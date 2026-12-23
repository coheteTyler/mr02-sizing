"""Track 3 (MSE-8) Panel c Grid-Convergence (GCI) & Off-Design Pc = 4-6 bar Sweep.

Runs:
  1. 3-grid GCI study on MR-02 panel c (0.55 mm coarse, 0.40 mm baseline, 0.30 mm fine)
     using Roache/Celik GCI (cfd.mesh_convergence.grid_convergence) on:
       - GOX bypass % (ray-traced VOF alpha < 0.05)
       - Diesel wall clearance (mm)
       - Pre-hit sheet half-angle (alpha >= 0.5, deg)
  2. Off-design Pc = 4, 5, 6 bar sweep on panel c (constant mdot_diesel=0.312, mdot_gox=0.088 kg/s)
     with physical GOX density & velocity scaling (rho_g ~ Pc, u_g ~ 1/Pc, J ~ 1/Pc)
     plus stability & acoustic screening (cfd.stability_and_acoustic).

All solver calls pass -noFunctionObjects (Debian OpenFOAM ESI v1912) and cap at <= 6 CPU cores.
All predictions are labeled PREDICTED.
"""
from __future__ import annotations

import json
import math
import shutil
import time
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .geometries.mr02_vof import build_mr02_tier2_vof_case, load_angled_panel
from .mesh_convergence import grid_convergence
from .openfoam import (
    OpenFOAMEnv,
    detect_openfoam,
    foam_header,
    list_time_dirs,
    parse_check_mesh,
    read_cell_centers,
    read_internal_scalar,
    read_internal_vector,
    read_patch_area,
    run_foam_cmd,
)
from .postprocess_m2 import _basis_perp, _build_3d_interpolator, parse_vof_log
from .schema import IN_TO_M, mr02_diesel_props, mr02_gox_props
from .stability_and_acoustic import (
    cylindrical_chamber_modes,
    feed_system_chug,
    ideal_gas_sound_speed,
    liquid_flow_sensitivity,
    screen_hewitt,
    screen_like_impinging_stiffness,
    stiffness_ratio,
)

CFD_ROOT = Path(__file__).resolve().parent
RUNS_DIR = CFD_ROOT / "runs"
RESULTS_DIR = CFD_ROOT / "results"
PLOTS_DIR = CFD_ROOT / "plots"

# Nominal MR-02 panel c operating point (Pc = 5.0 bar)
U_DIESEL_NOM = 15.76
U_GOX_NOM = 180.5
PC_NOM_BAR = 5.0
DP_DIESEL_NOM_PA = 4.5e5  # 4.5 bar nominal diesel injector dP (constant at constant mdot)
D_DIESEL_M = (1.0 / 16.0) * IN_TO_M
D_GOX_M = (5.0 / 32.0) * IN_TO_M
R_CHAMBER_M = 0.625 * IN_TO_M
L_CHAMBER_M = 0.120  # 120 mm representative MR-02 GG chamber length for acoustic/chug screening


def compute_offdesign_flow_point(pc_bar: float) -> dict[str, float]:
    """Scale GOX density, velocity, and momentum flux ratio J with Pc at constant mdot."""
    if pc_bar <= 0.0:
        raise ValueError("pc_bar must be positive")
    f = mr02_diesel_props()
    o = mr02_gox_props(pc_bar * 1e5)
    u_d = U_DIESEL_NOM
    # At constant mdot_gox and constant T_gox, rho_g ~ Pc so u_g = u_g_nom * (Pc_nom / Pc)
    u_g = U_GOX_NOM * (PC_NOM_BAR / pc_bar)
    j_ratio = (o.rho * u_g ** 2) / (f.rho * u_d ** 2)
    vr = u_g / u_d
    return {
        "pc_bar": float(pc_bar),
        "rho_diesel_kg_m3": float(f.rho),
        "rho_gox_kg_m3": float(o.rho),
        "u_diesel_m_s": float(u_d),
        "u_gox_m_s": float(u_g),
        "J": float(j_ratio),
        "VR": float(vr),
    }


def evaluate_stability_margins(pc_bar: float) -> dict[str, Any]:
    """Evaluate SP-8089 stiffness, Helmholtz chug, cylindrical modes, and Hewitt margin at Pc."""
    pc_pa = pc_bar * 1e5
    f = mr02_diesel_props()
    dp_over_pc = stiffness_ratio(DP_DIESEL_NOM_PA, pc_pa)
    stiff = screen_like_impinging_stiffness(dp_over_pc)
    sens = liquid_flow_sensitivity(dp_over_pc)

    # Fuel-rich diesel/GOX GG exhaust at T0 ~ 840 K, gamma ~ 1.25, R ~ 330 J/(kg*K)
    gamma_gg = 1.25
    r_gg = 330.0
    t0_gg = 840.0
    c_sound = ideal_gas_sound_speed(gamma_gg, r_gg, t0_gg)
    modes = cylindrical_chamber_modes(c_sound, length_m=L_CHAMBER_M, radius_m=R_CHAMBER_M)

    # Lumped Helmholtz chug: V_c = pi * R_ch^2 * L_ch, 1/4 in OD (0.18 in ID) x 0.30 m diesel feed line
    v_ch = math.pi * R_CHAMBER_M ** 2 * L_CHAMBER_M
    a_feed = math.pi * (0.5 * 0.18 * IN_TO_M) ** 2
    chug = feed_system_chug(
        gamma=gamma_gg,
        pc_pa=pc_pa,
        rho_feed_kg_m3=f.rho,
        feed_length_m=0.30,
        feed_area_m2=a_feed,
        volume_m3=v_ch,
    )
    hewitt = screen_hewitt(D_DIESEL_M, U_DIESEL_NOM, modes_hz=modes, like_on_like=True)
    return {
        "status": "PREDICTED",
        "pc_bar": float(pc_bar),
        "dp_diesel_bar": round(DP_DIESEL_NOM_PA * 1e-5, 3),
        "dp_over_pc": round(dp_over_pc, 4),
        "flow_sensitivity_dmdot_dpc": round(sens, 4),
        "stiffness_screen": stiff["status"],
        "helmholtz_chug_hz": round(float(chug["frequency_hz"]), 2),
        "sound_speed_m_s": round(c_sound, 1),
        "mode_1T_hz": round(float(modes["1T"]), 1),
        "mode_1L_hz": round(float(modes["1L"]), 1),
        "hewitt_do_over_v_us": round(float(hewitt["d_over_v_s"]) * 1e6, 2),
        "hewitt_f_inj_hz": round(float(hewitt["f_inj_hz"]), 1),
        "hewitt_status": hewitt["status"],
    }


def postprocess_panel_c_case(case_dir: Path, panel_id: str = "c") -> dict[str, Any]:
    """Postprocess any panel c Tier 2 VOF case identically to Milestone 2 postprocess_m2.py."""
    mesh = parse_check_mesh((case_dir / "log.checkMesh").read_text())
    vof = parse_vof_log((case_dir / "log.interFoam").read_text())
    geom = load_angled_panel(panel_id)
    cc = read_cell_centers(case_dir)
    tdirs = [(t, p) for t, p in list_time_dirs(case_dir) if t >= 1.2e-3 - 1e-9]
    if not tdirs:
        tdirs = list_time_dirs(case_dir)[-1:]
    alpha = np.mean([read_internal_scalar(p / "alpha.diesel") for _, p in tdirs], axis=0)
    U = np.mean([read_internal_vector(p / "U") for _, p in tdirs], axis=0)

    interp_a = _build_3d_interpolator(cc, alpha)

    rel = cc - geom["I"]
    s_b = rel @ geom["b"]
    s_f = rel @ geom["f"]
    s_n = rel @ geom["n"]

    # 1. Pre-GOX sheet half-angle at s_b = 3.5 mm
    m_pre = (np.abs(s_b - 3.5e-3) < 0.6e-3) & (np.abs(s_n) < 1.2e-3)
    f_pre_05 = float(np.max(np.abs(s_f[m_pre][alpha[m_pre] >= 0.5]))) if np.any(alpha[m_pre] >= 0.5) else 0.0
    f_pre_01 = float(np.max(np.abs(s_f[m_pre][alpha[m_pre] >= 0.1]))) if np.any(alpha[m_pre] >= 0.1) else 0.0
    phi_pre_05 = math.degrees(math.atan2(f_pre_05, 3.5e-3))
    phi_pre_01 = math.degrees(math.atan2(f_pre_01, 3.5e-3))

    # 2. Post-GOX spray deflection & lateral spread
    m_post = (s_b > geom["s_b_m"] + 2.0e-3) & (s_b < geom["s_b_m"] + 6.0e-3) & (alpha >= 0.05)
    if np.any(m_post):
        w_post = alpha[m_post]
        centroid = np.sum(cc[m_post] * w_post[:, None], axis=0) / w_post.sum()
        v_spray = centroid - geom["C"]
        v_spray = v_spray / max(float(np.linalg.norm(v_spray)), 1e-12)
        deflect_deg = math.degrees(math.acos(min(1.0, max(-1.0, float(np.dot(v_spray, geom["b"]))))))
        n_shift_mm = float(np.dot(centroid - geom["I"], geom["n"]) * 1e3)
    else:
        deflect_deg = 0.0
        n_shift_mm = 0.0

    m_p4 = (np.abs(s_b - (geom["s_b_m"] + 4.0e-3)) < 0.8e-3) & (alpha >= 0.1)
    if m_p4.sum() > 0:
        f_p4 = float(np.percentile(np.abs(s_f[m_p4]), 95))
        phi_post_01 = math.degrees(math.atan2(f_p4, geom["s_b_m"] + 4.0e-3))
    else:
        phi_post_01 = 0.0

    # 3. 3D Ray-traced GOX bypass through time-averaged VOF alpha field
    r_ox = 0.5 * D_GOX_M
    u_perp, v_perp = _basis_perp(geom["d_ox"])
    xs_d = np.linspace(-r_ox, r_ox, 31)
    Xg, Yg = np.meshgrid(xs_d, xs_d)
    disk = Xg ** 2 + Yg ** 2 <= r_ox ** 2
    origins = geom["G"] + Xg[disk][:, None] * u_perp + Yg[disk][:, None] * v_perp
    L_gc = float(np.linalg.norm(geom["C"] - geom["G"]))
    ts = np.linspace(0.5 * L_gc, L_gc + 6.0e-3, 80)
    pts = origins[:, None, :] + ts[None, :, None] * geom["d_ox"][None, None, :]
    a_rays = interp_a(pts.reshape(-1, 3)).reshape(len(origins), len(ts))
    max_a_per_ray = a_rays.max(axis=1)
    gox_bypass_005_pct = float(np.mean(max_a_per_ray < 0.05) * 100.0)
    gox_bypass_010_pct = float(np.mean(max_a_per_ray < 0.10) * 1e2)

    # 4. Wall impingement check at R_ch = 0.625 in = 15.875 mm for z in [4, 19] mm
    r_cyl = np.hypot(cc[:, 0], cc[:, 1])
    m_d = (cc[:, 2] >= 4.0e-3) & (cc[:, 2] <= 19.0e-3) & (alpha >= 0.05)
    r_max_d_mm = float(r_cyl[m_d].max() * 1e3) if m_d.sum() > 0 else 0.0
    diesel_clr_mm = R_CHAMBER_M * 1e3 - r_max_d_mm

    return {
        "status": "PREDICTED",
        "case_name": case_dir.name,
        "mesh": mesh,
        "vof": vof,
        "snapshots_ms": [round(t * 1e3, 3) for t, _ in tdirs],
        "patch_areas_mm2": {
            p: round(read_patch_area(case_dir, p) * 1e6, 3) for p in ("diesel1", "diesel2", "gox")
        },
        "phi_pre_alpha05_deg": round(phi_pre_05, 2),
        "phi_pre_alpha01_deg": round(phi_pre_01, 2),
        "phi_post_alpha01_deg": round(phi_post_01, 2),
        "gox_bypass_vof_a005_pct": round(gox_bypass_005_pct, 2),
        "gox_bypass_vof_a010_pct": round(gox_bypass_010_pct, 2),
        "spray_deflection_deg": round(deflect_deg, 2),
        "sheet_normal_shift_mm": round(n_shift_mm, 2),
        "max_diesel_r_mm": round(r_max_d_mm, 2),
        "diesel_wall_clearance_mm": round(diesel_clr_mm, 2),
        "wall_hit_diesel": bool(diesel_clr_mm < 0.0),
    }


def _case_is_done(case_dir: Path, end_time_s: float = 1.8e-3) -> bool:
    log_p = case_dir / "log.interFoam"
    if not log_p.exists():
        return False
    vof = parse_vof_log(log_p.read_text())
    if not vof.get("completed", False):
        return False
    tdirs = list_time_dirs(case_dir)
    return any(abs(t - end_time_s) < 1e-4 for t, _ in tdirs)


def _run_panel_c_case(
    case_dir: Path,
    *,
    dx_target_m: float,
    pc_bar: float,
    u_gox_m_s: float,
    of_env: OpenFOAMEnv,
    n_procs: int = 6,
    end_time_s: float = 1.8e-3,
    write_interval_s: float = 0.3e-3,
    timeout_s: int = 2400,
) -> dict[str, Any]:
    """Build, mesh, decompose, solve, reconstruct, and postprocess a panel c VOF case."""
    if _case_is_done(case_dir, end_time_s):
        print(f"  [reuse] {case_dir.name} already completed.", flush=True)
        return postprocess_panel_c_case(case_dir)

    if case_dir.exists():
        shutil.rmtree(case_dir)

    t0 = time.monotonic()
    f = mr02_diesel_props()
    o = mr02_gox_props(pc_bar * 1e5)
    build_mr02_tier2_vof_case(
        case_dir,
        panel_id="c",
        u_diesel_m_s=U_DIESEL_NOM,
        u_gox_m_s=u_gox_m_s,
        pc_bar=pc_bar,
        liquid=f,
        gas=o,
        end_time_s=end_time_s,
        write_interval_s=write_interval_s,
        n_procs=n_procs,
        dx_target_m=dx_target_m,
    )
    # Override decomposeParDict to match exact n_procs (e.g. 6 -> 2x3x1) with simple decomp
    decomp_n = {1: "(1 1 1)", 2: "(2 1 1)", 4: "(2 2 1)", 6: "(2 3 1)"}[n_procs]
    (case_dir / "system" / "decomposeParDict").write_text(
        foam_header("dictionary", "decomposeParDict", "system")
        + f"numberOfSubdomains {n_procs};\nmethod simple;\nsimpleCoeffs {{ n {decomp_n}; delta 0.001; }}\n"
    )

    for cmd, logn, to in [
        (["blockMesh", "-noFunctionObjects"], "log.blockMesh", 120),
        (["topoSet", "-noFunctionObjects"], "log.topoSet", 120),
        (["createPatch", "-overwrite", "-noFunctionObjects"], "log.createPatch", 120),
        (["checkMesh", "-noFunctionObjects"], "log.checkMesh", 120),
    ]:
        rc, txt = run_foam_cmd(case_dir, cmd, logn, of_env=of_env, timeout_s=to)
        if rc != 0:
            raise RuntimeError(f"{cmd[0]} failed ({rc}) on {case_dir.name}: {txt[-600:]}")

    mesh = parse_check_mesh((case_dir / "log.checkMesh").read_text())
    if not mesh.get("ok", False):
        raise RuntimeError(f"checkMesh failed on {case_dir.name}: {mesh}")

    print(
        f"  [solve] {case_dir.name}: {mesh['cells']:,} cells, Pc={pc_bar:.1f} bar, "
        f"u_gox={u_gox_m_s:.1f} m/s, np={n_procs}...",
        flush=True,
    )
    rc, txt = run_foam_cmd(case_dir, ["decomposePar", "-force", "-noFunctionObjects"], "log.decomposePar", of_env=of_env, timeout_s=180)
    if rc != 0:
        raise RuntimeError(f"decomposePar failed ({rc}) on {case_dir.name}: {txt[-600:]}")

    rc, txt = run_foam_cmd(
        case_dir,
        ["mpirun", "--oversubscribe", "-np", str(n_procs), "interFoam", "-parallel", "-noFunctionObjects"],
        "log.interFoam",
        of_env=of_env,
        timeout_s=timeout_s,
    )
    if rc != 0:
        raise RuntimeError(f"interFoam failed ({rc}) on {case_dir.name}: {txt[-800:]}")

    rc, txt = run_foam_cmd(case_dir, ["reconstructPar", "-noFunctionObjects"], "log.reconstructPar", of_env=of_env, timeout_s=300)
    if rc != 0:
        raise RuntimeError(f"reconstructPar failed ({rc}) on {case_dir.name}: {txt[-600:]}")

    wall_s = time.monotonic() - t0
    res = postprocess_panel_c_case(case_dir)
    res["wall_time_s"] = round(wall_s, 1)
    print(
        f"  [done]  {case_dir.name} ({wall_s:.1f} s): bypass={res['gox_bypass_vof_a005_pct']}%, "
        f"clr={res['diesel_wall_clearance_mm']} mm, phi_pre={res['phi_pre_alpha05_deg']} deg",
        flush=True,
    )
    return res


def make_gci_offdesign_plot(summary: dict[str, Any], out_path: Path) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(13, 9.2), dpi=160)
    fig.suptitle("MR-02 Panel c: 3-Grid GCI Study & Off-Design Pc = 4–6 bar Sweep (PREDICTED)", fontsize=13, fontweight="bold")

    # Data for GCI (fine -> medium -> coarse)
    grids = summary["gci_grids"]
    hs = [grids["fine"]["h_mm"], grids["medium"]["h_mm"], grids["coarse"]["h_mm"]]
    byp = [grids["fine"]["gox_bypass_vof_a005_pct"], grids["medium"]["gox_bypass_vof_a005_pct"], grids["coarse"]["gox_bypass_vof_a005_pct"]]
    clr = [grids["fine"]["diesel_wall_clearance_mm"], grids["medium"]["diesel_wall_clearance_mm"], grids["coarse"]["diesel_wall_clearance_mm"]]
    phi = [grids["fine"]["phi_pre_alpha05_deg"], grids["medium"]["phi_pre_alpha05_deg"], grids["coarse"]["phi_pre_alpha05_deg"]]
    gci = summary["gci_analysis"]

    # Panel 1: GCI GOX bypass & wall clearance vs h
    ax = axes[0, 0]
    ax2 = ax.twinx()
    l1 = ax.plot(hs, byp, "o-", color="#1f77b4", lw=2, ms=7, label="GOX bypass (%)")
    l2 = ax2.plot(hs, clr, "s--", color="#d62728", lw=2, ms=7, label="Diesel wall clr (mm)")
    if gci["gox_bypass_vof_a005_pct"].get("phi_ext") is not None:
        ax.scatter([0.0], [gci["gox_bypass_vof_a005_pct"]["phi_ext"]], marker="*", s=130, color="#1f77b4", label=r"$\phi_{\mathrm{ext}}$ bypass")
    if gci["diesel_wall_clearance_mm"].get("phi_ext") is not None:
        ax2.scatter([0.0], [gci["diesel_wall_clearance_mm"]["phi_ext"]], marker="*", s=130, color="#d62728", label=r"$\phi_{\mathrm{ext}}$ clr")
    ax.set_xlabel("Representative cell size h (mm)")
    ax.set_ylabel("GOX bypass (%)", color="#1f77b4")
    ax2.set_ylabel("Diesel wall clearance (mm)", color="#d62728")
    gci_b = gci["gox_bypass_vof_a005_pct"].get("gci_fine")
    gci_c = gci["diesel_wall_clearance_mm"].get("gci_fine")
    ax.set_title(
        f"GCI Convergence: bypass GCI_fine={100*gci_b:.2f}% | clr GCI_fine={100*gci_c:.2f}%"
        if (gci_b is not None and gci_c is not None) else "GCI Convergence (Bypass & Wall Clearance)"
    )
    ax.grid(True, alpha=0.3)
    lines = l1 + l2
    ax.legend(lines, [l.get_label() for l in lines], loc="best", fontsize=8.5)

    # Panel 2: GCI Pre-hit sheet half-angle vs h
    ax = axes[0, 1]
    ax.plot(hs, phi, "D-", color="#2ca02c", lw=2, ms=7, label=r"$\phi_{\mathrm{pre}}$ ($\alpha \geq 0.5$)")
    if gci["phi_pre_alpha05_deg"].get("phi_ext") is not None:
        ax.scatter([0.0], [gci["phi_pre_alpha05_deg"]["phi_ext"]], marker="*", s=130, color="#2ca02c", label=r"Richardson $\phi_{\mathrm{ext}}$")
    for h_v, p_v, lbl in zip(hs, phi, ["Fine (0.30 mm)", "Med (0.40 mm)", "Coarse (0.55 mm)"]):
        ax.annotate(f"{lbl}\n{p_v:.1f}°", (h_v, p_v), textcoords="offset points", xytext=(0, 8), ha="center", fontsize=8)
    gci_p = gci["phi_pre_alpha05_deg"].get("gci_fine")
    ax.set_title(
        f"Pre-Hit Sheet Half-Angle GCI_fine = {100*gci_p:.2f}%"
        if gci_p is not None else "Pre-Hit Sheet Half-Angle GCI"
    )
    ax.set_xlabel("Representative cell size h (mm)")
    ax.set_ylabel("Pre-hit half-angle (deg)")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", fontsize=8.5)

    # Panel 3: Off-design Pc = 4, 5, 6 bar VOF metrics
    ax = axes[1, 0]
    ax2 = ax.twinx()
    od = summary["offdesign_pc_sweep"]
    pcs = [r["flow"]["pc_bar"] for r in od]
    od_byp = [r["cfd"]["gox_bypass_vof_a005_pct"] for r in od]
    od_clr = [r["cfd"]["diesel_wall_clearance_mm"] for r in od]
    od_j = [r["flow"]["J"] for r in od]
    l1 = ax.plot(pcs, od_byp, "o-", color="#1f77b4", lw=2, ms=7, label="GOX bypass (%)")
    l2 = ax2.plot(pcs, od_clr, "s--", color="#d62728", lw=2, ms=7, label="Wall clearance (mm)")
    ax2.axhline(0.0, color="#d62728", ls=":", lw=1.2, alpha=0.7)
    for pc_v, b_v, j_v in zip(pcs, od_byp, od_j):
        ax.annotate(f"J={j_v:.2f}", (pc_v, b_v), textcoords="offset points", xytext=(0, 8), ha="center", fontsize=8.5)
    ax.set_xticks(pcs)
    ax.set_xlabel("Chamber Pressure $P_c$ (bar)")
    ax.set_ylabel("GOX bypass (%)", color="#1f77b4")
    ax2.set_ylabel("Diesel wall clearance (mm)", color="#d62728")
    ax.set_title("Off-Design $P_c$ Sweep (Panel c, 0.40 mm): Bypass & Wall Clearance")
    ax.grid(True, alpha=0.3)
    lines = l1 + l2
    ax.legend(lines, [l.get_label() for l in lines], loc="best", fontsize=8.5)

    # Panel 4: Stability & Acoustic Margins across Pc = 4, 5, 6 bar
    ax = axes[1, 1]
    ax2 = ax.twinx()
    stiffs = [r["stability"]["dp_over_pc"] for r in od]
    chugs = [r["stability"]["helmholtz_chug_hz"] for r in od]
    l1 = ax.plot(pcs, stiffs, "o-", color="#9467bd", lw=2, ms=7, label=r"$\Delta P_{\mathrm{diesel}} / P_c$")
    ax.axhline(0.20, color="#9467bd", ls=":", lw=1.3, label="SP-8089 min (0.20)")
    l2 = ax2.plot(pcs, chugs, "^--", color="#ff7f0e", lw=2, ms=7, label="Helmholtz chug (Hz)")
    ax.set_xticks(pcs)
    ax.set_xlabel("Chamber Pressure $P_c$ (bar)")
    ax.set_ylabel(r"Injector Stiffness $\Delta P / P_c$", color="#9467bd")
    ax2.set_ylabel("Helmholtz Chug Frequency (Hz)", color="#ff7f0e")
    ax.set_title(f"Stability Margins (1T={od[1]['stability']['mode_1T_hz']:.0f} Hz, Hewitt={od[1]['stability']['hewitt_status']})")
    ax.grid(True, alpha=0.3)
    lines = l1 + l2
    ax.legend(lines, [l.get_label() for l in lines], loc="best", fontsize=8.5)

    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def main() -> None:
    of_env = detect_openfoam()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Existing baseline medium grid (0.40 mm, Pc = 5 bar)
    print("[1/5] Postprocessing baseline panel c (0.40 mm, Pc = 5.0 bar)...", flush=True)
    base_dir = RUNS_DIR / "mr02_tier2_panel_c"
    med_res = postprocess_panel_c_case(base_dir)
    med_res["h_mm"] = 0.40
    print(f"  baseline (0.40 mm): {med_res['mesh']['cells']:,} cells, bypass={med_res['gox_bypass_vof_a005_pct']}%, clr={med_res['diesel_wall_clearance_mm']} mm", flush=True)

    # 2. Coarse grid (0.55 mm, Pc = 5 bar)
    print("[2/5] Running coarse grid (0.55 mm, Pc = 5.0 bar)...", flush=True)
    coarse_res = _run_panel_c_case(
        RUNS_DIR / "panel_c_gci_coarse",
        dx_target_m=0.55e-3,
        pc_bar=5.0,
        u_gox_m_s=U_GOX_NOM,
        of_env=of_env,
        n_procs=6,
        timeout_s=600,
    )
    coarse_res["h_mm"] = 0.55

    # 3. Off-design Pc = 4.0 bar (0.40 mm)
    print("[3/5] Running off-design Pc = 4.0 bar (0.40 mm)...", flush=True)
    f4 = compute_offdesign_flow_point(4.0)
    pc4_res = _run_panel_c_case(
        RUNS_DIR / "panel_c_pc4",
        dx_target_m=0.40e-3,
        pc_bar=4.0,
        u_gox_m_s=f4["u_gox_m_s"],
        of_env=of_env,
        n_procs=6,
        timeout_s=1200,
    )

    # 4. Off-design Pc = 6.0 bar (0.40 mm)
    print("[4/5] Running off-design Pc = 6.0 bar (0.40 mm)...", flush=True)
    f6 = compute_offdesign_flow_point(6.0)
    pc6_res = _run_panel_c_case(
        RUNS_DIR / "panel_c_pc6",
        dx_target_m=0.40e-3,
        pc_bar=6.0,
        u_gox_m_s=f6["u_gox_m_s"],
        of_env=of_env,
        n_procs=6,
        timeout_s=1200,
    )

    # 5. Fine grid (0.30 mm, Pc = 5 bar)
    print("[5/5] Running fine grid (0.30 mm, Pc = 5.0 bar)...", flush=True)
    fine_res = _run_panel_c_case(
        RUNS_DIR / "panel_c_gci_fine",
        dx_target_m=0.30e-3,
        pc_bar=5.0,
        u_gox_m_s=U_GOX_NOM,
        of_env=of_env,
        n_procs=6,
        timeout_s=3600,
    )
    fine_res["h_mm"] = 0.30

    # Compute Roache/Celik 3-grid GCI
    v_domain = 20.0e-3 * 22.0e-3 * 21.6e-3  # exact panel c domain volume (m^3)
    n_cells_seq = [fine_res["mesh"]["cells"], med_res["mesh"]["cells"], coarse_res["mesh"]["cells"]]
    gci_out: dict[str, Any] = {}
    for key in ("gox_bypass_vof_a005_pct", "diesel_wall_clearance_mm", "phi_pre_alpha05_deg"):
        phi_seq = [fine_res[key], med_res[key], coarse_res[key]]
        r = grid_convergence(phi_seq, n_cells=n_cells_seq, volume_m3=v_domain, dimension=3, quantity=key)
        gci_out[key] = r.to_dict()

    f5 = compute_offdesign_flow_point(5.0)
    offdesign_rows = [
        {"flow": f4, "cfd": pc4_res, "stability": evaluate_stability_margins(4.0)},
        {"flow": f5, "cfd": med_res, "stability": evaluate_stability_margins(5.0)},
        {"flow": f6, "cfd": pc6_res, "stability": evaluate_stability_margins(6.0)},
    ]

    summary = {
        "status": "PREDICTED",
        "openfoam_version": of_env.version,
        "gci_grids": {
            "fine": fine_res,
            "medium": med_res,
            "coarse": coarse_res,
        },
        "gci_analysis": gci_out,
        "offdesign_pc_sweep": offdesign_rows,
    }
    out_json = RESULTS_DIR / "panel_c_gci_offdesign_summary.json"
    out_json.write_text(json.dumps(summary, indent=2))
    out_png = PLOTS_DIR / "panel_c_gci_and_offdesign.png"
    make_gci_offdesign_plot(summary, out_png)
    print(f"Saved {out_json} and {out_png}", flush=True)


if __name__ == "__main__":
    main()
