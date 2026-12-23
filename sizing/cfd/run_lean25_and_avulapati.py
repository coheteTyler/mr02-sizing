"""Run the 2.5 deg lean VOF case, the Avulapati speed pair, the WSL deck check, and the summary plot.

Idempotent: a case whose interFoam log reached the requested end time and whose
fields were reconstructed is not solved again. Uses at most 4 MPI ranks.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cfd.geometries.lean25_and_avulapati import (  # noqa: E402
    AVU_END_S,
    AVU_U_LOW,
    AVU_U_MR02,
    CFD_ROOT,
    LEAN25_ID,
    N_PROCS,
    TIER2_DX_M,
    TIER2_END_S,
    TIER2_U_DIESEL,
    TIER2_U_GOX,
    _round_metrics,
    avulapati_point,
    build_avulapati_case,
    build_lean25_vof_case,
    case_status,
    comparison_block,
    compute_lean25_evaluation,
    geometry_block,
    lean25_frame,
    lean25_screen,
    momentum_flux_ratio_j,
    postprocess_avulapati,
    postprocess_lean25,
    prepare_mesh,
    reconstruct_only,
    solve_interfoam,
    tier2_grid,
    write_lean25_rows,
)
from cfd.openfoam import detect_openfoam, read_patch_area  # noqa: E402
from cfd.wsl_export.generate_wsl_deck import generate_decks, load_config, validate_deck, validated_mesh  # noqa: E402

# read_patch_area is imported via the geometry module's re-export? It is not.
# Import it from openfoam directly below if the name is missing.

RUNS = CFD_ROOT / "runs"
RESULTS = CFD_ROOT / "results"
PLOTS = CFD_ROOT / "plots"
SUMMARY_PATH = RESULTS / "lean25_avulapati_summary.json"
PLOT_PATH = PLOTS / "lean25_and_avulapati_vof.png"
M2_PATH = RESULTS / "milestone2_summary.json"
LEAN_CASE = RUNS / "vof_lean25_lam2p5"
LEAN_ROWS = RUNS / "vof_lean25_row.json"
AVU_LOW = RUNS / "vof_avulapati_ul5"
AVU_HIGH = RUNS / "vof_avulapati_ul15p76"
WSL_DECKS = CFD_ROOT / "wsl_export" / "decks"


def _prepare_case(case_dir: Path, end_time_s: float, build, of_env) -> str:
    """Build and mesh a case that still needs a solve. Return skip, reconstruct, or ready."""
    status = case_status(case_dir, end_time_s)
    print(f"{case_dir.name}: {status}", flush=True)
    if status in ("skip", "reconstruct"):
        return status
    # A live solver in this directory owns the mesh. Rebuilding would delete it.
    for pid_cwd in Path("/proc").glob("[0-9]*/cwd"):
        try:
            if pid_cwd.resolve() == case_dir.resolve() and "interFoam" in Path(f"/proc/{pid_cwd.parts[-2]}/cmdline").read_bytes().replace(b"\x00", b" ").decode():
                raise RuntimeError(f"{case_dir.name} interFoam is still running; not rebuilding")
        except (FileNotFoundError, PermissionError, OSError):
            continue
    build()
    mesh = prepare_mesh(case_dir, of_env)
    print(f"{case_dir.name}: mesh cells={mesh['cells']} ok={mesh['ok']}", flush=True)
    return "ready"


def _finish_case(case_dir: Path, end_time_s: float, status: str, of_env, timeout_s: int) -> None:
    if status == "skip":
        return
    if status == "reconstruct":
        reconstruct_only(case_dir, of_env)
        return
    solve_interfoam(case_dir, N_PROCS, of_env, timeout_s=timeout_s)
    if case_status(case_dir, end_time_s) != "skip":
        raise RuntimeError(f"{case_dir.name} did not finish")


def _check_patches(case_dir: Path, minima_m2: dict[str, float]) -> None:
    for name, amin in minima_m2.items():
        area = read_patch_area(case_dir, name)
        print(f"{case_dir.name}: patch {name} area={area:.6e} m^2", flush=True)
        if area < amin:
            raise RuntimeError(f"{case_dir.name} patch {name} area {area:.3e} m^2 is below {amin:.3e}")


def make_plot(lean_plot, lean, panels, low_plot, low, high_plot, high, path: Path) -> None:
    fig, axes = plt.subplots(2, 3, figsize=(14.6, 8.6), constrained_layout=True)

    ax = axes[0, 0]
    sb, sf = np.meshgrid(lean_plot["sb_mm"], lean_plot["sf_mm"], indexing="ij")
    cf = ax.contourf(sf, sb, lean_plot["alpha"], levels=np.linspace(0.05, 1.0, 16), cmap="Blues")
    fan = np.linspace(0.0, 13.0, 40)
    ax.plot(fan * np.tan(np.radians(30.0)), fan, "k--", lw=1.0, label="30 deg")
    ax.plot(-fan * np.tan(np.radians(30.0)), fan, "k--", lw=1.0)
    ax.plot(0.0, 0.0, "ko", ms=4)
    ax.plot(0.0, lean_plot["s_b_C_mm"], "r*", ms=9, label=f"C s={lean_plot['s_b_C_mm']:.2f} mm")
    ax.set_xlim(-8.5, 8.5)
    ax.set_ylim(-1.5, 13.5)
    ax.set_xlabel("sheet lateral f [mm]")
    ax.set_ylabel("s_b from I [mm]")
    ax.set_title(
        "2.5 deg lean, 0.40 mm interFoam\n"
        f"pre phi {lean['phi_pre_alpha05_deg']:.1f} deg, post {lean['phi_post_alpha01_deg']:.1f} deg\n"
        f"GOX bypass {lean['gox_bypass_vof_a005_pct']:.1f}%, deflect {lean['spray_deflection_deg']:.1f} deg",
        fontsize=9,
    )
    ax.legend(fontsize=7, loc="lower right")
    fig.colorbar(cf, ax=ax, fraction=0.046, pad=0.04).set_label("alpha")

    labels = ["a", "c", "e", "lean25"]
    colors = ["#4c78a8", "#f58518", "#54a24b", "#e45756"]

    def bars(ax, key, ylabel, title):
        vals = [panels[k][key] for k in labels]
        ax.bar(labels, vals, color=colors)
        ax.set_ylabel(ylabel)
        ax.set_title(title, fontsize=9)
        ax.grid(axis="y", alpha=0.3)
        for i, v in enumerate(vals):
            ax.text(i, v, f"{v:.1f}", ha="center", va="bottom", fontsize=7)

    bars(axes[0, 1], "gox_bypass_vof_a005_pct", "bypass of rays with max alpha < 0.05 [%]", "VOF GOX bypass")
    bars(axes[0, 2], "spray_deflection_deg", "spray deflection [deg]", "Spray deflection from bisector")
    bars(axes[1, 0], "diesel_wall_clearance_mm", "clearance to R = 15.875 mm [mm]", "Diesel wall clearance")

    def sheet_panel(ax, plot, summary, title):
        yy, zz = np.meshgrid(plot["y_mm"], plot["z_mm"], indexing="ij")
        # alpha_sheet is (ny, nz); mirror across y = 0 for the symmetry plane.
        y_full = np.concatenate([-yy[::-1, :], yy])
        a_full = np.concatenate([plot["alpha_sheet"][::-1, :], plot["alpha_sheet"]], axis=0)
        z_full = np.concatenate([zz[::-1, :], zz], axis=0)
        cf = ax.contourf(y_full, z_full, a_full, levels=np.linspace(0.05, 1.0, 16), cmap="Blues")
        ax.axhline(plot["z_imp_mm"], color="k", ls=":", lw=0.8)
        ax.set_xlabel("sheet-plane y [mm]")
        ax.set_ylabel("z [mm]")
        brk = summary["centerline_breakup_s_mm"]
        brk_txt = "intact" if brk is None else f"break s={brk:.2f} mm"
        ax.set_title(
            f"{title}\n"
            f"h {summary['h_cfd_mm']:.3f} mm (Taylor {summary['h_taylor_mm']:.3f}), "
            f"defl {summary['normal_deflection_deg']:.1f} deg\n"
            f"spread sheet/jet {summary['phi_sheet_plane_deg']:.1f}/{summary['phi_jet_plane_deg']:.1f} deg, {brk_txt}",
            fontsize=8,
        )
        return cf

    cf_l = sheet_panel(axes[1, 1], low_plot, low, f"Avulapati geometry, U_l = {low['u_liquid_m_s']:.2f} m/s")
    sheet_panel(axes[1, 2], high_plot, high, f"Same hardware, U_l = {high['u_liquid_m_s']:.2f} m/s")
    fig.colorbar(cf_l, ax=axes[1, 1:], fraction=0.02, pad=0.01).set_label("alpha (quarter domain, mirrored)")

    fig.suptitle(
        "Lean-25 VOF vs panels a/c/e, and Avulapati gas-on-sheet at 5 m/s vs 15.76 m/s\n"
        "interFoam, 4 cores, -noFunctionObjects — fields from the runs on this machine",
        fontsize=11,
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def _plain_point(u_liquid: float) -> dict:
    spec = avulapati_point(u_liquid)
    out = {}
    for key, val in spec.items():
        if isinstance(val, np.ndarray):
            out[key] = [float(x) for x in val]
        else:
            out[key] = val
    return out


def main() -> None:
    of_env = detect_openfoam()
    print(f"OpenFOAM {of_env.flavor} {of_env.version}, np={N_PROCS}", flush=True)
    ev = compute_lean25_evaluation()
    screen = lean25_screen(ev)
    write_lean25_rows(LEAN_ROWS, ev)
    frame = lean25_frame(LEAN_ROWS, ev)
    print(
        f"lean25 screen feasible={screen['feasible']} strict={screen['strict']} "
        f"s_b={frame['s_b_m']*1e3:.4f} mm graze={frame['graze_deg']:.2f} deg",
        flush=True,
    )

    def build_lean():
        build_lean25_vof_case(LEAN_CASE, LEAN_ROWS, N_PROCS)

    def build_low():
        build_avulapati_case(AVU_LOW, AVU_U_LOW, N_PROCS)

    def build_high():
        build_avulapati_case(AVU_HIGH, AVU_U_MR02, N_PROCS)

    # Mesh every case before the long lean25 solve so a bad inlet fails in seconds.
    st_low = _prepare_case(AVU_LOW, AVU_END_S, build_low, of_env)
    st_high = _prepare_case(AVU_HIGH, AVU_END_S, build_high, of_env)
    st_lean = _prepare_case(LEAN_CASE, TIER2_END_S, build_lean, of_env)
    _check_patches(AVU_LOW, {"liquidInlet": 5e-8, "gasInlet": 5e-8})
    _check_patches(AVU_HIGH, {"liquidInlet": 5e-8, "gasInlet": 5e-8})
    _check_patches(LEAN_CASE, {"diesel1": 0.5e-6, "diesel2": 0.5e-6, "gox": 2.0e-6})

    _finish_case(LEAN_CASE, TIER2_END_S, st_lean, of_env, timeout_s=7200)
    _finish_case(AVU_LOW, AVU_END_S, st_low, of_env, timeout_s=500)
    _finish_case(AVU_HIGH, AVU_END_S, st_high, of_env, timeout_s=500)

    print("post-processing", flush=True)
    lean_summary, lean_plot = postprocess_lean25(LEAN_CASE, frame)
    low_raw, low_plot = postprocess_avulapati(AVU_LOW)
    high_raw, high_plot = postprocess_avulapati(AVU_HIGH)
    low = _round_metrics(low_raw)
    high = _round_metrics(high_raw)
    milestone2 = json.loads(M2_PATH.read_text())
    nx, ny, nz = tier2_grid(LEAN25_ID, TIER2_DX_M)

    print("WSL decks", flush=True)
    wsl_config = load_config()
    generate_decks(WSL_DECKS, wsl_config)
    validate_id = str(wsl_config.get("validate_panel", "lean25"))
    vcase = WSL_DECKS / validate_id
    expected_cells = 1
    gx, gy, gz = tier2_grid(validate_id, float(wsl_config["dx_m"]))
    expected_cells = gx * gy * gz
    cached = validated_mesh(vcase)
    if cached and cached["cells"] == expected_cells:
        wsl_mesh = cached
        print(f"WSL {validate_id} mesh already checked, cells={wsl_mesh['cells']}", flush=True)
    else:
        print(f"validating WSL deck {vcase}", flush=True)
        wsl_mesh = validate_deck(vcase)
    if not wsl_mesh["ok"] or wsl_mesh["cells"] != expected_cells:
        raise RuntimeError(f"WSL mesh check failed: {wsl_mesh}, expected {expected_cells}")

    j_mr02 = momentum_flux_ratio_j()
    summary = {
        "openfoam": {"flavor": of_env.flavor, "version": of_env.version, "n_procs": N_PROCS, "flag": "-noFunctionObjects"},
        "lean25": {
            "case_dir": str(LEAN_CASE),
            "geometry": geometry_block(frame, ev, screen),
            "grid": {
                "dx_target_m": TIER2_DX_M,
                "dims": [nx, ny, nz],
                "cells_expected": nx * ny * nz,
                "end_time_s": TIER2_END_S,
                "u_diesel_m_s": TIER2_U_DIESEL,
                "u_gox_m_s": TIER2_U_GOX,
                "momentum_flux_ratio_J": j_mr02,
            },
            **{k: lean_summary[k] for k in lean_summary if k != "panel_id"},
        },
        "comparison_to_milestone2": comparison_block(lean_summary, milestone2),
        "avulapati_2012": {
            "reference": "Avulapati, Anand and Ravikrishna, ICLASS 2012, Contribution 1215",
            "paper_inputs": {
                "d_liquid_m": 0.76e-3,
                "d_gas_m": 1.1e-3,
                "included_angles_deg": [60, 90, 120],
                "simulated_included_angle_deg": 90,
                "liquid_speed_range_m_s": [1.8, 7.3],
                "gas_flow_lpm_at_90deg_smd": 10.0,
            },
            "modeling": {
                "free_jet_l_over_d": 4.0,
                "free_jet_length_note": "Abstract does not state the orifice-to-impingement distance; L/d = 4 matches the MR-02 diesel jets.",
                "liquid": "water at 20 C, 1 atm (abstract does not name the liquid)",
                "gas": "dry air at 20 C, 1 atm; speed = 10 L/min divided by the 1.1 mm orifice area",
                "gravity": "omitted, consistent with the MR-02 VOF cases",
                "domain": "quarter domain, symmetry on the sheet plane and the jet plane",
                "h_definition": "symmetry-completed integral of alpha along the sheet normal (mass thickness)",
                "deflection_definition": "atan2(alpha-weighted |U_normal|, alpha-weighted downstream U) for liquid downstream of impingement",
                "breakup_definition": "first station along the centerline where max alpha falls below 0.1 after the sheet has reached alpha 0.2",
            },
            "inputs_low_5ms": _plain_point(AVU_U_LOW),
            "inputs_15p76ms": _plain_point(AVU_U_MR02),
            "low_5ms": low,
            "mr02_15p76ms": high,
        },
        "wsl_fine_grid": {
            "dx_m": float(wsl_config["dx_m"]),
            "solver": wsl_config["solver"],
            "panels": list(wsl_config["panels"]),
            "core_counts": [int(n) for n in wsl_config["core_counts"]],
            "validated_panel": validate_id,
            "validated_case": str(vcase),
            "mesh": wsl_mesh,
            "cells_expected": expected_cells,
        },
    }
    # Drop the large direction vector duplicate's non-json pieces already handled.
    RESULTS.mkdir(parents=True, exist_ok=True)
    SUMMARY_PATH.write_text(json.dumps(summary, indent=1) + "\n")
    print(f"wrote {SUMMARY_PATH}", flush=True)

    make_plot(lean_plot, lean_summary, summary["comparison_to_milestone2"]["panels"], low_plot, low, high_plot, high, PLOT_PATH)
    print(f"wrote {PLOT_PATH}", flush=True)
    print(
        f"lean25 bypass={lean_summary['gox_bypass_vof_a005_pct']} "
        f"defl={lean_summary['spray_deflection_deg']} "
        f"wall_d={lean_summary['diesel_wall_clearance_mm']} "
        f"wall_g={lean_summary['gox_wall_clearance_mm']}",
        flush=True,
    )
    print(
        f"avulapati low h={low['h_cfd_mm']:.4f} phi_s/j={low['phi_sheet_plane_deg']:.2f}/{low['phi_jet_plane_deg']:.2f} "
        f"defl={low['normal_deflection_deg']:.2f} J={low['momentum_flux_ratio_J']:.3f}",
        flush=True,
    )
    print(
        f"avulapati high h={high['h_cfd_mm']:.4f} phi_s/j={high['phi_sheet_plane_deg']:.2f}/{high['phi_jet_plane_deg']:.2f} "
        f"defl={high['normal_deflection_deg']:.2f} J={high['momentum_flux_ratio_J']:.3f}",
        flush=True,
    )


if __name__ == "__main__":
    main()
