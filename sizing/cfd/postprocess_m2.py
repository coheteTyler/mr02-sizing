"""Post-process Milestone 2 VOF runs, save milestone2_summary.json, and generate plots."""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RegularGridInterpolator

from .correlations import (
    taylor_hasson_half_angle_for_fraction,
    taylor_hasson_sheet_mass_fraction,
    watson_radial_film,
)
from .geometries.mr02_vof import load_angled_panel
from .openfoam import (
    latest_time_dir,
    list_time_dirs,
    parse_check_mesh,
    parse_vof_log,
    read_cell_centers,
    read_internal_scalar,
    read_internal_vector,
    read_patch_area,
)
from .schema import IN_TO_M, mr02_diesel_props

CFD_ROOT = Path("/workspace/mr02/work/sizing/cfd")
RUNS_DIR = CFD_ROOT / "runs"
PLOTS_DIR = CFD_ROOT / "plots"
RESULTS_DIR = CFD_ROOT / "results"
R_CHAMBER_M = 0.625 * IN_TO_M  # 15.875 mm


def _basis_perp(d: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    a = np.array([1.0, 0.0, 0.0]) if abs(d[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = a - np.dot(a, d) * d
    u = u / np.linalg.norm(u)
    v = np.cross(d, u)
    return u, v


def _build_3d_interpolator(cc: np.ndarray, field: np.ndarray) -> RegularGridInterpolator:
    """Build fast RegularGridInterpolator for uniform/structured blockMesh hex grid."""
    xs = np.unique(np.round(cc[:, 0], 8))
    ys = np.unique(np.round(cc[:, 1], 8))
    zs = np.unique(np.round(cc[:, 2], 8))
    nx, ny, nz = len(xs), len(ys), len(zs)
    assert nx * ny * nz == len(cc), f"Grid mismatch: {nx}*{ny}*{nz} != {len(cc)}"
    # Map cell indices to (ix, iy, iz)
    ix = np.searchsorted(xs, np.round(cc[:, 0], 8))
    iy = np.searchsorted(ys, np.round(cc[:, 1], 8))
    iz = np.searchsorted(zs, np.round(cc[:, 2], 8))
    if field.ndim == 1:
        grid = np.zeros((nx, ny, nz), dtype=float)
        grid[ix, iy, iz] = field
    else:
        grid = np.zeros((nx, ny, nz, field.shape[1]), dtype=float)
        grid[ix, iy, iz, :] = field
    return RegularGridInterpolator((xs, ys, zs), grid, bounds_error=False, fill_value=0.0)


def postprocess_validation2() -> dict[str, Any]:
    case_dir = RUNS_DIR / "validation2_doublet_vof"
    mesh = parse_check_mesh((case_dir / "log.checkMesh").read_text())
    vof = parse_vof_log((case_dir / "log.interFoam").read_text())
    cc = read_cell_centers(case_dir)
    tdirs = [(t, p) for t, p in list_time_dirs(case_dir) if t >= 2.0e-3 - 1e-9]
    alpha = np.mean([read_internal_scalar(p / "alpha.diesel") for _, p in tdirs], axis=0)
    U = np.mean([read_internal_vector(p / "U") for _, p in tdirs], axis=0)

    x, y, z = cc[:, 0], cc[:, 1], cc[:, 2]
    z_imp = 5.20e-3
    stations = []
    for s_mm in [2.0, 4.0, 5.74, 6.10, 6.35, 8.0, 10.0, 12.0]:
        z_t = z_imp + s_mm * 1e-3
        m_sp = (x < 0.25e-3) & (np.abs(z - z_t) < 0.25e-3)
        ys, als = y[m_sp], alpha[m_sp]
        y05 = float(ys[als >= 0.5].max()) if np.any(als >= 0.5) else 0.0
        y01 = float(ys[als >= 0.1].max()) if np.any(als >= 0.1) else 0.0
        phi05 = math.degrees(math.atan2(y05, s_mm * 1e-3))
        phi01 = math.degrees(math.atan2(y01, s_mm * 1e-3))

        m_z = np.abs(z - z_t) < 0.25e-3
        flux = np.maximum(alpha[m_z] * U[m_z, 2], 0.0)
        order = np.argsort(y[m_z])
        ys_z = y[m_z][order]
        cum = np.cumsum(flux[order])
        if cum[-1] > 0:
            frac = cum / cum[-1]
            p90 = math.degrees(math.atan2(float(ys_z[np.searchsorted(frac, 0.90)]), s_mm * 1e-3))
            p95 = math.degrees(math.atan2(float(ys_z[np.searchsorted(frac, 0.95)]), s_mm * 1e-3))
        else:
            p90 = p95 = 0.0
        stations.append({
            "s_mm": s_mm,
            "phi_alpha05_deg": round(phi05, 2),
            "phi_alpha01_deg": round(phi01, 2),
            "phi_flux90_deg": round(p90, 2),
            "phi_flux95_deg": round(p95, 2),
        })

    gox_zone = [st for st in stations if 5.5 <= st["s_mm"] <= 6.5]
    mid_zone = [st for st in stations if 4.0 <= st["s_mm"] <= 10.0]
    return {
        "mesh": mesh,
        "vof": vof,
        "snapshots_ms": [round(t * 1e3, 3) for t, _ in tdirs],
        "stations": stations,
        "phi_at_gox_station_alpha05_deg": round(float(np.mean([s["phi_alpha05_deg"] for s in gox_zone])), 2),
        "phi_at_gox_station_flux90_deg": round(float(np.mean([s["phi_flux90_deg"] for s in gox_zone])), 2),
        "phi_mean_4_10mm_alpha05_deg": round(float(np.mean([s["phi_alpha05_deg"] for s in mid_zone])), 2),
        "phi_mean_4_10mm_flux90_deg": round(float(np.mean([s["phi_flux90_deg"] for s in mid_zone])), 2),
        "assumed_straight_ray_deg": 30.0,
        "taylor_hasson_mass_within_30deg_pct": round(100.0 * taylor_hasson_sheet_mass_fraction(30.0, 30.0), 1),
        "taylor_hasson_phi_90pct_deg": round(taylor_hasson_half_angle_for_fraction(0.90, 30.0), 1),
    }


def postprocess_mr02_panel(panel_id: str) -> tuple[dict[str, Any], dict[str, Any]]:
    case_dir = RUNS_DIR / f"mr02_tier2_panel_{panel_id}"
    mesh = parse_check_mesh((case_dir / "log.checkMesh").read_text())
    vof = parse_vof_log((case_dir / "log.interFoam").read_text())
    geom = load_angled_panel(panel_id)
    cc = read_cell_centers(case_dir)
    tdirs = [(t, p) for t, p in list_time_dirs(case_dir) if t >= 1.2e-3 - 1e-9]
    alpha = np.mean([read_internal_scalar(p / "alpha.diesel") for _, p in tdirs], axis=0)
    U = np.mean([read_internal_vector(p / "U") for _, p in tdirs], axis=0)

    interp_a = _build_3d_interpolator(cc, alpha)
    interp_U = _build_3d_interpolator(cc, U)

    rel = cc - geom["I"]
    s_b = rel @ geom["b"]
    s_f = rel @ geom["f"]
    s_n = rel @ geom["n"]

    # 1. Pre-GOX sheet half-angle at s_b = 3.5 mm (before GOX hit at ~6 mm)
    m_pre = (np.abs(s_b - 3.5e-3) < 0.6e-3) & (np.abs(s_n) < 1.2e-3)
    f_pre_05 = float(np.max(np.abs(s_f[m_pre][alpha[m_pre] >= 0.5]))) if np.any(alpha[m_pre] >= 0.5) else 0.0
    f_pre_01 = float(np.max(np.abs(s_f[m_pre][alpha[m_pre] >= 0.1]))) if np.any(alpha[m_pre] >= 0.1) else 0.0
    phi_pre_05 = math.degrees(math.atan2(f_pre_05, 3.5e-3))
    phi_pre_01 = math.degrees(math.atan2(f_pre_01, 3.5e-3))

    # 2. Post-GOX spray lateral spread and deflection angle
    m_post = (s_b > geom["s_b_m"] + 2.0e-3) & (s_b < geom["s_b_m"] + 6.0e-3) & (alpha >= 0.05)
    w_post = alpha[m_post]
    centroid = np.sum(cc[m_post] * w_post[:, None], axis=0) / w_post.sum()
    v_spray = centroid - geom["C"]
    v_spray = v_spray / np.linalg.norm(v_spray)
    deflect_deg = math.degrees(math.acos(min(1.0, float(np.dot(v_spray, geom["b"])))))
    n_shift_mm = float(np.dot(centroid - geom["I"], geom["n"]) * 1e3)
    # Effective post-GOX lateral half-angle at s_b = s_b_C + 4 mm
    m_p4 = (np.abs(s_b - (geom["s_b_m"] + 4.0e-3)) < 0.8e-3) & (alpha >= 0.1)
    if m_p4.sum() > 0:
        f_p4 = float(np.percentile(np.abs(s_f[m_p4]), 95))
        phi_post_01 = math.degrees(math.atan2(f_p4, geom["s_b_m"] + 4.0e-3))
    else:
        phi_post_01 = 0.0

    # 3. True 3D Ray-traced GOX bypass through time-averaged VOF alpha field
    # Sample uniform disk of diameter D_ox = 5/32 in at G along d_ox
    r_ox = 0.5 * (5.0 / 32.0) * IN_TO_M
    u_perp, v_perp = _basis_perp(geom["d_ox"])
    n_grid = 31
    xs_d = np.linspace(-r_ox, r_ox, n_grid)
    Xg, Yg = np.meshgrid(xs_d, xs_d)
    disk = Xg**2 + Yg**2 <= r_ox**2
    origins = geom["G"] + Xg[disk][:, None] * u_perp + Yg[disk][:, None] * v_perp  # (N_rays, 3)
    L_gc = float(np.linalg.norm(geom["C"] - geom["G"]))
    # Trace from 0.5*L_gc to L_gc + 6 mm in 80 steps
    ts = np.linspace(0.5 * L_gc, L_gc + 6.0e-3, 80)
    pts = origins[:, None, :] + ts[None, :, None] * geom["d_ox"][None, None, :]  # (N_rays, 80, 3)
    a_rays = interp_a(pts.reshape(-1, 3)).reshape(len(origins), len(ts))
    max_a_per_ray = a_rays.max(axis=1)
    gox_bypass_005_pct = float(np.mean(max_a_per_ray < 0.05) * 100.0)
    gox_bypass_010_pct = float(np.mean(max_a_per_ray < 0.10) * 100.0)

    # Also compute Eulerian momentum-flux retention 3 mm past C along d_ox
    d_c = (cc - geom["C"]) @ geom["d_ox"]
    u_dox = U @ geom["d_ox"]
    m_down = (np.abs(d_c - 3.0e-3) < 0.6e-3) & (u_dox > 30.0)
    if m_down.sum() > 0:
        mom_all = (1.0 - alpha[m_down]) * (u_dox[m_down] ** 2)
        mom_bypass = mom_all[(alpha[m_down] < 0.05) & (u_dox[m_down] > 90.0)].sum()
        euler_fast_bypass_pct = float(mom_bypass / max(mom_all.sum(), 1e-12) * 100.0)
    else:
        euler_fast_bypass_pct = 0.0

    # 4. Wall impingement check at R_ch = 0.625 in = 15.875 mm for z in [4, 19] mm
    r_cyl = np.hypot(cc[:, 0], cc[:, 1])
    m_d = (cc[:, 2] >= 4.0e-3) & (cc[:, 2] <= 19.0e-3) & (alpha >= 0.05)
    r_max_d_mm = float(r_cyl[m_d].max() * 1e3) if m_d.sum() > 0 else 0.0
    m_g = (cc[:, 2] >= 4.0e-3) & (cc[:, 2] <= 19.0e-3) & (alpha < 0.05) & (np.linalg.norm(U, axis=1) > 30.0)
    r_max_g_mm = float(r_cyl[m_g].max() * 1e3) if m_g.sum() > 0 else 0.0

    summary = {
        "panel_id": panel_id,
        "row_key": geom["row_key"],
        "mesh": mesh,
        "vof": vof,
        "snapshots_ms": [round(t * 1e3, 3) for t, _ in tdirs],
        "patch_areas_mm2": {
            p: round(read_patch_area(case_dir, p) * 1e6, 3) for p in ("diesel1", "diesel2", "gox")
        },
        "s_b_mm": round(geom["s_b_m"] * 1e3, 2),
        "graze_deg": round(geom["graze_deg"], 1),
        "phi_pre_alpha05_deg": round(phi_pre_05, 1),
        "phi_pre_alpha01_deg": round(phi_pre_01, 1),
        "phi_post_alpha01_deg": round(phi_post_01, 1),
        "gox_bypass_vof_a005_pct": round(gox_bypass_005_pct, 2),
        "gox_bypass_vof_a010_pct": round(gox_bypass_010_pct, 2),
        "gox_fast_momentum_past_sheet_pct": round(euler_fast_bypass_pct, 1),
        "spray_deflection_deg": round(deflect_deg, 1),
        "sheet_normal_shift_mm": round(n_shift_mm, 2),
        "max_diesel_r_mm": round(r_max_d_mm, 2),
        "diesel_wall_clearance_mm": round(R_CHAMBER_M * 1e3 - r_max_d_mm, 2),
        "max_gox_r_mm": round(r_max_g_mm, 2),
        "gox_wall_clearance_mm": round(R_CHAMBER_M * 1e3 - r_max_g_mm, 2),
        "wall_hit_diesel": bool(r_max_d_mm >= R_CHAMBER_M * 1e3 - 0.5),
    }

    # Build 2D sheet-plane slice for plotting: (s_b in [-2, 14] mm, s_f in [-9, 9] mm)
    # Integrate/take max alpha over slab s_n in [-3.5, +1.0] mm so deflected sheet is visible
    sb_g = np.linspace(-1.5e-3, 13.5e-3, 90)
    sf_g = np.linspace(-8.5e-3, 8.5e-3, 90)
    SB, SF = np.meshgrid(sb_g, sf_g, indexing="ij")
    sn_vals = np.linspace(-3.0e-3, 1.0e-3, 9)
    a_slice = np.zeros_like(SB)
    u_slice_b = np.zeros_like(SB)
    u_slice_f = np.zeros_like(SB)
    for sn_v in sn_vals:
        pts_sl = geom["I"] + SB[..., None] * geom["b"] + SF[..., None] * geom["f"] + sn_v * geom["n"]
        a_sl = interp_a(pts_sl.reshape(-1, 3)).reshape(SB.shape)
        a_slice = np.maximum(a_slice, a_sl)
    # Velocity on the nominal sheet plane s_n = 0 (showing GOX jet arriving)
    pts_0 = geom["I"] + SB[..., None] * geom["b"] + SF[..., None] * geom["f"]
    U0 = interp_U(pts_0.reshape(-1, 3)).reshape(SB.shape + (3,))
    u_slice_b = U0 @ geom["b"]
    u_slice_f = U0 @ geom["f"]
    u_mag = np.linalg.norm(U0, axis=-1)

    plot_data = {
        "sb_mm": sb_g * 1e3,
        "sf_mm": sf_g * 1e3,
        "alpha": a_slice,
        "u_b": u_slice_b,
        "u_f": u_slice_f,
        "u_mag": u_mag,
        "s_b_C_mm": geom["s_b_m"] * 1e3,
    }
    return summary, plot_data


def postprocess_splash_plate() -> tuple[dict[str, Any], dict[str, Any]]:
    case_dir = RUNS_DIR / "splash_plate_tier2_vof"
    mesh = parse_check_mesh((case_dir / "log.checkMesh").read_text())
    vof = parse_vof_log((case_dir / "log.interFoam").read_text())
    tdir = latest_time_dir(case_dir)
    cc = read_cell_centers(case_dir)
    alpha = read_internal_scalar(tdir / "alpha.diesel")
    U = read_internal_vector(tdir / "U")

    d_m = (1.0 / 16.0) * IN_TO_M
    H = 2.0 * d_m
    Rp = 4.0 * d_m
    diesel = mr02_diesel_props()

    x = cc[:, 0]
    r = np.hypot(cc[:, 1], cc[:, 2])
    ur = (U[:, 1] * cc[:, 1] + U[:, 2] * cc[:, 2]) / np.maximum(r, 1e-12)
    ux = U[:, 0]

    film_rows = []
    for r_mm in [2.0, 3.0, 4.0, 5.0, 6.0]:
        rm = r_mm * 1e-3
        mask = (np.abs(r - rm) < 0.12e-3) & (x <= H) & (x >= H - 1.0e-3)
        r_vals = np.unique(np.round(r[mask], 7))
        r_best = float(r_vals[np.argmin(np.abs(r_vals - rm))])
        m2 = (np.abs(r - r_best) < 1e-6) & (x <= H) & (x >= H - 1.0e-3)
        o2 = np.argsort(x[m2])
        xs, als, urs = x[m2][o2], alpha[m2][o2], ur[m2][o2]
        h_cfd = float(np.trapezoid(als, xs))
        u_mean = float(np.sum(als * urs) / max(np.sum(als), 1e-12))
        w = watson_radial_film(r_best, d_m, 15.76, diesel.nu)
        film_rows.append({
            "r_mm": round(r_best * 1e3, 2),
            "h_cfd_mm": round(h_cfd * 1e3, 4),
            "h_inviscid_mm": round(w["h_inviscid_m"] * 1e3, 4),
            "h_watson_mm": round(w["h_watson_dev_m"] * 1e3, 4),
            "diff_vs_watson_pct": round(100.0 * (h_cfd - w["h_watson_dev_m"]) / w["h_watson_dev_m"], 2),
            "u_r_cfd_m_s": round(u_mean, 2),
            "u_r_watson_m_s": round(w["u_watson_dev_m_s"], 2),
        })

    r_bins = np.linspace(Rp + 0.3e-3, Rp + 3.8e-3, 8)
    pts_r, pts_x, pts_ur, pts_ux = [], [], [], []
    for r0, r1 in zip(r_bins[:-1], r_bins[1:]):
        m = (r >= r0) & (r < r1) & (alpha > 0.1)
        if m.sum() > 0:
            w = alpha[m]
            pts_r.append(float(np.sum(r[m] * w) / w.sum()))
            pts_x.append(float(np.sum(x[m] * w) / w.sum()))
            pts_ur.append(float(np.sum(ur[m] * w) / w.sum()))
            pts_ux.append(float(np.sum(ux[m] * w) / w.sum()))
    slope = float(np.polyfit(pts_r, pts_x, 1)[0])
    detach_deg = float(math.degrees(math.atan(slope)))

    summary = {
        "mesh": mesh,
        "vof": vof,
        "time_s": float(tdir.name),
        "standoff_mm": round(H * 1e3, 3),
        "plate_radius_mm": round(Rp * 1e3, 3),
        "film_profile": film_rows,
        "rim_detachment_angle_deg": round(detach_deg, 2),
        "rim_free_sheet_ur_m_s": round(float(np.mean(pts_ur)), 2),
        "rim_free_sheet_ux_m_s": round(float(np.mean(pts_ux)), 2),
    }
    plot_data = {"x_mm": x * 1e3, "r_mm": r * 1e3, "alpha": alpha, "ur": ur, "H_mm": H * 1e3, "Rp_mm": Rp * 1e3, "film_rows": film_rows}
    return summary, plot_data


def make_plots(panels_summary: dict[str, Any], panels_plot: dict[str, Any], sp_summary: dict[str, Any], sp_plot: dict[str, Any]) -> None:
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)

    # 1. MR-02 Tier 2 side-by-side sheet-plane slices for panels a, c, e
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.2), constrained_layout=True)
    panel_titles = {
        "a": "Panel a (current, b40e1d7)",
        "c": "Panel c (yaw only, 40 deg)",
        "e": "Panel e (L/d 5, 20 deg lean)",
    }
    for ax, pid in zip(axes, ["a", "c", "e"]):
        pd = panels_plot[pid]
        sm = panels_summary[pid]
        SB, SF = np.meshgrid(pd["sb_mm"], pd["sf_mm"], indexing="ij")
        cf = ax.contourf(SF, SB, pd["alpha"], levels=np.linspace(0.05, 1.0, 20), cmap="Blues", extend="max")
        # Overlay GOX velocity streamlines/quiver
        skip = 6
        q_mask = pd["u_mag"][::skip, ::skip] > 20.0
        ax.quiver(
            SF[::skip, ::skip][q_mask],
            SB[::skip, ::skip][q_mask],
            pd["u_f"][::skip, ::skip][q_mask],
            pd["u_b"][::skip, ::skip][q_mask],
            color="crimson", alpha=0.75, scale=900, width=0.004,
        )
        # Assumed 30-deg straight-ray fan lines
        s_line = np.linspace(0, 13.0, 50)
        ax.plot(s_line * math.tan(math.radians(30.0)), s_line, "k--", lw=1.4, label="Assumed 30 deg fan")
        ax.plot(-s_line * math.tan(math.radians(30.0)), s_line, "k--", lw=1.4)
        # Validation 2 measured ~38 deg fan lines
        ax.plot(s_line * math.tan(math.radians(38.3)), s_line, color="darkorange", ls=":", lw=1.5, label="Val 2 VOF 38.3 deg")
        ax.plot(-s_line * math.tan(math.radians(38.3)), s_line, color="darkorange", ls=":", lw=1.5)
        # Mark I and C
        ax.plot(0, 0, "ko", ms=5, label="Diesel imp. I")
        ax.plot(0, pd["s_b_C_mm"], "r*", ms=9, label=f"GOX hit C (s={pd['s_b_C_mm']:.2f} mm)")

        ax.set_title(
            f"{panel_titles[pid]}\n"
            f"VOF GOX bypass: {sm['gox_bypass_vof_a005_pct']:.1f}% | Deflect: {sm['spray_deflection_deg']:.1f} deg\n"
            f"Wall clear: {sm['diesel_wall_clearance_mm']:.2f} mm (diesel)",
            fontsize=10,
        )
        ax.set_xlabel("Sheet lateral coord f [mm]")
        if pid == "a":
            ax.set_ylabel("Sheet axial coord s_b from I [mm]")
        ax.set_xlim(-8.5, 8.5)
        ax.set_ylim(-1.5, 13.5)
        ax.grid(alpha=0.25)
        ax.legend(loc="lower right", fontsize=7.5, framealpha=0.9)

    cbar = fig.colorbar(cf, ax=axes, shrink=0.88, pad=0.02)
    cbar.set_label("Time-averaged max diesel VOF alpha (slab) [-]")
    fig.suptitle(
        "MR-02 Tier 2 Cold-Flow 3D VOF (interFoam, 8 cores, Pc = 5 bar, J = 0.973) — PREDICTED",
        fontsize=12, fontweight="bold",
    )
    fig.savefig(PLOTS_DIR / "mr02_tier2_vof_sheets.png", dpi=180)
    plt.close(fig)

    # 2. Splash-plate Tier 2 VOF plot
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.0), constrained_layout=True)
    # Left: 2D axisymmetric alpha field (mirror r -> -r for visual clarity)
    x_mm, r_mm, al = sp_plot["x_mm"], sp_plot["r_mm"], sp_plot["alpha"]
    H_mm, Rp_mm = sp_plot["H_mm"], sp_plot["Rp_mm"]
    sc = ax1.scatter(r_mm, x_mm, c=al, s=4, cmap="Blues", vmin=0, vmax=1)
    ax1.scatter(-r_mm, x_mm, c=al, s=4, cmap="Blues", vmin=0, vmax=1)
    # Draw solid splash plate rectangle
    rect = plt.Rectangle((-Rp_mm, H_mm), 2 * Rp_mm, 1.5875, facecolor="0.45", edgecolor="k", lw=1.2, zorder=5, label="Splash plate (D/d = 8)")
    ax1.add_patch(rect)
    ax1.invert_yaxis()
    ax1.set_xlim(-12.5, 12.5)
    ax1.set_ylim(8.5, 0.0)
    ax1.set_xlabel("Radial coordinate r [mm]")
    ax1.set_ylabel("Axial coordinate x from nozzle exit [mm]")
    ax1.set_title(
        f"Splash-Plate Axisymmetric VOF (t = {sp_summary['time_s']*1e3:.1f} ms)\n"
        f"Rim detach: {sp_summary['rim_detachment_angle_deg']:.2f} deg, u_r,rim = {sp_summary['rim_free_sheet_ur_m_s']:.2f} m/s",
        fontsize=10,
    )
    ax1.legend(loc="lower right", fontsize=8.5)
    ax1.grid(alpha=0.25)
    fig.colorbar(sc, ax=ax1, label="Diesel volume fraction alpha [-]")

    # Right: Film thickness vs Watson (1964) & inviscid theory
    rows = sp_plot["film_rows"]
    rs = [row["r_mm"] for row in rows]
    h_cfd = [row["h_cfd_mm"] for row in rows]
    h_wat = [row["h_watson_mm"] for row in rows]
    h_inv = [row["h_inviscid_mm"] for row in rows]
    ax2.plot(rs, h_cfd, "bo-", lw=2, ms=6, label="CFD VOF (interFoam, 10,656 cells)")
    ax2.plot(rs, h_wat, "r--", lw=2, label="Watson (1964) developing film")
    ax2.plot(rs, h_inv, "k:", lw=1.6, label="Inviscid h = d^2 / (8r)")
    ax2.axvline(Rp_mm, color="0.4", ls="-.", lw=1.2, label=f"Plate rim R_p = {Rp_mm:.2f} mm")
    ax2.set_xlabel("Radial position r [mm]")
    ax2.set_ylabel("Liquid film thickness h(r) [mm]")
    ax2.set_title("Radial Film Thickness on Splash Plate vs Theory", fontsize=10)
    ax2.grid(alpha=0.3)
    ax2.legend(fontsize=8.5)

    fig.suptitle(
        "Splash-Plate Tier 2 VOF (1/16 in Diesel Jet, 15.76 m/s, H/d = 2, D/d = 8, 5 bar Gas) — PREDICTED",
        fontsize=11.5, fontweight="bold",
    )
    fig.savefig(PLOTS_DIR / "splash_plate_tier2_vof.png", dpi=180)
    plt.close(fig)


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    val2 = postprocess_validation2()
    panels_summary: dict[str, Any] = {}
    panels_plot: dict[str, Any] = {}
    for pid in ["a", "c", "e"]:
        sm, pd = postprocess_mr02_panel(pid)
        panels_summary[pid] = sm
        panels_plot[pid] = pd
    sp_summary, sp_plot = postprocess_splash_plate()
    make_plots(panels_summary, panels_plot, sp_summary, sp_plot)

    out = {
        "validation2_doublet_vof": val2,
        "mr02_tier2_panels": panels_summary,
        "splash_plate_tier2_vof": sp_summary,
    }
    (RESULTS_DIR / "milestone2_summary.json").write_text(json.dumps(out, indent=2))
    print("=== VALIDATION 2 ===")
    print(json.dumps({k: v for k, v in val2.items() if k != "stations"}, indent=2))
    print("\n=== MR-02 TIER 2 PANELS (a, c, e) ===")
    for pid in ["a", "c", "e"]:
        s = panels_summary[pid]
        print(
            f"Panel {pid}: cells={s['mesh']['cells']}, maxCo={s['vof']['max_co']:.3f}, "
            f"wall={s['vof']['clock_time_s']:.0f}s, phi_pre(0.5)={s['phi_pre_alpha05_deg']} deg, "
            f"phi_post(0.1)={s['phi_post_alpha01_deg']} deg, "
            f"GOX_bypass(a<0.05)={s['gox_bypass_vof_a005_pct']}%, "
            f"GOX_bypass(a<0.10)={s['gox_bypass_vof_a010_pct']}%, "
            f"fast_mom_past={s['gox_fast_momentum_past_sheet_pct']}%, "
            f"deflect={s['spray_deflection_deg']} deg, n_shift={s['sheet_normal_shift_mm']} mm, "
            f"wall_clear_d={s['diesel_wall_clearance_mm']} mm, wall_clear_g={s['gox_wall_clearance_mm']} mm"
        )
    print("\n=== SPLASH PLATE TIER 2 ===")
    print(json.dumps({k: v for k, v in sp_summary.items() if k != "film_profile"}, indent=2))


if __name__ == "__main__":
    main()
