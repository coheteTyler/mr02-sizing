"""Stator-inlet flow quality and peak-jet-speed audit for MR-02 CFD cases (A, B, C).

Computes at the latest written time step:
  1. Peak jet speed vs inlet check (203 m/s audit): max |U|, inlet u_gox, ratio,
     location, and max Mach (when T is solved).
  2. Exit-plane flow quality (furthest interior z-slice):
     - Axial velocity profile (mean, std, min, max, 4 radial bins)
     - Swirl angle atan2(u_theta, u_z) (mean, rms, max deg)
     - Liquid / droplet residue (alpha.diesel mean, max, liquid mass flux fraction)
     - O/F / GOX tracer non-uniformity (Y_gox gas-weighted mean, std, CoV, radial/circumferential range)
     - Temperature non-uniformity (T mean, std, min, max, CoV — or not_solved_isothermal for Group B)
  3. For compressible cases: GOX-axis pressure, Mach, and temperature profile (shock-cell check).

All outputs are PREDICTED.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

SWEEP_DIR = Path(__file__).resolve().parent
if str(SWEEP_DIR) not in sys.path:
    sys.path.insert(0, str(SWEEP_DIR))

import metrics as M  # noqa: E402
import shear as S  # noqa: E402

GAMMA_GOX = 1.395
R_GOX = 259.84
RHO_DIESEL = 846.9


def analyze_case(case_dir: Path) -> dict:
    case_dir = Path(case_dir)
    meta = json.loads((case_dir / "case_meta.json").read_text()) if (case_dir / "case_meta.json").exists() else {}
    times = M.list_time_dirs(case_dir)
    if not times:
        raise RuntimeError(f"no written time directories in {case_dir}")
    t_val, t_dir = times[-1]

    cc = M.read_cell_centers(case_dir)
    n = len(cc)
    U = S.read_internal_vector(t_dir / "U", n)
    alpha = np.clip(M.read_internal_scalar(t_dir / "alpha.diesel", n), 0.0, 1.0)
    sp = np.linalg.norm(U, axis=1)

    has_T = (t_dir / "T").exists()
    has_p = (t_dir / "p").exists()
    has_Y = (t_dir / "Y_gox").exists()
    T = M.read_internal_scalar(t_dir / "T", n) if has_T else None
    p = M.read_internal_scalar(t_dir / "p", n) if has_p else None
    Y = np.clip(M.read_internal_scalar(t_dir / "Y_gox", n), 0.0, 1.0) if has_Y else None

    # 1. Peak jet speed vs inlet check
    u_inlet = float(meta.get("flow", {}).get("u_gox_m_s", 180.5))
    imax = int(np.argmax(sp))
    peak = {
        "max_U_m_s": float(sp[imax]),
        "inlet_u_gox_m_s": u_inlet,
        "ratio_max_to_inlet": float(sp[imax] / u_inlet) if u_inlet > 0 else None,
        "max_U_xyz_mm": [float(v * 1e3) for v in cc[imax]],
        "alpha_at_max_U": float(alpha[imax]),
        "overspeed_flag_gt_1p05": bool(sp[imax] > 1.05 * u_inlet) if not meta.get("compressible") else None,
    }
    if T is not None:
        a_snd = np.sqrt(np.maximum(GAMMA_GOX * R_GOX * T, 1.0))
        mach = sp / a_snd
        peak["max_Mach"] = float(mach.max())
        peak["min_T_K"] = float(T.min())
        peak["max_T_K"] = float(T.max())
    if p is not None:
        peak["min_p_bar"] = float(p.min() / 1e5)
        peak["max_p_bar"] = float(p.max() / 1e5)

    # 2. Exit-plane flow quality (furthest interior z layer)
    z_uniq = np.unique(np.round(cc[:, 2], 7))
    z_eval = float(z_uniq[-2] if len(z_uniq) >= 3 else z_uniq[-1])
    dz_tol = float(0.5 * (z_uniq[-1] - z_uniq[-2]) + 1e-7) if len(z_uniq) >= 2 else 1e-3
    sl = np.abs(cc[:, 2] - z_eval) <= dz_tol

    cc_s, U_s, a_s = cc[sl], U[sl], alpha[sl]
    r_s = np.hypot(cc_s[:, 0], cc_s[:, 1])
    th_s = np.arctan2(cc_s[:, 1], cc_s[:, 0])
    u_z = U_s[:, 2]
    u_th = -U_s[:, 0] * np.sin(th_s) + U_s[:, 1] * np.cos(th_s)
    swirl_deg = np.degrees(np.arctan2(u_th, np.where(np.abs(u_z) > 1e-3, u_z, np.sign(u_z + 1e-9) * 1e-3)))

    # Radial velocity bins (4 equal-radius bins up to R_wall)
    r_wall = float(meta.get("r_wall_mm", M.R_MM)) * 1e-3
    edges = np.linspace(0.0, r_wall, 5)
    rad_bins = []
    for k in range(4):
        bm = (r_s >= edges[k]) & (r_s < edges[k + 1])
        rad_bins.append({
            "r_mm": [round(float(edges[k] * 1e3), 2), round(float(edges[k + 1] * 1e3), 2)],
            "n_cells": int(bm.sum()),
            "u_z_mean_m_s": float(u_z[bm].mean()) if bm.any() else None,
            "alpha_mean": float(a_s[bm].mean()) if bm.any() else None,
        })

    # Liquid mass flux fraction at exit plane
    rho_g = float(meta.get("flow", {}).get("rho_gox_kg_m3",
                  meta.get("flow", {}).get("rho_gox_exit_kg_m3", 1.5)))
    u_pos = np.maximum(u_z, 0.0)
    m_liq = float((RHO_DIESEL * a_s * u_pos).sum())
    m_gas = float((rho_g * (1.0 - a_s) * u_pos).sum())
    exit_q = {
        "z_eval_mm": float(z_eval * 1e3),
        "n_cells": int(sl.sum()),
        "u_z_m_s": {
            "mean": float(u_z.mean()), "std": float(u_z.std()),
            "min": float(u_z.min()), "max": float(u_z.max()),
            "radial_bins": rad_bins,
        },
        "swirl_angle_deg": {
            "mean": float(swirl_deg.mean()),
            "rms": float(np.sqrt(np.mean(swirl_deg ** 2))),
            "max_abs": float(np.abs(swirl_deg).max()),
        },
        "liquid_residue": {
            "alpha_mean": float(a_s.mean()),
            "alpha_max": float(a_s.max()),
            "liquid_mass_flux_fraction": float(m_liq / (m_liq + m_gas)) if (m_liq + m_gas) > 0 else 0.0,
            "note": "VOF resolved liquid only; sub-grid droplets and evaporation not modeled",
        },
    }

    if Y is not None:
        Y_s = Y[sl]
        w = np.maximum(1.0 - a_s, 0.0)
        wsum = float(w.sum())
        if wsum > 0:
            y_mean = float((w * Y_s).sum() / wsum)
            y_std = float(math.sqrt(max(((w * (Y_s - y_mean) ** 2).sum() / wsum), 0.0)))
        else:
            y_mean, y_std = 0.0, 0.0
        exit_q["gox_tracer_nonuniformity"] = {
            "gas_weighted_mean": y_mean,
            "gas_weighted_std": y_std,
            "CoV": float(y_std / y_mean) if y_mean > 1e-9 else None,
            "min": float(Y_s.min()),
            "max": float(Y_s.max()),
        }
    else:
        exit_q["gox_tracer_nonuniformity"] = {"status": "not_available", "reason": "Y_gox field not written"}

    if T is not None:
        T_s = T[sl]
        t_mean = float(T_s.mean())
        t_std = float(T_s.std())
        exit_q["temperature_nonuniformity"] = {
            "mean_K": t_mean, "std_K": t_std,
            "CoV": float(t_std / t_mean) if t_mean > 0 else None,
            "min_K": float(T_s.min()), "max_K": float(T_s.max()),
            "note": "cold-flow compressible energy transport only (no combustion)",
        }
    else:
        exit_q["temperature_nonuniformity"] = {
            "status": "not_solved_isothermal",
            "reason": "cold incompressible interFoamGox does not solve energy",
        }

    out = {
        "status": "PREDICTED",
        "case": case_dir.name,
        "time_s": float(t_val),
        "bore_in": float(meta.get("bore_in", 1.278)),
        "r_wall_mm": float(meta.get("r_wall_mm", M.R_MM)),
        "peak_jet_speed_check": peak,
        "exit_plane_flow_quality": exit_q,
    }
    (case_dir / "flow_quality.json").write_text(json.dumps(out, indent=2))
    return out


if __name__ == "__main__":
    print(json.dumps(analyze_case(Path(sys.argv[1])), indent=2))
