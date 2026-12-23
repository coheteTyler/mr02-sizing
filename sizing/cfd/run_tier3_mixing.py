"""Run the MR-02 Tier 3 chamber mixing study for panels a, c, and e.

Writes results/tier3_mixing_summary.json and plots/mr02_tier3_wall_of.png.
Every mixing number in the JSON is read from a converged OpenFOAM field.
"""
from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any

import numpy as np

from cfd.geometries.mr02_chamber_mixing import (
    DEFAULT_LENGTH_M,
    OF_EPS,
    PANELS,
    SC_T,
    Z_STATIONS_M,
    analytical_chamber_volume,
    build_chamber_mixing_case,
    combine_yf,
    element_inlets,
    extract_profiles,
    mesh_inlet_report,
    mixing_operating_point,
    phi_inflow,
    prepare_mesh,
    read_mesh_fields,
    solve_flow,
    solve_scalar,
    wall_cell_ids,
    write_vol_scalar,
    _set_dt,
)
from cfd.openfoam import detect_openfoam, latest_time_dir, read_internal_scalar

CFD_ROOT = Path(__file__).resolve().parent
SUMMARY_PATH = CFD_ROOT / "results" / "tier3_mixing_summary.json"
PLOT_PATH = CFD_ROOT / "plots" / "mr02_tier3_wall_of.png"


def _mean_nut(nut: np.ndarray, volumes: np.ndarray) -> float:
    return float(np.sum(np.maximum(nut, 0.0) * volumes) / np.sum(volumes))


def run_panel(
    case_dir: Path,
    panel_id: str,
    op: dict[str, Any],
    of_env: Any,
    length_m: float = DEFAULT_LENGTH_M,
    n_procs: int = 2,
    flow_iters: int = 2000,
    scalar_iters: int = 120,
) -> dict[str, Any]:
    """Mesh, solve, and extract one panel. n_procs is capped at 2."""
    n_procs = max(1, min(int(n_procs), 2))
    t0 = time.monotonic()
    print(f"[tier3] panel {panel_id}: writing case in {case_dir}", flush=True)
    meta = build_chamber_mixing_case(
        case_dir,
        panel_id,
        op=op,
        length_m=length_m,
        n_procs=n_procs,
        flow_iters=flow_iters,
    )
    mesh = prepare_mesh(case_dir, of_env)
    geo = read_mesh_fields(case_dir)
    volume = float(np.sum(geo["volumes"]))
    volume_exact = analytical_chamber_volume(length_m, float(op["chamber_radius_m"]))
    inlets = element_inlets(panel_id, op)
    imposed = mesh_inlet_report(case_dir, panel_id, op)
    print(
        f"[tier3] panel {panel_id}: mesh ok, cells={mesh['cells']}, "
        f"simpleFoam {flow_iters} iters on {n_procs} ranks",
        flush=True,
    )
    flow = solve_flow(case_dir, of_env, n_procs, flow_iters)
    flow_time = case_dir / flow["time_dir"]
    nut = read_internal_scalar(flow_time / "nut")
    if nut.size != geo["n_cells"]:
        raise RuntimeError(f"nut size {nut.size} != n_cells {geo['n_cells']}")
    nut_mean = _mean_nut(nut, geo["volumes"])
    dt = max(nut_mean, float(op["nu_m2_s"])) / float(op["Sc_t"])
    _set_dt(case_dir, float(op["nu_m2_s"]), dt)
    print(f"[tier3] panel {panel_id}: DT={dt:.6e} m^2/s from <nut>={nut_mean:.6e}", flush=True)

    start = int(round(float(flow["time_dir"])))
    sf, sf_info = solve_scalar(
        case_dir, of_env, start, scalar_iters, float(op["sf_equilibrium"]), inlets, "s_fuel"
    )
    so, so_info = solve_scalar(
        case_dir, of_env, start, scalar_iters, float(op["so_equilibrium"]), inlets, "s_ox"
    )
    if sf.size != geo["n_cells"] or so.size != geo["n_cells"]:
        raise RuntimeError("scalar field size does not match the mesh")
    yf, raw = combine_yf(sf, so)
    scalar_time = latest_time_dir(case_dir)
    write_vol_scalar(scalar_time / "Yf", "Yf", yf, case_dir)

    profiles = extract_profiles(
        geo["centers"],
        geo["volumes"],
        yf,
        wall_cell_ids(case_dir, geo["owner"]),
        stations=Z_STATIONS_M,
        eps=float(op["of_eps"]),
    )
    solved_inlets = []
    for inlet in inlets:
        q = phi_inflow(case_dir, flow_time, inlet["name"])
        s_marker = float(inlet["s_fuel"] + inlet["s_ox"])
        solved_inlets.append(
            {
                "name": inlet["name"],
                "stream": inlet["stream"],
                "Q_solved_m3_s": q,
                "mdot_solved_kg_s": s_marker * q,
            }
        )
    mdot_d_solved = sum(r["mdot_solved_kg_s"] for r in solved_inlets if r["stream"] == "diesel")
    mdot_g_solved = sum(r["mdot_solved_kg_s"] for r in solved_inlets if r["stream"] == "gox")
    scalar_ok = (
        sf_info["final_residual_T"] is not None
        and so_info["final_residual_T"] is not None
        and sf_info["final_residual_T"] < 1.0e-3
        and so_info["final_residual_T"] < 1.0e-3
    )
    wall_s = time.monotonic() - t0
    print(
        f"[tier3] panel {panel_id}: done in {wall_s:.1f}s, "
        f"Yf=[{profiles['Yf_min']:.4f}, {profiles['Yf_max']:.4f}], "
        f"flow converged={flow['converged']}",
        flush=True,
    )
    return {
        "panel_id": panel_id,
        "row_key": meta["row_key"],
        "theta_half_deg": meta["theta_half_deg"],
        "graze_deg": meta["graze_deg"],
        "s_b_m": meta["s_b_m"],
        "case_dir": str(case_dir),
        "mesh": {
            "ok": bool(mesh["ok"]),
            "cells": int(mesh["cells"]),
            "max_non_orthogonality_deg": float(mesh["max_non_orthogonality"]),
            "max_skewness": float(mesh["max_skewness"]),
            "max_aspect_ratio": float(mesh["max_aspect_ratio"]),
            "volume_m3": volume,
            "volume_analytical_m3": volume_exact,
            "volume_error_pct": 100.0 * (volume - volume_exact) / volume_exact,
        },
        "flow": flow,
        "scalar": {
            "field_name": "T",
            "yf_definition": "Yf = s_f / (s_f + s_o)",
            "DT_m2_s": dt,
            "nut_mean_m2_s": nut_mean,
            "Sc_t": float(op["Sc_t"]),
            "dt_formula": "DT = max(volume_mean(nut), nu) / Sc_t",
            "fuel_marker": sf_info,
            "ox_marker": so_info,
            "converged": scalar_ok,
            **raw,
        },
        "mass_flow": {
            "diesel_design_kg_s": float(op["mdot_fuel_kg_s"]),
            "gox_design_kg_s": float(op["mdot_ox_kg_s"]),
            "diesel_imposed_kg_s": float(imposed["mdot_diesel_imposed_kg_s"]),
            "gox_imposed_kg_s": float(imposed["mdot_gox_imposed_kg_s"]),
            "diesel_solved_kg_s": mdot_d_solved,
            "gox_solved_kg_s": mdot_g_solved,
            "momentum_flux_diesel_Pa": float(op["momentum_flux_diesel_Pa"]),
            "momentum_flux_gox_Pa": float(op["momentum_flux_gox_Pa"]),
            "momentum_flux_ratio_J": float(op["momentum_flux_ratio_J"]),
            "inlets": imposed["inlets"],
            "solved_inlets": solved_inlets,
        },
        "Yf_min": profiles["Yf_min"],
        "Yf_max": profiles["Yf_max"],
        "Yf_mean": profiles["Yf_mean"],
        "axial": profiles["axial"],
        "wall_of": profiles["wall_of"],
        "wall_time_s": wall_s,
        "n_procs": n_procs,
    }


def _operating_point_block(op: dict[str, Any], length_m: float) -> dict[str, Any]:
    keys = [
        "pc_bar",
        "pc_pa",
        "mdot_fuel_kg_s",
        "mdot_ox_kg_s",
        "mdot_diesel_per_hole_kg_s",
        "mdot_gox_per_hole_kg_s",
        "n_diesel_holes",
        "n_gox_holes",
        "d_diesel_m",
        "d_gox_m",
        "rho_diesel_kg_m3",
        "rho_gox_kg_m3",
        "rho_ref_kg_m3",
        "nu_m2_s",
        "u_diesel_bulk_m_s",
        "u_gox_bulk_m_s",
        "u_diesel_model_m_s",
        "u_gox_model_m_s",
        "momentum_flux_diesel_Pa",
        "momentum_flux_gox_Pa",
        "momentum_flux_ratio_J",
        "Yf_design",
        "OF_design",
        "Sc_t",
        "of_eps",
        "T_ox_k",
    ]
    block = {k: op[k] for k in keys}
    block["chamber_radius_m"] = float(op["chamber_radius_m"])
    block["chamber_length_m"] = float(length_m)
    block["chamber_id_in"] = 1.25
    block["n_elements"] = 2
    block["element_angles_deg"] = [0.0, 180.0]
    return block


def run_study(
    panels: tuple[str, ...] | list[str] = PANELS,
    pc_bar: float = 5.0,
    length_m: float = DEFAULT_LENGTH_M,
    n_procs: int = 2,
    flow_iters: int = 2000,
    scalar_iters: int = 120,
    run_root: Path | None = None,
    summary_path: Path = SUMMARY_PATH,
    plot_path: Path = PLOT_PATH,
) -> dict[str, Any]:
    of_env = detect_openfoam()
    op = mixing_operating_point(pc_bar)
    run_root = Path(run_root) if run_root else CFD_ROOT / "runs"
    panel_results: dict[str, Any] = {}
    for panel_id in panels:
        case_dir = run_root / f"tier3_panel_{panel_id}"
        panel_results[panel_id] = run_panel(
            case_dir,
            panel_id,
            op,
            of_env,
            length_m=length_m,
            n_procs=n_procs,
            flow_iters=flow_iters,
            scalar_iters=scalar_iters,
        )
    summary = {
        "openfoam": {"flavor": of_env.flavor, "version": of_env.version},
        "model": {
            "solver_flow": "simpleFoam",
            "turbulence": "kOmegaSST",
            "solver_scalar": "scalarTransportFoam",
            "noFunctionObjects": True,
            "n_procs_max": 2,
            "scalar_field_openfoam": "T",
            "yf_definition": "Yf = s_f / (s_f + s_o) with s the mass-flux marker",
            "diesel_inlet_Yf": 1.0,
            "gox_inlet_Yf": 0.0,
            "of_definition": "(1 - Yf) / max(Yf, eps)",
            "of_eps": OF_EPS,
            "wall_bc": "zeroGradient",
            "Sc_t": SC_T,
            "dt_formula": "DT = max(volume_mean(nut), nu) / Sc_t",
            "velocity_scaling": "u_model = u_bulk * sqrt(rho_stream / rho_ref)",
            "rho_ref": "GOX at Pc",
            "nu": "mu_GOX / rho_GOX",
            "z_stations_mm": [z * 1.0e3 for z in Z_STATIONS_M],
            "elements": "0 deg and 180 deg, hole coordinates from angled_rows.json",
        },
        "operating_point": _operating_point_block(op, length_m),
        "panels": panel_results,
    }
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    plot_wall_of(summary, plot_path)
    print(f"[tier3] wrote {summary_path}", flush=True)
    print(f"[tier3] wrote {plot_path}", flush=True)
    return summary


def plot_wall_of(summary: dict[str, Any], path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {"a": "#1b4f72", "c": "#b9770e", "e": "#196f3d"}
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.8))
    for pid, color in colors.items():
        if pid not in summary["panels"]:
            continue
        panel = summary["panels"][pid]
        z = [row["z_mm"] for row in panel["axial"]]
        axes[0].plot(
            z,
            [row["mixing_index"] for row in panel["axial"]],
            marker="o",
            color=color,
            label=f"panel {pid}",
        )
        zw = [row["z_mm"] for row in panel["wall_of"]]
        axes[1].plot(
            zw,
            [row["mean_OF"] for row in panel["wall_of"]],
            marker="o",
            color=color,
            label=f"{pid} mean",
        )
        axes[1].plot(
            zw,
            [row["p95_OF"] for row in panel["wall_of"]],
            marker="s",
            ms=4,
            ls="--",
            color=color,
            label=f"{pid} p95",
        )
    of_design = float(summary["operating_point"]["OF_design"])
    axes[1].axhline(of_design, color="0.25", ls=":", lw=1.2, label=f"design O/F {of_design:.3f}")
    axes[0].set_xlabel("Axial station z [mm]")
    axes[0].set_ylabel("Mixing index  1 − RMS(Yf) / RMS0")
    axes[0].set_title("Core mixing vs z")
    axes[0].set_ylim(-0.05, 1.05)
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(frameon=False)
    axes[1].set_xlabel("Axial station z [mm]")
    axes[1].set_ylabel("Wall-adjacent O/F")
    axes[1].set_title("Wall O/F map")
    axes[1].set_yscale("log")
    axes[1].grid(True, which="both", alpha=0.3)
    axes[1].legend(frameon=False, fontsize=8, ncol=2)
    j = summary["operating_point"]["momentum_flux_ratio_J"]
    fig.suptitle(
        f"MR-02 Tier 3 cold flow, Pc = {summary['operating_point']['pc_bar']:.0f} bar, "
        f"two elements, J = {j:.3f}"
    )
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=140)
    plt.close(fig)


def main() -> None:
    run_study()


if __name__ == "__main__":
    main()
