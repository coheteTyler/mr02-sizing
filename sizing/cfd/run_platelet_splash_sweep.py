"""Track 2 driver: platelet taper optimizer + splash-plate VOF sweep.

Run from the sizing tree::

    PYTHONPATH=/workspace/mr02/work/sizing \\
        /workspace/mr02/work/venv/bin/python -m cfd.run_platelet_splash_sweep

Or pass a YAML config with the same keys as ``default_config()``.
Solvers are invoked only through ``cfd.openfoam`` (``-noFunctionObjects``).
At most two cores are used: simpleFoam cases run two-at-a-time, interFoam
uses ``mpirun -np 2``.
"""
from __future__ import annotations

import json
import os
import time
import traceback
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml

from cfd.geometries.platelet_opt import (
    PlateletOptSpec,
    build_platelet_opt_case,
    extract_platelet_opt,
)
from cfd.geometries.splash_sweep import (
    SplashSweepSpec,
    build_splash_sweep_case,
    extract_splash_vof,
)
from cfd.openfoam import detect_openfoam, run_case, run_parallel_vof_case
from cfd.schema import mr02_diesel_props

BASE = Path("/workspace/mr02/work/sizing/cfd")
RUNS = BASE / "runs"
RESULTS = BASE / "results" / "platelet_splash_sweep.json"
PLOT = BASE / "plots" / "platelet_opt_and_splash_sweep.png"

os.environ["OMP_NUM_THREADS"] = "1"


def default_config() -> dict[str, Any]:
    """YAML-serialisable sweep definition. Edit and pass ``--config`` to repeat."""
    d_jet = (1.0 / 16.0) * 0.0254
    return {
        "platelet": {
            "n_ports": 3,
            "orifice_width_m": 0.8e-3,
            "orifice_length_m": 3.2e-3,
            "pitch_m": 3.2e-3,
            "header_height_m": 3.2e-3,
            "channel_depth_m": 0.8e-3,
            "mdot_total_kg_s": 0.015,
            "max_iter": 700,
            "taper_ratios": [1.0, 0.70, 0.50, 0.35, 0.25, 0.15],
            "center_taper_ratios": [1.0],
            "dual_taper_ratios": [1.0],
            "maldistribution_target_pct": 5.0,
        },
        "splash": {
            "jet_diameter_m": d_jet,
            "u_jet_m_s": 15.76,
            "plate_diameter_over_d": 8.0,
            "end_time_s": 2.5e-3,
            "n_procs": 1,
            "cases": [
                {"name": "sweep_splash_Hd15_a0", "standoff_over_d": 1.5, "cone_half_angle_deg": 0.0, "u_coflow_m_s": 0.0},
                {"name": "sweep_splash_Hd20_a0", "standoff_over_d": 2.0, "cone_half_angle_deg": 0.0, "u_coflow_m_s": 0.0},
                {"name": "sweep_splash_Hd30_a0", "standoff_over_d": 3.0, "cone_half_angle_deg": 0.0, "u_coflow_m_s": 0.0},
                {"name": "sweep_splash_Hd20_a15", "standoff_over_d": 2.0, "cone_half_angle_deg": 15.0, "u_coflow_m_s": 0.0},
                {"name": "sweep_splash_Hd20_coflow", "standoff_over_d": 2.0, "cone_half_angle_deg": 0.0, "u_coflow_m_s": 20.0},
            ],
        },
    }


def _ratio_tag(ratio: float) -> str:
    return f"r{int(round(ratio * 1000)):04d}"


def _platelet_name(feed: str, ratio: float) -> str:
    return f"opt_platelet_{feed}_{_ratio_tag(ratio)}"


def _json_ready(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _json_ready(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_ready(v) for v in obj]
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    if isinstance(obj, float) and (np.isnan(obj) or np.isinf(obj)):
        return None
    return obj


def _run_platelet_job(feed: str, ratio: float, base_spec: dict[str, Any], fluid) -> dict[str, Any]:
    name = _platelet_name(feed, ratio)
    case_dir = RUNS / name
    t0 = time.perf_counter()
    spec = PlateletOptSpec.from_dict({**base_spec, "feed": feed, "taper_ratio": ratio})
    meta = build_platelet_opt_case(case_dir, spec, fluid=fluid)
    of_env = detect_openfoam()
    run = run_case(case_dir, "simpleFoam", of_env=of_env, timeout_s=240)
    ext = extract_platelet_opt(case_dir, meta)
    wall = time.perf_counter() - t0
    row = {
        "name": name,
        "case_dir": str(case_dir),
        "feed": meta["feed_label"],
        "feed_key": feed,
        "taper_ratio": ratio,
        "geometry": meta["geometry"],
        "rho": meta["rho"],
        "nu": meta["nu"],
        "u_in_m_s": meta["u_in"],
        "re_orf": meta["re_orf"],
        "area_orf_total_m2": meta["area_orf_total_m2"],
        "mdot_set_kg_s": meta["mdot_total_kg_s"],
        "mdot_cfd_kg_s": ext["mdot_cfd_kg_s"],
        "Cd_overall": ext["Cd_overall"],
        "dP_bar": ext["dP_bar"],
        "dP_pa": ext["dP_pa"],
        "mass_error_pct": ext["mass_error_pct"],
        "port_flow_pct": ext["port_flow_pct"],
        "maldistribution_pct": ext["maldistribution_pct"],
        "converged": bool(run["converged"]),
        "iterations": run["iterations"],
        "final_residuals": run["final_residuals"],
        "mesh": run["mesh"],
        "extract_meta": {
            "rho": meta["rho"],
            "n_ports": meta["n_ports"],
            "area_orf_total_m2": meta["area_orf_total_m2"],
            "u_in": meta["u_in"],
            "inlet_patches": meta["inlet_patches"],
        },
        "wall_time_s": wall,
    }
    print(
        f"  {name}: maldist={row['maldistribution_pct']:.3f}% "
        f"Cd={row['Cd_overall']:.4f} dP={row['dP_bar']:.4f} bar "
        f"mass_err={row['mass_error_pct']:.4f}% split={[round(p, 2) for p in row['port_flow_pct']]} "
        f"conv={row['converged']} it={row['iterations']} cells={row['mesh']['cells']} "
        f"wall={wall:.1f}s",
        flush=True,
    )
    return row


def _refinement_ratios(done: dict[float, float]) -> list[float]:
    ratios = sorted(done)
    best = min(ratios, key=lambda r: done[r])
    idx = ratios.index(best)
    candidates: list[float] = []
    if idx > 0:
        candidates.append(0.5 * (ratios[idx - 1] + best))
    elif len(ratios) >= 2 and done[ratios[0]] <= done[ratios[1]]:
        step = ratios[1] - ratios[0]
        candidates.append(max(0.12, best - 0.5 * step))
    if idx < len(ratios) - 1:
        candidates.append(0.5 * (best + ratios[idx + 1]))
    elif len(ratios) >= 2 and done[ratios[-1]] <= done[ratios[-2]]:
        step = ratios[-1] - ratios[-2]
        candidates.append(min(0.95, best + 0.5 * step))
    out: list[float] = []
    for cand in candidates:
        cand = round(float(cand), 3)
        if cand <= 0.1:
            continue
        if all(abs(cand - r) > 0.015 for r in done):
            out.append(cand)
    return out


def run_platelet_sweep(cfg: dict[str, Any], fluid) -> dict[str, Any]:
    pcfg = cfg["platelet"]
    base_spec = {
        k: pcfg[k]
        for k in (
            "n_ports",
            "orifice_width_m",
            "orifice_length_m",
            "pitch_m",
            "header_height_m",
            "channel_depth_m",
            "mdot_total_kg_s",
            "max_iter",
        )
        if k in pcfg
    }
    jobs: list[tuple[str, float]] = [("side", float(r)) for r in pcfg["taper_ratios"]]
    print("Platelet side-fed taper sweep", flush=True)
    rows = _run_platelet_pool(jobs, base_spec, fluid)
    done = {row["taper_ratio"]: row["maldistribution_pct"] for row in rows}
    target = float(pcfg["maldistribution_target_pct"])
    for round_i in range(3):
        if min(done.values()) < target and round_i >= 1:
            break
        extra = _refinement_ratios(done)
        if not extra:
            break
        print(f"Platelet refinement pass {round_i + 1}: {extra}", flush=True)
        new_rows = _run_platelet_pool([("side", r) for r in extra], base_spec, fluid)
        rows.extend(new_rows)
        for row in new_rows:
            done[row["taper_ratio"]] = row["maldistribution_pct"]

    best_side = min(done)
    # best_side is the ratio key from min() which returns the key if we use min(done, key=)
    best_side_ratio = min(done, key=done.get)
    center_ratios = [float(r) for r in pcfg.get("center_taper_ratios", [1.0])]
    if all(abs(best_side_ratio - r) > 0.015 for r in center_ratios):
        center_ratios.append(best_side_ratio)
    dual_ratios = [float(r) for r in pcfg.get("dual_taper_ratios", [1.0])]
    print(f"Platelet center-fed {center_ratios} and dual-fed {dual_ratios}", flush=True)
    extra_jobs = [("center", r) for r in center_ratios] + [("dual", r) for r in dual_ratios]
    rows.extend(_run_platelet_pool(extra_jobs, base_spec, fluid))

    best = min(rows, key=lambda row: row["maldistribution_pct"])
    return {
        "target_maldistribution_pct": target,
        "target_met": bool(best["maldistribution_pct"] < target),
        "optimum_name": best["name"],
        "cases": rows,
        "reference_tier1_case": "runs/platelet_3port_diesel",
        "reference_note": (
            "Uniform side-fed 3-port maldistribution in milestone1_summary.json "
            "platelet_tier1 is the prior uniform-header result this sweep starts from."
        ),
    }


def _run_platelet_pool(jobs: list[tuple[str, float]], base_spec: dict[str, Any], fluid) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        futs = [pool.submit(_run_platelet_job, feed, ratio, base_spec, fluid) for feed, ratio in jobs]
        for fut in as_completed(futs):
            rows.append(fut.result())
    rows.sort(key=lambda row: (row["feed_key"], row["taper_ratio"]))
    return rows


def _run_splash_job(case_cfg: dict[str, Any], splash_cfg: dict[str, Any]) -> dict[str, Any]:
    name = case_cfg["name"]
    case_dir = RUNS / name
    spec = SplashSweepSpec.from_dict({
        "jet_diameter_m": splash_cfg["jet_diameter_m"],
        "u_jet_m_s": case_cfg.get("u_jet_m_s", splash_cfg["u_jet_m_s"]),
        "plate_diameter_over_d": splash_cfg.get("plate_diameter_over_d", 8.0),
        "end_time_s": splash_cfg.get("end_time_s", 2.5e-3),
        "n_procs": min(2, int(splash_cfg.get("n_procs", 2))),
        "standoff_over_d": case_cfg["standoff_over_d"],
        "cone_half_angle_deg": case_cfg["cone_half_angle_deg"],
        "u_coflow_m_s": case_cfg.get("u_coflow_m_s", 0.0),
    })
    t0 = time.perf_counter()
    meta = build_splash_sweep_case(case_dir, spec)
    of_env = detect_openfoam()
    run = run_parallel_vof_case(
        case_dir,
        solver="interFoam",
        n_procs=spec.n_procs,
        of_env=of_env,
        timeout_s=400,
    )
    ext = extract_splash_vof(case_dir, meta)
    wall = time.perf_counter() - t0
    row = {
        "name": name,
        "case_dir": str(case_dir),
        "standoff_over_d": spec.standoff_over_d,
        "cone_half_angle_deg": spec.cone_half_angle_deg,
        "u_jet_m_s": spec.u_jet_m_s,
        "u_coflow_m_s": spec.u_coflow_m_s,
        "jet_diameter_m": spec.jet_diameter_m,
        "jet_diameter_mm": spec.jet_diameter_m * 1e3,
        "jet_diameter_in": spec.jet_diameter_m / 0.0254,
        "standoff_mm": meta["standoff_m"] * 1e3,
        "plate_radius_mm": meta["plate_radius_m"] * 1e3,
        "re_d": meta["re_d"],
        "we_d": meta["we_d"],
        "film_profile": ext["film_profile"],
        "mean_abs_watson_error_pct": ext["mean_abs_watson_error_pct"],
        "rim_detachment_angle_deg": ext["rim_detachment_angle_deg"],
        "radial_sheet_speed_m_s": ext["radial_sheet_speed_m_s"],
        "axial_sheet_speed_m_s": ext["axial_sheet_speed_m_s"],
        "coanda_wrap_around": ext["coanda_wrap_around"],
        "backface_max_alpha": ext["backface_max_alpha"],
        "backface_alpha_gt_0p3_cells": ext["backface_alpha_gt_0p3_cells"],
        "liquid_r_max_mm": ext["liquid_r_max_mm"],
        "time_s": ext["time_s"],
        "mesh": run["mesh"],
        "vof": run["vof"],
        "completed": bool(run["completed"]),
        "wall_time_s": wall,
        "extract_meta": {
            "jet_diameter_m": meta["jet_diameter_m"],
            "standoff_m": meta["standoff_m"],
            "cone_half_angle_deg": meta["cone_half_angle_deg"],
            "plate_radius_m": meta["plate_radius_m"],
            "x_back_m": meta["x_back_m"],
            "r_dom_m": meta["r_dom_m"],
            "nu_liquid": meta["nu_liquid"],
            "u_jet_m_s": meta["u_jet_m_s"],
        },
    }
    print(
        f"  {name}: H/d={spec.standoff_over_d:g} cone={spec.cone_half_angle_deg:g} "
        f"Uco={spec.u_coflow_m_s:g} Watson|err|={row['mean_abs_watson_error_pct']:.2f}% "
        f"detach={row['rim_detachment_angle_deg']:.2f} deg "
        f"ur={row['radial_sheet_speed_m_s']:.2f} m/s "
        f"Coanda={row['coanda_wrap_around']} rmax={row['liquid_r_max_mm']:.2f} mm "
        f"cells={row['mesh']['cells']} wall={wall:.1f}s",
        flush=True,
    )
    return row


def run_splash_sweep(cfg: dict[str, Any]) -> dict[str, Any]:
    scfg = cfg["splash"]
    rows = []
    print("Splash-plate VOF sweep (np=2)", flush=True)
    for case_cfg in scfg["cases"]:
        rows.append(_run_splash_job(case_cfg, scfg))
    return {"cases": rows}


def _best_row(rows: list[dict[str, Any]], feed: str | None = None) -> dict[str, Any]:
    pool = [row for row in rows if feed is None or row["feed_key"] == feed]
    return min(pool, key=lambda row: row["maldistribution_pct"])


def make_plot(platelet: dict[str, Any], splash: dict[str, Any], path: Path) -> None:
    rows = platelet["cases"]
    side = sorted((row for row in rows if row["feed_key"] == "side"), key=lambda r: r["taper_ratio"])
    center = [row for row in rows if row["feed_key"] == "center"]
    dual = [row for row in rows if row["feed_key"] == "dual"]
    best = _best_row(rows)
    uniform = next(row for row in side if abs(row["taper_ratio"] - 1.0) < 1e-9)
    best_side = _best_row(rows, "side")

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.4), dpi=160)

    ax = axes[0, 0]
    ax.plot(
        [r["taper_ratio"] for r in side],
        [r["maldistribution_pct"] for r in side],
        "o-",
        color="#4c78a8",
        lw=2,
        ms=6,
        label="Side-fed linear taper",
    )
    if center:
        ax.scatter(
            [r["taper_ratio"] for r in center],
            [r["maldistribution_pct"] for r in center],
            marker="D",
            s=46,
            color="#f58518",
            zorder=4,
            label="Center-fed",
        )
    if dual:
        ax.scatter(
            [r["taper_ratio"] for r in dual],
            [r["maldistribution_pct"] for r in dual],
            marker="s",
            s=42,
            color="#54a24b",
            zorder=4,
            label="Dual-fed",
        )
    ax.axhline(5.0, color="crimson", ls="--", lw=1.2, label="5% target")
    ax.set_xlabel(r"Header taper $h_{end}/h_{inlet}$")
    ax.set_ylabel("Port maldistribution [%]")
    ax.set_title(
        f"Platelet manifold taper\nbest {best['maldistribution_pct']:.2f}% ({best['feed']}, ratio {best['taper_ratio']:.3f})"
    )
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    ax.invert_xaxis()

    ax = axes[0, 1]
    series = [uniform, best_side]
    if center:
        series.append(min(center, key=lambda r: r["maldistribution_pct"]))
    labels = []
    width = 0.22
    n_ports = len(series[0]["port_flow_pct"])
    x = np.arange(n_ports)
    colors = ["#4c78a8", "#f58518", "#54a24b"]
    for i, row in enumerate(series):
        offset = (i - (len(series) - 1) / 2.0) * width
        ax.bar(x + offset, row["port_flow_pct"], width=width, color=colors[i % 3], label=(
            f"{row['feed']} r={row['taper_ratio']:.2f}\n{row['maldistribution_pct']:.2f}%"
        ))
        labels.append(row["feed"])
    ax.axhline(100.0 / n_ports, color="black", ls="--", lw=1.0, label=f"Uniform {100.0 / n_ports:.1f}%")
    ax.set_xticks(x)
    ax.set_xticklabels([f"Port {k + 1}" for k in range(n_ports)])
    ax.set_ylabel("Share of mass flow [%]")
    ax.set_title(
        f"Port split  |  optimum Cd={best['Cd_overall']:.3f}, dP={best['dP_bar']:.3f} bar"
    )
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(fontsize=7.5, loc="upper right")

    ax = axes[1, 0]
    scases = splash["cases"]
    for row, style in zip(
        [c for c in scases if c["cone_half_angle_deg"] == 0.0 and c["u_coflow_m_s"] == 0.0],
        ["o-", "s-", "^-"],
    ):
        film = row["film_profile"]
        ax.plot(
            [p["r_mm"] for p in film],
            [p["h_cfd_mm"] for p in film],
            style,
            lw=1.8,
            ms=5,
            label=f"CFD H/d={row['standoff_over_d']:g}",
        )
    flat2 = next(c for c in scases if abs(c["standoff_over_d"] - 2.0) < 1e-9 and c["cone_half_angle_deg"] == 0.0 and c["u_coflow_m_s"] == 0.0)
    film2 = flat2["film_profile"]
    ax.plot([p["r_mm"] for p in film2], [p["h_watson_mm"] for p in film2], "k--", lw=1.6, label="Watson (1964) developing")
    ax.plot(
        [p["r_mm"] for p in film2],
        [p["h_inviscid_m"] * 1e3 for p in film2],
        "k:",
        lw=1.2,
        label=r"Inviscid $d^2/(8r)$",
    )
    ax.set_xlabel("Radius r [mm]")
    ax.set_ylabel("Film thickness h [mm]")
    ax.set_title(
        f"Flat-plate film vs Watson\nH/d=2 mean |error| = {flat2['mean_abs_watson_error_pct']:.1f}%"
    )
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5)

    ax = axes[1, 1]
    names = []
    for row in scases:
        tag = f"H/d={row['standoff_over_d']:g}"
        if row["cone_half_angle_deg"]:
            tag += f"\ncone {row['cone_half_angle_deg']:g}°"
        elif row["u_coflow_m_s"]:
            tag += f"\ncoflow {row['u_coflow_m_s']:g} m/s"
        else:
            tag += "\nflat"
        names.append(tag)
    xpos = np.arange(len(scases))
    angles = [row["rim_detachment_angle_deg"] for row in scases]
    speeds = [row["radial_sheet_speed_m_s"] for row in scases]
    bars = ax.bar(xpos, angles, color="#4c78a8", width=0.62, label="Rim detachment angle")
    ax.set_ylabel("Detachment angle [deg]")
    ax.set_xticks(xpos)
    ax.set_xticklabels(names, fontsize=8)
    ax2 = ax.twinx()
    ax2.plot(xpos, speeds, "o-", color="#e45756", lw=1.8, ms=6, label="Radial sheet speed")
    ax2.set_ylabel("Radial sheet speed [m/s]", color="#e45756")
    for bar, row in zip(bars, scases):
        mark = "wrap" if row["coanda_wrap_around"] else "no wrap"
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height() + (0.4 if bar.get_height() >= 0 else -1.2),
            mark,
            ha="center",
            va="bottom",
            fontsize=7,
        )
    ax.axhline(0.0, color="gray", lw=0.8)
    ax.set_title("Rim detachment, sheet speed, Coanda check")
    ax.grid(True, axis="y", alpha=0.3)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7.5, loc="upper left")

    fig.suptitle(
        "MR-02 platelet taper optimizer and splash-plate VOF sweep — PREDICTED",
        fontsize=13,
        fontweight="bold",
    )
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)


def main(config_path: Path | None = None) -> dict[str, Any]:
    cfg = default_config()
    if config_path is not None:
        loaded = yaml.safe_load(Path(config_path).read_text())
        cfg["platelet"].update(loaded.get("platelet", {}))
        if "splash" in loaded:
            splash_loaded = loaded["splash"]
            cases = splash_loaded.pop("cases", None)
            cfg["splash"].update(splash_loaded)
            if cases is not None:
                cfg["splash"]["cases"] = cases
    RUNS.mkdir(parents=True, exist_ok=True)
    fluid = mr02_diesel_props()
    of_env = detect_openfoam()
    t0 = time.perf_counter()
    platelet = run_platelet_sweep(cfg, fluid)
    splash = run_splash_sweep(cfg)
    summary = {
        "schema": "platelet_splash_sweep_v1",
        "openfoam": {"flavor": of_env.flavor, "version": of_env.version},
        "fluid_liquid": {"name": fluid.name, "rho": fluid.rho, "nu": fluid.nu, "sigma": fluid.sigma},
        "config": cfg,
        "platelet_optimizer": platelet,
        "splash_sweep": splash,
        "wall_time_s": time.perf_counter() - t0,
    }
    # Attach the optimum block explicitly for readers of the JSON.
    best = _best_row(platelet["cases"])
    summary["platelet_optimizer"]["optimum"] = {
        "name": best["name"],
        "feed": best["feed"],
        "taper_ratio": best["taper_ratio"],
        "geometry": best["geometry"],
        "Cd_overall": best["Cd_overall"],
        "dP_bar": best["dP_bar"],
        "mass_error_pct": best["mass_error_pct"],
        "port_flow_pct": best["port_flow_pct"],
        "maldistribution_pct": best["maldistribution_pct"],
        "converged": best["converged"],
        "case_dir": best["case_dir"],
    }
    make_plot(platelet, splash, PLOT)
    RESULTS.parent.mkdir(parents=True, exist_ok=True)
    RESULTS.write_text(json.dumps(_json_ready(summary), indent=2))
    print(f"Wrote {RESULTS}", flush=True)
    print(f"Wrote {PLOT}", flush=True)
    print(
        f"Optimum {best['name']}: maldistribution {best['maldistribution_pct']:.3f}% "
        f"(target {platelet['target_maldistribution_pct']}%), "
        f"Cd {best['Cd_overall']:.4f}, dP {best['dP_bar']:.4f} bar",
        flush=True,
    )
    return summary


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=None)
    args = parser.parse_args()
    try:
        main(args.config)
    except Exception:
        traceback.print_exc()
        raise
