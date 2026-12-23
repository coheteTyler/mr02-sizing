"""Automated CFD-vs-Prior-Art Benchmark Engine.

Scans results/*.json in the CFD package (gracefully handling missing files) and
compares predicted OpenFOAM outputs against the cited correlations in
correlations_prior_art.py. All CFD values are explicitly labeled PREDICTED.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from . import correlations_prior_art as cp

DEFAULT_RESULTS_DIR = Path(__file__).resolve().parent / "results"


def _pct_diff(cfd_val: float, ref_val: float) -> float | None:
    if ref_val == 0.0:
        return None
    return 100.0 * (cfd_val - ref_val) / ref_val


def _load_json_safe(path: Path) -> dict[str, Any] | None:
    if not path.exists():
        return None
    try:
        data = json.loads(path.read_text())
        return data if isinstance(data, dict) else None
    except Exception:
        return None


def benchmark_results(results_dir: Path | str | None = None) -> dict[str, Any]:
    """Compare CFD JSON outputs in results_dir against prior-art correlations."""
    rdir = Path(results_dir) if results_dir is not None else DEFAULT_RESULTS_DIR
    files_found = sorted(p.name for p in rdir.glob("*.json")) if rdir.exists() else []

    m1 = _load_json_safe(rdir / "milestone1_summary.json")
    m2 = _load_json_safe(rdir / "milestone2_summary.json")

    rows: list[dict[str, Any]] = []
    validity_notes: list[str] = []

    if m1 and isinstance(m1.get("validation1"), list):
        for entry in m1["validation1"]:
            ld = float(entry["l_over_d"])
            re_d = float(entry["Re_d"])
            cd_cfd = float(entry["Cd_cfd"])
            cd_lich = cp.lichtarowicz_cd(ld, re_d)
            cd_sp = cp.sp8089_fig15_cd(ld)
            in_lich = cp.lichtarowicz_inside_straight_line_bounds(ld, re_d)
            in_sp = cp.sp8089_fig15_in_digitized_range(ld)
            rows.append({
                "benchmark": f"Orifice Cd (L/d={ld:g}, Re={re_d:.0f})",
                "status": "PREDICTED",
                "cfd_value": cd_cfd,
                "reference_name": "Lichtarowicz (1965)",
                "reference_value": cd_lich,
                "diff_pct": _pct_diff(cd_cfd, cd_lich),
                "in_validity_range": in_lich,
                "secondary_ref": {"SP-8089 Fig. 15": cd_sp, "diff_pct": _pct_diff(cd_cfd, cd_sp), "in_range": in_sp},
            })
            if not in_lich:
                validity_notes.append(f"L/d={ld:g}, Re={re_d:.0f} outside Lichtarowicz straight-line bounds.")

    if m1 and isinstance(m1.get("mr02_diesel_1_16_Ld4"), dict):
        d = m1["mr02_diesel_1_16_Ld4"]
        dp_bar = float(d["dP_bar"])
        stiff = cp.sp8089_stiffness_check(dp_bar / 5.0, element="like_impinging")
        rows.append({
            "benchmark": "MR-02 Diesel 1/16 in stiffness (Pc=5 bar)",
            "status": "PREDICTED",
            "cfd_value": dp_bar / 5.0,
            "reference_name": "NASA SP-8089 15-25% band",
            "reference_value": 0.20,
            "diff_pct": _pct_diff(dp_bar / 5.0, 0.20),
            "in_validity_range": bool(stiff.get("inside_band", False)),
            "secondary_ref": stiff,
        })

    if m1 and isinstance(m1.get("platelet_tier1"), dict):
        pl = m1["platelet_tier1"]
        ports = pl.get("port_flow_pct", [])
        dead_end_rising = bool(len(ports) >= 2 and ports[-1] > ports[0])
        bias_note = cp.bajura_dead_end_bias_expected(True)
        rows.append({
            "benchmark": "Platelet 3-port maldistribution (%)",
            "status": "PREDICTED",
            "cfd_value": float(pl["maldistribution_pct"]),
            "reference_name": "Bajura & Jones (1976) dead-end recovery",
            "reference_value": 0.0,
            "diff_pct": None,
            "in_validity_range": dead_end_rising,
            "secondary_ref": {"port_flow_pct": ports, "dead_end_bias": bias_note},
        })

    if m2 and isinstance(m2.get("validation2_doublet_vof"), dict):
        v2 = m2["validation2_doublet_vof"]
        phi_cfd = float(v2["phi_at_gox_station_flux90_deg"])
        phi_th = cp.taylor_hasson_half_angle_deg(0.90, 30.0)
        rows.append({
            "benchmark": "Like-doublet 90%-flux sheet half-angle (deg)",
            "status": "PREDICTED",
            "cfd_value": phi_cfd,
            "reference_name": "Taylor (1960) / Hasson-Peck (1964) 90% mass",
            "reference_value": phi_th,
            "diff_pct": _pct_diff(phi_cfd, phi_th),
            "in_validity_range": True,
            "secondary_ref": {"assumed_straight_ray_deg": float(v2.get("assumed_straight_ray_deg", 30.0))},
        })

    if m2 and isinstance(m2.get("mr02_tier2_panels"), dict):
        av = cp.avulapati_regime(u_liquid_m_s=15.76, glr=0.28, momentum_ratio=0.973)
        validity_notes.append(
            f"Avulapati (2012/2013) liquid speed regime is {cp.AVULAPATI_U_LIQUID_MIN_M_S}-{cp.AVULAPATI_U_LIQUID_MAX_M_S} m/s; "
            "MR-02 diesel is 15.76 m/s (above tested range)."
        )
        for pid, pdata in sorted(m2["mr02_tier2_panels"].items()):
            rows.append({
                "benchmark": f"MR-02 Panel {pid} VOF GOX bypass (%)",
                "status": "PREDICTED",
                "cfd_value": float(pdata["gox_bypass_vof_a005_pct"]),
                "reference_name": "Avulapati (2012) / Lefebvre (1990) gas-on-sheet",
                "reference_value": 0.0,
                "diff_pct": None,
                "in_validity_range": bool(not av.get("outside_liquid_speed_window", True)),
                "secondary_ref": {
                    "diesel_wall_clearance_mm": pdata.get("diesel_wall_clearance_mm"),
                    "spray_deflection_deg": pdata.get("spray_deflection_deg"),
                },
            })

    if m2 and isinstance(m2.get("splash_plate_vof"), dict):
        sp = m2["splash_plate_vof"]
        stations = sp.get("film_stations", [])
        if stations:
            max_abs_err = max(abs(float(s.get("diff_pct", 0.0))) for s in stations)
            rows.append({
                "benchmark": "Splash-plate film thickness max |diff| vs Watson (%)",
                "status": "PREDICTED",
                "cfd_value": max_abs_err,
                "reference_name": "Watson (1964) developing radial film",
                "reference_value": 0.0,
                "diff_pct": None,
                "in_validity_range": max_abs_err <= 10.0,
                "secondary_ref": {"n_stations": len(stations), "first_station": stations[0]},
            })

    return {
        "results_dir": str(rdir),
        "files_found": files_found,
        "n_benchmarks": len(rows),
        "benchmarks": rows,
        "validity_notes": validity_notes,
        "label": "PREDICTED",
    }


def render_benchmark_markdown(report: dict[str, Any]) -> str:
    """Format a benchmark_results dictionary as a Markdown table."""
    lines = [
        "# Prior-Art Literature Benchmark Report (PREDICTED)",
        "",
        f"Results directory: {report['results_dir']} ({len(report['files_found'])} JSON file(s) scanned).",
        "",
        "| Benchmark | Status | CFD Value | Prior-Art Reference | Ref Value | Diff (%) | In Validity Range |",
        "|---|---|---:|---|---:|---:|:---:|",
    ]
    for r in report["benchmarks"]:
        diff_str = f"{r['diff_pct']:+.2f}%" if r["diff_pct"] is not None else "n/a"
        ref_str = f"{r['reference_value']:.4g}"
        cfd_str = f"{r['cfd_value']:.4g}"
        valid_str = "yes" if r["in_validity_range"] else "no"
        lines.append(
            f"| {r['benchmark']} | {r['status']} | {cfd_str} | {r['reference_name']} | {ref_str} | {diff_str} | {valid_str} |"
        )
    if report["validity_notes"]:
        lines.append("")
        lines.append("## Validity Notes")
        for note in report["validity_notes"]:
            lines.append(f"- {note}")
    return "\n".join(lines) + "\n"