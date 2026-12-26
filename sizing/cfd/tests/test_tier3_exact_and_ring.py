"""Verification of exact-area Tier 3 panels and the 3D mixing-ring CFD (PREDICTED)."""
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pytest

CFD = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CFD.parent))
sys.path.insert(0, str(CFD / "mse13"))

from cfd import run_tier3_exact_and_ring as r
from cfd.openfoam import read_boundary_info, read_internal_scalar, read_patch_area, read_patch_flux
import ring_post as rp

SUMMARY = CFD / "results/tier3_exact_and_ring_summary.json"
PANELS = ("a", "c", "e")
LONG = {
    "bare": ("tier3_bare_long_c", None),
    "ring_1p5in": ("tier3_ring_1p5in_c", 1.5 * 0.0254),
    "ring_2p0in": ("tier3_ring_2p0in_c", 2.0 * 0.0254),
}


@pytest.fixture(scope="module")
def summary():
    assert SUMMARY.exists(), "run mse13/summarize.py first"
    return json.loads(SUMMARY.read_text())


def _require_run(c: Path) -> None:
    if not c.exists():
        pytest.skip(f"OpenFOAM run {c.name} not present in clean checkout")


def marker_flux(c, ft, marker, panel):
    b = read_boundary_info(c)
    txt = marker.read_text()
    out = {"diesel": 0.0, "gox": 0.0}
    for inlet in r.m3.element_inlets(panel, r.m3.mixing_operating_point(5.0)):
        name = inlet["name"]
        n = b[name][0]
        block = re.search(rf"\b{name}\s*\{{([^}}]*)\}}", txt, re.S).group(1)
        value = re.search(r"\bvalue\s+uniform\s+([-+\d.eE]+)\s*;", block)
        assert value, f"{name}: expected uniform inlet marker"
        q = read_patch_flux(c / ft / "phi", name)
        if q.size == 1:
            q = np.full(n, q[0])
        out[inlet["stream"]] += -float(q.sum()) * float(value.group(1))
    return out


@pytest.mark.parametrize("panel", PANELS)
def test_panel_marker_inlets_match_design_flows(panel):
    c = CFD / "runs" / f"tier3_exact_{panel}"
    _require_run(c)
    d = json.loads((c / "exact_result.json").read_text())
    ft = d["flow"]["time_dir"]
    fuel = marker_flux(c, ft, c / d["scalar"]["fuel_marker"]["time_dir"] / "s_fuel", panel)
    ox = marker_flux(c, ft, c / d["scalar"]["ox_marker"]["time_dir"] / "s_ox", panel)
    assert fuel["diesel"] == pytest.approx(0.078, rel=1e-5)
    assert ox["gox"] == pytest.approx(0.022, rel=1e-5)
    assert fuel["gox"] == pytest.approx(0.0, abs=1e-12)
    assert ox["diesel"] == pytest.approx(0.0, abs=1e-12)
    assert ox["gox"] / fuel["diesel"] == pytest.approx(0.022 / 0.078, rel=1e-5)


@pytest.mark.parametrize("tag", list(LONG))
def test_long_case_marker_inlets_match_design_flows(tag):
    c = CFD / "runs" / LONG[tag][0]
    _require_run(c)
    s = json.loads((c / "scalar_stage.json").read_text())
    fuel = marker_flux(c, s["flow_time"], c / s["markers"]["fuel_marker"]["time_dir"] / "s_fuel", "c")
    ox = marker_flux(c, s["flow_time"], c / s["markers"]["ox_marker"]["time_dir"] / "s_ox", "c")
    assert fuel["diesel"] == pytest.approx(0.078, rel=1e-5)
    assert ox["gox"] == pytest.approx(0.022, rel=1e-5)


def test_marker_writer_does_not_reapply_velocity_correction(tmp_path):
    c = CFD / "runs/tier3_ring_1p5in_c"
    _require_run(c)
    (tmp_path / "constant").mkdir()
    (tmp_path / "constant/polyMesh").symlink_to(c / "constant/polyMesh", target_is_directory=True)
    (tmp_path / "100").mkdir()
    op = r.m3.mixing_operating_point(5.0)
    inlets = r.m3.element_inlets("c", op)
    scales = json.loads((c / "exact_area_scales.json").read_text())
    r.write_marker_field(tmp_path, "100", op["sf_equilibrium"], inlets, "s_fuel", scales)
    txt = (tmp_path / "100/T").read_text()
    assert 'location    "100";' in txt
    assert re.search(r"\bring\s*\{\s*type zeroGradient;", txt)
    for inlet in inlets:
        m = re.search(rf"\b{inlet['name']}\s*\{{[^}}]*value uniform ([-+\d.eE]+)", txt)
        assert float(m.group(1)) == pytest.approx(inlet["s_fuel"], rel=1e-7, abs=1e-12)


@pytest.mark.parametrize("tag", list(LONG))
def test_ring_geometry_and_wall_patches(tag):
    from mesh_geom import cell_geometry
    name, z0 = LONG[tag]
    c = CFD / "runs" / name
    _require_run(c)
    boundary = (c / "constant/polyMesh/boundary").read_text()
    walls = ["chamberWall", "injectorFace"] + (["ring"] if z0 is not None else [])
    for w in walls:
        assert re.search(rf"\b{w}\s*\{{\s*type\s+wall;", boundary)
    assert "Mesh OK" in (c / "log.checkMesh").read_text()
    g = cell_geometry(c)
    expected = math.pi * rp.R_CHAMBER ** 2 * 0.140
    if z0 is not None:
        expected -= math.pi * (rp.R_CHAMBER ** 2 - rp.R_HOLE ** 2) * rp.T_RING
        n, s = read_boundary_info(c)["ring"]
        fc = g["cf"][s:s+n]
        assert fc[:, 2].min() == pytest.approx(z0, abs=1e-8)
        assert fc[:, 2].max() == pytest.approx(z0 + 3 / 16 * 0.0254, abs=1e-8)
        radius = np.hypot(fc[:, 0], fc[:, 1])
        assert 2 * radius.min() == pytest.approx(15 / 16 * 0.0254, rel=0.01)
    assert g["volumes"].sum() == pytest.approx(expected, rel=0.005)


def test_panel_e_is_time_averaged_over_completed_transient(summary):
    c = CFD / "runs/tier3_exact_e"
    e = summary["panels"]["e"]
    av = e["flow"]["averaging"]
    assert e["flow"]["solver"] == "pimpleFoam"
    assert av["start_s"] == pytest.approx(0.010, abs=1e-5)
    assert av["end_s"] == pytest.approx(0.030, abs=1e-5)
    assert av["snapshots"] == 81
    if c.exists():
        assert "End" in (c / "log.pimpleFoam").read_text()[-500:]
        from avg_fields import time_dirs
        times = time_dirs(c, 0.00999, 0.0301)
        t = np.array([float(x) for x in times])
        # Check the stored mean against an independent integration of a subset of cells.
        vals = np.array([read_internal_scalar(c / tm / "p")[:200] for tm in times])
        expected = np.trapezoid(vals, t, axis=0) / (t[-1] - t[0]) if hasattr(np, "trapezoid") else np.trapz(vals, t, axis=0) / (t[-1] - t[0])
        np.testing.assert_allclose(read_internal_scalar(c / "2000/p")[:200], expected, rtol=1e-5, atol=1e-5)


def all_cases(summary):
    return list(summary["panels"].values()) + list(summary["rings"].values())


def test_marker_conservation_and_scalar_convergence(summary):
    assert summary["status"] == "PREDICTED"
    for d in all_cases(summary):
        assert d["status"] == "PREDICTED"
        b = d["balance"]
        assert b["OF_in"] == pytest.approx(0.022 / 0.078, rel=1e-5)
        # Convective inlet flow excludes diffusion through the fixed-value inlets.
        assert abs(b["diesel_total_balance_rel"]) < 0.01
        assert abs(b["gox_total_balance_rel"]) < 0.01
        assert b["diesel_out_kg_s"] == pytest.approx(
            b["diesel_in_kg_s"] + b["diesel_inlet_diffusion_kg_s"], rel=0.01)
        markers = d["scalar"].get("markers", d["scalar"])
        for key in ("fuel_marker", "ox_marker"):
            assert markers[key]["final_residual_T"] < 2e-3


def test_panel_profiles_reproduce_from_fields(summary):
    for p in PANELS:
        c = CFD / "runs" / f"tier3_exact_{p}"
        if c.exists():
            d = json.loads((c / "exact_result.json").read_text())
            sf = read_internal_scalar(c / d["scalar"]["fuel_marker"]["time_dir"] / "s_fuel")
            so = read_internal_scalar(c / d["scalar"]["ox_marker"]["time_dir"] / "s_ox")
            yf = np.maximum(sf, 0) / (np.maximum(sf, 0) + np.maximum(so, 0))
            assert yf.min() >= 0 and yf.max() <= 1
            g = r.m3.read_mesh_fields(c)
            m = np.abs(g["centers"][:, 2] - 0.070) <= 0.0025
            v = g["volumes"][m]
            mean = np.average(yf[m], weights=v)
            rms = np.sqrt(np.average((yf[m] - mean) ** 2, weights=v))
            mix = 1 - rms / np.sqrt(mean * (1 - mean))
            assert summary["panels"][p]["exit_70mm"]["mixing_index"] == pytest.approx(mix, abs=1e-8)
        if p in ("a", "c"):
            assert summary["panels"][p]["flow"]["converged"]
    ranking = summary["panel_ranking_exit_mixing"]
    vals = [summary["panels"][p]["exit_70mm"]["mixing_index"] for p in ranking]
    assert sorted(ranking) == list(PANELS)
    assert vals == sorted(vals, reverse=True)


@pytest.mark.parametrize("tag", ["ring_1p5in", "ring_2p0in"])
def test_ring_pressure_units_and_baseline_subtraction(summary, tag):
    d = summary["rings"][tag]
    bare = summary["rings"]["bare"]
    q = summary["reference"]["dynamic_pressure_cold_model_Pa"]
    for key, comp in d["pressure_comparison"].items():
        assert comp["ring_Pa"] == pytest.approx(d["pressure_at_positions"][tag][key])
        assert comp["bare_Pa"] == pytest.approx(bare["pressure_at_positions"][tag][key])
        assert comp["net_Pa"] == pytest.approx(comp["ring_Pa"] - comp["bare_Pa"])
        assert comp["net_bar"] * 1e5 == pytest.approx(comp["net_Pa"])
        assert comp["net_percent_of_5bar"] == pytest.approx(100 * comp["net_Pa"] / 5e5)
        assert comp["K_net"] * q == pytest.approx(comp["net_Pa"])
    assert d["pressure_comparison"]["dp_forward_flux_Pa"]["net_Pa"] > 0
    assert 0 <= d["recirculation"]["downstream_connected_length_m"] < 0.140 - d["ring_z0_m"]


def test_analytic_reference_and_mixing_definitions(summary):
    ref = summary["reference"]
    assert ref["beta"] == pytest.approx((15 / 16 / 1.25) ** 2)
    assert ref["K_1d_without_friction"] == pytest.approx(ref["K_1d_reported"], abs=0.01)
    assert ref["K_1d_reported"] * ref["dynamic_pressure_hot_Pa"] == pytest.approx(10768, rel=0.005)
    assert rp.of_from_yf(np.array([0.78]))[0] == pytest.approx(0.022 / 0.078)
    y = np.array([0.0, 1.0])
    assert np.var(y) == pytest.approx(y.mean() * (1 - y.mean()))


def test_solver_logs_record_parallel_limit_and_disabled_function_objects():
    cases = [CFD / "runs" / f"tier3_exact_{p}" for p in PANELS]
    cases += [CFD / "runs" / v[0] for v in LONG.values()]
    if not any(c.exists() for c in cases):
        pytest.skip("OpenFOAM runs/ not present in clean checkout")
    for c in cases:
        logs = [p for p in c.glob("log.*") if p.name.startswith(
            ("log.simpleFoam", "log.pimpleFoam", "log.scalarTransportFoam"))]
        assert logs
        for p in logs:
            head = p.read_text(errors="replace")[:3000]
            ex = re.search(r"^Exec\s*:\s*(.+)$", head, re.M)
            assert ex, p
            assert "-noFunctionObjects" in ex.group(1), p
            n = re.search(r"^nProcs\s*:\s*(\d+)", head, re.M)
            assert n and int(n.group(1)) <= 3, p


def test_report_and_figure_exist():
    doc = (CFD / "D_cfd_sec11_tier3_ring.md").read_text()
    assert "PREDICTED" in doc
    assert "Laser" in doc and "Sign-off" in doc
    fig = CFD / "results/tier3_exact_and_ring.png"
    assert fig.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
