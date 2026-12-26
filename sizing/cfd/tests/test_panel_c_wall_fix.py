"""Tests for the panel c wall-contact fix. All CFD values are PREDICTED."""
from __future__ import annotations

import json
import math
import re

import numpy as np
import pytest

from cfd import wall_fix_compact as W
from cfd import wall_fix_post as P

GRID_NAMES = ("coarse", "medium", "fine")


@pytest.fixture(scope="module")
def summary():
    assert W.SUMMARY_PATH.exists(), "Run cfd.wall_fix_report first"
    return json.loads(W.SUMMARY_PATH.read_text())


def test_fixed_geometry_preserves_drills_and_injector_rules(summary):
    d = summary["geometry"][W.FIXED]
    row = json.loads(W.ROWS_PATH.read_text())[W.FIXED]
    g = P.load_angled_panel(W.FIXED, W.ROWS_PATH)
    assert row["r_i"] == pytest.approx(9 / 64)
    assert row["r_i"] < 0.155
    assert row["td"] == -5 and row["lam"] == 0 and row["chi"] == 40
    assert g["theta_half_deg"] == pytest.approx(15.0)
    assert np.linalg.norm(g["I"] - g["H1"]) / (0.0254 / 16) <= 4.0 + 1e-9
    assert np.linalg.norm(g["I"] - g["H2"]) / (0.0254 / 16) <= 4.0 + 1e-9
    assert d["feasible"]
    assert d["web_min_mm"] >= 1.0
    assert min(d["gap_mm"], d["gap_other_mm"]) >= 0.5
    assert d["resultant_miss_mm"] < 1e-6
    topo_path = W.case_path("coarse") / "system/topoSetDict"
    if topo_path.exists():
        topo = topo_path.read_text()
        radii = [float(x) for x in re.findall(r"radius\s+([0-9.eE+-]+);", topo)]
        assert radii == pytest.approx([0.0254 / 32, 0.0254 / 32, 0.0254 * 5 / 64])
    assert W.R_MM == pytest.approx(1.25 * 25.4 / 2)


def test_ray_cylinder_intersection():
    hit = P.ray_wall([0, 0, 0], [1, 0, 1])
    assert hit["xyz_mm"] == pytest.approx([W.R_MM, 0, W.R_MM])
    assert P.ray_wall([0, 0, 0], [0, 0, 1]) is None
    hit = P.ray_wall([3, 4, 2], [0, -1, 0])
    assert hit["xyz_mm"][1] == pytest.approx(-math.sqrt(W.R_MM**2 - 9))


def test_gci_recovers_known_power_law():
    h = np.array([0.36, 0.48, 0.64])
    phi = 2.5 + 7.0 * h**1.7
    g = P.gci(phi, h)
    assert g["kind"] == "monotonic convergent"
    assert g["p"] == pytest.approx(1.7, abs=1e-7)
    assert g["extrapolated"] == pytest.approx(2.5, abs=1e-7)
    assert g["uncertainty_abs"] == pytest.approx(1.25 * 7.0 * h[0]**1.7, rel=1e-6)

    h2 = np.array([0.35, 0.46, 0.63])
    g2 = P.gci(3.0 - 2.0 * h2**2, h2)
    assert g2["p"] == pytest.approx(2.0, abs=1e-7)
    assert g2["extrapolated"] == pytest.approx(3.0, abs=1e-7)


def test_gci_does_not_invent_extrapolation_for_oscillation():
    g = P.gci([1.0, 1.2, 1.1], [0.35, 0.46, 0.60])
    assert g["kind"] == "oscillatory"
    assert g["p"] is None and g["extrapolated"] is None and g["gci_fine_pct"] is None


def test_baseline_reproduces_reported_wall_contact(summary):
    ref = json.loads((W.CFD_ROOT / "results/panel_c_gci_offdesign_summary.json").read_text())["gci_grids"]
    for k in GRID_NAMES:
        b = summary["baseline"][k]
        assert b["clearance_mm"] == pytest.approx(ref[k]["diesel_wall_clearance_mm"], abs=0.011)
        assert b["bypass_pct"] == pytest.approx(ref[k]["gox_bypass_vof_a005_pct"], abs=0.011)
        assert b["fan_half_angle_deg"] == pytest.approx(ref[k]["phi_pre_alpha05_deg"], abs=0.011)
    assert summary["baseline"]["fine"]["clearance_mm"] < 0


@pytest.mark.parametrize("grid", GRID_NAMES)
def test_fixed_grid_completed_and_clears_wall(summary, grid):
    d = summary["fixed"][grid]
    case = W.case_path(grid)
    assert d["status"] == "PREDICTED"
    assert d["mesh_ok"] and d["solver"]["completed"]
    assert d["solver"]["end_time_s"] == pytest.approx(0.0018)
    assert d["cells"] == int(np.prod(W.GRIDS[grid]))
    assert d["clearance_mm"] > 0
    assert d["clearance_all_z_mm"] > 0
    assert d["side_boundary_liquid_cells"] == 0
    assert 0 <= d["bypass_pct"] <= 100
    assert 0 < d["fan_half_angle_deg"] < 90

    g = P.load_angled_panel(W.FIXED, W.ROWS_PATH)
    for patch, direction, diameter in (
        ("diesel1", "d1", 1 / 16), ("diesel2", "d2", 1 / 16), ("gox", "d_ox", 5 / 32)
    ):
        expected = math.pi * (diameter * 25.4)**2 / 4 / abs(g[direction][2])
        assert 0.5 <= d["patch_areas_mm2"][patch] / expected <= 1.5

    log_path = case / "log.interFoam"
    if log_path.exists():
        log = log_path.read_text()
        assert "Exec   : interFoam -parallel -noFunctionObjects" in log
        assert re.search(r"nProcs\s*:\s*4", log)
        alphas = re.findall(r"Min\(alpha.diesel\) = ([-0-9.eE+]+)\s+Max\(alpha.diesel\) = ([-0-9.eE+]+)", log)
        assert alphas
        assert min(float(a) for a, _ in alphas) > -1e-3
        assert max(float(b) for _, b in alphas) < 1.001


@pytest.mark.parametrize("grid", GRID_NAMES)
def test_instantaneous_clearance_is_reported(summary, grid):
    d = summary["fixed"][grid]
    late = [h["clearance_mm"] for h in d["history"] if h["t_ms"] >= 1.2 - 1e-6]
    assert d["late_min_snapshot_clearance_mm"] == pytest.approx(min(late))
    if min(late) <= 0:
        doc = (W.CFD_ROOT / "D_cfd_sec10_wall_fix.md").read_text()
        assert "not demonstrated to be fully wall-safe" in doc
        assert "PENDING" in doc


@pytest.mark.parametrize("grid", GRID_NAMES)
def test_instantaneous_wall_safety(summary, grid):
    assert summary["fixed"][grid]["late_min_snapshot_clearance_mm"] > 0


def test_nonconverged_gci_is_not_reported_as_converged(summary):
    for g in summary["gci"].values():
        if g["kind"] in ("oscillatory", "monotonic divergent"):
            assert g["p"] is None
            assert g["extrapolated"] is None
            assert g["gci_fine_pct"] is None
            assert g["fallback_spread_abs"] > 0


def test_domain_fan_ends_lie_beyond_chamber_wall():
    assert -W.BOX_MM[2] > W.R_MM
    assert W.BOX_MM[3] > W.R_MM
    g = P.load_angled_panel(W.FIXED, W.ROWS_PATH)
    T = W.rotation(g)
    assert np.allclose(T @ T.T, np.eye(3))
    assert np.linalg.det(T) == pytest.approx(1)
    pts = P.bypass_points(g).reshape(-1, 3) @ T.T * 1e3
    lo = np.array(W.BOX_MM[::2])
    hi = np.array(W.BOX_MM[1::2])
    assert np.all(pts >= lo) and np.all(pts <= hi)


def test_three_grid_refinement_and_saved_gci(summary):
    fixed = summary["fixed"]
    h = [fixed[k]["h_mm"] for k in GRID_NAMES]
    assert h[0] / h[1] >= 1.3
    assert h[1] / h[2] >= 1.3
    for m in P.METRICS:
        calc = P.gci([fixed[k][m] for k in GRID_NAMES], h)
        saved = summary["gci"][m]
        assert calc["kind"] == saved["kind"]
        for key in ("p", "extrapolated", "gci_fine_pct"):
            if calc[key] is None:
                assert saved[key] is None
            else:
                assert saved[key] == pytest.approx(calc[key])


def test_saved_coarse_metrics_match_raw_fields(summary):
    if not W.case_path("coarse").exists():
        pytest.skip("OpenFOAM runs/ not present in clean checkout")
    d = P.analyse(W.case_path("coarse"), W.FIXED)
    for m in P.METRICS:
        assert d[m] == pytest.approx(summary["fixed"]["coarse"][m], abs=1e-10)


def test_deliverables_are_labeled_and_await_signoff(summary):
    assert summary["status"] == "PREDICTED"
    assert summary["mpi_ranks"] <= 4
    assert W.PLOT_PATH.exists() and W.PLOT_PATH.stat().st_size > 10000
    doc = (W.CFD_ROOT / "D_cfd_sec10_wall_fix.md").read_text()
    assert "PREDICTED" in doc
    assert "Laser sign-off" in doc
