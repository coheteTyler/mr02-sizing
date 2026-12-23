"""Tier 3 chamber mixing: mesh, summary JSON, Yf bounds, and YAML dry-run."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cfd.cli import main as cli_main
from cfd.geometries.mr02_chamber_mixing import (
    CHAMBER_RADIUS_M,
    Z_STATIONS_M,
    build_chamber_mixing_case,
    mixing_operating_point,
    prepare_mesh,
)
from cfd.openfoam import detect_openfoam

CFD_ROOT = Path(__file__).resolve().parents[1]
SUMMARY_PATH = CFD_ROOT / "results" / "tier3_mixing_summary.json"
PLOT_PATH = CFD_ROOT / "plots" / "mr02_tier3_wall_of.png"
CONFIGS = (
    "configs/mr02_default.yaml",
    "configs/splash_plate_default.yaml",
    "configs/platelet_default.yaml",
)
Z_MM = [5.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0]


def test_operating_point_uses_mr02_spec():
    op = mixing_operating_point(5.0)
    assert op["chamber_radius_m"] == pytest.approx(CHAMBER_RADIUS_M)
    assert op["chamber_radius_m"] == pytest.approx(0.015875)
    assert op["mdot_fuel_kg_s"] == pytest.approx(0.078)
    assert op["mdot_ox_kg_s"] == pytest.approx(0.022)
    assert op["n_diesel_holes"] == 4
    assert op["n_gox_holes"] == 2
    assert op["momentum_flux_ratio_J"] > 0.5
    assert op["Yf_design"] == pytest.approx(0.078 / 0.100)
    assert op["u_diesel_model_m_s"] > 0.0
    assert op["u_gox_model_m_s"] > 0.0
    assert list(Z_STATIONS_M) == pytest.approx([z * 1.0e-3 for z in Z_MM])


@pytest.mark.parametrize("panel_id", ["a", "c", "e"])
def test_chamber_case_meshes_and_exposes_six_inlets(tmp_path: Path, panel_id: str):
    of_env = detect_openfoam()
    case_dir = tmp_path / f"panel_{panel_id}"
    meta = build_chamber_mixing_case(case_dir, panel_id, n_procs=2, flow_iters=10)
    assert meta["n_inlets"] == 6
    assert (case_dir / "Allrun").exists()
    assert "simpleFoam" in (case_dir / "Allrun").read_text()
    assert "-noFunctionObjects" in (case_dir / "Allrun").read_text()
    info = prepare_mesh(case_dir, of_env)
    assert info["ok"] is True
    assert info["cells"] > 5000
    boundary = (case_dir / "constant/polyMesh/boundary").read_text()
    for element in (0, 1):
        for name in ("diesel1", "diesel2", "gox"):
            assert f"{name}_e{element}" in boundary
    assert "chamberWall" in boundary
    assert "zeroGradient" in (case_dir / "0/T").read_text()


def test_summary_json_schema_yf_bounds_and_physical_sanity():
    assert SUMMARY_PATH.exists(), "run python -m cfd.run_tier3_mixing first"
    assert PLOT_PATH.exists()
    assert PLOT_PATH.stat().st_size > 1000
    data = json.loads(SUMMARY_PATH.read_text())

    assert data["openfoam"]["flavor"] == "esi"
    assert "simpleFoam" in data["model"]["solver_flow"]
    assert data["model"]["solver_scalar"] == "scalarTransportFoam"
    assert data["model"]["noFunctionObjects"] is True
    assert data["model"]["diesel_inlet_Yf"] == 1.0
    assert data["model"]["gox_inlet_Yf"] == 0.0
    assert data["model"]["wall_bc"] == "zeroGradient"
    assert data["model"]["Sc_t"] == pytest.approx(0.7)

    op = data["operating_point"]
    assert op["pc_bar"] == pytest.approx(5.0)
    assert op["mdot_fuel_kg_s"] == pytest.approx(0.078)
    assert op["mdot_ox_kg_s"] == pytest.approx(0.022)
    assert op["chamber_radius_m"] == pytest.approx(0.015875)
    assert 0.060 <= op["chamber_length_m"] <= 0.080
    assert op["n_elements"] == 2
    assert op["momentum_flux_ratio_J"] > 0.5
    assert op["nu_m2_s"] > 0.0

    assert set(data["panels"]) == {"a", "c", "e"}
    for pid, panel in data["panels"].items():
        assert panel["mesh"]["ok"] is True
        assert panel["mesh"]["cells"] > 5000
        assert abs(panel["mesh"]["volume_error_pct"]) < 1.0
        assert panel["flow"]["converged"] is True
        assert panel["flow"]["iterations"] >= 100
        assert panel["scalar"]["converged"] is True
        assert panel["scalar"]["DT_m2_s"] > 0.0
        assert panel["scalar"]["nut_mean_m2_s"] > 0.0
        assert panel["n_procs"] <= 2
        assert 0.0 <= panel["Yf_min"] <= panel["Yf_max"] <= 1.0
        assert 0.0 <= panel["Yf_mean"] <= 1.0

        mass = panel["mass_flow"]
        assert mass["diesel_design_kg_s"] == pytest.approx(0.078)
        assert mass["gox_design_kg_s"] == pytest.approx(0.022)
        assert mass["diesel_imposed_kg_s"] > 0.0
        assert mass["gox_imposed_kg_s"] > 0.0
        assert mass["diesel_solved_kg_s"] > 0.0
        assert mass["gox_solved_kg_s"] > 0.0
        assert mass["momentum_flux_ratio_J"] == pytest.approx(op["momentum_flux_ratio_J"])
        assert len(mass["inlets"]) == 6
        assert {row["Yf_inlet"] for row in mass["inlets"] if row["stream"] == "diesel"} == {1.0}
        assert {row["Yf_inlet"] for row in mass["inlets"] if row["stream"] == "gox"} == {0.0}

        assert [row["z_mm"] for row in panel["axial"]] == pytest.approx(Z_MM)
        assert [row["z_mm"] for row in panel["wall_of"]] == pytest.approx(Z_MM)
        for row in panel["axial"]:
            assert 0.0 <= row["mean_Yf"] <= 1.0
            assert row["rms_Yf"] >= 0.0
            assert -0.05 <= row["mixing_index"] <= 1.05
            assert row["mean_local_OF"] > 0.0
            assert row["n_cells"] > 0
        for row in panel["wall_of"]:
            assert row["mean_OF"] > 0.0
            assert row["max_OF"] + 1.0e-9 >= row["p95_OF"] >= row["mean_OF"] * 0.5
            assert row["p95_OF"] + 1.0e-6 >= row["mean_OF"]
            assert row["mean_r_m"] > 0.012
            assert row["azimuth_std_OF"] >= 0.0
        # Mixing should not get worse from the first interior station to the last.
        assert panel["axial"][-1]["mixing_index"] + 0.05 >= panel["axial"][0]["mixing_index"]


@pytest.mark.parametrize("config_name", CONFIGS)
def test_cli_yaml_dry_run(config_name: str):
    rc = cli_main(["run", str(CFD_ROOT / config_name), "--dry-run"])
    assert rc == 0


def test_cli_list_shows_three_families():
    rc = cli_main(["list"])
    assert rc == 0
    rc_bad = cli_main(["run", str(CFD_ROOT / "configs" / "does_not_exist.yaml"), "--dry-run"])
    assert rc_bad == 1
