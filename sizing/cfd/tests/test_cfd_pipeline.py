"""Pytest suite for the modular MR-02 / Splash-Plate / Platelet OpenFOAM CFD pipeline."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from cfd.correlations import compressible_cd, incompressible_cd, lichtarowicz_cd, sp8089_fig15_cd
from cfd.geometries.mr02_doublet_gox import (
    build_compressible_gox_orifice_case,
    build_incompressible_orifice_case,
    build_tier2_vof_scaffold,
)
from cfd.geometries.platelet import build_platelet_case
from cfd.geometries.splash_plate import build_splash_plate_case
from cfd.openfoam import detect_openfoam, parse_check_mesh, run_foam_cmd
from cfd.schema import load_mr02_spec

SUMMARY_PATH = Path("/workspace/mr02/work/sizing/cfd/results/milestone1_summary.json")


def test_schema_loads_mr02_defaults():
    spec = load_mr02_spec(pc_bar=5.0)
    assert spec.injector_type == "mr02_doublet_gox"
    assert spec.fuel_orifice.drill_label == "1/16 in"
    assert spec.fuel_orifice.diameter_m == pytest.approx(0.0625 * 0.0254, rel=1e-6)
    assert spec.ox_orifice is not None
    assert spec.ox_orifice.drill_label == "5/32 in"
    assert spec.ox_orifice.diameter_m == pytest.approx((5.0 / 32.0) * 0.0254, rel=1e-6)
    assert spec.operating_point.pc_pa == pytest.approx(5.0e5)
    assert spec.operating_point.mdot_fuel_kg_s == pytest.approx(0.0780)
    assert spec.operating_point.mdot_ox_kg_s == pytest.approx(0.0220)
    assert "angled_row" in spec.extra


def test_correlations_sanity():
    assert 0.72 < lichtarowicz_cd(1.0, 6595.0) < 0.77
    assert 0.75 < lichtarowicz_cd(4.0, 6595.0) < 0.80
    assert sp8089_fig15_cd(4.0) == pytest.approx(0.82)
    area = 0.25 * 3.141592653589793 * (0.0625 * 0.0254) ** 2
    assert incompressible_cd(0.0195, area, 846.9, 1.05219e5) == pytest.approx(0.738, rel=1e-2)
    area_ox = 0.25 * 3.141592653589793 * ((5.0 / 32.0) * 0.0254) ** 2
    assert compressible_cd(0.0110, area_ox, 6.17478e5, 5.0e5, 306.094, 1.395, 259.84) == pytest.approx(0.738, rel=1e-2)


@pytest.mark.parametrize("family", ["mr02_diesel", "mr02_gox", "mr02_vof", "splash_plate", "platelet"])
def test_all_injector_meshes_pass_checkmesh(tmp_path: Path, family: str):
    of_env = detect_openfoam()
    spec = load_mr02_spec(pc_bar=5.0)
    case_dir = tmp_path / family

    if family == "mr02_diesel":
        build_incompressible_orifice_case(
            case_dir, spec.fuel_orifice.diameter_m, 4.0, 0.0195, spec.operating_point.fuel
        )
    elif family == "mr02_gox":
        build_compressible_gox_orifice_case(
            case_dir, spec.ox_orifice.diameter_m, 4.0, 6.1748e5, 5.0e5, 306.094, spec.operating_point.ox
        )
    elif family == "mr02_vof":
        build_tier2_vof_scaffold(case_dir, spec.fuel_orifice.diameter_m, spec.operating_point.fuel)
    elif family == "splash_plate":
        build_splash_plate_case(case_dir, spec.fuel_orifice.diameter_m, fluid=spec.operating_point.fuel)
    elif family == "platelet":
        build_platelet_case(case_dir, n_ports=3, fluid=spec.operating_point.fuel)

    assert (case_dir / "Allrun").exists()
    rc_bm, _ = run_foam_cmd(case_dir, ["blockMesh"], "log.blockMesh", of_env)
    assert rc_bm == 0
    rc_cm, log_cm = run_foam_cmd(case_dir, ["checkMesh"], "log.checkMesh", of_env)
    info = parse_check_mesh(log_cm)
    assert rc_cm == 0
    assert info["ok"] is True
    assert info["cells"] > 500


def test_milestone1_validation_and_tier1_results():
    assert SUMMARY_PATH.exists(), "Run run_milestone1.py first"
    data = json.loads(SUMMARY_PATH.read_text())

    val = data["validation1"]
    assert len(val) == 4
    for row in val:
        assert row["converged"] is True
        assert row["mass_error_pct"] < 0.5
        assert abs(row["diff_vs_lichtarowicz_pct"]) < 10.0
        if row["l_over_d"] >= 4.0:
            assert abs(row["diff_vs_lichtarowicz_pct"]) < 5.0

    diesel = data["mr02_diesel_1_16_Ld4"]
    assert 0.70 < diesel["Cd_cfd"] < 0.80
    assert diesel["mass_error_pct"] < 0.5

    gox = data["mr02_gox_5_32_Ld4"]
    assert gox["converged"] is True
    assert 0.70 < gox["Cd_cfd"] < 0.85
    assert gox["mass_error_pct"] < 1.0
    assert 0.50 < gox["mach_exit_centerline"] < 0.62

    sp = data["splash_plate_tier1"]
    assert sp["converged"] is True
    assert sp["mass_error_pct"] < 0.1
    assert 1.0 < sp["Cp_stag"] < 1.6

    pl = data["platelet_tier1"]
    assert pl["converged"] is True
    assert pl["mass_error_pct"] < 0.1
    assert len(pl["port_flow_pct"]) == 3
    assert sum(pl["port_flow_pct"]) == pytest.approx(100.0, abs=0.05)
    assert pl["port_flow_pct"][2] > pl["port_flow_pct"][0]
