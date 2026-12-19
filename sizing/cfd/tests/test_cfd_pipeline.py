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


M2_SUMMARY_PATH = Path("/workspace/mr02/work/sizing/cfd/results/milestone2_summary.json")


@pytest.mark.parametrize("panel_id", ["a", "c", "e"])
def test_angled_rows_ingestion_and_panel_frame(panel_id):
    from cfd.geometries.mr02_vof import load_angled_panel

    g = load_angled_panel(panel_id)
    assert g["panel_id"] == panel_id
    assert g["theta_half_deg"] == pytest.approx(30.0, abs=0.2)
    assert 25.0 < g["graze_deg"] < 40.0
    assert 5.0e-3 < g["s_b_m"] < 7.0e-3
    # Orthonormal sheet basis (b, f, n)
    assert abs(float(g["b"] @ g["n"])) < 1e-6
    assert abs(float(g["b"] @ g["f"])) < 1e-6
    assert abs(float(g["f"] @ g["n"])) < 1e-6


@pytest.mark.parametrize(
    "mode",
    ["val2_doublet", "mr02_panel_c_incomp", "mr02_panel_a_comp", "splash_plate_vof"],
)
def test_vof_case_generators_mesh_valid(tmp_path, mode):
    from cfd.geometries.mr02_vof import build_doublet_validation_vof_case, build_mr02_tier2_vof_case
    from cfd.geometries.splash_plate import build_splash_plate_vof_case
    from cfd.schema import IN_TO_M

    of_env = detect_openfoam()
    case_dir = tmp_path / mode
    use_topo = False

    if mode == "val2_doublet":
        build_doublet_validation_vof_case(case_dir, nx=12, ny=16, nz=20, n_procs=1)
        use_topo = True
    elif mode == "mr02_panel_c_incomp":
        meta = build_mr02_tier2_vof_case(case_dir, panel_id="c", dx_target_m=1.2e-3, n_procs=1)
        assert meta["solver"] == "interFoam"
        assert 0.90 < meta["momentum_flux_ratio_J"] < 1.05
        use_topo = True
    elif mode == "mr02_panel_a_comp":
        meta = build_mr02_tier2_vof_case(
            case_dir, panel_id="a", dx_target_m=1.2e-3, n_procs=1, compressible_toggle=True
        )
        assert meta["solver"] == "compressibleInterFoam"
        assert (case_dir / "constant/thermophysicalProperties.diesel").exists()
        assert (case_dir / "0/T").exists()
        use_topo = True
    elif mode == "splash_plate_vof":
        build_splash_plate_vof_case(case_dir, jet_diameter_m=(1.0 / 16.0) * IN_TO_M, n_procs=1)

    assert (case_dir / "Allrun").exists()
    rc_bm, _ = run_foam_cmd(case_dir, ["blockMesh"], "log.blockMesh", of_env)
    assert rc_bm == 0
    if use_topo:
        rc_ts, _ = run_foam_cmd(case_dir, ["topoSet"], "log.topoSet", of_env)
        assert rc_ts == 0
        rc_cp, _ = run_foam_cmd(case_dir, ["createPatch", "-overwrite"], "log.createPatch", of_env)
        assert rc_cp == 0
    rc_cm, log_cm = run_foam_cmd(case_dir, ["checkMesh"], "log.checkMesh", of_env)
    info = parse_check_mesh(log_cm)
    assert rc_cm == 0
    assert info["ok"] is True
    assert info["cells"] > 1000


def test_milestone2_vof_results_and_plots():
    assert M2_SUMMARY_PATH.exists(), "Run python3 -m cfd.postprocess_m2 first"
    data = json.loads(M2_SUMMARY_PATH.read_text())

    v2 = data["validation2_doublet_vof"]
    assert v2["vof"]["completed"] is True
    assert v2["vof"]["max_co"] < 1.0
    assert 30.0 < v2["phi_at_gox_station_alpha05_deg"] < 48.0

    panels = data["mr02_tier2_panels"]
    for pid in ("a", "c", "e"):
        p = panels[pid]
        assert p["mesh"]["ok"] is True
        assert p["vof"]["completed"] is True
        assert p["vof"]["max_co"] < 1.0
        assert 0.0 <= p["gox_bypass_vof_a005_pct"] <= 100.0
    # Oblique sweep reduces bypass vs normal-symmetric panel a
    assert panels["e"]["gox_bypass_vof_a005_pct"] < panels["c"]["gox_bypass_vof_a005_pct"] < panels["a"]["gox_bypass_vof_a005_pct"]

    sp = data["splash_plate_tier2_vof"]
    assert sp["vof"]["completed"] is True
    assert abs(sp["rim_detachment_angle_deg"]) < 5.0
    for row in sp["film_profile"]:
        assert abs(row["diff_vs_watson_pct"]) < 5.0

    assert Path("/workspace/mr02/work/sizing/cfd/plots/mr02_tier2_vof_sheets.png").exists()
    assert Path("/workspace/mr02/work/sizing/cfd/plots/splash_plate_tier2_vof.png").exists()
