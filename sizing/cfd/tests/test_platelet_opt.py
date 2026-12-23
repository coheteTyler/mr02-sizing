"""Tests for the platelet taper optimizer and splash-plate VOF sweep."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pytest
import yaml

from cfd.correlations import watson_radial_film
from cfd.geometries.platelet_opt import (
    PlateletOptSpec,
    build_platelet_opt_case,
    extract_platelet_opt,
    geometry_summary,
    length_record,
    maldistribution_pct,
    manifold_layout,
)
from cfd.geometries.splash_sweep import (
    SplashSweepSpec,
    build_splash_sweep_case,
    extract_splash_vof,
)
from cfd.openfoam import detect_openfoam, parse_check_mesh, run_foam_cmd
from cfd.schema import IN_TO_M, mr02_diesel_props

SUMMARY = Path("/workspace/mr02/work/sizing/cfd/results/platelet_splash_sweep.json")
PLOT = Path("/workspace/mr02/work/sizing/cfd/plots/platelet_opt_and_splash_sweep.png")
BASE = Path("/workspace/mr02/work/sizing/cfd")


def test_length_record_exact_and_fractional_label():
    rec = length_record(0.8e-3)
    assert rec["mm"] == pytest.approx(0.8)
    assert rec["in"] == pytest.approx(0.8e-3 / IN_TO_M)
    assert rec["nearest_64th_in"] == "1/32 in"
    pitch = length_record(3.2e-3)
    assert pitch["nearest_64th_in"] == "1/8 in"
    assert pitch["mm"] == pytest.approx(3.2)


def test_side_fed_uniform_matches_legacy_stations_and_taper_ramps_only_across_ports():
    uniform = PlateletOptSpec(feed="side", taper_ratio=1.0)
    layout = manifold_layout(uniform)
    assert layout["xs"][0] == 0.0
    assert layout["xs"][-1] == pytest.approx(4.0 * 3.2e-3)
    assert len(layout["port_intervals"]) == 3
    assert all(layout["height_at"](x) == pytest.approx(3.2e-3) for x in layout["xs"])

    tapered = PlateletOptSpec(feed="side", taper_ratio=0.25)
    lay_t = manifold_layout(tapered)
    h = lay_t["height_at"]
    x0, x1 = lay_t["port_intervals"][0][0], lay_t["port_intervals"][-1][1]
    assert h(0.0) == pytest.approx(3.2e-3)
    assert h(x0) == pytest.approx(3.2e-3)
    assert h(x1) == pytest.approx(0.25 * 3.2e-3)
    assert h(lay_t["x_max"]) == pytest.approx(0.25 * 3.2e-3)
    mid = 0.5 * (x0 + x1)
    assert h(mid) == pytest.approx(0.5 * (3.2e-3 + 0.8e-3))


def test_center_and_dual_feeds_are_symmetric():
    for feed, ratio in (("center", 0.4), ("dual", 0.4)):
        lay = manifold_layout(PlateletOptSpec(feed=feed, taper_ratio=ratio, n_ports=3))
        h = lay["height_at"]
        xs = lay["xs"]
        for x in xs:
            mirror = -x
            assert h(mirror) == pytest.approx(h(x))
        assert len(lay["port_intervals"]) == 3
    center = manifold_layout(PlateletOptSpec(feed="center", taper_ratio=0.4))
    dual = manifold_layout(PlateletOptSpec(feed="dual", taper_ratio=0.4))
    assert center["height_at"](0.0) == pytest.approx(3.2e-3)
    assert center["height_at"](center["port_intervals"][-1][1]) == pytest.approx(0.4 * 3.2e-3)
    assert dual["height_at"](0.0) == pytest.approx(0.4 * 3.2e-3)
    assert dual["height_at"](dual["x_min"]) == pytest.approx(3.2e-3)
    assert center["inlet_intervals"]
    assert dual["inlet_intervals"] == []


def test_yaml_roundtrip_builds_case(tmp_path: Path):
    spec = PlateletOptSpec(feed="dual-fed", taper_ratio=0.5, n_ports=4)
    path = tmp_path / "platelet.yaml"
    path.write_text(yaml.safe_dump(spec.to_dict()))
    loaded = PlateletOptSpec.from_dict(yaml.safe_load(path.read_text()))
    assert loaded.feed_key() == "dual"
    assert loaded.n_ports == 4
    case = tmp_path / "case"
    meta = build_platelet_opt_case(case, loaded, fluid=mr02_diesel_props())
    assert (case / "Allrun").exists()
    assert "inlet_0" in meta["inlet_patches"] and "inlet_1" in meta["inlet_patches"]
    text = (case / "system/blockMeshDict").read_text()
    assert "outlet_3" in text and "outlet_0" in text
    geom = geometry_summary(loaded)
    assert geom["feed"] == "dual-fed"
    assert geom["n_ports"] == 4
    assert geom["h_end"]["mm"] == pytest.approx(0.5 * geom["h_inlet"]["mm"])


def test_generated_meshes_pass_checkmesh(tmp_path: Path):
    of_env = detect_openfoam()
    fluid = mr02_diesel_props()
    platelet = tmp_path / "platelet"
    build_platelet_opt_case(
        platelet,
        PlateletOptSpec(feed="side", taper_ratio=0.25),
        fluid=fluid,
    )
    splash = tmp_path / "splash"
    build_splash_sweep_case(
        splash,
        SplashSweepSpec(standoff_over_d=2.0, cone_half_angle_deg=15.0, u_coflow_m_s=20.0, n_procs=1),
    )
    u_text = (splash / "0/U").read_text()
    assert "20.000000" in u_text or "20.000000 " in u_text or "(20.000000 0 0)" in u_text
    assert "jetInlet" in u_text
    for case in (platelet, splash):
        rc_bm, log_bm = run_foam_cmd(case, ["blockMesh"], "log.blockMesh", of_env, timeout_s=90)
        assert rc_bm == 0, log_bm[-400:]
        rc_cm, log_cm = run_foam_cmd(case, ["checkMesh"], "log.checkMesh", of_env, timeout_s=90)
        info = parse_check_mesh(log_cm)
        assert rc_cm == 0
        assert info["ok"] is True
        assert info["cells"] > 500


def test_summary_schema_target_and_reextraction():
    assert SUMMARY.exists(), "run run_platelet_splash_sweep.py first"
    data = json.loads(SUMMARY.read_text())
    assert data["schema"] == "platelet_splash_sweep_v1"
    opt = data["platelet_optimizer"]
    assert opt["target_met"] is True
    assert opt["optimum"]["maldistribution_pct"] < 5.0
    assert opt["optimum"]["converged"] is True
    assert math.isfinite(opt["optimum"]["Cd_overall"])
    assert opt["optimum"]["dP_bar"] > 0.0
    assert abs(opt["optimum"]["mass_error_pct"]) < 1.0
    assert len(opt["optimum"]["port_flow_pct"]) >= 2
    assert abs(sum(opt["optimum"]["port_flow_pct"]) - 100.0) < 0.05
    geom = opt["optimum"]["geometry"]
    assert "mm" in geom["orifice_width"] and "in" in geom["orifice_width"]
    assert "nearest_64th_in" in geom["h_inlet"]

    feeds = {row["feed_key"] for row in opt["cases"]}
    assert {"side", "center", "dual"} <= feeds
    side_ratios = {round(row["taper_ratio"], 3) for row in opt["cases"] if row["feed_key"] == "side"}
    for required in (1.0, 0.7, 0.5, 0.35, 0.25):
        assert any(abs(r - required) < 1e-6 for r in side_ratios)

    for row in opt["cases"]:
        assert row["converged"] is True
        assert row["mesh"]["ok"] is True
        assert abs(row["mass_error_pct"]) < 1.0
        assert Path(row["case_dir"]).is_dir()
        ext = extract_platelet_opt(Path(row["case_dir"]), row["extract_meta"])
        assert ext["maldistribution_pct"] == pytest.approx(row["maldistribution_pct"], rel=1e-6, abs=1e-6)
        assert ext["Cd_overall"] == pytest.approx(row["Cd_overall"], rel=1e-6, abs=1e-8)
        assert ext["dP_bar"] == pytest.approx(row["dP_bar"], rel=1e-6, abs=1e-8)
        assert maldistribution_pct(ext["port_q_m3_s"]) == pytest.approx(row["maldistribution_pct"], abs=1e-6)

    splash = data["splash_sweep"]["cases"]
    assert len(splash) >= 5
    hd = sorted(row["standoff_over_d"] for row in splash if row["cone_half_angle_deg"] == 0.0 and row["u_coflow_m_s"] == 0.0)
    assert hd == pytest.approx([1.5, 2.0, 3.0])
    assert any(row["cone_half_angle_deg"] == pytest.approx(15.0) and row["standoff_over_d"] == pytest.approx(2.0) for row in splash)
    assert any(row["u_coflow_m_s"] > 0.0 for row in splash)
    for row in splash:
        assert row["completed"] is True
        assert row["mesh"]["ok"] is True
        assert len(row["film_profile"]) >= 3
        assert math.isfinite(row["rim_detachment_angle_deg"])
        assert math.isfinite(row["radial_sheet_speed_m_s"])
        assert isinstance(row["coanda_wrap_around"], bool)
        assert "backface_max_alpha" in row

    assert PLOT.exists() and PLOT.stat().st_size > 20_000
    assert PLOT.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def test_watson_comparison_sanity():
    data = json.loads(SUMMARY.read_text())
    diesel = mr02_diesel_props()
    flat = [
        row for row in data["splash_sweep"]["cases"]
        if row["cone_half_angle_deg"] == 0.0 and row["u_coflow_m_s"] == 0.0
    ]
    assert flat
    for row in data["splash_sweep"]["cases"]:
        for sample in row["film_profile"]:
            w = watson_radial_film(sample["r_m"], row["jet_diameter_m"], row["u_jet_m_s"], diesel.nu)
            assert sample["h_watson_m"] == pytest.approx(w["h_watson_dev_m"], rel=1e-6)
            assert sample["h_cfd_m"] > 0.0
            assert sample["h_inviscid_m"] == pytest.approx(w["h_inviscid_m"], rel=1e-6)
        hs = [sample["h_cfd_m"] for sample in row["film_profile"]]
        # Developing radial film thins as radius grows.
        assert hs[-1] < hs[0]

    ref = next(row for row in flat if row["standoff_over_d"] == pytest.approx(2.0))
    assert ref["mean_abs_watson_error_pct"] < 35.0
    for sample in ref["film_profile"]:
        assert abs(sample["diff_vs_watson_pct"]) < 50.0
    # Recompute one saved case from the OpenFOAM fields.
    ext = extract_splash_vof(Path(ref["case_dir"]), ref["extract_meta"])
    assert ext["mean_abs_watson_error_pct"] == pytest.approx(ref["mean_abs_watson_error_pct"], abs=1e-6)
    assert ext["rim_detachment_angle_deg"] == pytest.approx(ref["rim_detachment_angle_deg"], abs=1e-6)
    assert ext["coanda_wrap_around"] is ref["coanda_wrap_around"]
    assert ext["liquid_r_max_mm"] > 0.85 * ref["plate_radius_mm"]
