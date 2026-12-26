"""Behaviour tests for the MR-02 turbulence generator model."""
import json
import math
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE.parents[1]))

from sizing.turbulence_gen import model as m  # noqa: E402


@pytest.fixture(scope="module")
def flow():
    return m.chamber_flow()


# --- drill labels -------------------------------------------------------------
def test_fraction_labels():
    assert m.size_str(7 / 32) == "7/32 in (5.556 mm)"
    assert m.size_str(15 / 16) == "15/16 in (23.812 mm)"
    assert m.size_str(1 + 7 / 32) == "1-7/32 in (30.956 mm)"
    assert m.size_str(1.0) == "1 in (25.400 mm)"


# --- loss coefficients --------------------------------------------------------
def test_thin_grid_limits():
    # beta -> 1: no blockage, K -> 0
    assert m.k_thin_sharp_grid(0.9999) < 1e-3
    # monotone decreasing in beta
    ks = [m.k_thin_sharp_grid(b) for b in (0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)]
    assert all(a > b for a, b in zip(ks, ks[1:]))


def test_thin_grid_known_value():
    # hand evaluation at beta = 0.5: [0.707*0.5^0.375 + 0.5]^2 / 0.25
    expect = (0.707 * 0.5 ** 0.375 + 0.5) ** 2 / 0.25
    assert m.k_thin_sharp_grid(0.5) == pytest.approx(expect, rel=1e-12)
    assert 4.0 < expect < 4.7


def test_borda_carnot_consistency():
    # A sharp orifice loss should be close to the sudden-expansion bound with Cc ~ 0.61-0.8
    k = m.k_thin_sharp_grid(0.5)
    cc = 1.0 / (0.5 * (math.sqrt(k) + 1.0))
    assert 0.6 < cc < 0.85
    assert m.k_borda_carnot_single_orifice(0.5, cc) == pytest.approx(k, rel=1e-9)


def test_thick_grid_lower_than_thin_at_moderate_thickness():
    # reattachment inside a thick hole recovers pressure: K_thick < K_thin for t/d ~ 0.5
    for b in (0.4, 0.5, 0.6, 0.7):
        assert m.k_thick_grid(b, 0.5) < m.k_thin_sharp_grid(b)


def test_thin_thick_switch():
    assert m.k_plate(0.6, 0.01) == m.k_thin_sharp_grid(0.6)
    assert m.k_plate(0.6, 0.5) == m.k_thick_grid(0.6, 0.5)


def test_tau_limits():
    assert m.tau_thickness(0.0) == pytest.approx(2.4e-5, rel=1e-6)
    assert m.tau_thickness(1.0) == pytest.approx(1.4 * 10 ** (-(0.785 / 1.05)), rel=1e-9)


def test_beta_validation():
    with pytest.raises(ValueError):
        m.k_thin_sharp_grid(1.0)
    with pytest.raises(ValueError):
        m.k_thick_grid(0.0, 0.5)


def test_friction_factor():
    assert m.darcy_friction(1000) == pytest.approx(0.064)
    f = m.darcy_friction(1e5)
    assert 0.016 < f < 0.020


# --- chamber flow -------------------------------------------------------------
def test_chamber_flow_baseline(flow):
    assert flow.t0_k == pytest.approx(1047.9, abs=1.0)
    assert 100.0 < flow.u_c < 125.0
    assert 0.12 < flow.mach_c < 0.18
    assert 0.013 < flow.q_c / flow.pc_pa < 0.016
    assert 1.3 < 0.02 * flow.pc_pa / flow.q_c < 1.45


def test_choke_limit(flow):
    b = m.choked_beta_limit(flow, 0.7)
    assert 0.3 < b < 0.45
    # all candidates are well above the choking beta
    for key in m.CANDIDATES:
        c = m.evaluate_candidate(key, flow, 3.0, m.bare_pipe_diffusivity(flow))
        assert min(s["beta"] for s in c["stages"]) > b


# --- geometry -----------------------------------------------------------------
def test_circle_overlap():
    assert m.circle_overlap_area(1.0, 0.5, 2.0) == 0.0
    assert m.circle_overlap_area(1.0, 0.5, 0.1) == pytest.approx(math.pi * 0.25)
    # equal circles, d = r: classic lens
    r = 1.0
    lens = 2 * math.pi / 3 - math.sqrt(3) / 2
    assert m.circle_overlap_area(r, r, r) == pytest.approx(lens, rel=1e-12)


def test_central_orifice_beta():
    assert m.open_area_ratio(m.central_orifice(15 / 16)) == pytest.approx((15 / 16 / 1.25) ** 2)


def test_hex_pattern_counts():
    hs = m.hex_pattern(7 / 32, 1 / 4, 0.5)
    assert len(hs) == 19
    assert m.hole_web_in(hs) == pytest.approx(1 / 32, abs=1e-9)


def test_candidate_webs_drillable():
    # hole-to-hole webs at least 1/32 in for every multi-hole candidate
    for key, c in m.CANDIDATES.items():
        stages = c.get("stages", [c["holes"]])
        for hs in stages:
            if len(hs) > 1:
                assert m.hole_web_in(hs) >= 1 / 32 - 1e-9, key


# --- mixing -------------------------------------------------------------------
def test_mixing_length_bare_formula():
    L = m.mixing_length_m(100.0, 0.01, 3.0, radius=0.01)
    assert L == pytest.approx(100.0 / (2 * 0.01 * (300.0) ** 2), rel=1e-12)


def test_mixing_decaying_reduces_to_bare():
    f = m.chamber_flow()
    a = m.mixing_length_decaying(f, 0.006, 0.0, 0.003, 3.0)
    b = m.mixing_length_m(f.u_c, 0.006, 3.0)
    assert a == pytest.approx(b, rel=1e-6)


def test_more_turbulence_shortens_mixing(flow):
    dt = m.bare_pipe_diffusivity(flow)
    L1 = m.mixing_length_decaying(flow, dt, 100.0, 0.003, 3.0)
    L2 = m.mixing_length_decaying(flow, dt, 1000.0, 0.003, 3.0)
    L0 = m.mixing_length_decaying(flow, dt, 0.0, 0.003, 3.0)
    assert L0 > L1 > L2


def test_tier3_calibration():
    st = m.tier3_stations()
    cal = m.calibrate_mode(st)
    assert cal["fit_r2"] > 0.98
    assert 2.5 < cal["kappa_eff"] < 3.5
    # exit mixing index matches the published panel c value 0.9957
    i = min(range(len(st["z_mm"])), key=lambda j: abs(st["z_mm"][j] - 70))
    yb = st["mean_yf"][i]
    mi = 1 - math.sqrt(st["var"][i]) / math.sqrt(yb * (1 - yb))
    assert mi == pytest.approx(0.9957, abs=0.001)


# --- thermal / structural -----------------------------------------------------
def test_lumped_converges_to_gas_temperature():
    M = m.METALS["SS316"]
    T = m.lumped_temperature(1048.0, 5000.0, 1500.0, M, 293.15, (5.0, 30.0))
    assert 293.15 < T[0] <= T[1] <= 1048.0 + 1e-6
    assert T[1] == pytest.approx(1048.0, abs=0.5)


def test_gnielinski_range():
    nu = m.hole_nusselt(3.5e4, 0.51, 0.57)
    assert 50 < nu < 300


def test_hot_streak_exceeds_solidus(flow):
    t_hot = m.equilibrium_state(flow.pc_pa, 1.0).t0_k
    assert t_hot > m.METALS["SS316"].t_solidus_k
    assert flow.t0_k < m.METALS["SS316"].t_oxidation_k


def test_expansion_clearance_choice():
    # 1/64 in cold clearance binds under a sustained O/F = 1 streak; 1/32 in does not
    t_hot = m.equilibrium_state(5e5, 1.0).t0_k
    assert m.expansion_check("SS316", t_hot, 800.0, 1 / 64)["binds"]
    assert not m.expansion_check("SS316", t_hot, 800.0, 1 / 32)["binds"]
    assert not m.expansion_check("SS316", 1048.0, 600.0, 1 / 64)["binds"]


def test_bending_stress_small():
    s = m.plate_bending_stress(1.0e4, m.DC, 1 / 8 * m.IN, 0.58)
    assert s < 10e6


# --- outputs ------------------------------------------------------------------
def test_results_written_and_budget():
    res = m.run()
    p = HERE / "results.json"
    assert p.exists()
    data = json.loads(p.read_text())
    assert "PREDICTED" in data["status"]
    assert (HERE / "turbulence_gen_trade.png").stat().st_size > 10000
    for key in ("R2", "P1", "S2"):
        c = data["candidates"][key]
        assert 0.015 < c["dp_over_pc"] < 0.05, key
    # loss fraction scales as 1/Pc^2 at fixed mdot (q ~ 1/rho ~ 1/Pc)
    c = data["candidates"]["R2"]["off_design"]
    assert c["Pc_4bar"]["dp_over_pc"] > data["candidates"]["R2"]["dp_over_pc"] > c["Pc_6bar"]["dp_over_pc"]
    assert res["candidates"]["R2"]["turbine"]["loss_fraction"] < 0.02


# --- clean-checkout fallback ---------------------------------------------------
def test_extracted_json_matches_live_npz(monkeypatch):
    """The portable summary reproduces published mixing results and, when present, the raw fields."""
    import hashlib

    data = json.loads(m.TIER3_EXTRACTED_JSON.read_text())
    saved = data["stations"]
    published = json.loads((HERE / "results.json").read_text())["tier3"]
    cal = m.calibrate_mode(saved)
    for k, v in published["calibration"].items():
        assert cal[k] == pytest.approx(v, rel=1e-10, abs=1e-12), k
    for station in published["stations"]:
        i = saved["z_mm"].index(station["z_mm"])
        yb = saved["mean_yf"][i]
        var = saved["var"][i]
        assert math.sqrt(var) == pytest.approx(station["std_yf"], rel=1e-10)
        mi = 1 - math.sqrt(var) / math.sqrt(yb * (1 - yb))
        assert mi == pytest.approx(station["mixing_index"], rel=1e-10)

    paths = (m.TIER3_NPZ, m.TIER3_TURB_NPZ)
    for path in paths:
        if path.exists():
            assert hashlib.sha256(path.read_bytes()).hexdigest() == data["npz_sha256"][path.name]
    if all(path.exists() for path in paths):
        live = m.tier3_stations()
        assert saved.keys() == live.keys()
        for k in live:
            assert saved[k] == pytest.approx(live[k], rel=1e-12, abs=1e-15), k


def test_fallback_without_npz(monkeypatch, tmp_path):
    """With the .npz files absent, tier3_stations() returns the JSON summary and calibration still passes."""
    monkeypatch.setattr(m, "TIER3_NPZ", tmp_path / "missing_fields.npz")
    monkeypatch.setattr(m, "TIER3_TURB_NPZ", tmp_path / "missing_turb.npz")
    st = m.tier3_stations()
    assert st == json.loads(m.TIER3_EXTRACTED_JSON.read_text())["stations"]
    cal = m.calibrate_mode(st)
    assert cal["fit_r2"] > 0.98
    assert 2.5 < cal["kappa_eff"] < 3.5
    assert m.TIER3_EXTRACTED_JSON.stat().st_size < 10_000
