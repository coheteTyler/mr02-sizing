"""Behaviour tests for the MR-02 Phase 1 exit trade model."""
import json
import math
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))

import model as m  # noqa: E402


def test_baseline_flows_and_of():
    assert m.MDOT_F + m.MDOT_O == pytest.approx(m.MDOT)
    assert m.OF == pytest.approx(0.28205, abs=1e-5)


def test_exit_sizes_are_standard_fractional_inches():
    ds = [d for _, d, _ in m.EXITS]
    assert ds[:5] == [0.625, 0.75, 0.875, 1.0, 1.25]
    assert ds[5] == pytest.approx(1.278)
    assert m.EXITS[0][2] == "plate" and m.EXITS[-1][2] == "open"


def test_thermo_table_matches_cantera():
    from sizing.thermo import equilibrium_state
    for pc in (1.05e5, 1.8e5, 3.3e5, 5.7e5):
        a = m._eq(pc)
        b = equilibrium_state(pc, m.OF)
        assert a.cstar_fr_m_s == pytest.approx(b.cstar_fr_m_s, rel=1e-4)
        assert a.gamma_fr == pytest.approx(b.gamma_fr, rel=1e-4)


def test_five_eighth_contoured_matches_throat_module():
    from sizing.throat.throat import pc_for_fixed_throat
    s = m.solve_exit("5/8", 0.625, "plate", 0.90, 0.97)
    ref = pc_for_fixed_throat(0.625 * m.IN, 0.100, of_ratio=0.282, eta_cstar=0.90, cd_t=0.97)
    assert s.choked
    assert s.pc0_pa == pytest.approx(ref, rel=2e-3)
    assert s.pc0_pa / 1e5 == pytest.approx(4.967, abs=0.01)


def test_choked_plate_pressure_scales_with_eta_over_cd():
    a = m.solve_exit("5/8", 0.625, "plate", 0.90, 0.97)
    b = m.solve_exit("5/8", 0.625, "plate", 0.90, 0.85)
    # Pc = mdot eta c*(Pc) / (Cd A): ratio close to 0.97/0.85, slightly shifted by c*(Pc)
    assert b.pc0_pa / a.pc0_pa == pytest.approx(0.97 / 0.85, rel=0.01)
    c = m.solve_exit("5/8", 0.625, "plate", 1.00, 0.97)
    assert c.pc0_pa / a.pc0_pa == pytest.approx(1.0 / 0.9, rel=0.01)


def test_all_plates_choked_and_exit_mach_not_above_one():
    for d in (0.625, 0.75, 0.875, 1.0):
        for cd in (0.61, 0.85, 0.97):
            s = m.solve_exit("p", d, "plate", 0.90, cd)
            assert s.choked
            assert s.m_exit == pytest.approx(1.0)
            assert s.p_exit_static_pa > m.P_AMB
            assert s.m_chamber < 0.5


def test_open_exit_is_unchoked_at_design_flow():
    for bore in (1.25, 1.278):
        s = m.solve_exit("o", bore, "open", 0.90, bore_in=bore)
        assert not s.choked
        assert s.m_exit < 1.0
        assert s.p_exit_static_pa == pytest.approx(m.P_AMB)
        assert s.g_exit_kg_m2s < s.g_sonic_amb_kg_m2s
        f = m.solve_fanno_open(bore_in=bore, eta=0.90)
        assert not f["choked"]
        assert f["m_exit"] < 1.0
        assert f["p_exit_static_pa"] == pytest.approx(m.P_AMB, rel=1e-6)
        # friction raises the injector-face static pressure above the exit static
        assert f["p_face_static_pa"] > m.P_AMB
        assert f["m_inlet"] < f["m_exit"]


def test_open_exit_chokes_only_above_onset_flow():
    onset = 0.1578
    assert not m.solve_fanno_open(mdot=onset * 0.97)["choked"]
    assert m.solve_fanno_open(mdot=onset * 1.03)["choked"]


def test_sonic_flux_at_ambient_matches_definition():
    g = m.gas_at(m.solve_exit("o", 1.278, "open", 1.0, bore_in=1.278).pc0_pa, 1.0)
    t_star = g.t0_k * 2.0 / (g.gamma + 1.0)
    gs = m.P_AMB / (g.r_eff * t_star) * math.sqrt(g.gamma * g.r_eff * t_star)
    s = m.solve_exit("o", 1.278, "open", 1.0, bore_in=1.278)
    assert s.g_sonic_amb_kg_m2s == pytest.approx(gs, rel=2e-3)


def test_gox_chokes_below_threshold():
    pc = m.gox_choke_threshold_pa()
    assert pc / 1e5 == pytest.approx(2.53, abs=0.02)
    assert m.injector_coupling(pc * 0.98)["gox_choked"]
    assert not m.injector_coupling(pc * 1.02)["gox_choked"]


def test_diesel_pressure_drop_is_independent_of_chamber_pressure():
    a = m.injector_coupling(5.0e5)
    b = m.injector_coupling(1.2e5)
    assert a["diesel_dp_pa"] == pytest.approx(b["diesel_dp_pa"])
    assert a["diesel_dp_pa"] / 1e5 == pytest.approx(1.052, abs=0.005)
    assert b["diesel_stiffness"] > a["diesel_stiffness"]


def test_choked_gox_upstream_pressure_is_fixed():
    a = m.injector_coupling(1.2e5)
    b = m.injector_coupling(2.0e5)
    assert a["gox_choked"] and b["gox_choked"]
    assert a["gox_p0_pa"] == pytest.approx(b["gox_p0_pa"], rel=1e-6)


def test_ring_k_matches_turbulence_model_in_1p25_bore():
    r = m.ring_coupling(5e5, 1.07, 116.0, 737.0, bore_in=1.25)
    assert r["K"] == pytest.approx(1.4653, rel=2e-3)
    assert r["dp_over_pc"] == pytest.approx(0.0211, rel=0.03)


def test_ring_chokes_at_open_exit_and_sets_face_pressure():
    f = m.solve_fanno_open(bore_in=1.278, eta=0.90)
    for cd in m.RING_CD_BRACKET:
        r = m.ring_compressible(f["p_face_static_pa"], m.MDOT, cd, 0.90, 1.278)
        assert r["choked"]
        assert r["p_up_pa"] > 2.5e5


def test_residence_falls_as_exit_opens():
    taus = []
    for d in (0.625, 0.75, 0.875, 1.0):
        s = m.solve_exit("p", d, "plate", 0.90, 0.85)
        taus.append(m.residence(s)["tau_res_s"])
    taus.append(m.solve_fanno_open()["tau_res_s"])
    assert all(a > b for a, b in zip(taus, taus[1:]))
    assert taus[-1] < 1.0e-3


def test_evaporation_time_scales_with_diameter_squared():
    g = m._eq(5e5)
    from sizing.chamber.chamber import diesel_droplet_evap_time_s
    t50 = diesel_droplet_evap_time_s(50e-6, g)[0]
    t100 = diesel_droplet_evap_time_s(100e-6, g)[0]
    # not exactly 4 because the Ranz-Marshall term depends on d
    assert 3.0 < t100 / t50 < 4.0


def test_chamber_fill_time_choked_matches_analytic():
    s = m.solve_exit("5/8", 0.625, "plate", 0.90, 0.97)
    gas = m.gas_at(s.pc0_pa, 0.90)
    v = m.area(m.BORE_SCH80S_IN * m.IN) * m.L_CHAMBER_M
    tau = v * gas.cstar_eff / (0.97 * m.area(0.625 * m.IN) * gas.rt0_eff)
    assert m.chamber_fill_time(s)["tau_c_s"] == pytest.approx(tau, rel=2e-2)  # finite difference includes dc*/dPc


def test_throttled_open_exit_hits_target_static_pressure():
    for tgt in (1.05e5, 1.10e5):
        md = m.throttled_open_mdot(tgt, "static", "fanno")
        assert md < m.MDOT
        f = m.solve_fanno_open(mdot=md)
        assert f["p_face_static_pa"] == pytest.approx(tgt, rel=1e-4)
        assert not f["choked"]


def test_results_json_complete_if_present():
    p = HERE / "results.json"
    if not p.exists():
        pytest.skip("results.json not generated")
    d = json.loads(p.read_text())
    assert len(d["cases"]) == 4 * 5 + 2 * 2
    assert d["status"].startswith("PREDICTED")
    for c in d["cases"]:
        assert c["exit"]["m_exit"] <= 1.0 + 1e-9
