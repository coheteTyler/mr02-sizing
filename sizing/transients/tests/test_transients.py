"""Unit & physics verification tests for MR-02 transient model (MSE-11)."""
from __future__ import annotations

import math

import pytest

from sizing.transients.model import (
    ThermoTable,
    ValveSchedule,
    characteristic_time_constants,
    diesel_mdot_and_pman,
    gox_bottle_blowdown,
    gox_mdot_and_pman,
    load_baseline,
    n2_purge_sizing,
    run_all,
    simulate_transient,
    throat_mdot,
    water_hammer_analysis,
)


@pytest.fixture(scope="module")
def baseline():
    return load_baseline()


@pytest.fixture(scope="module")
def thermo(baseline):
    return ThermoTable(pc_pa=baseline.pc_nom_pa, eta_cstar=baseline.eta_cstar)


def test_characteristic_time_constants_physics(baseline):
    tau = characteristic_time_constants(baseline)
    # tau_c = L* * c*_eff / (Cd_t * R_eff * T_0) ~ 3.16 ms
    assert 2.8 <= tau["tau_c_isothermal_ms"] <= 3.5
    # Adiabatic blowdown is strictly faster by factor gamma
    assert math.isclose(
        tau["tau_c_isothermal_ms"] / tau["tau_c_adiabatic_ms"],
        baseline.gamma_nom,
        rel_tol=1e-6,
    )
    # t_90 = ln(10) * tau_c
    assert math.isclose(
        tau["t_90_first_order_ms"],
        math.log(10.0) * tau["tau_c_isothermal_ms"],
        rel_tol=1e-6,
    )


def test_throat_mdot_continuous_across_choking_boundary(baseline):
    p = baseline
    pr_crit = (2.0 / (p.gamma_nom + 1.0)) ** (p.gamma_nom / (p.gamma_nom - 1.0))
    pc_crit = p.p_amb_pa / pr_crit
    m_below = throat_mdot(pc_crit * 0.9999, p.t0_nom_k, p.r_eff_nom, p.gamma_nom, p.cstar_eff_nom, p)
    m_above = throat_mdot(pc_crit * 1.0001, p.t0_nom_k, p.r_eff_nom, p.gamma_nom, p.cstar_eff_nom, p)
    assert math.isclose(m_below, m_above, rel_tol=1e-3)
    # Zero outflow at ambient pressure
    assert throat_mdot(p.p_amb_pa, p.t0_nom_k, p.r_eff_nom, p.gamma_nom, p.cstar_eff_nom, p) == 0.0


def test_nominal_injector_flows_match_baseline(baseline):
    p = baseline
    mf, pmf = diesel_mdot_and_pman(p.pc_nom_pa, 1.0, p)
    mo, pmo = gox_mdot_and_pman(p.pc_nom_pa, 1.0, p)
    assert math.isclose(mf, p.mdot_f_nom_kg_s, rel_tol=1e-3)
    assert math.isclose(mo, p.mdot_o_nom_kg_s, rel_tol=1e-3)
    assert math.isclose(pmf, p.p_man_f_nom_pa, rel_tol=1e-3)
    assert math.isclose(pmo, p.p_man_o_nom_pa, rel_tol=1e-3)
    # Startup surge at ambient Pc: incompressible diesel surges more than choked GOX
    mf_atm, _ = diesel_mdot_and_pman(p.p_amb_pa, 1.0, p)
    mo_atm, _ = gox_mdot_and_pman(p.p_amb_pa, 1.0, p)
    assert (mf_atm / mf) > 1.8
    assert 1.1 < (mo_atm / mo) < 1.35


def test_recommended_sequence_reaches_steady_pc_and_avoids_hot_spike(baseline, thermo):
    sc = ValveSchedule(
        name="rec",
        t_gox_open=0.050,
        t_diesel_open=0.125,
        t_open_ramp=0.050,
        t_gox_close=0.400,
        t_diesel_close=0.425,
        t_close_ramp=0.050,
    )
    out = simulate_transient(sc, baseline, thermo)
    s = out["summary"]
    assert 4.90 <= s["steady_pc_bar"] <= 5.05
    assert s["hot_excursion_duration_ms"] == 0.0
    assert s["wall_temp_spike_k"] == 0.0
    assert s["pooled_diesel_g"] < 1.0
    # Smooth blowdown: no unphysical throat mass flow spike above 115 g/s
    assert float(out["series"]["mdot_t"].max()) < 0.115


def test_diesel_lead_pools_far_more_than_gox_lead(baseline, thermo):
    sc_gox = ValveSchedule("gox", 0.050, 0.125, 0.050, 0.350, 0.375, 0.050, t_end=0.450)
    sc_dsl = ValveSchedule("dsl", 0.125, 0.050, 0.050, 0.350, 0.375, 0.050, t_end=0.450)
    out_gox = simulate_transient(sc_gox, baseline, thermo)
    out_dsl = simulate_transient(sc_dsl, baseline, thermo)
    assert out_dsl["summary"]["pooled_diesel_g"] > 20.0 * out_gox["summary"]["pooled_diesel_g"]
    assert out_dsl["summary"]["hard_start_bound_bar"] > 50.0


def test_diesel_first_shutdown_causes_hot_of_spike(baseline, thermo):
    sc_safe = ValveSchedule("safe", 0.050, 0.125, 0.050, 0.400, 0.425, 0.050)
    sc_bad = ValveSchedule("bad", 0.050, 0.125, 0.050, 0.450, 0.400, 0.050)
    out_safe = simulate_transient(sc_safe, baseline, thermo)
    out_bad = simulate_transient(sc_bad, baseline, thermo)
    assert out_bad["summary"]["peak_tc_k"] > 2500.0
    assert out_bad["summary"]["wall_temp_spike_k"] > 30.0
    assert out_safe["summary"]["peak_tc_k"] < 1200.0


def test_water_hammer_joukowsky_and_monotonic_decay(baseline):
    wh = water_hammer_analysis(baseline)
    # Elastic SS tube wave speed for ULSD should be ~1150-1300 m/s
    assert 1150.0 <= wh["wave_speed_m_s"] <= 1300.0
    assert 2.5 <= wh["reflection_time_ms"] <= 3.5
    assert 18.0 <= wh["dp_joukowsky_bar"] <= 23.0
    # 1/4 in tube must be significantly worse than 3/8 in tube
    assert wh["comparison_quarter_inch"]["dp_joukowsky_bar"] > 2.5 * wh["dp_joukowsky_bar"]
    # Sweep dP must be monotonically non-increasing with closing time
    dps = [r["dp_linear_bar"] for r in wh["sweep"]]
    assert all(dps[i] >= dps[i + 1] for i in range(len(dps) - 1))
    # At 50 ms, linear dP < 1.5 bar
    dp_50 = next(r["dp_linear_bar"] for r in wh["sweep"] if r["t_close_ms"] == 50.0)
    assert dp_50 < 1.5


def test_gox_blowdown_thermodynamics_and_margin(baseline):
    bd = gox_bottle_blowdown(baseline, burn_duration_s=30.0, p_bottle_init_psig=2000.0)
    assert math.isclose(bd["m_o2_consumed_kg"], 30.0 * baseline.mdot_o_nom_kg_s, rel_tol=1e-6)
    # Adiabatic end pressure must be strictly lower than isothermal
    assert bd["p_end_ad_psig"] < bd["p_end_iso_psig"] < 2000.0
    # Positive regulator margin at end of 30 s burn
    assert bd["margin_end_ad_bar"] > 2.0
    assert 350.0 <= bd["min_start_bottle_psig_for_30s"] <= 460.0


def test_n2_purge_sizing_pressure_and_sweep_times(baseline):
    purge = n2_purge_sizing(baseline)
    # Recommended supply must exceed minimum required
    assert purge["p_purge_rec_bar_abs"] > purge["p_purge_min_bar_abs"] > 8.0
    rec_opt = next(o for o in purge["options"] if o["drill_in"] == "3/32 in")
    # 5x gas exchange well under 500 ms
    assert 100.0 <= rec_opt["t_5x_exchange_ms"] <= 250.0
    # Larger drills must give strictly shorter sweep time
    t5 = [o["t_5x_exchange_ms"] for o in purge["options"]]
    assert all(t5[i] > t5[i + 1] for i in range(len(t5) - 1))


def test_run_all_and_controls_handoff_complete():
    summary, _ = run_all()
    h = summary["controls_handoff"]
    assert h["startup_sequence"]["diesel_lead_forbidden"] is True
    assert 50 <= h["startup_sequence"]["gox_lead_over_diesel_ms"] <= 100
    assert h["shutdown_sequence"]["gox_close_first_ms"] == 0
    assert h["shutdown_sequence"]["min_diesel_valve_close_time_ms"] >= 50
    assert h["daq_and_control_rates"]["recommended_pt_sample_rate_hz"] >= 1000
