"""Tests for the MR-02 spark-torch igniter model. All checks are against physics identities,
recorded RocketCEA values, or published property data. Predictions are PREDICTED."""
import json
import math
import subprocess
import sys
from pathlib import Path

import pytest

from sizing.igniter import model as m

HERE = Path(__file__).resolve().parents[1]
A32 = m.area(m.drill_by_label("1/32 in"))
AT = m.area(m.drill_by_label("5/64 in"))


def design():
    return m.solve_operating_point("propane", A32, A32, AT, 8.0e5, m.P_GOX_SET_PA)


# ---------------- drill table ----------------
def test_drill_sizes_actual_diameters():
    assert m.drill_by_label("1/32 in") == pytest.approx(0.03125 * m.IN)
    assert m.drill_by_label("5/64 in") == pytest.approx(0.078125 * m.IN)
    assert m.drill_by_label("#77") == pytest.approx(0.018 * m.IN)
    assert m.drill_str("1/32 in", 0.03125) == "1/32 in (0.794 mm)"


# ---------------- thermochemistry ----------------
def test_fuel_lhv_matches_known_values():
    assert m.fuel_lhv_j_kg("methane") / 1e6 == pytest.approx(50.0, abs=0.2)
    assert m.fuel_lhv_j_kg("propane") / 1e6 == pytest.approx(46.35, abs=0.3)
    # DieselTyp card LHV 43.29 MJ/kg (eval/DIESEL_CARD.md)
    assert m.fuel_lhv_j_kg("diesel") / 1e6 == pytest.approx(43.29, abs=0.05)


def test_gas_propane_card_is_gaseous_298k():
    out = m.cea("propane").get_full_cea_output(100.0, 3.6, 1.0)
    assert "C3H8(L)" not in out
    assert "h,kj/mol=-104.68 t(k)=298.15" in out


def test_main_gg_temperature_matches_recorded_rocketcea():
    # eval/output.txt Table 1: DieselTyp, O/F 0.282, 5 bar, T0 = 1049 K
    assert m.torch_state("diesel", 5e5, 0.282).t0_k == pytest.approx(1049, abs=2)


def test_main_thermal_power_definition():
    q = m.heat_release_j_kg("diesel", m.MAIN_OF, 5e5)
    assert 0.1 * q / 1e3 == pytest.approx(388.0, abs=1.0)
    # fuel-rich: heat release per kg mixture is far below fuel LHV times fuel fraction
    assert q < 0.78 * m.fuel_lhv_j_kg("diesel")


def test_stoich_torch_temperatures_are_high():
    for f in m.FUELS:
        s = m.torch_state(f, 6.5e5, m.stoich_of(f))
        assert 3200 < s.t0_k < 3450


def test_design_torch_state_and_no_soot():
    op = design()
    s = m.torch_state("propane", op.pc_pa, op.of_ratio)
    assert s.soot_mass_frac == 0.0
    assert 1650 < s.t0_k < 1900
    assert s.m_1n == pytest.approx(s.mw_gas, rel=1e-3)


# ---------------- gas dynamics identities ----------------
def test_critical_ratio_known_values():
    assert m.critical_ratio(1.4) == pytest.approx(1.8929, abs=1e-3)
    assert m.critical_ratio(1.2) == pytest.approx(1.7716, abs=1e-3)


def test_choked_orifice_formula_matches_cstar_relation():
    # mdot = Cd A P0 / c*, with c* = sqrt(R T0) / Gamma(gamma)
    g, r = 1.3, 300.0
    p0, t0, a = 8e5, 293.15, 1e-6
    md = m.gas_orifice_mdot(1.0, a, p0, 1e5, t0, g, r)
    cstar = math.sqrt(r * t0) / m.gamma_function(g)
    assert md == pytest.approx(p0 * a / cstar, rel=1e-9)


def test_unchoked_flow_below_choked_and_zero_at_equal_pressure():
    g, r = 1.25, 190.0
    choked = m.gas_orifice_mdot(0.7, 1e-6, 8e5, 1e5, 293.15, g, r)
    unchoked = m.gas_orifice_mdot(0.7, 1e-6, 8e5, 6.5e5, 293.15, g, r)
    assert 0 < unchoked < choked
    assert m.gas_orifice_mdot(0.7, 1e-6, 8e5, 8e5, 293.15, g, r) == 0.0


def test_subsonic_mach_area_relation_roundtrip():
    g = 1.3
    mm = m.subsonic_mach_from_area_ratio(4.0, g)
    eps = (1 / mm) * ((2 + (g - 1) * mm * mm) / (g + 1)) ** ((g + 1) / (2 * (g - 1)))
    assert eps == pytest.approx(4.0, rel=1e-6)
    assert mm < 1.0


# ---------------- operating point ----------------
def test_design_point_values():
    op = design()
    assert op.pc_pa / 1e5 == pytest.approx(6.51, abs=0.03)
    assert op.of_ratio == pytest.approx(1.241, abs=0.01)
    assert op.pc_pa > 6.0e5                      # above top of main Pc band
    assert not op.fuel_choked and not op.ox_choked
    assert op.stiffness_fuel == pytest.approx((8.0e5 - op.pc_pa) / op.pc_pa)
    q = m.heat_release_j_kg("propane", op.of_ratio, op.pc_pa)
    pct = 100 * op.mdot_total * q / (0.1 * m.heat_release_j_kg("diesel", m.MAIN_OF, 5e5))
    assert 1.0 < pct < 5.0


def test_operating_point_mass_balance_with_throat():
    op = design()
    mt = 0.97 * op.pc_pa * AT / (0.90 * op.cstar_eq_m_s)
    assert op.mdot_fuel + op.mdot_ox == pytest.approx(mt, rel=1e-4)
    assert op.mdot_ox / op.mdot_fuel == pytest.approx(op.of_ratio)


def test_back_pressure_ambient_matches_design_and_positive_flow_at_6_bar():
    op = design()
    amb = m.solve_with_back_pressure("propane", A32, A32, AT, 8.0e5, m.P_GOX_SET_PA, m.ATM)
    assert amb["pc_pa"] == pytest.approx(op.pc_pa, rel=2e-3)
    assert amb["throat_choked"]
    hot = m.solve_with_back_pressure("propane", A32, A32, AT, 8.0e5, m.P_GOX_SET_PA, 6.0e5)
    assert not hot["reverse_or_zero"]
    assert hot["pc_pa"] > 6.0e5
    assert not hot["throat_choked"]
    assert hot["mdot_total"] < op.mdot_total


def test_unregulated_propane_of_drifts_with_bottle_temperature():
    cold = m.solve_operating_point("propane", A32, A32, AT, m.propane_vapor_pressure_pa(288.15), m.P_GOX_SET_PA)
    warm = m.solve_operating_point("propane", A32, A32, AT, m.propane_vapor_pressure_pa(298.15), m.P_GOX_SET_PA)
    assert cold.of_ratio > 1.5      # bottle at 15 C: too little propane, hot torch
    assert warm.of_ratio < 1.0      # bottle at 25 C: too much propane, sooting


def test_propane_vapor_pressure_coolprop():
    assert m.propane_vapor_pressure_pa(293.15) / 1e5 == pytest.approx(8.36, abs=0.05)
    assert m.propane_vapor_pressure_pa(273.15) / 1e5 == pytest.approx(4.74, abs=0.05)


# ---------------- diesel ignitability ----------------
def test_diesel_surrogate_vapor_far_below_lfl_at_ambient():
    d = m.diesel_vapor_margin(293.15)
    assert d["y_over_lfl"] < 0.05
    assert m.diesel_vapor_margin(313.15)["y_over_lfl"] < 0.2


def test_propane_design_of_inside_oxygen_flammability():
    lo, hi = m.FLAMM_O2["propane"]
    of_rich = m.of_from_fuel_vol_pct(hi, "propane")
    of_lean = m.of_from_fuel_vol_pct(lo, "propane")
    assert of_rich < design().of_ratio < of_lean


# ---------------- thermal ----------------
def test_wall_energy_and_survival_3s():
    op = design()
    s = m.torch_state("propane", op.pc_pa, op.of_ratio)
    dt = m.drill_by_label("5/64 in")
    h = m.wall_transient(s, op.pc_pa, dt, 0.277 * m.IN, 0.049 * m.IN, 3.0, "throat")
    assert h["t_inner_k"][-1] > h["t_inner_k"][0]
    assert h["t_inner_k"][-1] <= h["t_aw_k"]
    assert h["t_outer_k"][-1] <= h["t_inner_k"][-1]
    assert h["t_inner_k"][-1] < m.SS304["t_melt"]
    tm = m.time_to_temperature(h, m.SS304["t_melt"])
    assert tm is None


def test_chamber_wall_cooler_than_throat():
    op = design()
    s = m.torch_state("propane", op.pc_pa, op.of_ratio)
    dt = m.drill_by_label("5/64 in")
    ht = m.wall_transient(s, op.pc_pa, dt, 0.277 * m.IN, 0.049 * m.IN, 3.0, "throat")
    hc = m.wall_transient(s, op.pc_pa, dt, 0.277 * m.IN, 0.049 * m.IN, 3.0, "chamber")
    assert hc["t_inner_k"][-1] < ht["t_inner_k"][-1]
    assert hc["hg_initial"] < ht["hg_initial"]


# ---------------- outputs ----------------
def test_results_json_and_plots_exist():
    res = json.loads((HERE / "results.json").read_text())
    assert res["status"].startswith("PREDICTED")
    assert res["design"]["throat"].startswith("5/64 in")
    assert res["design"]["fuel_orifice"].startswith("1/32 in")
    assert (HERE / "igniter_trade.png").stat().st_size > 10000
    assert (HERE / "D_igniter.md").exists()
