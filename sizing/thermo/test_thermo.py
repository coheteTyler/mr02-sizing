"""Tests for MR-02 diesel/GOX equilibrium module against RocketCEA eval/output.txt."""
import math
import pytest
from sizing.thermo import DIESEL_CARDS, equilibrium_state, gamma_function


def test_gamma_function_bounds():
    g12 = gamma_function(1.2)
    g14 = gamma_function(1.4)
    assert 0.64 < g12 < 0.66
    assert 0.68 < g14 < 0.69
    with pytest.raises(ValueError):
        gamma_function(1.0)


@pytest.mark.parametrize(
    "pc_bar,of_ratio,cea_t0,cea_m1n,cea_gam_fr,cea_cstar_fr,cea_soot",
    [
        # Recorded RocketCEA DieselTyp values from /workspace/mr02/work/eval/output.txt Tables 1 & 2
        (4.0, 0.282, 1036.0, 18.55, 1.181, 1056.0, 0.502),
        (5.0, 0.282, 1049.0, 18.69, 1.179, 1059.0, 0.498),
        (6.0, 0.282, 1060.0, 18.81, 1.177, 1062.0, 0.495),
        (5.0, 1.000, 1672.0, 15.59, 1.298, 1416.0, 0.057),
    ],
)
def test_cantera_matches_rocketcea_eval_table(
    pc_bar, of_ratio, cea_t0, cea_m1n, cea_gam_fr, cea_cstar_fr, cea_soot
):
    st = equilibrium_state(pc_bar * 1e5, of_ratio, "DieselTyp")
    assert abs(st.t0_k - cea_t0) < 3.0, f"T0 mismatch: {st.t0_k} vs {cea_t0}"
    assert abs(st.m_1n_kg_kmol - cea_m1n) / cea_m1n < 0.005
    assert abs(st.gamma_fr - cea_gam_fr) < 0.005
    assert abs(st.cstar_fr_m_s - cea_cstar_fr) / cea_cstar_fr < 0.005
    assert abs(st.y_soot - cea_soot) < 0.005


def test_panel_c_wall_of_cooler_than_core():
    core = equilibrium_state(5e5, 0.282, "DieselTyp")
    wall = equilibrium_state(5e5, 0.260, "DieselTyp")
    assert wall.t0_k < core.t0_k
    assert wall.y_soot > core.y_soot
    assert 0.3 < wall.pr_gas < 1.0
    assert wall.mu_gas_pa_s > 0.0


def test_fuel_card_band_ordering():
    lo = equilibrium_state(5e5, 0.282, "DieselS4")
    typ = equilibrium_state(5e5, 0.282, "DieselTyp")
    hi = equilibrium_state(5e5, 0.282, "DieselS1")
    d1 = equilibrium_state(5e5, 0.282, "D1Proxy")
    assert d1.t0_k < lo.t0_k < typ.t0_k < hi.t0_k
