"""Unit tests for MR-02 throat & turbine interface sizing."""
import math
import pytest
from sizing.throat.throat import (
    IN_TO_M,
    evaluate_turbine_match,
    nearest_fractional_inch,
    pc_for_fixed_throat,
    size_throat,
)


def test_nearest_fractional_inch():
    lbl, d = nearest_fractional_inch(0.015875, denom=64)
    assert lbl == "5/8 in"
    assert abs(d - 0.625 * IN_TO_M) < 1e-9
    lbl2, d2 = nearest_fractional_inch(0.03175, denom=64)
    assert lbl2 == "1-1/4 in"
    assert abs(d2 - 1.25 * IN_TO_M) < 1e-9


def test_choked_throat_identity_and_pc_scaling():
    t4 = size_throat(mdot_kg_s=0.100, pc_pa=4e5)
    t5 = size_throat(mdot_kg_s=0.100, pc_pa=5e5)
    t6 = size_throat(mdot_kg_s=0.100, pc_pa=6e5)
    # Higher Pc -> smaller throat area (roughly inverse with Pc)
    assert t4.a_t_m2 > t5.a_t_m2 > t6.a_t_m2
    assert abs(t5.a_t_m2 * t5.pc_pa * t5.cd_t / (t5.mdot_kg_s * t5.cstar_eff_m_s) - 1.0) < 1e-12
    # Fixed drill round-trip Pc check
    pc_rt = pc_for_fixed_throat(t5.d_t_drill_m, 0.100, eta_cstar=t5.eta_cstar, cd_t=t5.cd_t)
    assert abs(pc_rt - t5.pc_actual_drill_pa) / pc_rt < 0.005
    # 1.25 in bore has comfortable contraction ratio (> 3) at 0.100 kg/s
    assert t5.contraction_ratio > 3.0


def test_turbine_power_scales_4x_with_mass_flow():
    m_010 = evaluate_turbine_match(mdot_kg_s=0.100, pc_pa=5e5)
    m_040 = evaluate_turbine_match(mdot_kg_s=0.400, pc_pa=5e5)
    assert abs(m_040.power_isentropic_w / m_010.power_isentropic_w - 4.0) < 1e-9
    assert abs(m_040.power_shaft_matched_rpm_w / m_010.power_shaft_matched_rpm_w - 4.0) < 1e-9
    # 5.75 in rotor at 12,500 rpm is significantly under-sped for 5 bar -> 1 atm expansion
    assert m_010.u_over_c0 < 0.15
    assert m_010.u_over_c0 < m_010.u_over_c0_opt
    assert m_010.opt_rpm_at_rotor_d > 50000.0
