"""Unit tests for MR-02 Bartz heat transfer and 1D transient heat-sink wall solver."""
import math
from sizing.chamber.chamber import PIPE_SPECS, size_chamber
from sizing.cooling.cooling import (
    MATERIALS,
    bartz_hg,
    dittus_boelter_hg,
    recovery_temperature_k,
    simulate_transient_wall,
)
from sizing.thermo import equilibrium_state


def test_bartz_vs_dittus_boelter_chamber_order_of_magnitude():
    ch = size_chamber(lstar_m=1.50, pipe_key="1.25_nominal_tube")
    gas = ch.throat.gas
    hg_b = bartz_hg(
        gas, ch.throat.pc_actual_drill_pa, ch.throat.cstar_eff_m_s,
        ch.throat.d_t_drill_m, ch.throat.a_t_drill_m2 / ch.pipe.area_m2,
        ch.mach_c, t_w_k=500.0,
    )
    hg_db = dittus_boelter_hg(gas, ch.u_c_m_s, ch.pipe.id_m)
    # Bartz exceeds Dittus-Boelter at Tw < T0 by sigma * (0.026/0.023) * Pr^(-0.2) ~ 1.5
    ratio = hg_b / hg_db
    assert 1.10 < ratio < 1.75, f"Bartz/DB ratio unexpected: {ratio:.3f}"
    # At Tw = T0 (sigma = 1), ratio collapses to ~(0.026/0.023)*Pr^(-0.2) < 1.35
    hg_b_iso = bartz_hg(
        gas, ch.throat.pc_actual_drill_pa, ch.throat.cstar_eff_m_s,
        ch.throat.d_t_drill_m, ch.throat.a_t_drill_m2 / ch.pipe.area_m2,
        ch.mach_c, t_w_k=gas.t0_k,
    )
    assert 0.95 < hg_b_iso / hg_db < 1.35


def test_throat_hg_exceeds_chamber_hg():
    ch = size_chamber(lstar_m=1.50, pipe_key="1.25_nominal_tube")
    gas = ch.throat.gas
    hg_ch = bartz_hg(
        gas, ch.throat.pc_actual_drill_pa, ch.throat.cstar_eff_m_s,
        ch.throat.d_t_drill_m, ch.throat.a_t_drill_m2 / ch.pipe.area_m2,
        ch.mach_c, t_w_k=500.0,
    )
    hg_th = bartz_hg(
        gas, ch.throat.pc_actual_drill_pa, ch.throat.cstar_eff_m_s,
        ch.throat.d_t_drill_m, 1.0, 1.0, t_w_k=500.0, dt_over_rc=4.0 / 3.0,
    )
    assert hg_th > 2.5 * hg_ch


def test_transient_wall_monotonic_and_panel_c_cooler():
    ch = size_chamber(lstar_m=1.50, pipe_key="NPS_1.25_Sch40S")
    gas_core = equilibrium_state(ch.throat.pc_actual_drill_pa, 0.282, "DieselTyp")
    gas_wall_c = equilibrium_state(ch.throat.pc_actual_drill_pa, 0.260, "DieselTyp")

    res_core = simulate_transient_wall(
        gas_core, ch.throat.pc_actual_drill_pa, ch.throat.cstar_eff_m_s,
        ch.throat.d_t_drill_m, 0.5 * ch.pipe.id_m, ch.pipe.wall_m,
        ch.throat.a_t_drill_m2 / ch.pipe.area_m2, ch.mach_c,
        material_key="SS304",
    )
    res_wall_c = simulate_transient_wall(
        gas_wall_c, ch.throat.pc_actual_drill_pa, ch.throat.cstar_eff_m_s,
        ch.throat.d_t_drill_m, 0.5 * ch.pipe.id_m, ch.pipe.wall_m,
        ch.throat.a_t_drill_m2 / ch.pipe.area_m2, ch.mach_c,
        material_key="SS304",
    )
    # Monotonic temperature rise with time; inner > outer
    assert list(res_core.t_inner_k) == sorted(res_core.t_inner_k)
    assert res_core.t_inner_k[-1] > res_core.t_outer_k[-1] > 293.15
    # Panel c fuel-rich wall (O/F 0.260) runs cooler than core (O/F 0.282)
    assert res_wall_c.t_inner_k[-1] < res_core.t_inner_k[-1]
    # Bounded below adiabatic wall temperature
    assert res_core.t_inner_k[-1] < res_core.t_aw_k
