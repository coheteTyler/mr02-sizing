"""Unit tests for MR-02 chamber L*, length, residence time, Mach, and droplet evaporation."""
import math
import pytest
from sizing.chamber.chamber import (
    PIPE_SPECS,
    diesel_droplet_evap_time_s,
    rayleigh_stagnation_pressure_ratio,
    size_chamber,
    subsonic_mach_from_area_ratio,
)


def test_residence_time_analytic_identity():
    for lstar in [1.0, 1.5, 2.5, 4.27]:
        ch = size_chamber(lstar_m=lstar, pipe_key="1.25_nominal_tube")
        # Direct rho*V/mdot must match analytic eta_c* * L* / (Cd_t * Gamma^2 * c*_fr) to < 0.2%
        assert abs(ch.tau_res_s - ch.tau_res_analytic_s) / ch.tau_res_s < 0.002


def test_mach_and_rayleigh_bounds():
    m = subsonic_mach_from_area_ratio(4.0, 1.18)
    assert 0.10 < m < 0.20
    r = rayleigh_stagnation_pressure_ratio(m, 1.18)
    assert 0.95 < r < 1.0


def test_pipe_schedule_ordering():
    c_nom = size_chamber(lstar_m=1.50, pipe_key="1.25_nominal_tube")
    c_80 = size_chamber(lstar_m=1.50, pipe_key="NPS_1.25_Sch80S")
    c_40 = size_chamber(lstar_m=1.50, pipe_key="NPS_1.25_Sch40S")
    # Larger ID -> shorter cylindrical length and lower Mach for same L*
    assert c_nom.l_cyl_m > c_80.l_cyl_m > c_40.l_cyl_m
    assert c_nom.mach_c > c_80.mach_c > c_40.mach_c


def test_droplet_evap_d2_scaling():
    ch = size_chamber(lstar_m=1.50)
    t50, _, bt = diesel_droplet_evap_time_s(50e-6, ch.throat.gas, rel_vel_m_s=0.0)
    t100, _, _ = diesel_droplet_evap_time_s(100e-6, ch.throat.gas, rel_vel_m_s=0.0)
    # Without convection (Re=0), t_evap scales strictly as d0^2 -> 4x
    assert abs(t100 / t50 - 4.0) < 1e-9
    assert bt > 1.0
    # With convection at 15 m/s, 100 um droplet evaporates faster than quiescent
    t100_conv, _, _ = diesel_droplet_evap_time_s(100e-6, ch.throat.gas, rel_vel_m_s=15.0)
    assert t100_conv < t100
