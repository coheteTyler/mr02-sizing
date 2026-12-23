"""Screens for SP-8089 stiffness, Hewitt d_o/v_jet, Bessel acoustics, Rupe E_m, and film cooling."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from cfd.correlations import incompressible_dp, solve_gas_p0
from cfd.prior_art_audit import (
    CHAMBER_ID_CALLOUT,
    DIESEL_CP_LIQUID_J_KGK,
    DRILL_DIESEL,
    DRILL_GOX,
    IPA_ANTOINE_A,
    IPA_ANTOINE_B,
    IPA_ANTOINE_C,
    MR02_LEAN_2P5_CHI0,
    TENKARA_FILM_COOLING_PATH,
    adiabatic_film_core_temperature,
    audit,
    equilibrium,
    film_cooling_screen,
    film_mass_fraction,
    heat_addition,
    ipa_saturation_temperature_k,
    tenkara_transfer_step,
)
from cfd.schema import load_mr02_spec
from cfd.stability_and_acoustic import (
    ALPHA_1R,
    ALPHA_1T,
    ALPHA_2T,
    MR02_CHAMBER_ID_M,
    MR02_CHAMBER_RADIUS_M,
    acoustic_capacitance_m3_per_pa,
    combined_mode_frequency_hz,
    cylindrical_chamber_modes,
    feed_system_chug,
    helmholtz_frequency_hz,
    hewitt_injection_frequency_hz,
    hewitt_parameter_s,
    hydraulic_inertance_pa_s2_per_m3,
    longitudinal_frequency_hz,
    rupe_from_analytical_profile,
    rupe_from_fuel_mass_fraction,
    rupe_mixing_efficiency,
    screen_hewitt,
    screen_like_impinging_stiffness,
    transverse_frequency_hz,
)

A_SOUND = 500.0  # m/s, a test input, not a diesel/GOX exhaust speed
L_C = 0.20  # m


def test_bessel_roots_are_the_screener_values():
    assert ALPHA_1T == 1.8412
    assert ALPHA_2T == 3.0542
    assert ALPHA_1R == 3.8317
    assert MR02_CHAMBER_ID_M == pytest.approx(1.25 * 0.0254)
    assert MR02_CHAMBER_RADIUS_M == pytest.approx(0.015875)


def test_acoustic_modes_for_1_25_in_bore():
    modes = cylindrical_chamber_modes(A_SOUND, L_C)
    radius = 0.5 * 1.25 * 0.0254
    assert modes["radius_m"] == pytest.approx(radius)
    assert modes["1T"] == pytest.approx(ALPHA_1T * A_SOUND / (2.0 * math.pi * radius))
    assert modes["2T"] == pytest.approx(ALPHA_2T * A_SOUND / (2.0 * math.pi * radius))
    assert modes["1R"] == pytest.approx(ALPHA_1R * A_SOUND / (2.0 * math.pi * radius))
    assert modes["1L"] == pytest.approx(A_SOUND / (2.0 * L_C))
    assert modes["2L"] == pytest.approx(A_SOUND / L_C)
    assert modes["1T1L"] == pytest.approx(math.hypot(modes["1T"], modes["1L"]))
    assert modes["1T1L"] == pytest.approx(
        combined_mode_frequency_hz(
            transverse_frequency_hz(ALPHA_1T, A_SOUND, radius),
            longitudinal_frequency_hz(1, A_SOUND, L_C),
        )
    )
    # Ordering of the pure transverse roots, and 2L = 2 * 1L.
    assert modes["1T"] < modes["2T"] < modes["1R"]
    assert modes["2L"] == pytest.approx(2.0 * modes["1L"])
    # Transverse frequencies do not depend on length. Longitudinal frequencies do not depend on radius.
    longer = cylindrical_chamber_modes(A_SOUND, 2.0 * L_C)
    assert longer["1T"] == pytest.approx(modes["1T"])
    assert longer["1L"] == pytest.approx(0.5 * modes["1L"])
    wider = cylindrical_chamber_modes(A_SOUND, L_C, radius_m=2.0 * radius)
    assert wider["1T"] == pytest.approx(0.5 * modes["1T"])
    assert wider["1L"] == pytest.approx(modes["1L"])
    # Frequencies scale with sound speed.
    faster = cylindrical_chamber_modes(2.0 * A_SOUND, L_C)
    assert faster["1T"] == pytest.approx(2.0 * modes["1T"])
    assert faster["1L"] == pytest.approx(2.0 * modes["1L"])
    assert "1-1/4 in" in CHAMBER_ID_CALLOUT
    assert "31.75 mm" in CHAMBER_ID_CALLOUT


def test_stiffness_band_below_inside_above():
    below = screen_like_impinging_stiffness(0.149)
    inside_low = screen_like_impinging_stiffness(0.15)
    inside = screen_like_impinging_stiffness(0.20)
    inside_high = screen_like_impinging_stiffness(0.25)
    above = screen_like_impinging_stiffness(0.251)
    assert below["status"] == "fail" and below["band_position"] == "below"
    assert inside_low["status"] == "pass" and inside_low["band_position"] == "inside"
    assert inside["status"] == "pass"
    assert inside_high["status"] == "pass" and inside_high["band_position"] == "inside"
    assert above["status"] == "warn" and above["band_position"] == "above"
    # Incompressible orifice gain |(dm/m)/(dPc/Pc)| = 1 / (2 dP/Pc).
    assert inside["flow_sensitivity"] == pytest.approx(1.0 / (2.0 * 0.20))


def test_mr02_stiffness_matches_orifice_laws():
    spec = load_mr02_spec(pc_bar=5.0)
    op = spec.operating_point
    fuel = spec.fuel_orifice
    dp_f = incompressible_dp(
        op.mdot_fuel_kg_s / fuel.count, fuel.cd_assumed, fuel.area_single_m2, op.fuel.rho
    )
    report = audit(spec, a_m_s=A_SOUND, length_m=L_C)
    diesel = report["checks"]["diesel_stiffness"]
    assert diesel["dp_over_pc"] == pytest.approx(dp_f / op.pc_pa)
    assert diesel["status"] == "pass"
    assert diesel["band_position"] == "inside"
    assert "1/16" in diesel["drill"]
    ox = spec.ox_orifice
    assert ox is not None
    gas = solve_gas_p0(
        op.mdot_ox_kg_s / ox.count,
        ox.cd_assumed,
        ox.area_single_m2,
        op.pc_pa,
        op.T_ox_k,
        op.ox.gamma,
        op.ox.R,
    )
    gox = report["checks"]["gox_stiffness"]
    assert gox["dp_over_pc"] == pytest.approx(gas["dP_pa"] / op.pc_pa)
    assert gox["status"] == "pass"
    assert "5/32" in gox["drill"]


def test_chug_frequency_uses_lstar_capacitance_and_inertance():
    gamma = 1.30
    pc = 5.0e5
    rho = 846.9
    length = 0.40
    area = 2.0e-5
    lstar = 1.5
    throat = 1.0e-4
    inertance = hydraulic_inertance_pa_s2_per_m3(rho, length, area)
    volume = lstar * throat
    capacitance = acoustic_capacitance_m3_per_pa(volume, gamma, pc)
    expected = 1.0 / (2.0 * math.pi * math.sqrt(inertance * capacitance))
    got = feed_system_chug(
        gamma=gamma,
        pc_pa=pc,
        rho_feed_kg_m3=rho,
        feed_length_m=length,
        feed_area_m2=area,
        lstar_m=lstar,
        throat_area_m2=throat,
    )
    assert inertance == pytest.approx(rho * length / area)
    assert capacitance == pytest.approx(volume / (gamma * pc))
    assert got["frequency_hz"] == pytest.approx(expected)
    assert got["frequency_hz"] == pytest.approx(helmholtz_frequency_hz(inertance, capacitance))
    assert got["lstar_m"] == pytest.approx(lstar)
    assert got["predicted"] is True
    # Doubling the inertance lowers the frequency by sqrt(2).
    doubled = feed_system_chug(
        gamma=gamma,
        pc_pa=pc,
        rho_feed_kg_m3=rho,
        feed_length_m=2.0 * length,
        feed_area_m2=area,
        lstar_m=lstar,
        throat_area_m2=throat,
    )
    assert doubled["frequency_hz"] == pytest.approx(got["frequency_hz"] / math.sqrt(2.0))


def test_hewitt_parameter_and_mode_coupling():
    d_o = (1.0 / 16.0) * 0.0254
    v_slow = 15.0
    v_fast = 30.0
    assert hewitt_parameter_s(d_o, v_slow) == pytest.approx(d_o / v_slow)
    assert hewitt_parameter_s(d_o, v_fast) < hewitt_parameter_s(d_o, v_slow)
    f_single = hewitt_injection_frequency_hz(d_o, v_slow, like_on_like=False)
    f_lol = hewitt_injection_frequency_hz(d_o, v_slow, like_on_like=True)
    assert f_single == pytest.approx(0.2 * v_slow / d_o)
    assert f_lol == pytest.approx(0.5 * f_single)
    # 1T inside the injection band is a fail. A lone 1L inside the band is a warn.
    fail = screen_hewitt(d_o, v_slow, {"1T": 100.0, "1L": 50.0}, like_on_like=True)
    assert fail["status"] == "fail"
    assert "1T" in fail["coupled_modes"]
    warn = screen_hewitt(d_o, v_slow, {"1T": 1.0e6, "1L": 10.0}, like_on_like=True)
    assert warn["status"] == "warn"
    assert warn["coupled_modes"] == ["1L"]
    ok = screen_hewitt(d_o, v_slow, {"1T": 1.0e6, "1L": 1.0e6}, like_on_like=True)
    assert ok["status"] == "pass"
    assert ok["coupled_modes"] == []
    assert screen_hewitt(d_o, v_slow, None)["status"] == "info"


def test_rupe_uniform_is_100_percent():
    assert rupe_mixing_efficiency([0.3, 0.3, 0.3], [1.0, 2.0, 3.0]) == pytest.approx(100.0)
    assert rupe_mixing_efficiency([0.0, 0.0], [0.2, 0.8]) == pytest.approx(100.0)
    assert rupe_mixing_efficiency([1.0, 1.0], [4.0, 1.0]) == pytest.approx(100.0)
    field = rupe_from_fuel_mass_fraction(
        np.full((3, 4), 0.7),
        np.ones((3, 4)),
    )
    assert field["E_m_percent"] == pytest.approx(100.0)
    assert field["R_bar"] == pytest.approx(0.3)
    profile = rupe_from_analytical_profile(
        [0.25, 0.25, 0.25],
        [1.0, 1.0, 1.0],
        [0.0, 0.5, 1.0],
    )
    assert profile["E_m_percent"] == pytest.approx(100.0)


def test_rupe_segregated_is_0_percent():
    r_bar = 0.282
    e_m = rupe_mixing_efficiency([0.0, 1.0], [1.0 - r_bar, r_bar])
    assert e_m == pytest.approx(0.0, abs=1e-9)
    # Equal cell weights, half pure fuel and half pure oxidizer.
    y_f = np.array([[1.0, 1.0], [0.0, 0.0]])
    field = rupe_from_fuel_mass_fraction(y_f, np.ones_like(y_f))
    assert field["E_m_percent"] == pytest.approx(0.0, abs=1e-9)
    assert field["R_bar"] == pytest.approx(0.5)


def test_rupe_known_intermediate_value_and_weight_invariance():
    # w = 0.5 at R = 0.2 and w = 0.5 at R = 0.6.
    # R_bar = 0.4
    # low: 0.5 * (0.4 - 0.2) / 0.4 = 0.25
    # high: 0.5 * (0.6 - 0.4) / 0.6 = 1/6
    # E_m = 100 * (1 - 0.25 - 1/6) = 100 * (7/12) = 58.333...
    e_m = rupe_mixing_efficiency([0.2, 0.6], [0.5, 0.5])
    assert e_m == pytest.approx(100.0 * (1.0 - 0.25 - (1.0 / 6.0)))
    assert rupe_mixing_efficiency([0.2, 0.6], [2.0, 2.0]) == pytest.approx(e_m)
    # Zero weight on the mean does not move E_m. Positive weight on the mean
    # raises E_m, because that mass is already at R_bar.
    assert rupe_mixing_efficiency([0.2, 0.4, 0.6], [0.5, 0.0, 0.5]) == pytest.approx(e_m)
    with_mean = rupe_mixing_efficiency([0.2, 0.4, 0.6], [0.25, 0.5, 0.25])
    assert with_mean == pytest.approx(100.0 * (1.0 - 0.125 - 0.25 / 3.0))
    assert with_mean > e_m


def test_rupe_is_bounded_for_random_physical_samples():
    rng = np.random.default_rng(8089)
    for _ in range(40):
        n = int(rng.integers(2, 12))
        r = rng.random(n)
        w = rng.random(n)
        e_m = rupe_mixing_efficiency(r, w)
        assert 0.0 <= e_m <= 100.0
    # Area-weighted CFD samples stay inside the same interval.
    y_f = rng.random((5, 6, 2))
    flux = rng.random((5, 6, 2))
    area = rng.random((5, 6, 2))
    field = rupe_from_fuel_mass_fraction(y_f, flux, area)
    assert 0.0 <= field["E_m_percent"] <= 100.0


def test_rupe_rejects_bad_samples():
    with pytest.raises(ValueError):
        rupe_mixing_efficiency([0.2, 1.2], [0.5, 0.5])
    with pytest.raises(ValueError):
        rupe_mixing_efficiency([0.2, 0.4], [0.5, -0.1])
    with pytest.raises(ValueError):
        rupe_mixing_efficiency([0.2, 0.4], [0.0, 0.0])


def test_tenkara_energy_steps_match_the_source_algebra():
    text = TENKARA_FILM_COOLING_PATH.read_text()
    assert "def Heat_addition" in text
    assert "def equilibrium" in text
    assert "def film_core_mixed_temp" in text
    assert "def IPA_satTemp" in text
    state = [0.01, 0.0, 300.0, 1900.0]
    heated = heat_addition(state, 190.0)
    assert heated[0] == pytest.approx(0.01)
    assert heated[1] == pytest.approx(190.0)
    assert heated[2] == pytest.approx(310.0)
    assert heated[3] == pytest.approx(1900.0)
    mixed = equilibrium([1.0, 1000.0, 500.0, 2000.0], [1.0, 500.0, 300.0, 1000.0])
    assert mixed[0] == pytest.approx(2.0)
    assert mixed[1] == pytest.approx(1500.0)
    assert mixed[3] == pytest.approx(1500.0)
    assert mixed[2] == pytest.approx(1500.0 / (2.0 * 1500.0))
    film = [0.02, 10.0, 300.0, 1900.0]
    core = [0.10, 40.0, 800.0, 2000.0]
    film2, core2 = tenkara_transfer_step(film, core, step_size=0.01)
    e_trans = 0.5 * 0.01 * (800.0 - 300.0)
    assert film2[1] + core2[1] == pytest.approx(film[1] + core[1])
    assert film2[2] == pytest.approx(300.0 + e_trans / (0.02 * 1900.0))
    assert core2[2] == pytest.approx(800.0 - e_trans / (0.10 * 2000.0))
    # Film fraction as printed in the Tenkara main().
    assert film_mass_fraction(0.02, 0.05, 0.10) == pytest.approx(0.02 / 0.17)
    assert film_mass_fraction(0.02, 0.05, 0.10) * 100.0 == pytest.approx(100.0 * 0.02 / 0.17)
    p_bar = 5.0
    expected_ipa = (IPA_ANTOINE_B / (IPA_ANTOINE_A - math.log10(p_bar))) - IPA_ANTOINE_C
    assert ipa_saturation_temperature_k(p_bar * 1.0e5) == pytest.approx(expected_ipa)


def test_film_screen_does_not_invent_diesel_latent_heat():
    sensible = adiabatic_film_core_temperature(
        mdot_film=0.01,
        mdot_core=0.10,
        t_film_in_k=300.0,
        t_core_k=1000.0,
        cp_film_liquid=DIESEL_CP_LIQUID_J_KGK,
        cp_core=2000.0,
    )
    assert sensible["vaporization_evaluated"] is False
    denom = 0.10 * 2000.0 + 0.01 * DIESEL_CP_LIQUID_J_KGK
    t_expected = (0.10 * 2000.0 * 1000.0 + 0.01 * DIESEL_CP_LIQUID_J_KGK * 300.0) / denom
    assert sensible["T_mix_k"] == pytest.approx(t_expected)
    screen = film_cooling_screen(
        mdot_film=0.01,
        mdot_ox=0.022,
        mdot_core_fuel=0.078,
        ox_outboard=True,
        t_core_k=1000.0,
        cp_core=2000.0,
        t_film_in_k=300.0,
    )
    assert screen["vaporization_evaluated"] is False
    assert screen["film_mass_fraction"] == pytest.approx(0.01 / (0.01 + 0.022 + 0.078))
    assert screen["T_mix_k"] == pytest.approx(
        adiabatic_film_core_temperature(
            mdot_film=0.01,
            mdot_core=0.100,
            t_film_in_k=300.0,
            t_core_k=1000.0,
            cp_film_liquid=DIESEL_CP_LIQUID_J_KGK,
            cp_core=2000.0,
        )["T_mix_k"]
    )
    assert screen["status"] == "warn"
    # Zero film on a GOX-outboard wall fails the SP-8089 placement rule.
    bare = film_cooling_screen(
        mdot_film=0.0, mdot_ox=0.022, mdot_core_fuel=0.078, ox_outboard=True
    )
    assert bare["status"] == "fail"
    assert bare["film_mass_fraction"] == 0.0
    fuel_side = film_cooling_screen(
        mdot_film=0.0, mdot_ox=0.022, mdot_core_fuel=0.078, ox_outboard=False
    )
    assert fuel_side["status"] == "warn"


def test_adiabatic_mix_with_explicit_vapor_properties():
    # Properties below are test inputs, not a diesel measurement.
    mixed = adiabatic_film_core_temperature(
        mdot_film=0.01,
        mdot_core=0.10,
        t_film_in_k=300.0,
        t_core_k=1000.0,
        cp_film_liquid=1900.0,
        cp_core=2000.0,
        t_sat_k=450.0,
        h_vap_j_kg=250000.0,
        cp_film_gas=2000.0,
    )
    assert mixed["vaporization_evaluated"] is True
    assert mixed["film_state"] == "vapor"
    assert mixed["quality"] == pytest.approx(1.0)
    assert mixed["T_mix_k"] == pytest.approx(203650.0 / 220.0)
    partial = adiabatic_film_core_temperature(
        mdot_film=0.01,
        mdot_core=0.10,
        t_film_in_k=300.0,
        t_core_k=1000.0,
        cp_film_liquid=1900.0,
        cp_core=2000.0,
        t_sat_k=450.0,
        h_vap_j_kg=2.0e7,
        cp_film_gas=2000.0,
    )
    assert partial["film_state"] == "partial_vapor"
    assert partial["T_mix_k"] == pytest.approx(450.0)
    assert partial["quality"] == pytest.approx(107150.0 / 200000.0)
    hot_wall = film_cooling_screen(
        mdot_film=0.01,
        mdot_ox=0.05,
        mdot_core_fuel=0.05,
        ox_outboard=False,
        t_film_in_k=300.0,
        t_core_k=1000.0,
        t_allow_k=500.0,
        cp_core=2000.0,
        t_sat_k=450.0,
        h_vap_j_kg=250000.0,
        cp_film_gas=2000.0,
        cp_film_liquid=1900.0,
    )
    assert hot_wall["vaporization_evaluated"] is True
    assert hot_wall["T_mix_k"] is not None and hot_wall["T_mix_k"] > 500.0
    assert hot_wall["status"] == "fail"
    assert hot_wall["margin_k"] < 0.0


def test_mr02_panels_fail_gox_outboard_wall_rule():
    for panel_id in ("a", "c", "e"):
        report = audit(panel_id, a_m_s=A_SOUND, length_m=L_C)
        wall = report["checks"]["wall_compatibility"]
        assert wall["ox_outboard"] is True
        assert wall["status"] == "fail"
        assert wall["placement_status"] == "fail"
        assert report["overall"] == "fail"
        assert report["checks"]["film_cooling"]["status"] == "fail"
        assert report["checks"]["diesel_stiffness"]["status"] == "pass"
        assert report["checks"]["hewitt"]["d_over_v_s"] == pytest.approx(
            report["checks"]["hewitt"]["d_o_m"] / report["checks"]["hewitt"]["v_jet_m_s"]
        )
        assert report["checks"]["acoustic_modes"]["modes_hz"]["1T"] == pytest.approx(
            ALPHA_1T * A_SOUND / (2.0 * math.pi * MR02_CHAMBER_RADIUS_M)
        )
        assert "1/16 in" in report["dimensions"]["diesel_hole"]
        assert "5/32 in" in report["dimensions"]["gox_hole"]
        assert "1.588 mm" in DRILL_DIESEL
        assert "3.969 mm" in DRILL_GOX
        assert report["dimensions"]["post"].startswith("none")
        assert "mm" in report["dimensions"]["gap"]
    # Panel a fans lie on the radius. Panel e fans are yawed parallel to the wall.
    panel_a = audit("a")
    panel_e = audit("e")
    assert panel_a["checks"]["wall_compatibility"]["chi_deg"] == pytest.approx(0.0)
    assert panel_a["checks"]["wall_compatibility"]["orientation_status"] == "warn"
    assert panel_e["checks"]["wall_compatibility"]["chi_deg"] == pytest.approx(90.0)
    assert panel_e["checks"]["wall_compatibility"]["orientation_status"] == "pass"
    # Default spec is the yaw-only row (panel c) and carries the same flag.
    spec_report = audit(load_mr02_spec(pc_bar=5.0))
    assert spec_report["checks"]["wall_compatibility"]["ox_outboard"] is True
    assert spec_report["overall"] == "fail"
    # Chug frequency stays unscored until a feed line is supplied.
    assert spec_report["checks"]["chug_frequency"]["status"] == "info"
    assert "frequency_hz" not in spec_report["checks"]["chug_frequency"]


def test_lean_2p5_deg_candidate_is_still_gox_outboard():
    assert MR02_LEAN_2P5_CHI0["lam"] == 2.5
    assert MR02_LEAN_2P5_CHI0["ox_outboard"] is True
    assert MR02_LEAN_2P5_CHI0["fan_clearance_30_mm"] > 0.0
    assert MR02_LEAN_2P5_CHI0["fan_clearance_40_mm"] < 0.0
    report = audit("2.5-deg lean", a_m_s=A_SOUND, length_m=L_C)
    wall = report["checks"]["wall_compatibility"]
    assert report["name"] == "2.5-deg lean candidate"
    assert wall["ox_outboard"] is True
    assert wall["lam_deg"] == pytest.approx(2.5)
    assert wall["chi_deg"] == pytest.approx(0.0)
    assert wall["placement_status"] == "fail"
    assert wall["orientation_status"] == "warn"
    assert wall["clearance_status"] == "warn"
    assert wall["web_status"] == "pass"
    assert report["overall"] == "fail"
    assert "1/16 in" in report["dimensions"]["diesel_hole"]
    assert "5/32 in" in report["dimensions"]["gox_hole"]
    assert "0.61" in report["dimensions"]["gap"] or "0.0240" in report["dimensions"]["gap"]
    # The same hardware stiffness as the other panels: the lean does not resize the holes.
    base = audit("c", a_m_s=A_SOUND, length_m=L_C)
    assert report["checks"]["diesel_stiffness"]["dp_over_pc"] == pytest.approx(
        base["checks"]["diesel_stiffness"]["dp_over_pc"]
    )


def test_fuel_outboard_parallel_fan_passes_wall_rule():
    panel = {
        "name": "fuel-outboard synthetic",
        "chi": 90.0,
        "lam": 0.0,
        "H1_in": [0.55, 0.0, 0.0],
        "H2_in": [0.48, 0.0, 0.0],
        "G_in": [0.20, 0.0, 0.0],
    }
    report = audit(panel)
    wall = report["checks"]["wall_compatibility"]
    assert wall["ox_outboard"] is False
    assert wall["placement_status"] == "pass"
    assert wall["orientation_status"] == "pass"
    assert wall["status"] == "pass"
    assert report["overall"] == "pass"
    assert "in" in wall["r_fuel_callout"]
    assert "mm" in wall["r_ox_callout"]


def test_audit_chug_frequency_when_feed_is_supplied():
    report = audit(
        "c",
        a_m_s=A_SOUND,
        length_m=L_C,
        gamma_chamber=1.30,
        feed_length_m=0.5,
        feed_area_m2=1.0e-4,
        lstar_m=2.0,
        throat_area_m2=2.0e-4,
    )
    chug = report["checks"]["chug_frequency"]
    assert chug["predicted"] is True
    spec = load_mr02_spec()
    volume = 2.0 * 2.0e-4
    inertance = spec.operating_point.fuel.rho * 0.5 / 1.0e-4
    capacitance = volume / (1.30 * spec.operating_point.pc_pa)
    assert chug["frequency_hz"] == pytest.approx(1.0 / (2.0 * math.pi * math.sqrt(inertance * capacitance)))
    assert chug["lstar_m"] == pytest.approx(2.0)


def test_tenkara_source_is_not_written():
    path = Path(TENKARA_FILM_COOLING_PATH)
    assert path.is_file()
    # The port documents the path and does not need to execute the Tenkara module.
    assert path.stat().st_size > 0
