"""SP-8089 chug screen, Hewitt d_o/v_jet, cylindrical acoustics, and Rupe E_m.

Sources read for this module:
- NASA SP-8089 (1976), Liquid Rocket Engine Injectors, §2.1.1.3 (local OCR
  hardware/refs/sp8089.txt): like-impinging elements require approximately
  15 to 25 percent injector pressure drop over chamber pressure to prevent chug.
  The monograph points at feed-system analytical models (its refs. 59-61) and
  does not print a closed-form chug frequency. The Helmholtz estimate below is
  therefore a lumped model, labeled PREDICTED.
- Cylindrical cavity: rigid-wall transverse eigenvalues are the roots of
  J'_m(alpha) = 0. The four-decimal roots used here are the values specified
  for this screener: alpha_1T = 1.8412, alpha_2T = 3.0542, alpha_1R = 3.8317.
  Axial orders use the closed-closed (half-wave) series f_qL = q a / (2 L_c),
  the standard chamber idealization in NASA SP-194 (Harrje & Reardon, 1972)
  when both the injector face and the nozzle entrance are treated as velocity
  nodes. Combined modes follow from k^2 = (alpha/R)^2 + (q pi/L)^2.
- Rupe mixing efficiency: the sum given in the task statement, which is the
  cold-flow collection definition associated with Rupe, J. H., "The Liquid
  Phase Mixing of a Pair of Impinging Streams", JPL Progress Report 20-195
  (1953), cited as SP-8089 reference 3. This file implements that expression;
  PR 20-195 was not re-opened in this session.
- Hewitt parameter: d_o/v_jet of the least-volatile propellant. A reduction
  lowers the stability margin for impinging-jet injectors (Qin & Zhang, 2020,
  Int. J. Aerospace Eng. 3493214, paraphrasing the Hewitt correlation; the
  correlation itself is a chart, not a closed-form limit in SP-8089). The
  Strouhal screening frequency St = 0.2, and the like-on-like effective
  diameter 2 d_o, follow the RocketIsp reproduction of that chart
  (rocketisp comb_stability notes). Those two factors are a PREDICTED screen,
  not coefficients printed by Hewitt.

Unvalidated numerical outputs of the chug-frequency and Hewitt-frequency
screens are PREDICTED. The SP-8089 15-25% comparison is a guideline lookup,
not a prediction of a growth rate.
"""
from __future__ import annotations

import math
from typing import Any, Mapping, Sequence

import numpy as np

IN_TO_M = 0.0254

# NASA SP-8089 §2.1.1.3: like-impinging elements, approximately 15 to 25 percent.
SP8089_LIKE_IMPINGING_STIFFNESS_LOW = 0.15
SP8089_LIKE_IMPINGING_STIFFNESS_HIGH = 0.25
# Same section: minimum values of 5 to 20 percent are the general finding.
SP8089_GENERAL_STIFFNESS_LOW = 0.05

# Screener Bessel roots (four decimals). Roots of dJ_m/dα = 0.
ALPHA_1T = 1.8412  # first root of J_1'
ALPHA_2T = 3.0542  # first root of J_2'
ALPHA_1R = 3.8317  # first nonzero root of J_0' (= first root of J_1)

# MR-02 chamber bore, schema.OperatingPoint.chamber_id_m default.
MR02_CHAMBER_ID_IN = 1.25  # 1-1/4 in
MR02_CHAMBER_ID_M = MR02_CHAMBER_ID_IN * IN_TO_M  # 31.75 mm
MR02_CHAMBER_RADIUS_M = 0.5 * MR02_CHAMBER_ID_M

# RocketIsp reading of the Hewitt chart. PREDICTED screening constants.
HEWITT_STROUHAL = 0.2
HEWITT_LIKE_ON_LIKE_DIAMETER_FACTOR = 2.0


def ideal_gas_sound_speed(gamma: float, gas_constant_j_kgk: float, temperature_k: float) -> float:
    """a = sqrt(gamma * R * T) for a perfect gas, m/s.

    gamma, R, and T are caller inputs. This module does not embed a diesel/GOX
    exhaust temperature. The chat figure T0 ~ 840 K is recorded in
    eval/RESULTS.md as not the equilibrium temperature at O/F 0.282.
    """
    if gamma <= 1.0 or gas_constant_j_kgk <= 0.0 or temperature_k <= 0.0:
        raise ValueError("gamma > 1, R > 0, and T > 0 are required")
    return math.sqrt(gamma * gas_constant_j_kgk * temperature_k)


def transverse_frequency_hz(alpha: float, sound_speed_m_s: float, radius_m: float) -> float:
    """f = alpha * a / (2 π R) for a pure transverse mode (q = 0)."""
    if sound_speed_m_s <= 0.0 or radius_m <= 0.0:
        raise ValueError("sound speed and radius must be positive")
    return alpha * sound_speed_m_s / (2.0 * math.pi * radius_m)


def longitudinal_frequency_hz(order: int, sound_speed_m_s: float, length_m: float) -> float:
    """Closed-closed half-wave f_qL = q * a / (2 L_c), q = 1, 2, ..."""
    if order < 1:
        raise ValueError("longitudinal order q starts at 1")
    if sound_speed_m_s <= 0.0 or length_m <= 0.0:
        raise ValueError("sound speed and length must be positive")
    return order * sound_speed_m_s / (2.0 * length_m)


def combined_mode_frequency_hz(f_transverse_hz: float, f_longitudinal_hz: float) -> float:
    """f = sqrt(f_transverse^2 + f_longitudinal^2), from k^2 = k_r^2 + k_z^2."""
    return math.sqrt(f_transverse_hz ** 2 + f_longitudinal_hz ** 2)


def cylindrical_chamber_modes(
    sound_speed_m_s: float,
    length_m: float,
    radius_m: float = MR02_CHAMBER_RADIUS_M,
) -> dict[str, float]:
    """1T, 2T, 1R, 1L, 2L, and 1T1L frequencies for a cylindrical chamber, Hz.

    radius_m defaults to the MR-02 1.25 in (31.75 mm) bore, R = 0.625 in
    (15.875 mm). length_m is the chamber length L_c. sound_speed_m_s is the
    chamber-gas sound speed a, supplied by the caller.
    """
    f_1t = transverse_frequency_hz(ALPHA_1T, sound_speed_m_s, radius_m)
    f_2t = transverse_frequency_hz(ALPHA_2T, sound_speed_m_s, radius_m)
    f_1r = transverse_frequency_hz(ALPHA_1R, sound_speed_m_s, radius_m)
    f_1l = longitudinal_frequency_hz(1, sound_speed_m_s, length_m)
    f_2l = longitudinal_frequency_hz(2, sound_speed_m_s, length_m)
    f_1t1l = combined_mode_frequency_hz(f_1t, f_1l)
    return {
        "1T": f_1t,
        "2T": f_2t,
        "1R": f_1r,
        "1L": f_1l,
        "2L": f_2l,
        "1T1L": f_1t1l,
        "radius_m": radius_m,
        "length_m": length_m,
        "sound_speed_m_s": sound_speed_m_s,
    }


def stiffness_ratio(dp_pa: float, pc_pa: float) -> float:
    """dP/Pc, both pressures in the same units. SP-8089 §2.1.1.3."""
    if pc_pa <= 0.0:
        raise ValueError("pc must be positive")
    if dp_pa < 0.0:
        raise ValueError("dp must be non-negative")
    return dp_pa / pc_pa


def liquid_flow_sensitivity(dp_over_pc: float) -> float:
    """|(d m / m) / (d Pc / Pc)| = Pc / (2 dP) for an incompressible orifice.

    Fixed upstream pressure, mdot proportional to sqrt(P_up - Pc). This is the
    algebraic reason SP-8089 gives for raising injector pressure drop: a chamber
    pressure wobble then changes flow less. PREDICTED as a chug gain, exact as
    a steady orifice derivative.
    """
    if dp_over_pc <= 0.0:
        raise ValueError("dp/Pc must be positive")
    return 1.0 / (2.0 * dp_over_pc)


def screen_like_impinging_stiffness(dp_over_pc: float) -> dict[str, Any]:
    """Compare dP/Pc with the SP-8089 like-impinging 15-25% band.

    Below 15%: fail (under the stated like-impinging requirement).
    From 15% through 25% inclusive: pass (inside the cited band).
    Above 25%: warn. The monograph states the band as what like-impinging
    elements have been found to require, not as an upper stability limit.
    Higher drop weakens chug coupling and costs feed pressure.
    """
    if dp_over_pc < 0.0:
        raise ValueError("dp/Pc must be non-negative")
    if dp_over_pc < SP8089_LIKE_IMPINGING_STIFFNESS_LOW:
        status = "fail"
        position = "below"
        summary = (
            f"dP/Pc = {dp_over_pc:.4f} is below the SP-8089 like-impinging "
            "band of 15 to 25 percent (§2.1.1.3)."
        )
    elif dp_over_pc <= SP8089_LIKE_IMPINGING_STIFFNESS_HIGH:
        status = "pass"
        position = "inside"
        summary = (
            f"dP/Pc = {dp_over_pc:.4f} is inside the SP-8089 like-impinging "
            "band of 15 to 25 percent (§2.1.1.3)."
        )
    else:
        status = "warn"
        position = "above"
        summary = (
            f"dP/Pc = {dp_over_pc:.4f} is above the SP-8089 like-impinging "
            "band of 15 to 25 percent. Chug coupling is weaker than the cited "
            "minimum; the cost is feed pressure, which this screen does not score "
            "as a stability fail."
        )
    return {
        "name": "like_impinging_stiffness",
        "status": status,
        "band_position": position,
        "dp_over_pc": dp_over_pc,
        "band_low": SP8089_LIKE_IMPINGING_STIFFNESS_LOW,
        "band_high": SP8089_LIKE_IMPINGING_STIFFNESS_HIGH,
        "flow_sensitivity": liquid_flow_sensitivity(dp_over_pc) if dp_over_pc > 0.0 else math.inf,
        "summary": summary,
        "predicted": False,
        "source": "NASA SP-8089 (1976) §2.1.1.3, like-impinging elements, approximately 15 to 25 percent",
    }


def screen_general_stiffness(dp_over_pc: float) -> dict[str, Any]:
    """General SP-8089 floor: minimum dP/Pc of about 5 percent.

    Used for an element type the monograph does not put in the like-impinging
    sentence. Below 5% fails. From 5% up to the like-impinging floor (15%) warns,
    because the element sits under the like-impinging band and SP-8089 gives no
    separate gas-jet-on-sheet number. At or above 15% passes that floor.
    """
    if dp_over_pc < SP8089_GENERAL_STIFFNESS_LOW:
        status = "fail"
        position = "below_general"
    elif dp_over_pc < SP8089_LIKE_IMPINGING_STIFFNESS_LOW:
        status = "warn"
        position = "above_general_below_like"
    else:
        status = "pass"
        position = "at_or_above_like_floor"
    return {
        "name": "general_stiffness_floor",
        "status": status,
        "band_position": position,
        "dp_over_pc": dp_over_pc,
        "general_low": SP8089_GENERAL_STIFFNESS_LOW,
        "summary": (
            f"dP/Pc = {dp_over_pc:.4f} against the SP-8089 general minimum of "
            "5 to 20 percent and the like-impinging floor of 15 percent (§2.1.1.3)."
        ),
        "predicted": False,
        "source": "NASA SP-8089 (1976) §2.1.1.3",
    }


def characteristic_length_m(volume_m3: float, throat_area_m2: float) -> float:
    """L* = V_c / A_t, m.

    Definition only. NASA SP-8081 §3.1.1.2 says L* and volumetric loading should
    not be used as the combustion-stay criterion. This helper feeds the chamber
    volume into the acoustic capacitance; it is not a pass/fail stability limit.
    """
    if volume_m3 <= 0.0 or throat_area_m2 <= 0.0:
        raise ValueError("volume and throat area must be positive")
    return volume_m3 / throat_area_m2


def volume_from_lstar_m3(lstar_m: float, throat_area_m2: float) -> float:
    """V_c = L* * A_t."""
    if lstar_m <= 0.0 or throat_area_m2 <= 0.0:
        raise ValueError("L* and throat area must be positive")
    return lstar_m * throat_area_m2


def acoustic_capacitance_m3_per_pa(volume_m3: float, gamma: float, pc_pa: float) -> float:
    """Chamber gas capacitance C = V_c / (gamma P_c), m^3/Pa.

    Isentropic perfect-gas bulk relation dV/V = -dP / (gamma P). Lumped chamber
    compliance used with hydraulic inertance in a Helmholtz feed/chamber model.
    PREDICTED when used as a chug-frequency input.
    """
    if volume_m3 <= 0.0 or gamma <= 1.0 or pc_pa <= 0.0:
        raise ValueError("volume > 0, gamma > 1, and Pc > 0 are required")
    return volume_m3 / (gamma * pc_pa)


def hydraulic_inertance_pa_s2_per_m3(rho_kg_m3: float, length_m: float, area_m2: float) -> float:
    """Hydraulic inertance I = rho * L / A, Pa·s^2/m^3.

    Unsteady momentum on an incompressible column: dP = I * dQ/dt, with Q the
    volume flow. Applies to a feed line or, as a lower-bound inertance, to the
    liquid inside an orifice of length L and area A.
    """
    if rho_kg_m3 <= 0.0 or length_m <= 0.0 or area_m2 <= 0.0:
        raise ValueError("density, length, and area must be positive")
    return rho_kg_m3 * length_m / area_m2


def helmholtz_frequency_hz(inertance_pa_s2_per_m3: float, capacitance_m3_per_pa: float) -> float:
    """f = 1 / (2 π sqrt(I C)), Hz.

    Single-degree-of-freedom Helmholtz frequency of one inertance against one
    capacitance. PREDICTED chug-frequency estimate. SP-8089 does not print this
    formula; it refers the reader to feed-system models.
    """
    if inertance_pa_s2_per_m3 <= 0.0 or capacitance_m3_per_pa <= 0.0:
        raise ValueError("inertance and capacitance must be positive")
    return 1.0 / (2.0 * math.pi * math.sqrt(inertance_pa_s2_per_m3 * capacitance_m3_per_pa))


def feed_system_chug(
    *,
    gamma: float,
    pc_pa: float,
    rho_feed_kg_m3: float,
    feed_length_m: float,
    feed_area_m2: float,
    volume_m3: float | None = None,
    lstar_m: float | None = None,
    throat_area_m2: float | None = None,
) -> dict[str, Any]:
    """Chug-frequency estimate from L*, acoustic capacitance, and inertance.

    Volume is volume_m3 if given. Otherwise V_c = L* * A_t. Capacitance and
    inertance use the two helpers above. The returned frequency is PREDICTED.
    """
    if volume_m3 is None:
        if lstar_m is None or throat_area_m2 is None:
            raise ValueError("pass volume_m3, or both lstar_m and throat_area_m2")
        volume_m3 = volume_from_lstar_m3(lstar_m, throat_area_m2)
        lstar_used = lstar_m
    else:
        lstar_used = None if throat_area_m2 is None else characteristic_length_m(volume_m3, throat_area_m2)
    capacitance = acoustic_capacitance_m3_per_pa(volume_m3, gamma, pc_pa)
    inertance = hydraulic_inertance_pa_s2_per_m3(rho_feed_kg_m3, feed_length_m, feed_area_m2)
    frequency = helmholtz_frequency_hz(inertance, capacitance)
    return {
        "name": "feed_system_chug",
        "status": "info",
        "frequency_hz": frequency,
        "inertance_pa_s2_per_m3": inertance,
        "capacitance_m3_per_pa": capacitance,
        "volume_m3": volume_m3,
        "lstar_m": lstar_used,
        "summary": (
            f"PREDICTED Helmholtz chug frequency {frequency:.4g} Hz from "
            "I = rho L/A and C = V_c/(gamma Pc)."
        ),
        "predicted": True,
        "source": (
            "Lumped Helmholtz model (I = rho L/A, C = V/(gamma P), "
            "f = 1/(2 pi sqrt(I C))). SP-8089 §2.1.1.3 cites feed-system "
            "models rather than this closed form. L* = V_c/A_t is reported "
            "when a throat area is supplied; SP-8081 §3.1.1.2 says not to use "
            "L* as a stay-time criterion."
        ),
    }


def hewitt_parameter_s(d_o_m: float, v_jet_m_s: float) -> float:
    """Hewitt parameter d_o / v_jet, seconds.

    d_o is the orifice diameter of the least-volatile propellant (diesel on
    MR-02) and v_jet is that stream's injection speed. Smaller d_o/v_jet is a
    smaller stability margin (Qin & Zhang 2020, on the Hewitt correlation).
    """
    if d_o_m <= 0.0 or v_jet_m_s <= 0.0:
        raise ValueError("d_o and v_jet must be positive")
    return d_o_m / v_jet_m_s


def hewitt_injection_frequency_hz(
    d_o_m: float,
    v_jet_m_s: float,
    *,
    like_on_like: bool = False,
    strouhal: float = HEWITT_STROUHAL,
) -> float:
    """PREDICTED injection frequency f = St * v_jet / d_eff.

    St defaults to 0.2. like_on_like uses d_eff = 2 d_o (RocketIsp reading of
    the Hewitt chart for a like-on-like element). A single orifice uses d_eff = d_o.
    """
    if strouhal <= 0.0:
        raise ValueError("strouhal must be positive")
    d_eff = HEWITT_LIKE_ON_LIKE_DIAMETER_FACTOR * d_o_m if like_on_like else d_o_m
    return strouhal * v_jet_m_s / d_eff


def screen_hewitt(
    d_o_m: float,
    v_jet_m_s: float,
    modes_hz: Mapping[str, float] | None = None,
    *,
    like_on_like: bool = True,
    strouhal: float = HEWITT_STROUHAL,
) -> dict[str, Any]:
    """Screen d_o/v_jet against chamber acoustic modes.

    PREDICTED rule used here, consistent with "smaller d_o/v_jet is less stable":
    f_inj = St * v / d_eff is the highest frequency treated as able to couple.
    A mode whose frequency is at or below f_inj is inside that band.
    - fail if 1T is inside the band (transverse coupling)
    - warn if some other supplied mode is inside the band and 1T is not
    - pass if every supplied mode is above f_inj
    - info if no mode set is supplied (parameter only)

    The original Hewitt result is a chart. This threshold is a screener, not a
    measured diesel/GOX stability boundary.
    """
    parameter = hewitt_parameter_s(d_o_m, v_jet_m_s)
    f_inj = hewitt_injection_frequency_hz(
        d_o_m, v_jet_m_s, like_on_like=like_on_like, strouhal=strouhal
    )
    coupled: list[str] = []
    if modes_hz:
        for name, freq in modes_hz.items():
            if name in {"radius_m", "length_m", "sound_speed_m_s"}:
                continue
            if freq <= f_inj:
                coupled.append(name)
    if modes_hz is None:
        status = "info"
    elif "1T" in coupled:
        status = "fail"
    elif coupled:
        status = "warn"
    else:
        status = "pass"
    return {
        "name": "hewitt",
        "status": status,
        "d_over_v_s": parameter,
        "f_inj_hz": f_inj,
        "strouhal": strouhal,
        "like_on_like": like_on_like,
        "d_eff_factor": HEWITT_LIKE_ON_LIKE_DIAMETER_FACTOR if like_on_like else 1.0,
        "coupled_modes": coupled,
        "summary": (
            f"PREDICTED Hewitt screen: d_o/v_jet = {parameter:.6g} s, "
            f"f_inj = {f_inj:.4g} Hz, coupled modes = {coupled or 'none'}."
        ),
        "predicted": True,
        "source": (
            "Hewitt correlation parameter d_o/v_jet (least-volatile orifice). "
            "Margin direction: Qin & Zhang 2020. St = 0.2 and like-on-like "
            "d_eff = 2 d_o: RocketIsp comb_stability reading of the chart."
        ),
    }


def _as_1d(values: Sequence[float] | np.ndarray, name: str) -> np.ndarray:
    arr = np.asarray(values, dtype=float).reshape(-1)
    if arr.size == 0:
        raise ValueError(f"{name} is empty")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} contains a non-finite value")
    return arr


def rupe_mixing_efficiency(
    oxidizer_mass_fraction: Sequence[float] | np.ndarray,
    mass_weight: Sequence[float] | np.ndarray,
) -> float:
    """Rupe mixing efficiency E_m in percent, on [0, 100] for physical samples.

    E_m = 100 * [1 - (sum_{R_i < R_bar} w_i (R_bar - R_i) / R_bar
                    + sum_{R_i > R_bar} w_i (R_i - R_bar) / (1 - R_bar))]

    R_i = m_ox / (m_ox + m_f) is the local oxidizer mass fraction.
    w_i is the local share of the collected mass (renormalized to sum to 1).
    R_bar = sum w_i R_i is the overall oxidizer mass fraction.

    A uniform field (every R_i = R_bar, including pure fuel or pure oxidizer)
    returns 100. A fully segregated field, mass split between R = 0 and R = 1
    in the proportions (1 - R_bar) and R_bar, returns 0.
    """
    r = _as_1d(oxidizer_mass_fraction, "oxidizer_mass_fraction")
    w = _as_1d(mass_weight, "mass_weight")
    if r.shape != w.shape:
        raise ValueError("R and w must have the same number of samples")
    if np.any(w < 0.0):
        raise ValueError("mass weights must be non-negative")
    if np.any(r < -1e-8) or np.any(r > 1.0 + 1e-8):
        raise ValueError("oxidizer mass fraction must lie in [0, 1]")
    r = np.clip(r, 0.0, 1.0)
    w_sum = float(np.sum(w))
    if w_sum <= 0.0:
        raise ValueError("mass weights must sum to a positive value")
    w = w / w_sum
    r_bar = float(np.sum(w * r))
    # Equality band: points on the mean add nothing, and they avoid 0/0 at the pure limits.
    tol = 1e-12
    low = r < r_bar - tol
    high = r > r_bar + tol
    deficit = 0.0
    if np.any(low):
        if r_bar <= 0.0:
            raise ValueError("R_bar is 0 but a sample is below it")
        deficit += float(np.sum(w[low] * (r_bar - r[low]) / r_bar))
    if np.any(high):
        if r_bar >= 1.0:
            raise ValueError("R_bar is 1 but a sample is above it")
        deficit += float(np.sum(w[high] * (r[high] - r_bar) / (1.0 - r_bar)))
    e_m = 100.0 * (1.0 - deficit)
    # Mass-weighted R_bar makes the two sides consistent; tiny roundoff can
    # step just outside [0, 100]. A larger excursion is a caller error.
    if e_m < -0.05 or e_m > 100.05:
        raise ValueError(f"E_m = {e_m} is outside [0, 100]; check R and w")
    return float(min(100.0, max(0.0, e_m)))


def rupe_from_fuel_mass_fraction(
    fuel_mass_fraction: Sequence[float] | np.ndarray,
    mass_flux: Sequence[float] | np.ndarray,
    area: Sequence[float] | np.ndarray | None = None,
) -> dict[str, Any]:
    """Rupe E_m from a 2D or 3D fuel mass-fraction field and a mass-flux field.

    For a binary oxidizer/fuel sample, R_i = 1 - Y_f.
    The collection weight of a sample is mass_flux * area. area defaults to 1,
    so mass_flux may already be the mass flow in each cell. Arrays are flattened
    in C order; the shape is only a carrier for the samples.
    """
    y_f = _as_1d(fuel_mass_fraction, "fuel_mass_fraction")
    flux = _as_1d(mass_flux, "mass_flux")
    if y_f.shape != flux.shape:
        raise ValueError("Y_f and mass_flux must have the same number of samples")
    if area is None:
        weights = flux
    else:
        a = _as_1d(area, "area")
        if a.shape != y_f.shape:
            raise ValueError("area must match Y_f")
        if np.any(a < 0.0):
            raise ValueError("area must be non-negative")
        weights = flux * a
    if np.any(weights < 0.0):
        raise ValueError("mass_flux weights must be non-negative")
    r = 1.0 - y_f
    e_m = rupe_mixing_efficiency(r, weights)
    w = weights / float(np.sum(weights))
    return {
        "E_m_percent": e_m,
        "R_bar": float(np.sum(w * np.clip(r, 0.0, 1.0))),
        "n_samples": int(r.size),
        "predicted": False,
        "source": "Rupe (1953) JPL PR 20-195 collection definition, as stated for E_m",
    }


def rupe_from_analytical_profile(
    oxidizer_mass_fraction: Sequence[float] | np.ndarray,
    mass_density: Sequence[float] | np.ndarray,
    coordinate: Sequence[float] | np.ndarray,
) -> dict[str, Any]:
    """Rupe E_m for an analytical spray sampled along one coordinate.

    mass_density is mass flow per unit coordinate. Sample weights are the
    trapezoidal panel masses. The coordinate must be strictly increasing.
    """
    r = _as_1d(oxidizer_mass_fraction, "oxidizer_mass_fraction")
    dens = _as_1d(mass_density, "mass_density")
    s = _as_1d(coordinate, "coordinate")
    if not (r.shape == dens.shape == s.shape):
        raise ValueError("profile arrays must share one length")
    if r.size < 2:
        raise ValueError("an analytical profile needs at least two samples")
    if np.any(np.diff(s) <= 0.0):
        raise ValueError("coordinate must be strictly increasing")
    if np.any(dens < 0.0):
        raise ValueError("mass density must be non-negative")
    # Panel mass between samples i and i+1, split equally to the two nodes.
    ds = np.diff(s)
    panel = 0.5 * (dens[:-1] + dens[1:]) * ds
    weights = np.zeros_like(r)
    weights[:-1] += 0.5 * panel
    weights[1:] += 0.5 * panel
    e_m = rupe_mixing_efficiency(r, weights)
    w = weights / float(np.sum(weights))
    return {
        "E_m_percent": e_m,
        "R_bar": float(np.sum(w * np.clip(r, 0.0, 1.0))),
        "n_samples": int(r.size),
        "predicted": False,
        "source": "Rupe (1953) JPL PR 20-195 collection definition, trapezoidal spray profile",
    }
