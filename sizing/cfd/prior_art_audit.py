"""SP-8089 wall rule, Tenkara film-cooling screen, and MR-02 prior-art audit.

Wall rule, read from the local SP-8089 OCR (hardware/refs/sp8089.txt):
- §3.1.1.2.2 (p. 81): like-impinging elements near the wall should place the
  fuel element closer to the wall than the oxidizer element, and the fans
  parallel to the wall.
- §2.1.1.2.2: fans at right angles to the wall produced more streaking than
  fans redirected parallel to the wall. Canting elements inward lowered wall
  heat flux on XLR-129 and M-1.
MR-02 places GOX outboard of the diesel like-doublet (diesel inboard). That
layout fails the fuel-near-wall rule. The flag is the point of this screen.

Film cooling is ported from the read-only Tenkara script
``/workspace/mr02/tenkara/MARLIN V2/Tenkara/4 - Subteams/Gas Generator/Development/GG_filmcooling.py``
(Miles Cohen & Lily Brideau; IPA / LOX gas generator). That module imports
RocketCEA and reads a hardware YAML at import time, so this file does not
import it. The equations copied here are:

- film mass fraction
  m_film / (m_film + m_ox + m_core_fuel)
  as printed in ``main`` ("film cooling %").
- state [M, H, T, Cp]
- ``Heat_addition``: T_f = T + E / (M Cp), H_f = H + E
- ``equilibrium``: M_f = M_1 + M_2, H_f = H_1 + H_2,
  Cp = (M_1 Cp_1 + M_2 Cp_2) / M_f, T_f = H_f / (M_f Cp)
- sensible leg: E = (T_sat - T_film) * Cp_liquid * M_film, taken from the core
- vaporization leg: E = M_film * h_vap, taken from the core, film temperature
  held at T_sat
- one relaxation step from the mixing loop:
  E_trans = 0.5 * step_size * (T_core - T_film)
  applied with +E to the film and -E to the core
- IPA saturation, Antoine form in that file (IPA only, not used for diesel):
  T = B / (A - log10(P_bar)) - C, with A = 4.57795, B = 1221.423, C = -87.474,
  P_bar = P_Pa / 1e5

The loop's E_trans is a numerical relaxation, not a heat-transfer coefficient.
The screener's mixed temperature is the adiabatic endpoint those steps are
walking toward (energy conserved, common final temperature). That endpoint is
PREDICTED for MR-02: Tenkara's properties are IPA, and the MR-02 diesel set
does not include a latent heat or a saturation temperature.

Cited diesel liquid heat capacity, and only that:
- DIESEL_PROPERTIES.md: liquid cp about 1.9 kJ/kg/K near 20 C.
- DIESEL_CARD.md: about 1.9 kJ/kg per K, NBS Misc. Publ. 97 via KasperCalc.
Latent heat and T_sat are not in that set and are not invented. Without them
the vaporization leg is not evaluated.

Hole callouts use the MR-02 drills: diesel 1/16 in (1.588 mm), GOX 5/32 in
(3.969 mm), chamber 1-1/4 in (31.75 mm). There is no concentric-tube post on
this doublet.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Mapping, Sequence

from .correlations import incompressible_dp, solve_gas_p0
from .schema import IN_TO_M, InjectorSpec, load_mr02_spec
from .stability_and_acoustic import (
    MR02_CHAMBER_ID_M,
    MR02_CHAMBER_RADIUS_M,
    cylindrical_chamber_modes,
    feed_system_chug,
    screen_hewitt,
    screen_like_impinging_stiffness,
)

# Read-only Tenkara source. Never imported (import runs CEA and YAML I/O).
TENKARA_FILM_COOLING_PATH = Path(
    "/workspace/mr02/tenkara/MARLIN V2/Tenkara/4 - Subteams/Gas Generator/"
    "Development/GG_filmcooling.py"
)

# Cited approximate liquid heat capacity. Not a measured MR-02 sample.
DIESEL_CP_LIQUID_J_KGK = 1900.0
DIESEL_CP_LIQUID_SOURCE = (
    "DIESEL_PROPERTIES.md and DIESEL_CARD.md: liquid cp about 1.9 kJ/kg/K near 20 C "
    "(NBS Misc. Publ. 97 correlation, via the KasperCalc compilation). "
    "Diesel latent heat and saturation temperature are not in that set."
)

# Tenkara GG_filmcooling.IPA_satTemp coefficients. IPA only.
IPA_ANTOINE_A = 4.57795
IPA_ANTOINE_B = 1221.423
IPA_ANTOINE_C = -87.474

# ANGLED.md geometric floor, stated there as ASSUMED, not as an SP-8089 limit.
ANGLED_WEB_FLOOR_MM = 1.0

# SP-8089 fan orientation, applied to the doublet plane yaw chi.
# chi = 0: jet plane contains the radius (fans at right angles to the wall).
# chi = 90: jet plane parallel to the wall.
FAN_RIGHT_ANGLE_CHI_DEG = 20.0
FAN_PARALLEL_CHI_DEG = 70.0

# ANGLED.md refined L/d 4 table, first 2.5 deg lean row (chi = 0).
# Hardware stays the b40e1d7 set: diesel 4 x 1/16 in, GOX 2 x 5/32 in.
# GOX is on the outboard branch (D_injector.md §20). That row does not print
# the GOX hole radius, so this dict does not invent one.
MR02_LEAN_2P5_CHI0: dict[str, Any] = {
    "name": "2.5-deg lean candidate",
    "lam": 2.5,
    "chi": 0.0,
    "td": -7.0,
    "r_i_in": 0.215,
    "s_b_in": 0.220,
    "psi_deg": 2.9,
    "web_min_mm": 1.26,
    "gap_mm": 0.61,
    "fan_clearance_30_mm": 3.41,
    "fan_clearance_35_mm": 0.76,
    "fan_clearance_40_mm": -2.24,
    "ox_outboard": True,
    "source": (
        "ANGLED.md refined L/d 4 table, lam = 2.5 deg, chi = 0, th_d = -7 deg, "
        "r_I = 0.215 in, s_b = 0.220 in, psi = 2.9 deg, min web 1.26 mm, "
        "GOX-jet gap 0.61 mm, fan clearance 3.41 / 0.76 / -2.24 mm at 30 / 35 / 40 deg. "
        "Outboard GOX branch: D_injector.md §20."
    ),
}

_LEAN_NAMES = {
    "2.5",
    "2.5-deg",
    "2.5 deg",
    "2.5-deg lean",
    "2.5-deg lean candidate",
    "lean-2.5",
}


def _mm_text(inches: float) -> str:
    """Millimeters to 0.001 mm. 1 in = 25.4 mm, so thousandths = inches * 25400.

    Rounding through thousandths avoids the binary value of 25.4 turning
    1/16 in = 1.5875 mm into 1.587.
    """
    thousandths = int(round(inches * 25400.0))
    whole, frac = divmod(abs(thousandths), 1000)
    if frac == 0:
        return str(whole)
    return f"{whole}.{frac:03d}".rstrip("0")


def fractional_inch(inches: float, denominator: int = 64) -> str:
    """Exact length as a reduced 64th, with millimeters in parentheses.

    Use this for a real drill or bore (1/16 in, 5/32 in, 1-1/4 in). Values at
    or above 1 in are mixed numbers. The millimeter figure is the input length,
    not a re-rounded fraction.
    """
    if inches < 0.0:
        raise ValueError("length must be non-negative")
    numer = int(round(inches * denominator))
    if abs(inches * denominator - numer) > 1e-8:
        raise ValueError(f"{inches} in is not a multiple of 1/{denominator} in")
    if numer == 0:
        return f"0 in ({_mm_text(inches)} mm)"
    whole = numer // denominator
    numer = numer % denominator
    g = math.gcd(numer, denominator)
    frac = f"{numer // g}/{denominator // g}" if numer else ""
    if whole and frac:
        body = f"{whole}-{frac}"
    elif whole:
        body = str(whole)
    else:
        body = frac
    return f"{body} in ({_mm_text(inches)} mm)"


def format_length_in(inches: float) -> str:
    """Decimal inches and mm for a computed gap, web, or hole radius.

    Solved coordinates are not relabeled as a nearby fractional drill.
    """
    if inches < 0.0:
        raise ValueError("length must be non-negative")
    return f"{inches:.4f} in ({_mm_text(inches)} mm)"


DRILL_DIESEL = fractional_inch(1.0 / 16.0)
DRILL_GOX = fractional_inch(5.0 / 32.0)
CHAMBER_ID_CALLOUT = fractional_inch(1.25)


def ipa_saturation_temperature_k(pc_pa: float) -> float:
    """Tenkara ``IPA_satTemp``. Antoine inversion. IPA only. Do not use for diesel.

    P is converted from Pa to bar exactly as in GG_filmcooling.py (divide by 1e5).
    T = B / (A - log10(P_bar)) - C, with the coefficients printed in that function.
    """
    if pc_pa <= 0.0:
        raise ValueError("Pc must be positive")
    p_bar = pc_pa / 1.0e5
    return (IPA_ANTOINE_B / (IPA_ANTOINE_A - math.log10(p_bar))) - IPA_ANTOINE_C


def film_mass_fraction(mdot_film: float, mdot_ox: float, mdot_core_fuel: float) -> float:
    """Tenkara film cooling fraction m_film / (m_film + m_ox + m_core_fuel)."""
    total = mdot_film + mdot_ox + mdot_core_fuel
    if total <= 0.0:
        raise ValueError("total mass flow must be positive")
    if min(mdot_film, mdot_ox, mdot_core_fuel) < 0.0:
        raise ValueError("mass flows must be non-negative")
    return mdot_film / total


def heat_addition(state: Sequence[float], energy_in: float) -> list[float]:
    """Tenkara ``Heat_addition(state, E_in)``.

    state is [M, H, T, Cp]. T_f = T + E / (M Cp), H_f = H + E, M and Cp unchanged.
    Energy and Cp must share a unit system (J with J/(kg·K), or kJ with kJ/(kg·K)).
    """
    mass, enthalpy, temperature, cp = (float(x) for x in state)
    if mass == 0.0 or cp == 0.0:
        raise ValueError("mass and Cp must be non-zero")
    t_f = temperature + energy_in / (mass * cp)
    return [mass, enthalpy + energy_in, t_f, cp]


def equilibrium(state1: Sequence[float], state2: Sequence[float]) -> list[float]:
    """Tenkara ``equilibrium(state1, state2)``.

    M_f = M_1 + M_2, H_f = H_1 + H_2, Cp = (M_1 Cp_1 + M_2 Cp_2) / M_f,
    T_f = H_f / (M_f Cp). T_1 and T_2 are not used. The source initializes the
    film enthalpy at 0 while T is 298 K, so T_f from this function is consistent
    only when H was stored as M * Cp * T on the same reference.
    """
    m1, h1, _t1, cp1 = (float(x) for x in state1)
    m2, h2, _t2, cp2 = (float(x) for x in state2)
    m_f = m1 + m2
    h_f = h1 + h2
    if m_f == 0.0:
        raise ValueError("combined mass must be non-zero")
    cp = (m1 * cp1 + m2 * cp2) / m_f
    if cp == 0.0:
        raise ValueError("combined Cp must be non-zero")
    t_f = h_f / (m_f * cp)
    return [m_f, h_f, t_f, cp]


def tenkara_transfer_step(
    film: Sequence[float],
    core: Sequence[float],
    step_size: float = 0.01,
) -> tuple[list[float], list[float]]:
    """One iteration of the Tenkara film/core relaxation loop.

    E_trans = 0.5 * step_size * (T_core - T_film), then Heat_addition(+E) on the
    film and Heat_addition(-E) on the core. The sum of the two enthalpies is
    unchanged. step_size defaults to the module-level 0.01 in GG_filmcooling.py.
    """
    e_trans = 0.5 * step_size * (float(core[2]) - float(film[2]))
    return heat_addition(film, e_trans), heat_addition(core, -e_trans)


def adiabatic_film_core_temperature(
    *,
    mdot_film: float,
    mdot_core: float,
    t_film_in_k: float,
    t_core_k: float,
    cp_film_liquid: float,
    cp_core: float,
    t_sat_k: float | None = None,
    h_vap_j_kg: float | None = None,
    cp_film_gas: float | None = None,
) -> dict[str, Any]:
    """Adiabatic endpoint of the Tenkara sensible, vaporization, and mix legs.

    Energy leaving the core equals energy entering the film. Constant cp on each
    leg. Reference: liquid film enthalpy is 0 at t_film_in_k.

    If t_sat_k, h_vap_j_kg, and cp_film_gas are all supplied, the film is heated
    to saturation, vaporized, then brought to a common gas temperature with the
    core. If that common temperature would fall below t_sat_k, the film is only
    partly vaporized and the reported temperature is t_sat_k (core and film both
    at saturation, quality from the energy balance). If the core cannot bring
    the liquid film up to t_sat_k, both streams meet in the liquid-heating leg.

    If any vapor property is missing, only the sensible liquid mix is evaluated
    and vaporization_evaluated is False. No latent heat is assumed.
    The result is PREDICTED whenever it is used as a wall temperature.
    """
    if mdot_film < 0.0 or mdot_core <= 0.0:
        raise ValueError("film mass flow must be non-negative and core mass flow positive")
    if min(cp_film_liquid, cp_core) <= 0.0:
        raise ValueError("heat capacities must be positive")
    if mdot_film == 0.0:
        return {
            "T_mix_k": t_core_k,
            "vaporization_evaluated": False,
            "film_state": "no_film",
            "quality": 0.0,
            "predicted": True,
        }
    vapor_ready = t_sat_k is not None and h_vap_j_kg is not None and cp_film_gas is not None
    if not vapor_ready:
        denom = mdot_core * cp_core + mdot_film * cp_film_liquid
        t_mix = (mdot_core * cp_core * t_core_k + mdot_film * cp_film_liquid * t_film_in_k) / denom
        return {
            "T_mix_k": t_mix,
            "vaporization_evaluated": False,
            "film_state": "sensible_liquid_only",
            "quality": 0.0,
            "predicted": True,
            "note": (
                "Vaporization leg not evaluated. Diesel h_vap and T_sat are not "
                "in the cited property set and were not invented."
            ),
        }
    assert t_sat_k is not None and h_vap_j_kg is not None and cp_film_gas is not None
    if cp_film_gas <= 0.0:
        raise ValueError("film gas cp must be positive")
    if h_vap_j_kg < 0.0:
        raise ValueError("latent heat must be non-negative")
    if t_sat_k < t_film_in_k:
        raise ValueError("T_sat is below the film inlet temperature")
    q_to_sat = mdot_film * cp_film_liquid * (t_sat_k - t_film_in_k)
    core_capacity = mdot_core * cp_core
    t_core_at_sat = t_core_k - q_to_sat / core_capacity
    if t_core_at_sat <= t_sat_k:
        # Core and film meet while the film is still liquid.
        denom = core_capacity + mdot_film * cp_film_liquid
        t_mix = (core_capacity * t_core_k + mdot_film * cp_film_liquid * t_film_in_k) / denom
        return {
            "T_mix_k": t_mix,
            "vaporization_evaluated": True,
            "film_state": "liquid",
            "quality": 0.0,
            "predicted": True,
        }
    q_vap_full = mdot_film * h_vap_j_kg
    t_core_after_vap = t_core_at_sat - q_vap_full / core_capacity
    if t_core_after_vap <= t_sat_k:
        energy_left = core_capacity * (t_core_at_sat - t_sat_k)
        quality = 0.0 if q_vap_full == 0.0 else energy_left / q_vap_full
        return {
            "T_mix_k": t_sat_k,
            "vaporization_evaluated": True,
            "film_state": "partial_vapor",
            "quality": float(min(1.0, max(0.0, quality))),
            "predicted": True,
        }
    # Fully vapor film and core gas reach one temperature.
    # m_f cp_g (T - T_sat) = m_c cp_c (T_core_after_vap - T)
    # with T_core_after_vap already net of sensible and latent loads.
    numer = core_capacity * t_core_after_vap + mdot_film * cp_film_gas * t_sat_k
    denom = core_capacity + mdot_film * cp_film_gas
    return {
        "T_mix_k": numer / denom,
        "vaporization_evaluated": True,
        "film_state": "vapor",
        "quality": 1.0,
        "predicted": True,
    }


def film_cooling_screen(
    *,
    mdot_film: float,
    mdot_ox: float,
    mdot_core_fuel: float,
    ox_outboard: bool,
    t_film_in_k: float = 293.15,
    t_core_k: float | None = None,
    t_allow_k: float | None = None,
    cp_film_liquid: float = DIESEL_CP_LIQUID_J_KGK,
    cp_core: float | None = None,
    t_sat_k: float | None = None,
    h_vap_j_kg: float | None = None,
    cp_film_gas: float | None = None,
) -> dict[str, Any]:
    """Fuel-film screen for a stainless chamber wall.

    The mass fraction is the Tenkara definition. The temperature margin is the
    adiabatic mix above, and only when the caller supplies T_core, cp_core, and
    T_allow. A missing latent heat leaves vaporization_evaluated False.

    Status, before any temperature margin:
    - fail when the film fraction is 0 and the oxidizer is the outboard stream
      (SP-8089 fuel-near-wall rule, no film to replace it)
    - warn when the film fraction is 0 and fuel is already the outboard stream
      (no dedicated film orifices; the element placement still matches the rule)
    No numeric minimum film percent is applied. SP-8089 and the Tenkara script
    do not state one, and none is invented here.
    """
    fraction = film_mass_fraction(mdot_film, mdot_ox, mdot_core_fuel)
    out: dict[str, Any] = {
        "name": "film_cooling",
        "film_mass_fraction": fraction,
        "film_percent": 100.0 * fraction,
        "ox_outboard": ox_outboard,
        "cp_film_liquid_j_kgk": cp_film_liquid,
        "cp_liquid_source": DIESEL_CP_LIQUID_SOURCE,
        "vaporization_evaluated": False,
        "T_mix_k": None,
        "margin_k": None,
        "film_state": None,
        "predicted": True,
        "source": (
            f"Mass fraction and energy legs ported from {TENKARA_FILM_COOLING_PATH} "
            "(read-only; not imported). Diesel cp_liquid from DIESEL_PROPERTIES.md. "
            "Wall placement from NASA SP-8089 §3.1.1.2.2."
        ),
    }
    if fraction == 0.0 and ox_outboard:
        out["status"] = "fail"
        out["summary"] = (
            "No fuel film flow, and the oxidizer is outboard. SP-8089 §3.1.1.2.2 "
            "wants the fuel element closer to the wall than the oxidizer. "
            "MR-02's GOX-outboard layout is the case this flags."
        )
    elif fraction == 0.0:
        out["status"] = "warn"
        out["summary"] = (
            "No dedicated fuel film flow. The fuel element is the outboard stream, "
            "which is the SP-8089 near-wall placement, but there is no film mass fraction."
        )
    else:
        out["status"] = "pass"
        out["summary"] = (
            f"Fuel film fraction is {100.0 * fraction:.3f} percent "
            "(Tenkara definition m_film / (m_film + m_ox + m_core_fuel))."
        )
    can_mix = t_core_k is not None and cp_core is not None and mdot_film >= 0.0
    if can_mix and (mdot_film > 0.0 or t_core_k is not None):
        mdot_core = mdot_ox + mdot_core_fuel
        if mdot_core > 0.0 and cp_core is not None and t_core_k is not None and mdot_film > 0.0:
            mixed = adiabatic_film_core_temperature(
                mdot_film=mdot_film,
                mdot_core=mdot_core,
                t_film_in_k=t_film_in_k,
                t_core_k=t_core_k,
                cp_film_liquid=cp_film_liquid,
                cp_core=cp_core,
                t_sat_k=t_sat_k,
                h_vap_j_kg=h_vap_j_kg,
                cp_film_gas=cp_film_gas,
            )
            out["T_mix_k"] = mixed["T_mix_k"]
            out["vaporization_evaluated"] = mixed["vaporization_evaluated"]
            out["film_state"] = mixed["film_state"]
            out["quality"] = mixed["quality"]
            if not mixed["vaporization_evaluated"]:
                out["status"] = "warn" if out["status"] == "pass" else out["status"]
                out["summary"] += (
                    " PREDICTED sensible-only mix "
                    f"T = {mixed['T_mix_k']:.2f} K. Vaporization was not evaluated."
                )
            else:
                out["summary"] += (
                    f" PREDICTED adiabatic mix T = {mixed['T_mix_k']:.2f} K "
                    f"({mixed['film_state']})."
                )
            if t_allow_k is not None and mixed["T_mix_k"] is not None:
                margin = t_allow_k - mixed["T_mix_k"]
                out["margin_k"] = margin
                out["T_allow_k"] = t_allow_k
                if margin <= 0.0:
                    out["status"] = "fail"
                    out["summary"] += (
                        f" Mix temperature is above the supplied allowable "
                        f"by {-margin:.2f} K."
                    )
                else:
                    out["summary"] += f" Margin to the supplied allowable is {margin:.2f} K."
    return out


def _hypot_in(point: Sequence[float]) -> float:
    return math.hypot(float(point[0]), float(point[1]))


def _row_inches(panel: Mapping[str, Any]) -> dict[str, Any] | None:
    """Return an inches-coordinate row if the panel carries H1/H2/G."""
    if "raw" in panel and isinstance(panel["raw"], Mapping) and "H1" in panel["raw"]:
        return dict(panel["raw"])
    if "H1" in panel and "H2" in panel and "G" in panel:
        # Hole coordinates are either inches (angled_rows.json, components up to
        # ~0.6 in) or meters (load_angled_panel, all components under ~0.02 m
        # inside a 1-1/4 in bore). A peak above 0.05 cannot be meters.
        peak = max(abs(float(c)) for key in ("H1", "H2", "G") for c in panel[key][:3])
        scale = 1.0 if peak > 0.05 else 1.0 / IN_TO_M
        row = {
            "H1": [float(panel["H1"][0]) * scale, float(panel["H1"][1]) * scale, float(panel["H1"][2]) * scale],
            "H2": [float(panel["H2"][0]) * scale, float(panel["H2"][1]) * scale, float(panel["H2"][2]) * scale],
            "G": [float(panel["G"][0]) * scale, float(panel["G"][1]) * scale, float(panel["G"][2]) * scale],
        }
        for key in ("chi", "lam", "td", "gap", "web_min", "rho", "r_i", "s_b"):
            if key in panel:
                row[key] = panel[key]
        return row
    if "H1_in" in panel and "G_in" in panel:
        return {
            "H1": list(panel["H1_in"]),
            "H2": list(panel.get("H2_in", panel["H1_in"])),
            "G": list(panel["G_in"]),
            "chi": panel.get("chi", 0.0),
            "lam": panel.get("lam", 0.0),
        }
    return None


def wall_compatibility(panel: Mapping[str, Any], bore_radius_in: float = 0.625) -> dict[str, Any]:
    """SP-8089 fuel-near-wall and fan-orientation screen.

    Fail when the oxidizer hole is radially outside the fuel holes, or when the
    panel is marked ox_outboard (the MR-02 outboard branch, including the
    2.5 deg lean candidate, whose GOX radius is not printed in ANGLED.md).
    Warn when the fan yaw is at right angles to the wall (chi near 0) or oblique.
    Pass the orientation item when chi is near 90 deg (fans parallel to the wall).
    A negative 30 deg fan clearance fails that item. A negative clearance only
    on the wider 35 or 40 deg fans warns: the MR-02 sheet assumption is 30 deg.
    """
    row = _row_inches(panel)
    chi = None
    lam = None
    if row is not None:
        chi = float(row["chi"]) if "chi" in row else None
        lam = float(row["lam"]) if "lam" in row else None
    if chi is None and panel.get("chi") is not None:
        chi = float(panel["chi"])
    if lam is None and panel.get("lam") is not None:
        lam = float(panel["lam"])

    ox_outboard = bool(panel.get("ox_outboard", False))
    r_fuel_in = None
    r_ox_in = None
    if row is not None:
        r_fuel_in = max(_hypot_in(row["H1"]), _hypot_in(row["H2"]))
        r_ox_in = _hypot_in(row["G"])
        ox_outboard = r_ox_in > r_fuel_in + 1e-9
        fuel_outboard = r_fuel_in > r_ox_in + 1e-9
    else:
        fuel_outboard = False

    if ox_outboard:
        placement_status = "fail"
        placement = (
            "Oxidizer is outboard of the fuel. SP-8089 §3.1.1.2.2 says the fuel "
            "element should be closer to the wall than the oxidizer element. "
            "This is the MR-02 GOX-outboard flag."
        )
    elif fuel_outboard:
        placement_status = "pass"
        placement = (
            "Fuel is radially closer to the wall than the oxidizer, which matches "
            "SP-8089 §3.1.1.2.2."
        )
    elif r_fuel_in is not None and r_ox_in is not None:
        placement_status = "warn"
        placement = (
            "Fuel and oxidizer face radii match, so the fuel element is not closer "
            "to the wall. SP-8089 §3.1.1.2.2 asks for fuel nearer the wall."
        )
    else:
        placement_status = "info"
        placement = "No hole radii and no ox_outboard flag, so the fuel-near-wall rule was not scored."

    if chi is None:
        orientation_status = "info"
        orientation = "No fan yaw (chi), so fan-to-wall orientation was not scored."
    elif abs(chi) <= FAN_RIGHT_ANGLE_CHI_DEG or abs(abs(chi) - 180.0) <= FAN_RIGHT_ANGLE_CHI_DEG:
        orientation_status = "warn"
        orientation = (
            f"Fan yaw chi = {chi:.1f} deg places the doublet plane on the radius. "
            "SP-8089 §2.1.1.2.2: fans at right angles to the wall gave more streaking "
            "than fans parallel to the wall."
        )
    elif abs(abs(chi) - 90.0) <= (90.0 - FAN_PARALLEL_CHI_DEG):
        orientation_status = "pass"
        orientation = (
            f"Fan yaw chi = {chi:.1f} deg is near parallel to the wall "
            "(SP-8089 §3.1.1.2.2)."
        )
    else:
        orientation_status = "warn"
        orientation = (
            f"Fan yaw chi = {chi:.1f} deg is oblique to the wall. SP-8089 recommends "
            "fans parallel to the wall."
        )

    clearance_status = "info"
    clearance_summary = "No published fan clearance on this target."
    fan_clear = {}
    for key, label in (
        ("fan_clearance_30_mm", "30 deg"),
        ("fan_clearance_35_mm", "35 deg"),
        ("fan_clearance_40_mm", "40 deg"),
    ):
        if key in panel:
            fan_clear[label] = float(panel[key])
    if fan_clear:
        negative = [label for label, value in fan_clear.items() if value < 0.0]
        if "30 deg" in negative:
            clearance_status = "fail"
            clearance_summary = (
                "Published 30 deg fan clearance is negative, so the design fan "
                "intersects the wall. " + ", ".join(f"{k} = {v:.2f} mm" for k, v in fan_clear.items())
            )
        elif negative:
            clearance_status = "warn"
            clearance_summary = (
                "A wider-than-30 deg fan clearance is negative. The 30 deg fan, "
                "which is the MR-02 sheet assumption, still clears. "
                + ", ".join(f"{k} = {v:.2f} mm" for k, v in fan_clear.items())
            )
        else:
            clearance_status = "pass"
            clearance_summary = (
                "Published fan clearances are positive. "
                + ", ".join(f"{k} = {v:.2f} mm" for k, v in fan_clear.items())
            )

    web_status = "info"
    web_mm = None
    if "web_min_mm" in panel:
        web_mm = float(panel["web_min_mm"])
    elif row is not None and "web_min" in row:
        web_mm = float(row["web_min"]) * 25.4
    if web_mm is not None:
        if web_mm < ANGLED_WEB_FLOOR_MM:
            web_status = "warn"
        else:
            web_status = "pass"

    statuses = [placement_status, orientation_status, clearance_status, web_status]
    if "fail" in statuses:
        status = "fail"
    elif "warn" in statuses:
        status = "warn"
    elif "pass" in statuses:
        status = "pass"
    else:
        status = "info"

    gap_callout = None
    if row is not None and "gap" in row:
        gap_callout = format_length_in(float(row["gap"]))
    elif "gap_mm" in panel:
        gap_callout = format_length_in(float(panel["gap_mm"]) / 25.4)

    face_clearance_ox_in = None
    face_clearance_fuel_in = None
    if r_ox_in is not None:
        face_clearance_ox_in = bore_radius_in - r_ox_in - (5.0 / 32.0) / 2.0
    if r_fuel_in is not None:
        face_clearance_fuel_in = bore_radius_in - r_fuel_in - (1.0 / 16.0) / 2.0

    return {
        "name": "wall_compatibility",
        "status": status,
        "ox_outboard": ox_outboard,
        "placement_status": placement_status,
        "orientation_status": orientation_status,
        "clearance_status": clearance_status,
        "web_status": web_status,
        "chi_deg": chi,
        "lam_deg": lam,
        "r_fuel_in": r_fuel_in,
        "r_ox_in": r_ox_in,
        "r_fuel_callout": None if r_fuel_in is None else format_length_in(r_fuel_in),
        "r_ox_callout": None if r_ox_in is None else format_length_in(r_ox_in),
        "face_clearance_ox": None if face_clearance_ox_in is None else format_length_in(max(face_clearance_ox_in, 0.0)),
        "face_clearance_fuel": None if face_clearance_fuel_in is None else format_length_in(max(face_clearance_fuel_in, 0.0)),
        "gap": gap_callout,
        "web_mm": web_mm,
        "fan_clearance_mm": fan_clear,
        "summary": " ".join([placement, orientation, clearance_summary]),
        "predicted": False,
        "source": "NASA SP-8089 §3.1.1.2.2 and §2.1.1.2.2",
    }


def _overall(checks: Mapping[str, Mapping[str, Any]]) -> str:
    rank = {"fail": 3, "warn": 2, "pass": 1, "info": 0}
    best = 0
    saw_scored = False
    for check in checks.values():
        status = str(check.get("status", "info"))
        if status != "info":
            saw_scored = True
        best = max(best, rank.get(status, 0))
    if not saw_scored:
        return "info"
    return {3: "fail", 2: "warn", 1: "pass"}[best]


def _orifice_hydraulics(spec: InjectorSpec) -> dict[str, Any]:
    op = spec.operating_point
    fuel = spec.fuel_orifice
    mdot_f = op.mdot_fuel_kg_s / fuel.count
    dp_f = incompressible_dp(mdot_f, fuel.cd_assumed, fuel.area_single_m2, op.fuel.rho)
    # Bernoulli speed at the vena contracta. Cd sets the area term in dP, not this speed.
    # orifice.py liquid_velocity_vena: u = sqrt(2 dP / rho).
    u_vena = math.sqrt(2.0 * dp_f / op.fuel.rho)
    u_bulk = mdot_f / (op.fuel.rho * fuel.area_single_m2)
    fuel_check = screen_like_impinging_stiffness(dp_f / op.pc_pa)
    fuel_check["dp_pa"] = dp_f
    fuel_check["u_vena_m_s"] = u_vena
    fuel_check["u_bulk_m_s"] = u_bulk
    fuel_check["drill"] = fuel.drill_label
    fuel_check["drill_callout"] = DRILL_DIESEL if fuel.drill_label.startswith("1/16") else format_length_in(fuel.diameter_m / IN_TO_M)
    ox_check: dict[str, Any] | None = None
    if spec.ox_orifice is not None and op.ox.gamma and op.ox.R:
        ox = spec.ox_orifice
        mdot_o = op.mdot_ox_kg_s / ox.count
        gas = solve_gas_p0(
            mdot_o,
            ox.cd_assumed,
            ox.area_single_m2,
            op.pc_pa,
            op.T_ox_k,
            op.ox.gamma,
            op.ox.R,
        )
        ox_check = screen_like_impinging_stiffness(gas["dP_pa"] / op.pc_pa)
        ox_check["name"] = "gox_stiffness"
        ox_check["dp_pa"] = gas["dP_pa"]
        ox_check["P0_pa"] = gas["P0_pa"]
        ox_check["u_ideal_m_s"] = gas["u_ideal"]
        ox_check["mach"] = gas["M_ideal"]
        ox_check["drill"] = ox.drill_label
        ox_check["drill_callout"] = DRILL_GOX if ox.drill_label.startswith("5/32") else format_length_in(ox.diameter_m / IN_TO_M)
        # SP-8089's 15-25% sentence is the like-impinging (liquid) element.
        # The GOX hole is the oxidizer orifice on that injector. The same band
        # is reported, with the element identified, so a gas-jet number is not invented.
        ox_check["summary"] = (
            f"GOX orifice dP/Pc = {gas['dP_pa'] / op.pc_pa:.4f} "
            f"(ideal exit M = {gas['M_ideal']:.3f}). Scored on the same SP-8089 "
            "15-25% like-impinging band as the diesel doublet because the monograph "
            "requires the drop on both propellant elements and does not print a "
            "separate gas-jet-on-sheet number."
        )
    return {"fuel": fuel_check, "ox": ox_check, "u_vena_m_s": u_vena, "d_fuel_m": fuel.diameter_m}


def _dimensions(spec: InjectorSpec | None, wall: Mapping[str, Any]) -> dict[str, str]:
    dims = {
        "chamber_id": CHAMBER_ID_CALLOUT,
        "post": "none (like-doublet; no concentric-tube post)",
    }
    if spec is not None:
        dims["diesel_hole"] = DRILL_DIESEL if spec.fuel_orifice.drill_label.startswith("1/16") else spec.fuel_orifice.drill_label
        if spec.ox_orifice is not None:
            dims["gox_hole"] = DRILL_GOX if spec.ox_orifice.drill_label.startswith("5/32") else spec.ox_orifice.drill_label
    else:
        dims["diesel_hole"] = DRILL_DIESEL
        dims["gox_hole"] = DRILL_GOX
    if wall.get("gap"):
        dims["gap"] = str(wall["gap"])
    if wall.get("web_mm") is not None:
        dims["min_web"] = format_length_in(float(wall["web_mm"]) / 25.4)
    if wall.get("r_ox_callout"):
        dims["gox_radius"] = str(wall["r_ox_callout"])
    if wall.get("r_fuel_callout"):
        dims["outer_diesel_radius"] = str(wall["r_fuel_callout"])
    return dims


def audit(
    target: InjectorSpec | Mapping[str, Any] | str,
    *,
    a_m_s: float | None = None,
    length_m: float | None = None,
    gamma_chamber: float | None = None,
    feed_length_m: float | None = None,
    feed_area_m2: float | None = None,
    throat_area_m2: float | None = None,
    lstar_m: float | None = None,
    mdot_film_kg_s: float = 0.0,
    t_core_k: float | None = None,
    t_film_in_k: float = 293.15,
    t_allow_k: float | None = None,
    cp_core_j_kgk: float | None = None,
    h_vap_j_kg: float | None = None,
    t_sat_k: float | None = None,
    cp_film_gas_j_kgk: float | None = None,
    spec: InjectorSpec | None = None,
) -> dict[str, Any]:
    """Audit an InjectorSpec, a panel id, or a panel dict.

    Panel ids ``a``, ``c``, ``e`` (also ``d`` and ``f``) load angled_rows.json
    through geometries.mr02_vof and score the MR-02 diesel/GOX hydraulics.
    ``2.5-deg lean`` scores MR02_LEAN_2P5_CHI0 from the ANGLED.md table.

    Acoustic modes need a sound speed and a chamber length. The chug frequency
    needs a chamber gamma and a feed inertance (length and area), plus either a
    straight-pipe length (volume = pi R^2 L, stated as an assumption) or L* and
    a throat area. Missing inputs stay status ``info`` and do not invent a number.
    """
    panel: Mapping[str, Any] | None
    name: str
    if isinstance(target, str):
        key = target.strip().lower()
        if key in _LEAN_NAMES:
            panel = MR02_LEAN_2P5_CHI0
            name = str(panel["name"])
            if spec is None:
                spec = load_mr02_spec()
        else:
            from .geometries.mr02_vof import load_angled_panel

            loaded = load_angled_panel(target)
            panel = loaded
            name = f"MR-02 panel {loaded['panel_id']} ({loaded['row_key']})"
            if spec is None:
                spec = load_mr02_spec()
    elif isinstance(target, InjectorSpec):
        spec = target
        name = spec.name
        panel = spec.extra.get("angled_row")
        if panel is None and spec.injector_type == "mr02_doublet_gox":
            panel = {"name": spec.name, "ox_outboard": True}
    else:
        panel = target
        name = str(panel.get("name", "panel"))
        if spec is None and panel.get("ox_outboard") and "lam" in panel:
            # Same orifice hardware as the angled MR-02 family.
            spec = load_mr02_spec()

    checks: dict[str, Any] = {}
    u_vena = None
    d_fuel = None
    if spec is not None and spec.operating_point.mdot_fuel_kg_s > 0.0:
        hydro = _orifice_hydraulics(spec)
        checks["diesel_stiffness"] = hydro["fuel"]
        if hydro["ox"] is not None:
            checks["gox_stiffness"] = hydro["ox"]
        u_vena = hydro["u_vena_m_s"]
        d_fuel = hydro["d_fuel_m"]

    modes = None
    if a_m_s is not None and length_m is not None:
        radius = MR02_CHAMBER_RADIUS_M
        if spec is not None:
            radius = 0.5 * spec.operating_point.chamber_id_m
        modes = cylindrical_chamber_modes(a_m_s, length_m, radius)
        checks["acoustic_modes"] = {
            "name": "acoustic_modes",
            "status": "info",
            "modes_hz": {k: modes[k] for k in ("1T", "2T", "1R", "1L", "2L", "1T1L")},
            "radius_m": modes["radius_m"],
            "length_m": modes["length_m"],
            "sound_speed_m_s": a_m_s,
            "chamber_id": CHAMBER_ID_CALLOUT,
            "summary": (
                f"PREDICTED cylindrical modes at a = {a_m_s:.4g} m/s, "
                f"L_c = {length_m:.4g} m, bore {CHAMBER_ID_CALLOUT}: "
                + ", ".join(
                    f"{k} = {modes[k]:.4g} Hz" for k in ("1T", "2T", "1R", "1L", "2L", "1T1L")
                )
                + "."
            ),
            "predicted": True,
            "source": (
                "Rigid-wall Bessel roots alpha_1T = 1.8412, alpha_2T = 3.0542, "
                "alpha_1R = 3.8317; closed-closed f_qL = q a / (2 L_c); "
                "1T1L = sqrt(f_1T^2 + f_1L^2)."
            ),
        }
    else:
        checks["acoustic_modes"] = {
            "name": "acoustic_modes",
            "status": "info",
            "summary": "Pass a_m_s and length_m to score cylindrical modes. No frequency was assumed.",
            "predicted": True,
            "source": "stability_and_acoustic.cylindrical_chamber_modes",
        }

    if d_fuel is not None and u_vena is not None:
        mode_map = None if modes is None else checks["acoustic_modes"]["modes_hz"]
        checks["hewitt"] = screen_hewitt(d_fuel, u_vena, mode_map, like_on_like=True)
        checks["hewitt"]["v_jet_m_s"] = u_vena
        checks["hewitt"]["d_o_m"] = d_fuel
        checks["hewitt"]["d_o_callout"] = DRILL_DIESEL
        checks["hewitt"]["velocity_definition"] = (
            "Bernoulli vena speed sqrt(2 dP/rho) of the diesel jet, the least-volatile "
            "propellant. Like-on-like d_eff = 2 d_o."
        )
    else:
        checks["hewitt"] = {
            "name": "hewitt",
            "status": "info",
            "summary": "No diesel orifice flow on this target, so d_o/v_jet was not computed.",
            "predicted": True,
            "source": "Hewitt d_o/v_jet",
        }

    if (
        spec is not None
        and gamma_chamber is not None
        and feed_length_m is not None
        and feed_area_m2 is not None
        and (lstar_m is not None and throat_area_m2 is not None or length_m is not None)
    ):
        if lstar_m is not None and throat_area_m2 is not None:
            chug = feed_system_chug(
                gamma=gamma_chamber,
                pc_pa=spec.operating_point.pc_pa,
                rho_feed_kg_m3=spec.operating_point.fuel.rho,
                feed_length_m=feed_length_m,
                feed_area_m2=feed_area_m2,
                lstar_m=lstar_m,
                throat_area_m2=throat_area_m2,
            )
        else:
            assert length_m is not None
            radius = 0.5 * spec.operating_point.chamber_id_m
            volume = math.pi * radius * radius * length_m
            chug = feed_system_chug(
                gamma=gamma_chamber,
                pc_pa=spec.operating_point.pc_pa,
                rho_feed_kg_m3=spec.operating_point.fuel.rho,
                feed_length_m=feed_length_m,
                feed_area_m2=feed_area_m2,
                volume_m3=volume,
                throat_area_m2=throat_area_m2,
            )
            chug["volume_assumption"] = (
                "Straight cylindrical volume V = pi R^2 L_c. MR-02 phase-1 hardware "
                "notes describe an open exit and no choke, so this is not an L* throat volume."
            )
        checks["chug_frequency"] = chug
    else:
        checks["chug_frequency"] = {
            "name": "feed_system_chug",
            "status": "info",
            "summary": (
                "Chug frequency was not computed. It needs gamma_chamber, feed_length_m, "
                "feed_area_m2, and either length_m or both lstar_m and throat_area_m2. "
                "No line length was assumed."
            ),
            "predicted": True,
            "source": "stability_and_acoustic.feed_system_chug",
        }

    wall_panel: Mapping[str, Any]
    if panel is None:
        wall_panel = {"ox_outboard": spec.injector_type == "mr02_doublet_gox"} if spec else {}
    else:
        wall_panel = panel
    checks["wall_compatibility"] = wall_compatibility(wall_panel)

    mdot_ox = spec.operating_point.mdot_ox_kg_s if spec is not None else 0.0
    mdot_fuel = spec.operating_point.mdot_fuel_kg_s if spec is not None else 0.0
    if spec is None and mdot_film_kg_s == 0.0 and mdot_ox == 0.0 and mdot_fuel == 0.0:
        checks["film_cooling"] = {
            "name": "film_cooling",
            "status": "info",
            "summary": "No propellant flow on this target, so the film fraction was not computed.",
            "predicted": True,
            "source": str(TENKARA_FILM_COOLING_PATH),
        }
    else:
        checks["film_cooling"] = film_cooling_screen(
            mdot_film=mdot_film_kg_s,
            mdot_ox=mdot_ox,
            mdot_core_fuel=mdot_fuel,
            ox_outboard=bool(checks["wall_compatibility"]["ox_outboard"]),
            t_film_in_k=t_film_in_k,
            t_core_k=t_core_k,
            t_allow_k=t_allow_k,
            cp_core=cp_core_j_kgk,
            t_sat_k=t_sat_k,
            h_vap_j_kg=h_vap_j_kg,
            cp_film_gas=cp_film_gas_j_kgk,
        )

    return {
        "name": name,
        "overall": _overall(checks),
        "predicted": True,
        "dimensions": _dimensions(spec, checks["wall_compatibility"]),
        "checks": checks,
        "sources": [
            "NASA SP-8089 (1976) §2.1.1.3 stiffness, §2.1.1.2.2 and §3.1.1.2.2 wall and fans",
            "Rupe (1953) JPL PR 20-195 mixing efficiency, implemented in stability_and_acoustic.py",
            "Hewitt d_o/v_jet screen, PREDICTED, stability_and_acoustic.screen_hewitt",
            str(TENKARA_FILM_COOLING_PATH) + " (read-only port of the energy and mass-fraction equations)",
            DIESEL_CP_LIQUID_SOURCE,
        ],
    }
