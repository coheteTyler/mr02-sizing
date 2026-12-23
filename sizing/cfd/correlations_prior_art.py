"""Cited prior-art correlations for gas/liquid and liquid/liquid injector CFD benchmarks.

Every public function documents the equation, units, validity bounds, and the
source the constants were taken from. A result evaluated outside the stated
bounds is still returned, and the companion report flags it PREDICTED.
No coefficient in this module is a fit invented for MR-02.

Sources (full citations are repeated on the functions that use them):
- NASA SP-8089 (1976), Liquid Rocket Engine Injectors.
- Lichtarowicz, Duggins and Markland, J. Mech. Eng. Sci. 7(2):210-219, 1965.
- Taylor, Proc. Roy. Soc. A, formation of thin flat sheets; Hasson and Peck,
  AIChE J. 10(5):752-754, 1964. The thickness formula below is the one already
  used by ``cfd.correlations`` for the Milestone 2 sheet benchmark.
- Ryan, Anderson, Pal and Santoro, J. Propulsion and Power 11(1):135-145, 1995.
- Sweeney, PhD dissertation, University of Alabama in Huntsville, 2016,
  eqs. (4.2)-(4.4), as recorded in the MR-02 injector correlation notes.
- Lefebvre, ASME 90-GT-3, 1990. Equation (10) is reconstructed from the energy
  balance in ``injector/sources/lefebvre_1990_90-GT-3.txt`` (the page OCR of the
  displayed equation is garbled; the algebra below follows eqs. (5)-(9) of that
  text and C' = 0.007).
- Avulapati, Anand and Ravikrishna, ICLASS 2012; Avulapati and Ravikrishna,
  Int. J. Multiphase Flow 57:88-101, 2013.
- Xia, Khezzar, Alshehhi and Hardalupas, Int. J. Multiphase Flow 94:31-43, 2017.
- Watson, J. Fluid Mech. 20:481-499, 1964.
- Bajura and Jones, Trans. ASME J. Fluids Eng. 98:654-665, 1976.
- Rupe, JPL Progress Report 20-195, 1953.
"""
from __future__ import annotations

import math
from typing import Any, Sequence

import numpy as np
from scipy.optimize import brentq

IN_TO_M = 0.0254

# ---------------------------------------------------------------------------
# Hardware labels used when this library quotes a length. Fractional-inch
# drill / stock sizes with the exact millimetre conversion.
# ---------------------------------------------------------------------------

MR02_FRACTIONAL_DIMENSIONS: dict[str, dict[str, Any]] = {
    "diesel_hole": {
        "role": "hole",
        "drill": "1/16 in",
        "inches": 1.0 / 16.0,
        "mm": (1.0 / 16.0) * 25.4,
        "m": (1.0 / 16.0) * IN_TO_M,
        "note": "MR-02 diesel like-doublet orifice (schema.OrificeSpec).",
    },
    "gox_hole": {
        "role": "hole",
        "drill": "5/32 in",
        "inches": 5.0 / 32.0,
        "mm": (5.0 / 32.0) * 25.4,
        "m": (5.0 / 32.0) * IN_TO_M,
        "note": "MR-02 GOX orifice (schema.OrificeSpec).",
    },
    "diesel_metering_post_Ld4": {
        "role": "post",
        "drill": "1/4 in",
        "inches": 0.25,
        "mm": 6.35,
        "m": 0.25 * IN_TO_M,
        "note": "Metering length L = (L/d)*d = 4*(1/16 in) at the MR-02 diesel L/d = 4.",
    },
    "gox_metering_post_Ld4": {
        "role": "post",
        "drill": "5/8 in",
        "inches": 0.625,
        "mm": 15.875,
        "m": 0.625 * IN_TO_M,
        "note": "Metering length L = 4*(5/32 in) at the MR-02 GOX L/d = 4.",
    },
    "splash_plate_standoff_gap": {
        "role": "gap",
        "drill": "1/8 in",
        "inches": 0.125,
        "mm": 3.175,
        "m": 0.125 * IN_TO_M,
        "note": "Splash-plate jet-to-plate gap H/d = 2 on the 1/16 in diesel jet (D_cfd.md section 6.3).",
    },
    "splash_plate_radius": {
        "role": "plate radius",
        "drill": "1/4 in",
        "inches": 0.25,
        "mm": 6.35,
        "m": 0.25 * IN_TO_M,
        "note": "Splash-plate radius R_p = 4d so D/d = 8 (D_cfd.md section 6.3).",
    },
}


def format_fractional(key: str) -> str:
    """Format one MR-02 length as a fractional-inch drill size with millimetres.

    Equation:
        mm = inches * 25.4
    Units:
        Returned string, for example ``1/16 in (1.5875 mm)``.
    Validity:
        ``key`` must be an entry of ``MR02_FRACTIONAL_DIMENSIONS``.
    Citation:
        Drill labels are the MR-02 orifice specification (schema.py) and the
        splash-plate H/d = 2, D/d = 8 geometry in D_cfd.md section 6.3.
        1 in = 25.4 mm exactly.
    """
    row = MR02_FRACTIONAL_DIMENSIONS[key]
    mm = row["mm"]
    text = f"{mm:.4f}".rstrip("0").rstrip(".")
    return f"{row['drill']} ({text} mm)"


# ===========================================================================
# NASA SP-8089 (1976)
# ===========================================================================

# Table II / III are comparison matrices of element types. The prose around
# them names the patterns below. Qualitative good/fair/poor cells are figure
# content and are not transcribed as invented ratings.
_TABLE_II_ELEMENTS: tuple[dict[str, str], ...] = (
    {"designation": "unlike doublet", "pattern": "1 on 1", "family": "unlike impinging", "propellants": "liquid/liquid"},
    {"designation": "unlike triplet", "pattern": "2 on 1", "family": "unlike impinging", "propellants": "liquid/liquid"},
    {"designation": "unlike quadlet", "pattern": "2 on 2", "family": "unlike impinging", "propellants": "liquid/liquid"},
    {"designation": "unlike pentad", "pattern": "4 on 1", "family": "unlike impinging", "propellants": "liquid/liquid"},
    {"designation": "concentric tube", "pattern": "with swirler", "family": "nonimpinging", "propellants": "liquid/liquid"},
    {"designation": "like doublet", "pattern": "like on like", "family": "like impinging", "propellants": "liquid/liquid"},
    {"designation": "like triplet", "pattern": "like on like", "family": "like impinging", "propellants": "liquid/liquid"},
)

_STIFFNESS_BANDS: dict[str, tuple[float, float]] = {
    # SP-8089 p. 35, feed-system-coupled instability. Fractions of chamber pressure.
    "general": (0.05, 0.20),
    "unlike_impinging": (0.10, 0.15),
    "like_impinging": (0.15, 0.25),
    "concentric_tube": (0.05, 0.05),
}

# Digitization used by cfd.correlations.sp8089_fig15_cd and D_cfd.md section 2.
# CORRELATIONS.md (page image of Fig. 15) reads about 0.61, 0.75, 0.81, then
# about 0.82-0.83 for L/d >= 3. The points below keep the friction roll-off
# past the peak so the Milestone 1 Cd comparison stays on one curve.
_FIG15_LD_CD: tuple[tuple[float, float], ...] = (
    (0.0, 0.61),
    (0.5, 0.68),
    (1.0, 0.75),
    (2.0, 0.81),
    (3.0, 0.82),
    (4.0, 0.82),
    (6.0, 0.81),
    (10.0, 0.78),
)

# SP-8089 eq. (3) reference fluid, Shellwax 270, p. 22:
# mu = 2.69e-3 lbm/(ft*s), sigma = 17 dyn/cm, rho = 47.7 lbm/ft^3.
_SHELLWAX270_MU_SIGMA_OVER_RHO = 2.69e-3 * 17.0 / 47.7
_PA_S_PER_LBM_PER_FT_S = 1.488164
_KG_PER_M3_PER_LBM_PER_FT3 = 16.01846


def sp8089_table_ii() -> dict[str, Any]:
    """NASA SP-8089 Table II element-comparison metadata for liquid/liquid injection.

    Equation:
        None. Table II is a qualitative comparison, not a formula.
    Units:
        Dimensionless designations.
    Validity:
        Liquid/liquid elements that SP-8089 says have been used in production
        engines or studied extensively. The document states that more
        information is available for liquid/liquid injection (Table II) than
        for gas/liquid injection (Table III). Performance adjectives that
        appear only as table artwork are not copied here.
    Citation:
        NASA SP-8089, Liquid Rocket Engine Injectors, March 1976, Table II,
        "Comparison of Typical Injector Elements for Liquid/Liquid Injection",
        p. 10, and section 2.1.1.1. Like-doublet flight examples named in the
        same section: F-1, Atlas booster and sustainer, Titan I first stage.
    """
    return {
        "table": "II",
        "title": "Comparison of Typical Injector Elements for Liquid/Liquid Injection",
        "page": 10,
        "citation": "NASA SP-8089 (1976), Table II, p. 10",
        "elements": [dict(row) for row in _TABLE_II_ELEMENTS],
        "like_doublet_examples": (
            "F-1",
            "Atlas first-stage booster",
            "Atlas sustainer",
            "Titan I first stage",
        ),
        "ratings_transcribed": False,
    }


def sp8089_table_iii() -> dict[str, Any]:
    """NASA SP-8089 Table III element-comparison metadata for gas/liquid injection.

    Equation:
        None. Table III is a qualitative comparison, not a formula.
    Units:
        Dimensionless designations.
    Validity:
        Gas/liquid injection. SP-8089 states that considerably less information
        is available than for Table II. Cell-by-cell ratings are not transcribed.
        MR-02 (diesel like-doublet plus a GOX jet) falls in the hybrid category
        of section 2.1.1.1.1, not in a numeric Table III cell.
    Citation:
        NASA SP-8089 (1976), Table III, "Comparison of Typical Injector Elements
        for Gas/Liquid Injection", p. 12, and section 2.1.1.1.1, which divides
        elements into unlike impinging, like impinging, nonimpinging, and hybrid.
    """
    return {
        "table": "III",
        "title": "Comparison of Typical Injector Elements for Gas/Liquid Injection",
        "page": 12,
        "citation": "NASA SP-8089 (1976), Table III, p. 12",
        "categories": (
            "unlike impinging",
            "like impinging",
            "nonimpinging",
            "hybrid",
        ),
        "note": (
            "Qualitative Table III ratings are not transcribed. "
            "MR-02 is a hybrid like-doublet plus gas jet."
        ),
        "ratings_transcribed": False,
    }


def sp8089_stiffness_check(dp_over_pc: float, element: str = "like_impinging") -> dict[str, Any]:
    """Check injector stiffness dP/Pc against the SP-8089 stability bands.

    Equation:
        stiffness = dP_inj / P_c
        like-impinging guideline band: 0.15 to 0.25
        unlike-impinging guideline band: 0.10 to 0.15
        general minimum band: 0.05 to 0.20
        concentric tube: about 0.05 (a stated level, not a closed interval)
    Units:
        ``dp_over_pc`` is dimensionless (same pressure units in numerator and denominator).
    Validity:
        Experience guideline for feed-system-coupled chug, not an MR-02 measurement.
        ``element`` is one of general, unlike_impinging, like_impinging, concentric_tube.
        For the concentric-tube level, ``inside_band`` is null and
        ``distance_from_stated_level`` is dP/Pc - 0.05. No tolerance band is invented
        around the word "about".
    Citation:
        NASA SP-8089 (1976), feed-system-coupled instability, p. 35.
        The same page is the source of the 15-25% like-impinging band recorded
        in the MR-02 injector correlation notes.
    """
    if element not in _STIFFNESS_BANDS:
        raise ValueError(f"unknown element {element!r}; expected one of {tuple(_STIFFNESS_BANDS)}")
    if dp_over_pc < 0.0:
        raise ValueError("dp_over_pc must be non-negative")
    lo, hi = _STIFFNESS_BANDS[element]
    if element == "concentric_tube":
        inside: bool | None = None
    else:
        inside = lo <= dp_over_pc <= hi
    return {
        "element": element,
        "dp_over_pc": dp_over_pc,
        "band_low": lo,
        "band_high": hi,
        "inside_band": inside,
        "distance_from_stated_level": (dp_over_pc - 0.05) if element == "concentric_tube" else None,
        "predicted": False,
        "citation": "NASA SP-8089 (1976), p. 35",
    }


def sp8089_fig15_cd(l_over_d: float) -> float:
    """Discharge coefficient read from NASA SP-8089 Fig. 15 (square-edged short tube).

    Equation:
        Piecewise linear interpolation of the digitized Fig. 15 curve
        (L/d, Cd) = (0, 0.61), (0.5, 0.68), (1, 0.75), (2, 0.81),
        (3, 0.82), (4, 0.82), (6, 0.81), (10, 0.78).
        Outside [0, 10] the curve is clamped to the end value.
    Units:
        ``l_over_d`` dimensionless. Returned Cd dimensionless.
    Validity:
        Square-edged short tube flowing full, per the Fig. 15 caption.
        Reynolds number and fluid are not stated on the figure. The L/d >= 3
        plateau is about 0.82 to 0.83 on the page image; the digitized peak
        used here is 0.82, with the friction roll-off kept so Milestone 1
        uses one curve. Clamped values outside [0, 10] are PREDICTED.
    Citation:
        NASA SP-8089 (1976), Fig. 15, p. 43, "Discharge coefficient vs L/d
        for a square-edged short tube flowing full". Same digitization as
        ``cfd.correlations.sp8089_fig15_cd``.
    """
    if l_over_d < 0.0:
        raise ValueError("l_over_d must be non-negative")
    pts = _FIG15_LD_CD
    if l_over_d <= pts[0][0]:
        return pts[0][1]
    if l_over_d >= pts[-1][0]:
        return pts[-1][1]
    for (x0, y0), (x1, y1) in zip(pts[:-1], pts[1:]):
        if x0 <= l_over_d <= x1:
            span = x1 - x0
            t = (l_over_d - x0) / span
            return y0 + t * (y1 - y0)
    return pts[-1][1]


def sp8089_fig15_in_digitized_range(l_over_d: float) -> bool:
    """Return whether L/d lies on the digitized Fig. 15 interval [0, 10].

    Equation:
        0 <= L/d <= 10
    Units:
        ``l_over_d`` dimensionless. Returned flag dimensionless.
    Validity:
        See ``sp8089_fig15_cd``. False means the returned Cd is a clamped
        endpoint and is PREDICTED.
    Citation:
        NASA SP-8089 (1976), Fig. 15, p. 43.
    """
    return 0.0 <= l_over_d <= 10.0


def sp8089_eq4_kprop(
    mu_pa_s: float,
    sigma_dyn_cm: float,
    rho_kg_m3: float,
) -> float:
    """SP-8089 eq. (3) property factor relative to Shellwax 270.

    Equation:
        K_prop = [(mu * sigma / rho)_propellant / (mu * sigma / rho)_Shellwax270] ** (1/4)
        Shellwax 270: mu = 2.69e-3 lbm/(ft*s), sigma = 17 dyn/cm, rho = 47.7 lbm/ft^3.
        Conversions used with that equation in this project:
        mu [lbm/(ft*s)] = mu [Pa*s] / 1.488164
        rho [lbm/ft^3] = rho [kg/m^3] / 16.01846
        sigma stays in dyn/cm.
    Units:
        ``mu_pa_s`` in Pa*s, ``sigma_dyn_cm`` in dyn/cm, ``rho_kg_m3`` in kg/m^3.
        Returned K_prop is dimensionless.
    Validity:
        SP-8089 does not state a fluid or Reynolds-number range for eq. (3).
        Inputs must be positive. For No. 2 diesel at the properties used in
        this project (mu from nu = 2.8e-6 m^2/s, sigma = 27.9 dyn/cm,
        rho = 846.9 kg/m^3) the factor is about 0.968.
    Citation:
        NASA SP-8089 (1976), eq. (3), p. 22. Shellwax 270 reference values are
        those printed with eq. (3). Unit conversions are the ones used to
        obtain K_prop = 0.968 in the MR-02 injector notes.
    """
    if mu_pa_s <= 0.0 or sigma_dyn_cm <= 0.0 or rho_kg_m3 <= 0.0:
        raise ValueError("mu, sigma, and rho must be positive")
    mu_e = mu_pa_s / _PA_S_PER_LBM_PER_FT_S
    rho_e = rho_kg_m3 / _KG_PER_M3_PER_LBM_PER_FT3
    return ((mu_e * sigma_dyn_cm / rho_e) / _SHELLWAX270_MU_SIGMA_OVER_RHO) ** 0.25


def sp8089_eq4_mass_median_um(
    u_m_s: float,
    d_m: float,
    pc_over_pj: float = 1.0,
    kprop: float = 1.0,
) -> float:
    """SP-8089 eq. (4) mass-median drop size for a 60 deg like-impinging doublet.

    Equation:
        D_bar = 1.6e5 * V_j**(-1) * (P_c/P_j)**(-0.10) * d_j**0.57 * K_prop
        V_j = u_m_s / 0.3048   (ft/s)
        d_j = d_m / 0.0254     (inches)
        D_bar in microns.
        P_c/P_j is the velocity-profile parameter (centerline dynamic pressure
        over mean dynamic pressure), not chamber pressure over jet pressure.
    Units:
        ``u_m_s`` m/s, ``d_m`` m, ``pc_over_pj`` and ``kprop`` dimensionless.
        Returned diameter in micrometres (1e-6 m).
    Validity:
        Like-impinging doublet at a 60 deg included angle. SP-8089 does not
        state a Reynolds or Weber range. The correlation is for the doublet
        alone; a gas jet on the sheet is outside it. Results are indicative.
        This is SP-8089 eq. (4), "adapted from ref. 4". The MR-02 reading of
        ref. 4 is Zajac's drop-size report. Priem and Heidmann, NASA TR R-67
        (1960), is the vaporization design criterion that consumes a
        mass-median diameter; it is not a second drop-size formula here.
        Any use at an included angle other than 60 deg, or with a gas jet
        present, is PREDICTED.
    Citation:
        NASA SP-8089 (1976), eqs. (3) and (4), p. 22, like-impinging doublet,
        60 deg included angle.
    """
    if u_m_s <= 0.0 or d_m <= 0.0 or pc_over_pj <= 0.0 or kprop <= 0.0:
        raise ValueError("u, d, pc_over_pj, and kprop must be positive")
    v_ft_s = u_m_s / 0.3048
    d_in = d_m / IN_TO_M
    return 1.6e5 * (v_ft_s ** -1.0) * (pc_over_pj ** -0.10) * (d_in ** 0.57) * kprop


def sp8089_impingement_distance_check(l_free_over_d: float) -> dict[str, Any]:
    """SP-8089 impingement-distance guideline for an intact like-doublet jet.

    Equation:
        Guideline, not a fitted curve: 5 <= L_fs / d_j <= 7 gives minimum
        change in drop size. Values near 10 magnify misalignment.
    Units:
        ``l_free_over_d`` is dimensionless free-stream length over jet diameter.
    Validity:
        Section 2.4.1.1.4 guidance so that the jets are still solid streams
        at impingement. Outside [5, 7] the flag ``inside_guideline`` is false.
        This is not Sweeney's lb/li criterion (see ``sweeney_intact_jet_regime``).
    Citation:
        NASA SP-8089 (1976), section 2.4.1.1.4 "Impingement Distance", p. 29.
    """
    if l_free_over_d < 0.0:
        raise ValueError("l_free_over_d must be non-negative")
    inside = 5.0 <= l_free_over_d <= 7.0
    return {
        "l_free_over_d": l_free_over_d,
        "guideline_low": 5.0,
        "guideline_high": 7.0,
        "inside_guideline": inside,
        "near_misalignment_magnification": l_free_over_d >= 10.0,
        "predicted": not inside,
        "citation": "NASA SP-8089 (1976), section 2.4.1.1.4, p. 29",
    }


# ===========================================================================
# Lichtarowicz, Duggins and Markland (1965)
# ===========================================================================

def lichtarowicz_cd(l_over_d: float, re_d: float) -> float:
    """Sharp-edged circular-orifice discharge coefficient, Lichtarowicz et al. (1965).

    Equation:
        For L/d >= 2:
            Cd_u = 0.827 - 0.0085 * (L/d)
        For 1 <= L/d < 2, Cd_u is linear from 0.75 at L/d = 1 to 0.810 at L/d = 2.
        For 0 <= L/d < 1, Cd_u is linear from 0.611 at L/d = 0 to 0.75 at L/d = 1.
        The L/d < 2 branch is the Fig. 5 / SP-8089 Fig. 15 reattachment blend
        used by this CFD package, not the straight Cd_u line.
        Finite-Re correction (all L/d >= 0):
            1/Cd = 1/Cd_u
                   + (20/Re_d) * (1 + 2.25 * L/d)
                   - (0.005 * L/d) / (1 + 7.5 * (log10(Re_d) - 1.91)**2)
    Units:
        ``l_over_d`` and ``re_d`` dimensionless. Re_d = rho * u_bulk * d / mu
        with u_bulk = mdot / (rho * area). Returned Cd dimensionless.
    Validity:
        Lichtarowicz, Duggins and Markland state the Cd_u line for
        2 <= L/d <= 10 and give data over about 10 <= Re_d <= 1e5,
        incompressible, non-cavitating, flowing full. Below L/d = 2 the
        blend above is outside that straight-line statement and is PREDICTED
        relative to eq. form, though it is the curve Milestone 1 compares to.
        Re_d must be positive and L/d must be non-negative.
    Citation:
        A. Lichtarowicz, R. K. Duggins and E. Markland, "Discharge coefficients
        for incompressible non-cavitating flow through long orifices",
        J. Mechanical Engineering Science 7(2):210-219, 1965.
        Same algebra as ``cfd.correlations.lichtarowicz_cd``.
    """
    if re_d <= 0.0:
        raise ValueError("re_d must be positive")
    if l_over_d >= 2.0:
        cd_u = 0.827 - 0.0085 * l_over_d
    elif l_over_d >= 1.0:
        cd_u = 0.750 + (0.810 - 0.750) * (l_over_d - 1.0)
    elif l_over_d >= 0.0:
        cd_u = 0.611 + (0.750 - 0.611) * l_over_d
    else:
        raise ValueError("l_over_d must be non-negative")
    log_term = math.log10(re_d) - 1.91
    inv_cd = (
        (1.0 / cd_u)
        + (20.0 / re_d) * (1.0 + 2.25 * l_over_d)
        - (0.005 * l_over_d) / (1.0 + 7.5 * log_term * log_term)
    )
    return 1.0 / inv_cd


def lichtarowicz_inside_straight_line_bounds(l_over_d: float, re_d: float) -> bool:
    """True when (L/d, Re_d) is inside the Lichtarowicz straight-line statement.

    Equation:
        2 <= L/d <= 10 and 10 <= Re_d <= 1e5
    Units:
        Both inputs dimensionless. Returned flag dimensionless.
    Validity:
        See ``lichtarowicz_cd``. False means the Cd_u line was extrapolated
        or the short-tube blend was used, so the Cd is PREDICTED relative
        to that statement.
    Citation:
        Lichtarowicz, Duggins and Markland, J. Mech. Eng. Sci. 7(2):210-219, 1965.
    """
    return 2.0 <= l_over_d <= 10.0 and 10.0 <= re_d <= 1.0e5


# ===========================================================================
# Taylor (1960) and Hasson & Peck (1964)
# ===========================================================================

def hasson_peck_sheet_thickness_m(
    r_m: float,
    d_m: float,
    phi_deg: float,
    half_angle_deg: float,
) -> float:
    """Local thickness of an inviscid like-doublet sheet.

    Equation:
        h(r, phi) = d**2 * sin(theta)**3
                    / (4 * r * (1 - cos(phi) * cos(theta))**2)
        theta is the impingement half-angle (30 deg for a 60 deg included angle).
        phi is the azimuth in the sheet plane measured from the forward bisector.
    Units:
        ``r_m`` and ``d_m`` in metres, angles in degrees. Returned h in metres.
    Validity:
        Inviscid, equal round jets, constant sheet speed of magnitude equal to
        the jet speed, sheet extending over all azimuths (no rim). The formula
        is singular only if |cos(theta)| = 1, which is excluded. It does not
        include viscosity, impact waves, or a gas jet. Finite-We sheets are
        PREDICTED if this h is used as a measured thickness.
    Citation:
        D. Hasson and R. E. Peck, "Thickness distribution in a sheet formed by
        impinging jets", AIChE Journal 10(5):752-754, 1964, following
        G. I. Taylor's impinging-jet sheet. Same expression as
        ``cfd.correlations.taylor_hasson_sheet_mass_fraction``.
    """
    if r_m <= 0.0 or d_m <= 0.0:
        raise ValueError("r_m and d_m must be positive")
    theta = math.radians(half_angle_deg)
    phi = math.radians(phi_deg)
    s_th = math.sin(theta)
    c_th = math.cos(theta)
    denom = 1.0 - math.cos(phi) * c_th
    if abs(denom) < 1.0e-12:
        raise ValueError("thickness formula is singular at this angle")
    return (d_m ** 2) * (s_th ** 3) / (4.0 * r_m * denom * denom)


def hasson_peck_thickness_shape(phi_deg: float, half_angle_deg: float) -> float:
    """Angular sheet shape h(phi)/h(0) from Hasson and Peck.

    Equation:
        h(phi)/h(0) = [(1 - cos(theta)) / (1 - cos(phi) * cos(theta))]**2
        The inviscid sheet has no free edge. "Shape" here is this angular
        thickness distribution. Thickness still falls as 1/r at every azimuth.
    Units:
        Angles in degrees. Returned ratio dimensionless.
    Validity:
        Same inviscid limits as ``hasson_peck_sheet_thickness_m``. phi is
        wrapped into the sheet; |phi| may exceed 180 deg only after reduction
        by the caller. This function requires -180 <= phi_deg <= 180.
    Citation:
        Hasson and Peck, AIChE J. 10(5):752-754, 1964; Taylor impinging-jet sheet.
    """
    if not -180.0 <= phi_deg <= 180.0:
        raise ValueError("phi_deg must lie in [-180, 180]")
    h_phi = hasson_peck_sheet_thickness_m(1.0, 1.0, phi_deg, half_angle_deg)
    h_0 = hasson_peck_sheet_thickness_m(1.0, 1.0, 0.0, half_angle_deg)
    return h_phi / h_0


def taylor_hasson_mass_fraction(phi_deg: float, half_angle_deg: float) -> float:
    """Fraction of inviscid sheet mass between -phi and +phi about the bisector.

    Equation:
        mass fraction = integral_{-phi}^{phi} h(psi) d(psi)
                        / integral_{-pi}^{pi} h(psi) d(psi)
        with h from ``hasson_peck_sheet_thickness_m`` (the r and d factors cancel).
        Trapezoid rule, 4001 points on [-pi, pi] and 2001 points on [-phi, phi],
        matching ``cfd.correlations.taylor_hasson_sheet_mass_fraction``.
    Units:
        Angles in degrees. Returned fraction dimensionless, in (0, 1].
    Validity:
        Inviscid Hasson-Peck sheet. 0 < phi_deg <= 180. Not a finite-We
        rimmed sheet. Milestone 2 quotes 77.6% of the mass inside +/-30 deg
        and 90% inside +/-48.3 deg at theta = 30 deg.
    Citation:
        Hasson and Peck, AIChE J. 10(5):752-754, 1964; Taylor sheet.
        Integration practice identical to cfd.correlations.
    """
    if not 0.0 < phi_deg <= 180.0:
        raise ValueError("phi_deg must lie in (0, 180]")
    theta = math.radians(half_angle_deg)
    phi = math.radians(phi_deg)
    psi_all = np.linspace(-math.pi, math.pi, 4001)
    h_all = (math.sin(theta) ** 3) / (4.0 * (1.0 - np.cos(psi_all) * math.cos(theta)) ** 2)
    total = float(np.trapezoid(h_all, psi_all))
    psi_sub = np.linspace(-phi, phi, 2001)
    h_sub = (math.sin(theta) ** 3) / (4.0 * (1.0 - np.cos(psi_sub) * math.cos(theta)) ** 2)
    sub = float(np.trapezoid(h_sub, psi_sub))
    return sub / total


def taylor_hasson_half_angle_deg(mass_fraction: float, half_angle_deg: float) -> float:
    """Azimuthal half-angle that encloses ``mass_fraction`` of the inviscid sheet.

    Equation:
        Solve taylor_hasson_mass_fraction(phi, theta) = mass_fraction for phi.
    Units:
        ``mass_fraction`` dimensionless in (0, 1). ``half_angle_deg`` in degrees.
        Returned phi in degrees.
    Validity:
        Same inviscid sheet as ``taylor_hasson_mass_fraction``. At theta = 30 deg
        the 90% mass angle is 48.3 deg (Milestone 2). Finite-We rims pull a
        measured sheet inside this angle; using it as a CFD target outside
        the inviscid assumption is PREDICTED.
    Citation:
        Hasson and Peck, AIChE J. 10(5):752-754, 1964; Taylor sheet.
    """
    if not 0.0 < mass_fraction < 1.0:
        raise ValueError("mass_fraction must lie in (0, 1)")
    return float(
        brentq(
            lambda p: taylor_hasson_mass_fraction(p, half_angle_deg) - mass_fraction,
            0.1,
            179.9,
        )
    )


# ===========================================================================
# Ryan, Anderson, Pal and Santoro (1995)
# ===========================================================================

# Experimental window stated in the 1995 abstract.
RYAN_WE_MIN = 350.0
RYAN_WE_MAX = 6600.0
RYAN_RE_MIN = 2.8e3
RYAN_RE_MAX = 2.6e4


def _ryan_f_theta(half_angle_deg: float, phi_deg: float = 0.0) -> float:
    """Angular factor f = (1 - cos(phi) cos(theta))**2 / sin(theta)**3.

    At the centerline phi = 0 this is (1 - cos(theta))**2 / sin(theta)**3,
    the factor in the high-We breakup-length expression quoted from Ryan.
    """
    theta = math.radians(half_angle_deg)
    phi = math.radians(phi_deg)
    s_th = math.sin(theta)
    if abs(s_th) < 1.0e-12:
        raise ValueError("half-angle makes sin(theta) zero")
    brace = 1.0 - math.cos(phi) * math.cos(theta)
    return (brace * brace) / (s_th ** 3)


def ryan_breakup_length_over_d(
    we_j: float,
    half_angle_deg: float,
    rho_gas_over_rho_liquid: float,
) -> float:
    """High-Weber sheet breakup length from the linear-stability model Ryan compared.

    Equation:
        L / D = 5.451 * (rho_a / rho_L)**(-2/3) * [We_j * f(theta)]**(-1/3)
        f(theta) = (1 - cos(theta))**2 / sin(theta)**3
        theta is the impingement half-angle.
        We_j = rho_L * v_j**2 * D / sigma_L
    Units:
        ``we_j`` and the density ratio are dimensionless. ``half_angle_deg``
        in degrees. Returned L/D dimensionless.
    Validity:
        Ryan et al. measured sheets at 350 <= We <= 6600 and
        2.8e3 <= Re <= 2.6e4. They report that this linear-stability breakup
        length did not agree in trend or in magnitude with the measurements.
        For We < 350, laminar sheets, the measured length was within 50% of a
        different stationary antisymmetric-wave model; that low-We closed form
        is not coded here because the secondary OCR of it is ambiguous.
        Using L/D as a prediction is PREDICTED, and it is outside the measured
        window when We or Re (see ``ryan_range_flags``) is outside the bounds.
        Density ratio and We_j and half-angle must be such that f(theta) > 0
        and the density ratio is positive. half-angle in (0, 180) deg.
    Citation:
        H. M. Ryan, W. E. Anderson, S. Pal and R. J. Santoro, "Atomization
        characteristics of impinging liquid jets", J. Propulsion and Power
        11(1):135-145, 1995. The constant 5.451 and f(theta) are the high-We
        expression attributed to that linear-stability model by Xia, Khezzar,
        Bojanampati and Molki, Int. J. Chemical Engineering, 2019, 9514848, eq. (2).
    """
    if we_j <= 0.0 or rho_gas_over_rho_liquid <= 0.0:
        raise ValueError("we_j and density ratio must be positive")
    if not 0.0 < half_angle_deg < 180.0:
        raise ValueError("half_angle_deg must lie in (0, 180)")
    f_theta = _ryan_f_theta(half_angle_deg, 0.0)
    return 5.451 * (rho_gas_over_rho_liquid ** (-2.0 / 3.0)) * ((we_j * f_theta) ** (-1.0 / 3.0))


def ryan_drop_diameter_over_d(
    we_j: float,
    half_angle_deg: float,
    rho_gas_over_rho_liquid: float,
    phi_deg: float = 0.0,
) -> float:
    """Linear-stability drop diameter for a uniform jet profile, as reduced to Ryan (1995).

    Equation:
        d_D / d_0 = (2.62 / 12**(1/3)) * s**(-1/6) * [We_j * f(theta, phi)]**(-1/3)
        s = rho_gas / rho_liquid
        f = (1 - cos(phi) * cos(theta))**2 / sin(theta)**3
        phi = 0 is the sheet centerline, where f reduces to the breakup-length factor.
        12**(1/3) is approximately 2.289, so 2.62 / 12**(1/3) is approximately 1.144
        (the same reduction is sometimes written 1.14).
    Units:
        We and s dimensionless, angles in degrees. Returned d_D/d_0 dimensionless.
    Validity:
        Same We and Re window as ``ryan_breakup_length_over_d``. Ryan et al. say
        the drop-size prediction agreed in trend but not in magnitude with
        measured drops. Values are PREDICTED. phi in [-180, 180] deg.
    Citation:
        Ryan, Anderson, Pal and Santoro, J. Propulsion and Power 11(1):135-145, 1995.
        Algebraic reduction to the uniform-profile expression quoted above:
        Experiments in Fluids (2015), DOI 10.1007/s00348-015-1917-7, which states
        that the uniform-profile case is the Ryan et al. (1995) expression.
    """
    if we_j <= 0.0 or rho_gas_over_rho_liquid <= 0.0:
        raise ValueError("we_j and density ratio must be positive")
    if not 0.0 < half_angle_deg < 180.0:
        raise ValueError("half_angle_deg must lie in (0, 180)")
    if not -180.0 <= phi_deg <= 180.0:
        raise ValueError("phi_deg must lie in [-180, 180]")
    f_theta = _ryan_f_theta(half_angle_deg, phi_deg)
    pref = 2.62 / (12.0 ** (1.0 / 3.0))
    return pref * (rho_gas_over_rho_liquid ** (-1.0 / 6.0)) * ((we_j * f_theta) ** (-1.0 / 3.0))


def ryan_range_flags(we_j: float, re_d: float | None = None) -> dict[str, Any]:
    """Whether a condition sits in the Ryan et al. (1995) measured window.

    Equation:
        Inside when 350 <= We_j <= 6600 and, if Re is given,
        2.8e3 <= Re_d <= 2.6e4.
    Units:
        We_j and Re_d dimensionless.
    Validity:
        The window is the experimental range in the 1995 abstract, not a
        goodness-of-fit band. Outside it, breakup length and drop size from
        the stability expressions are PREDICTED extrapolations. The paper
        already reports that inside the window the breakup-length theory
        missed the measurements.
    Citation:
        Ryan, Anderson, Pal and Santoro, J. Propulsion and Power 11(1):135-145, 1995.
    """
    if we_j <= 0.0:
        raise ValueError("we_j must be positive")
    we_inside = RYAN_WE_MIN <= we_j <= RYAN_WE_MAX
    if re_d is None:
        re_inside: bool | None = None
    else:
        if re_d <= 0.0:
            raise ValueError("re_d must be positive")
        re_inside = RYAN_RE_MIN <= re_d <= RYAN_RE_MAX
    inside = we_inside and (re_inside is not False)
    return {
        "we_j": we_j,
        "re_d": re_d,
        "we_inside": we_inside,
        "re_inside": re_inside,
        "inside_measured_window": inside,
        "we_min": RYAN_WE_MIN,
        "we_max": RYAN_WE_MAX,
        "re_min": RYAN_RE_MIN,
        "re_max": RYAN_RE_MAX,
        "predicted": not inside,
        "citation": "Ryan et al., J. Propulsion and Power 11(1):135-145, 1995",
    }


# ===========================================================================
# Sweeney (2016)
# ===========================================================================

def sweeney_intact_jet_regime(lb_over_li: float) -> dict[str, Any]:
    """Like-doublet regime from the jet-breakup-length / impingement-distance ratio.

    Equation:
        lb/li < 1: no sheet forms
        lb/li = 1: unsteady flat sheet (jets intermittently break before impact)
        lb/li > 1: a flat sheet forms
        The sheet-length fit in ``sweeney_sheet_breakup`` was made for lb/li >= 1.5.
        Equality with 1 uses a relative tolerance of 1e-6.
    Units:
        ``lb_over_li`` dimensionless. Jet breakup length and impingement
        distance in the same unit.
    Validity:
        Cold-flow water, atmospheric pressure, like doublets. The regime
        statements are from the journal summary of the dissertation campaign.
        Applying them to diesel at chamber pressure is PREDICTED.
    Citation:
        B. A. Sweeney, "Jet Breakup Length to Impingement Distance Ratio for
        Like Doublet Injectors", and the 2016 UAH dissertation
        "Like-Doublet Injectors: The Effects of Varying the Impingement
        Distance and an Analysis of the Primary Atomization Zone".
        Regime split: J. Propulsion and Power 32(6), DOI 10.2514/1.B36137
        (abstract). The lb/li >= 1.5 fit limit is the dissertation condition
        recorded with eqs. (4.2)-(4.4) in the MR-02 correlation notes.
    """
    if lb_over_li <= 0.0:
        raise ValueError("lb_over_li must be positive")
    if math.isclose(lb_over_li, 1.0, rel_tol=1.0e-6, abs_tol=0.0):
        regime = "unsteady_sheet"
    elif lb_over_li < 1.0:
        regime = "no_sheet"
    else:
        regime = "flat_sheet"
    return {
        "lb_over_li": lb_over_li,
        "regime": regime,
        "sheet_forms": regime != "no_sheet",
        "correlation_applicable": lb_over_li >= 1.5,
        "predicted": False,
        "citation": "Sweeney, J. Propulsion and Power 32(6), DOI 10.2514/1.B36137; UAH dissertation 2016",
    }


def sweeney_sheet_breakup(
    u_j_m_s: float,
    d_o_m: float,
    half_angle_deg: float = 30.0,
    rho_kg_m3: float = 846.9,
    sigma_n_m: float = 0.0279,
    nu_m2_s: float | None = None,
) -> dict[str, Any]:
    """Sweeney (2016) like-doublet sheet breakup length and regime.

    Equation:
        We_j = rho_l * u_j**2 * d_o / sigma
        We_j,tp = 455 * (sin theta)**(-2.5)
        ruffled sheet (We_j <= We_j,tp):
            l_s / d_o = 3.47 * We_j**0.22 * (sin theta)**(-0.42)
        fully developed (We_j > We_j,tp):
            l_s / d_o = 51.28 * We_j**(-0.22) * (sin theta)**(-1.52)
        theta is the impingement half-angle.
        The two branches meet at We_j,tp (that is how eq. (4.4) was built).
    Units:
        ``u_j_m_s`` m/s, ``d_o_m`` m, ``half_angle_deg`` degrees,
        ``rho_kg_m3`` kg/m^3, ``sigma_n_m`` N/m, ``nu_m2_s`` m^2/s.
        Returned ``ls_m`` in metres, ``ls_over_d`` dimensionless.
    Validity:
        Cold-flow water at atmospheric pressure, included angles 30, 60 and
        90 deg (half-angles 15, 30 and 45 deg), jet speeds 5, 10, 15 and
        20 m/s, and lb/li >= 1.5. Speed outside [5, 20] m/s, half-angle
        outside {15, 30, 45} deg, or We_j above the Ryan window of 6600
        sets ``inside_stated_range`` false and ``predicted`` true.
        Default rho and sigma are No. 2 diesel from schema.mr02_diesel_props,
        which is already outside the water fit. The dissertation PDF was only
        partly verified when these constants were recorded; they are the
        constants used by injector/breakup.py.
    Citation:
        B. A. Sweeney, UAH PhD dissertation, 2016, eqs. (4.2), (4.3) and (4.4),
        pp. 164-165, as recorded in the MR-02 correlation notes and
        injector/breakup.py. Related paper: J. Propulsion and Power 32(6),
        DOI 10.2514/1.B36137.
    """
    if u_j_m_s <= 0.0 or d_o_m <= 0.0 or rho_kg_m3 <= 0.0 or sigma_n_m <= 0.0:
        raise ValueError("u_j, d_o, rho, and sigma must be positive")
    if not 0.0 < half_angle_deg < 180.0:
        raise ValueError("half_angle_deg must lie in (0, 180)")
    theta = math.radians(half_angle_deg)
    sin_th = math.sin(theta)
    if sin_th <= 0.0:
        raise ValueError("sin(theta) must be positive")
    we = rho_kg_m3 * u_j_m_s ** 2 * d_o_m / sigma_n_m
    we_tp = 455.0 * sin_th ** -2.5
    ls_do_ruffled = 3.47 * we ** 0.22 * sin_th ** -0.42
    ls_do_developed = 51.28 * we ** -0.22 * sin_th ** -1.52
    fully = we > we_tp
    ls_do = ls_do_developed if fully else ls_do_ruffled
    speed_inside = 5.0 <= u_j_m_s <= 20.0
    angle_inside = any(math.isclose(half_angle_deg, a, abs_tol=0.05) for a in (15.0, 30.0, 45.0))
    we_vs_ryan = we <= RYAN_WE_MAX
    inside = speed_inside and angle_inside and we_vs_ryan
    re = None if nu_m2_s is None else u_j_m_s * d_o_m / nu_m2_s
    return {
        "We": we,
        "We_tp": we_tp,
        "Re": re,
        "mode": "fully developed" if fully else "ruffled sheet",
        "ls_over_d_ruffled": ls_do_ruffled,
        "ls_over_d_fully_developed": ls_do_developed,
        "ls_over_d": ls_do,
        "ls_m": ls_do * d_o_m,
        "speed_inside_5_to_20_m_s": speed_inside,
        "angle_inside_tested_set": angle_inside,
        "we_inside_ryan_window": we_vs_ryan,
        "inside_stated_range": inside,
        "predicted": not inside,
        "citation": "Sweeney, UAH dissertation 2016, eqs. (4.2)-(4.4)",
    }


# ===========================================================================
# Lefebvre (1990)
# ===========================================================================

def lefebvre_1990_smd_m(
    t_m: float,
    rho_l_kg_m3: float,
    u_a_m_s: float,
    sigma_n_m: float,
    alr: float,
) -> float:
    """Lefebvre (1990) eq. (10) Sauter mean diameter for prompt sheet atomization.

    Equation:
        SMD = 3 / [1/t + 0.007 * rho_L * U_A**2 / (4 * sigma * (1 + 1/ALR))]
        Obtained by equating the surface-energy rise from a sheet of thickness t
        to drops of diameter D,
            E_L = (sigma * m_L / rho_L) * (6/D - 2/t),
        to C times the air kinetic energy m_A * U_A**2 / 2, then replacing the
        bare ALR factor by 1/(1 + 1/ALR) and setting C' = 0.007.
        The sheet can disintegrate with no air energy only for D > 3 t, which
        is why the leading 3 is present: as U_A -> 0, SMD -> 3 t.
        Ohnesorge number does not appear. Lefebvre calls the missing viscosity
        term conspicuous. Weber number enters only as rho_L * U_A**2 * t / sigma
        inside the aerodynamic term (liquid density, not gas density).
    Units:
        ``t_m`` metres, ``rho_l_kg_m3`` kg/m^3, ``u_a_m_s`` m/s,
        ``sigma_n_m`` N/m, ``alr`` dimensionless mass ratio air/liquid.
        Returned SMD in metres.
    Validity:
        C' = 0.007 was chosen to fit Beck et al. flat-sheet data with air
        impinging at 30 deg, mostly at sheet thickness 102 um.
        Comparison figures use U_A from 32.6 to 59.5 m/s. The paper attributes
        disagreement below about 20 m/s to the wavy-sheet mechanism, so this
        equation is the wrong regime there. Air pressures in the comparison
        are 0.101, 0.305 and 0.507 MPa. The paper says a different impingement
        angle would change C'. ALR below about 2 is where extra air still
        helps a lot; above about 5 it helps much less (qualitative, from the
        text). Outside 32.6 <= U_A <= 59.5 m/s the result is PREDICTED.
        See ``lefebvre_1990_validity``.
    Citation:
        A. H. Lefebvre, "Energy Considerations in Twin-Fluid Atomization",
        ASME paper 90-GT-3, 1990 (Purdue). Text on file as
        injector/sources/lefebvre_1990_90-GT-3.txt. Equation (10) with C' = 0.007.
        The printed OCR of eq. (10) is garbled; the form above is the energy
        balance of eqs. (5)-(9) plus that constant.
    """
    if t_m <= 0.0 or rho_l_kg_m3 <= 0.0 or sigma_n_m <= 0.0 or alr <= 0.0:
        raise ValueError("t, rho, sigma, and ALR must be positive")
    if u_a_m_s < 0.0:
        raise ValueError("u_a_m_s must be non-negative")
    aero = 0.007 * rho_l_kg_m3 * u_a_m_s ** 2 / (4.0 * sigma_n_m * (1.0 + 1.0 / alr))
    return 3.0 / (1.0 / t_m + aero)


def lefebvre_1990_dimensionless(
    t_m: float,
    rho_l_kg_m3: float,
    u_a_m_s: float,
    sigma_n_m: float,
    alr: float,
    mu_l_pa_s: float | None = None,
) -> dict[str, Any]:
    """Weber, Ohnesorge and ALR groups for the Lefebvre (1990) sheet model.

    Equation:
        We_t = rho_L * U_A**2 * t / sigma
        Oh_t = mu_L / sqrt(rho_L * sigma * t)   (omitted from eq. (10))
        ALR = m_air / m_liquid
        Eq. (10) depends on We_t and ALR and does not depend on Oh_t.
    Units:
        SI inputs as in ``lefebvre_1990_smd_m``. Groups dimensionless.
    Validity:
        Same bounds as ``lefebvre_1990_smd_m``. Oh is reported only so a
        caller can see the group the 1990 prompt-atomization model leaves out.
    Citation:
        Lefebvre, ASME 90-GT-3, 1990. Viscosity absence: discussion section
        of that paper ("conspicuous by its absence").
    """
    we_t = rho_l_kg_m3 * u_a_m_s ** 2 * t_m / sigma_n_m
    oh_t = None
    if mu_l_pa_s is not None:
        if mu_l_pa_s <= 0.0:
            raise ValueError("mu_l_pa_s must be positive")
        oh_t = mu_l_pa_s / math.sqrt(rho_l_kg_m3 * sigma_n_m * t_m)
    flags = lefebvre_1990_validity(u_a_m_s)
    return {
        "We_t": we_t,
        "Oh_t": oh_t,
        "ALR": alr,
        "oh_enters_eq10": False,
        **flags,
    }


def lefebvre_1990_validity(u_a_m_s: float) -> dict[str, Any]:
    """Validity flags for Lefebvre (1990) eq. (10) versus atomizing-air speed.

    Equation:
        Fit-comparison window: 32.6 m/s <= U_A <= 59.5 m/s.
        Wavy-sheet warning: U_A < 20 m/s (paper Fig. 9 discussion).
    Units:
        ``u_a_m_s`` in m/s.
    Validity:
        Inside the fit window, ``predicted`` is false. Below 20 m/s the
        paper says the wavy-sheet mechanism intervenes, so eq. (10) is the
        wrong model. Between 20 and 32.6 m/s, and above 59.5 m/s, the result
        is PREDICTED.
    Citation:
        Lefebvre, ASME 90-GT-3, 1990, Figs. 6 and 9 and the accompanying text.
    """
    if u_a_m_s < 0.0:
        raise ValueError("u_a_m_s must be non-negative")
    in_fit = 32.6 <= u_a_m_s <= 59.5
    wavy = u_a_m_s < 20.0
    return {
        "u_a_m_s": u_a_m_s,
        "inside_fit_window_32p6_to_59p5_m_s": in_fit,
        "wavy_sheet_regime_below_20_m_s": wavy,
        "predicted": not in_fit,
        "citation": "Lefebvre, ASME 90-GT-3, 1990",
    }


# ===========================================================================
# Avulapati, Anand and Ravikrishna (ICLASS 2012 / IJMF 2013)
# ===========================================================================

# Liquid-jet speeds of that gas-assisted impinging-sheet campaign, as used
# for the MR-02 comparison. The primary PDF was not re-opened in this session.
AVULAPATI_U_LIQUID_MIN_M_S = 1.8
AVULAPATI_U_LIQUID_MAX_M_S = 7.3
# Critical GLR quoted by later authors of the 2013 paper: above this value,
# liquid properties stop controlling SMD. Not re-digitized from the IJMF figure.
AVULAPATI_CRITICAL_GLR_CITED = 0.05


def avulapati_regime(
    u_liquid_m_s: float,
    glr: float,
    momentum_ratio: float | None = None,
) -> dict[str, Any]:
    """Gas-assisted impinging-sheet regime flags from Avulapati and coauthors.

    Equation:
        GLR = m_gas / m_liquid.
        The 2013 paper reports that SMD becomes constant past a critical GLR
        and a critical momentum ratio. The critical GLR used here is 0.05,
        the value given by authors citing Avulapati and Ravikrishna (IJMF 2013)
        as the point above which liquid properties no longer control SMD.
        No numeric critical momentum ratio is applied: the primary paper's
        threshold was not re-read, so none is invented. If the caller passes
        ``momentum_ratio`` it is echoed and left unflagged.
        Liquid-speed window used for the MR-02 warning: 1.8 to 7.3 m/s.
        MR-02 diesel at 15.76 m/s (D_cfd.md) is above that window. The warning
        is that the campaign is a low-speed liquid regime relative to MR-02,
        so a regime or SMD read across to 15.76 m/s is PREDICTED.
    Units:
        ``u_liquid_m_s`` in m/s. ``glr`` and ``momentum_ratio`` dimensionless.
    Validity:
        Gas jet aimed at the impingement point of two liquid jets (ICLASS 2012
        geometry; IJMF 2013 property survey). Outside the liquid-speed window,
        ``low_speed_regime_warning`` is true when the MR-02 comparison is the
        reason for the call at high speed: the flag name follows the task
        wording. ``outside_liquid_speed_window`` is the unambiguous flag.
        ``predicted`` is true when the speed is outside the window.
    Citation:
        M. M. Avulapati, T. N. C. Anand and R. V. Ravikrishna, "Experimental
        spray characterisation of air-assisted impinging jets", ICLASS 2012.
        M. M. Avulapati and R. V. Ravikrishna, "Experimental studies on
        air-assisted impinging jet atomization", Int. J. Multiphase Flow
        57:88-101, 2013. Critical GLR = 0.05 is a secondary quotation of that
        paper, not a re-read of the figure.
    """
    if u_liquid_m_s <= 0.0 or glr < 0.0:
        raise ValueError("u_liquid_m_s must be positive and glr must be non-negative")
    speed_inside = AVULAPATI_U_LIQUID_MIN_M_S <= u_liquid_m_s <= AVULAPATI_U_LIQUID_MAX_M_S
    above_glr = glr >= AVULAPATI_CRITICAL_GLR_CITED
    if above_glr:
        glr_regime = "smd_plateau_liquid_properties_weak"
    else:
        glr_regime = "below_critical_glr"
    return {
        "u_liquid_m_s": u_liquid_m_s,
        "glr": glr,
        "momentum_ratio": momentum_ratio,
        "critical_glr_cited": AVULAPATI_CRITICAL_GLR_CITED,
        "critical_momentum_ratio": None,
        "above_critical_glr": above_glr,
        "glr_regime": glr_regime,
        "liquid_speed_window_m_s": (AVULAPATI_U_LIQUID_MIN_M_S, AVULAPATI_U_LIQUID_MAX_M_S),
        "outside_liquid_speed_window": not speed_inside,
        "low_speed_regime_warning": not speed_inside,
        "mr02_reference_speed_m_s": 15.76,
        "predicted": not speed_inside,
        "citation": "Avulapati, Anand and Ravikrishna, ICLASS 2012; Avulapati and Ravikrishna, IJMF 57:88-101, 2013",
    }


# ===========================================================================
# Xia, Khezzar, Alshehhi and Hardalupas (2017)
# ===========================================================================

def xia_2017_radial_smd_anchors() -> dict[str, Any]:
    """Reported radial SMD anchors for the Xia et al. (2017) water-air atomizer.

    Equation:
        No regression is given here. The paper's PDA result, as stated in the
        abstract, is an anchor pair:
            centerline minimum SMD = 50 um at air mass flow 13.50 g/min
            outer-spray SMD about 120 um
        SMD increases from the center toward the outer spray.
    Units:
        SMD in metres in this dict (50e-6 m and 120e-6 m). Air flow in g/min
        as reported. Angle is the included impingement angle in degrees.
    Validity:
        Water and air, the impinging-jet atomizer of that paper, included
        angle 90 deg in the campaign described by the abstract. These two
        numbers are not an MR-02 prediction. Interpolating them into a line
        is not a fit from the paper and is not provided.
    Citation:
        Y. Xia, L. Khezzar, M. Alshehhi and Y. Hardalupas, "Droplet size and
        velocity characteristics of water-air impinging jet atomizer",
        Int. J. Multiphase Flow 94:31-43, 2017. Abstract: minimum SMD of
        50 um at Q_m = 13.50 g/min, increasing to about 120 um outward.
    """
    return {
        "smd_center_m": 50.0e-6,
        "smd_outer_m": 120.0e-6,
        "air_mass_flow_at_center_minimum_g_min": 13.50,
        "included_angle_deg": 90.0,
        "fluids": "water-air",
        "trend": "center_finer_than_outer",
        "predicted": False,
        "citation": "Xia, Khezzar, Alshehhi and Hardalupas, Int. J. Multiphase Flow 94:31-43, 2017",
    }


def xia_2017_smd_scaling() -> dict[str, Any]:
    """Qualitative GLR, momentum-ratio and Weber scaling from Xia et al. (2017).

    Equation:
        No coefficients. The abstract states that SMD normalized by the air
        nozzle diameter first decreases with gas-to-liquid mass ratio (GLR)
        and with air-to-liquid momentum ratio (ALMR), then stays almost
        constant. It increases with aerodynamic Weber number; the abstract
        calls that rise an exponential variation but does not print the fit.
        This function therefore returns trend names only.
    Units:
        None. The returned fields are labels.
    Validity:
        The water-air impinging atomizer of Xia et al. (2017). Do not use the
        labels as a numeric SMD for MR-02. A numeric evaluation would be
        PREDICTED and is intentionally not returned.
    Citation:
        Xia, Khezzar, Alshehhi and Hardalupas, Int. J. Multiphase Flow
        94:31-43, 2017, abstract.
    """
    return {
        "smd_vs_glr": "decreases_then_plateaus",
        "smd_vs_almr": "decreases_then_plateaus",
        "smd_vs_aerodynamic_weber": "increases",
        "exponential_coefficients_published_here": False,
        "predicted": False,
        "citation": "Xia et al., Int. J. Multiphase Flow 94:31-43, 2017",
    }


# ===========================================================================
# Watson (1964)
# ===========================================================================

def watson_radial_film(
    r_m: float,
    d_jet_m: float,
    u_jet_m_s: float,
    nu_m2_s: float,
) -> dict[str, float]:
    """Developing radial film thickness on a flat plate, Watson (1964) with a Blasius estimate.

    Equation:
        Q = (pi/4) * d**2 * u_jet
        Re_d = u_jet * d / nu
        h_inv(r) = d**2 / (8 * r)          # inviscid continuity, equal to a**2 / (2 r)
        r_0 = 0.183 * d * Re_d**(1/3)
            This is the rounded form of Watson's radius where the boundary
            layer reaches the free surface. With a = d/2 and Re = Q / (nu * a),
            r_v = 0.315 * a * Re**(1/3) equals 0.1831 * d * Re_d**(1/3).
        Developing-film estimate used by this CFD package (not Watson's
        far-field similarity profile):
            h(r) = d**2 / (8 * r) + 0.56 * sqrt(nu * r / u_jet)
            u_mean(r) = Q / (2 * pi * r * h(r))
        The 0.56 coefficient is the package Blasius displacement estimate
        already compared with the splash-plate VOF film. It is smaller than
        the flat-plate value 1.72 because only the displacement that thickens
        the film is added.
    Units:
        ``r_m`` and ``d_jet_m`` in metres, ``u_jet_m_s`` in m/s, ``nu_m2_s`` in m^2/s.
        Thicknesses in metres, ``u_watson_dev_m_s`` in m/s, ``r_0_m`` in metres.
    Validity:
        Smooth laminar radial film on a horizontal plate, before a hydraulic
        jump. Gravity does not enter this thickness estimate. The splash-plate
        VOF runs use g = 0, so the thickness comparison is the relevant Watson
        result and the jump radius is not (see ``watson_hydraulic_jump_radius``).
        r, d, u and nu must be positive. The 0.56 term is an estimate; the
        inviscid part and r_0 follow Watson.
    Citation:
        E. J. Watson, "The radial spread of a liquid jet over a horizontal
        plane", J. Fluid Mech. 20:481-499, 1964.
        Same developing-film estimate as ``cfd.correlations.watson_radial_film``.
    """
    if r_m <= 0.0 or d_jet_m <= 0.0 or u_jet_m_s <= 0.0 or nu_m2_s <= 0.0:
        raise ValueError("r, d, u, and nu must be positive")
    q = 0.25 * math.pi * (d_jet_m ** 2) * u_jet_m_s
    re_d = u_jet_m_s * d_jet_m / nu_m2_s
    h_inv = (d_jet_m ** 2) / (8.0 * r_m)
    r_0 = 0.183 * d_jet_m * (re_d ** (1.0 / 3.0))
    h_dev = h_inv + 0.56 * math.sqrt(nu_m2_s * r_m / u_jet_m_s)
    u_dev = q / (2.0 * math.pi * r_m * h_dev)
    return {
        "r_m": r_m,
        "re_d": re_d,
        "r_0_m": r_0,
        "h_inviscid_m": h_inv,
        "h_watson_dev_m": h_dev,
        "u_watson_dev_m_s": u_dev,
    }


def watson_boundary_layer_merge_radius_m(a_m: float, re_watson: float) -> float:
    """Radius where Watson's laminar boundary layer reaches the free surface.

    Equation:
        r_v = 0.315 * a * Re**(1/3)
        Re = Q / (nu * a), a = jet radius, Q = volume flow.
    Units:
        ``a_m`` metres, ``re_watson`` dimensionless. Returned radius in metres.
    Validity:
        Laminar radial film, Watson's Karman-Pohlhausen match. Re must be
        positive. Equivalent package form r_0 = 0.183 * d * Re_d**(1/3)
        agrees to about 0.05% (0.315 * 0.5 * (pi/2)**(1/3) = 0.183085).
    Citation:
        Watson, J. Fluid Mech. 20:481-499, 1964, as quoted by Bush, Aristoff
        and Hosoi (the coefficient 0.315 on Re = Q/(nu*a)).
    """
    if a_m <= 0.0 or re_watson <= 0.0:
        raise ValueError("a_m and re_watson must be positive")
    return 0.315 * a_m * (re_watson ** (1.0 / 3.0))


def watson_hydraulic_jump_radius(
    a_m: float,
    u_jet_m_s: float,
    nu_m2_s: float,
    h_downstream_m: float,
    g_m_s2: float = 9.80665,
) -> dict[str, Any]:
    """Solve Watson's laminar circular hydraulic-jump radius.

    Equation:
        Q = pi * a**2 * u_jet,  Re = Q / (nu * a),  r_v = 0.315 * a * Re**(1/3).
        Momentum balance at the jump (Watson 1964, without the later
        surface-tension Bond correction):
            R_j * g * H**2 * a**2 / Q**2 + a**2 / (2 * pi**2 * R_j * H) = RHS
        Blasius region R_j < r_v:
            RHS = 0.10132 - 0.1297 * (R_j/a)**(3/2) * Re**(-1/2)
        Fully viscous region R_j > r_v:
            RHS = 1 / [0.01676 * (R_j/a)**3 * Re**(-1) + 0.1826]
        The root, if any, is bracketed inside one of those two regions.
        Bush, Aristoff and Hosoi multiply the hydrostatic term by (1 + 2/Bo).
        That factor is their addition and is not included.
    Units:
        ``a_m`` and ``h_downstream_m`` in metres, ``u_jet_m_s`` in m/s,
        ``nu_m2_s`` in m^2/s, ``g_m_s2`` in m/s^2. ``r_j_m`` in metres.
    Validity:
        Laminar jump on a horizontal plate with a finite downstream depth H
        and g > 0. If g <= 0 or H <= 0 the jump is not applicable (the MR-02
        splash-plate VOF cases set g = 0). If the residual does not change
        sign in either Watson region, ``applicable`` is false and no radius
        is invented. A solved radius is the Watson prediction for those
        inputs; it is not validated against the zero-gravity CFD film.
    Citation:
        E. J. Watson, J. Fluid Mech. 20:481-499, 1964. Coefficients 0.10132,
        0.1297, 0.01676 and 0.1826 as printed for Watson's two branches by
        Bush, Aristoff and Hosoi, J. Fluid Mech. (their eqs. 2.10 and 2.11
        with the Bond factor removed, which they identify as Watson's result).
    """
    if a_m <= 0.0 or u_jet_m_s <= 0.0 or nu_m2_s <= 0.0:
        raise ValueError("a, u, and nu must be positive")
    q = math.pi * a_m ** 2 * u_jet_m_s
    re = q / (nu_m2_s * a_m)
    r_v = watson_boundary_layer_merge_radius_m(a_m, re)
    base = {
        "q_m3_s": q,
        "re_watson": re,
        "r_v_m": r_v,
        "r_j_m": None,
        "branch": None,
        "applicable": False,
        "reason": "",
        "citation": "Watson, J. Fluid Mech. 20:481-499, 1964",
    }
    if g_m_s2 <= 0.0 or h_downstream_m <= 0.0:
        base["reason"] = "Watson jump radius needs g > 0 and a finite downstream depth H"
        return base

    def lhs(rj: float) -> float:
        return (
            rj * g_m_s2 * h_downstream_m ** 2 * a_m ** 2 / q ** 2
            + a_m ** 2 / (2.0 * math.pi ** 2 * rj * h_downstream_m)
        )

    def rhs(rj: float, branch: str) -> float:
        ratio = rj / a_m
        if branch == "blasius":
            return 0.10132 - 0.1297 * (ratio ** 1.5) * (re ** -0.5)
        return 1.0 / (0.01676 * (ratio ** 3) / re + 0.1826)

    # Blasius RHS stays non-negative only up to this radius.
    # 0.10132 = 0.1297 * (rj/a)**1.5 / sqrt(Re)
    cap_ratio = (0.10132 / 0.1297 * math.sqrt(re)) ** (2.0 / 3.0)
    r_blasius_cap = min(r_v * 0.999, cap_ratio * a_m * 0.999)

    def try_branch(branch: str, lo: float, hi: float) -> float | None:
        if not (hi > lo > 0.0):
            return None
        grid = np.linspace(lo, hi, 80)

        def residual(rj: float) -> float:
            return lhs(rj) - rhs(rj, branch)

        vals = [float(residual(float(x))) for x in grid]
        for v0, v1, x0, x1 in zip(vals[:-1], vals[1:], grid[:-1], grid[1:]):
            if v0 == 0.0:
                return float(x0)
            if v0 * v1 < 0.0:
                return float(brentq(residual, float(x0), float(x1)))
        return None

    r_j = try_branch("similarity", r_v * 1.001, max(r_v * 80.0, 50.0 * a_m))
    branch = "similarity"
    if r_j is None:
        r_j = try_branch("blasius", max(a_m * 1.01, r_v * 1.0e-3), r_blasius_cap)
        branch = "blasius"
    if r_j is None:
        base["reason"] = "no sign change of the Watson residual in either branch"
        return base
    base.update({
        "r_j_m": r_j,
        "branch": branch,
        "applicable": True,
        "reason": "root of Watson's laminar jump balance",
        "predicted": True,
    })
    return base


# ===========================================================================
# Bajura and Jones (1976)
# ===========================================================================

def bajura_jones_recovery_dp_pa(
    rho_kg_m3: float,
    u_up_m_s: float,
    u_down_m_s: float,
    beta: float,
    f_darcy: float = 0.0,
    length_m: float = 0.0,
    hydraulic_diameter_m: float = 1.0,
) -> float:
    """Static-pressure change along a dividing header from the Bajura momentum balance.

    Equation:
        Frictionless part, integrated from the dividing-header momentum balance:
            Δp = rho * (2 - beta) / 2 * (U_up**2 - U_down**2)
        beta is the fraction of the local header velocity still carried as
        axial momentum by fluid that turns into a lateral.
        beta = 1 recovers Bernoulli, Δp = rho/2 * (U_up**2 - U_down**2).
        beta = 0 is the limit of no axial momentum leaving in the lateral,
        Δp = rho * (U_up**2 - U_down**2).
        An optional lumped Darcy loss is then subtracted:
            Δp_friction = rho * f_darcy * (L / D_h) * U_mean**2 / 2
            U_mean = (U_up + U_down) / 2
        Bajura and Jones keep beta as an empirical coefficient of the model.
        This function does not assign a fitted beta.
    Units:
        Density kg/m^3, velocities m/s, length and diameter metres,
        f_darcy and beta dimensionless. Returned Δp in pascals (downstream
        minus upstream; positive means pressure recovery).
    Validity:
        Incompressible dividing manifold. beta must lie in [0, 2) so the
        recovery factor (2 - beta) stays positive. A numeric beta other than
        the two analytic limits is a caller choice, not a Bajura fit, and a
        flow split computed from it is PREDICTED. f_darcy = 0 leaves the
        pure momentum result.
    Citation:
        R. A. Bajura and E. H. Jones, "Flow distribution manifolds",
        Trans. ASME J. Fluids Engineering 98:654-665, 1976. The integrated
        limits above are the inviscid readings of their dividing-header
        momentum balance (pressure rises in the flow direction when branching
        recovery beats friction).
    """
    if rho_kg_m3 <= 0.0:
        raise ValueError("rho must be positive")
    if u_up_m_s < 0.0 or u_down_m_s < 0.0:
        raise ValueError("velocities must be non-negative")
    if not 0.0 <= beta < 2.0:
        raise ValueError("beta must lie in [0, 2)")
    if f_darcy < 0.0 or length_m < 0.0 or hydraulic_diameter_m <= 0.0:
        raise ValueError("friction inputs are out of range")
    dp = rho_kg_m3 * (2.0 - beta) / 2.0 * (u_up_m_s ** 2 - u_down_m_s ** 2)
    u_mean = 0.5 * (u_up_m_s + u_down_m_s)
    dp_friction = rho_kg_m3 * f_darcy * (length_m / hydraulic_diameter_m) * u_mean ** 2 / 2.0
    return dp - dp_friction


def bajura_jones_maldistribution_parameter(
    header_dynamic_pressure_pa: float,
    lateral_pressure_drop_pa: float,
) -> float:
    """Dividing-manifold maldistribution parameter, header dynamic pressure over lateral drop.

    Equation:
        Pi = (rho * U_header_inlet**2 / 2) / Δp_lateral
        Bajura and Jones show that header pressure recovery, of order the
        inlet dynamic pressure, competes with the resistance of the laterals.
        Pi << 1: laterals dominate and the port split stays near uniform.
        Pi of order 0.1 to 1: a measurable bias toward the dead end.
        Pi is an indicator of that bias. It is not a calibrated prediction
        of (q_max - q_min) / q_mean.
    Units:
        Both pressures in pascals. Returned Pi dimensionless.
    Validity:
        Dividing (not combining) manifold, lateral drop positive. Using Pi
        as a percent maldistribution is PREDICTED; the benchmark labels that
        comparison as an indicator.
    Citation:
        Bajura and Jones, Trans. ASME J. Fluids Eng. 98:654-665, 1976.
        The dimensionless competition between header dynamic pressure and
        lateral resistance is the parameter their manifold model isolates.
    """
    if header_dynamic_pressure_pa < 0.0 or lateral_pressure_drop_pa <= 0.0:
        raise ValueError("header dynamic pressure must be >= 0 and lateral drop must be > 0")
    return header_dynamic_pressure_pa / lateral_pressure_drop_pa


def bajura_dead_end_bias_expected(recovery_exceeds_friction: bool) -> str:
    """Direction of port bias in a dividing manifold when recovery wins.

    Equation:
        If header pressure rises toward the closed end, downstream laterals
        see a larger driving pressure and take more flow.
    Units:
        Boolean input. Returned label is ``downstream_richer`` or ``not_asserted``.
    Validity:
        Dividing header with a dead end. Combining manifolds reverse the bias
        and are not covered. The label is a direction, not a percent.
    Citation:
        Bajura and Jones, Trans. ASME J. Fluids Eng. 98:654-665, 1976.
    """
    if recovery_exceeds_friction:
        return "downstream_richer"
    return "not_asserted"


# ===========================================================================
# Rupe (1953)
# ===========================================================================

def rupe_criterion_parameter(
    rho1: float,
    v1: float,
    d1: float,
    rho2: float,
    v2: float,
    d2: float,
) -> float:
    """Rupe uniformity parameter (velocity-head ratio times diameter ratio).

    Equation:
        R = (rho_1 * v_1**2 * d_1) / (rho_2 * v_2**2 * d_2)
        The most uniform mixture-ratio distribution for a pair of impinging
        streams is at R = 1.
        Because stream momentum M = (rho v**2) * area and area scales as d**2,
        R = 1 is the same statement as M_1/M_2 = d_1/d_2.
    Units:
        Density, velocity and diameter in any consistent units. Returned R
        dimensionless.
    Validity:
        Liquid/liquid unlike pair, circular orifices. Rupe's own maximum
        mixing factors near this optimum were typically 75 to 85 on a 0-100
        scale. Diameter ratios in the supporting momentum statement are about
        1 to 3. A gas/liquid pair such as MR-02 diesel against GOX is outside
        that basis; the number is then PREDICTED. See ``rupe_applicability``.
    Citation:
        J. H. Rupe, "The Liquid-Phase Mixing of a Pair of Impinging Streams",
        JPL Progress Report 20-195, 1953. The R = 1 statement is the form
        quoted from Rupe by JPL Memorandum 30-5 (NTRS 20150018528): the
        product of the velocity-head ratio and the diameter ratio is unity.
    """
    if min(rho1, v1, d1, rho2, v2, d2) <= 0.0:
        raise ValueError("densities, velocities, and diameters must be positive")
    return (rho1 * v1 ** 2 * d1) / (rho2 * v2 ** 2 * d2)


def rupe_optimum_momentum_ratio(d1: float, d2: float) -> float:
    """Momentum ratio M1/M2 that satisfies the Rupe criterion.

    Equation:
        (M_1 / M_2)_opt = d_1 / d_2
        Follows from (rho v**2 d)_1 / (rho v**2 d)_2 = 1 together with
        M proportional to rho v**2 d**2.
    Units:
        Diameters in the same unit. Returned ratio dimensionless.
    Validity:
        Rupe, for stream diameter ratios between about 1 and about 3.
        Outside that diameter-ratio window the equality is PREDICTED.
    Citation:
        Rupe, JPL Progress Report 20-195, 1953, as reduced in JPL
        Memorandum 30-5 (NTRS 20150018528).
    """
    if d1 <= 0.0 or d2 <= 0.0:
        raise ValueError("diameters must be positive")
    return d1 / d2


def rupe_applicability(diameter_ratio: float, liquid_liquid: bool) -> dict[str, Any]:
    """Flags for whether the Rupe optimum statement is inside its stated basis.

    Equation:
        Diameter-ratio window used with the momentum form: about 1 to 3.
        Liquid/liquid unlike impingement is required for the 1953 basis.
    Units:
        ``diameter_ratio`` dimensionless (larger/smaller or as supplied;
        the window test uses the value as given and also accepts its reciprocal
        if that falls in [1, 3]).
    Validity:
        See ``rupe_criterion_parameter``. ``predicted`` is true when the
        call is outside the liquid/liquid basis or outside the diameter window.
    Citation:
        Rupe, JPL Progress Report 20-195, 1953; diameter-ratio remark in
        JPL Memorandum 30-5.
    """
    if diameter_ratio <= 0.0:
        raise ValueError("diameter_ratio must be positive")
    ratio = diameter_ratio if diameter_ratio >= 1.0 else 1.0 / diameter_ratio
    diam_ok = 1.0 <= ratio <= 3.0
    inside = bool(liquid_liquid) and diam_ok
    return {
        "diameter_ratio_ge_1": ratio,
        "diameter_window_ok": diam_ok,
        "liquid_liquid": liquid_liquid,
        "inside_basis": inside,
        "predicted": not inside,
        "typical_max_Em_percent": (75.0, 85.0),
        "citation": "Rupe, JPL Progress Report 20-195, 1953",
    }


def oxidizer_mass_fraction_from_mixture_ratio(mixture_ratio: float) -> float:
    """Convert oxidizer/fuel mass ratio to oxidizer mass fraction.

    Equation:
        phi = MR / (1 + MR),  MR = m_ox / m_fuel
    Units:
        ``mixture_ratio`` dimensionless. Returned mass fraction dimensionless in (0, 1).
    Validity:
        MR > 0. This is a definition, not a Rupe correlation.
    Citation:
        Definition consistent with the mass-fraction form of Rupe's mixing
        factor (Rupe, JPL Progress Report 20-195, 1953).
    """
    if mixture_ratio <= 0.0:
        raise ValueError("mixture_ratio must be positive")
    return mixture_ratio / (1.0 + mixture_ratio)


def rupe_mixing_efficiency_percent(
    sample_masses: Sequence[float],
    oxidizer_mass_fractions: Sequence[float],
    injected_oxidizer_mass_fraction: float,
) -> float:
    """Rupe mixing factor E_m on a 0 to 100 scale.

    Equation:
        E_m = 100 * [1 - sum_{r < R} (m/m_t) * (R - r) / R
                       - sum_{r > R} (m/m_t) * (r - R) / (1 - R)]
        R is the injected oxidizer mass fraction. r is the local oxidizer
        mass fraction. Samples with r = R add nothing.
        A uniform spray scores 100. A fully segregated spray (cups of pure
        oxidizer and pure fuel, with the injected mass fraction R) scores 0.
        The rich-side denominator is (1 - R), the oxidizer-lean complement.
        Written on mixture ratio instead of mass fraction, that denominator
        is easy to mis-transcribe; mass fraction is the form that scores
        both limits correctly.
    Units:
        Masses in one common unit, fractions dimensionless. Returned E_m
        in percent, nominally 0 to 100.
    Validity:
        Cold-flow collection of an unlike impinging pair, which is how Rupe
        defined the factor. R must lie in (0, 1). Local fractions must lie
        in [0, 1]. Masses must be positive. Rupe's measured maxima near the
        dynamic optimum were typically 75 to 85. There is no CFD mixture
        pattern in the MR-02 milestone JSON, so an E_m for MR-02 is not
        evaluated by the benchmark.
    Citation:
        J. H. Rupe, JPL Progress Report 20-195, 1953. The summed, mass-weighted
        departure from the injected mixture is Rupe's definition. The (1 - R)
        rich-side weight is the form that later injector papers (Hoehn and
        followers; the structure of Won et al., J. Propulsion and Power, 2002,
        eq. 1) use so that a segregated spray scores zero. Rupe's own typical
        maxima of 75 to 85 are from that body of cold-flow results.
    """
    if not 0.0 < injected_oxidizer_mass_fraction < 1.0:
        raise ValueError("injected oxidizer mass fraction must lie in (0, 1)")
    if len(sample_masses) == 0 or len(sample_masses) != len(oxidizer_mass_fractions):
        raise ValueError("masses and fractions must be the same non-empty length")
    masses = [float(m) for m in sample_masses]
    fracs = [float(r) for r in oxidizer_mass_fractions]
    if any(m <= 0.0 for m in masses):
        raise ValueError("sample masses must be positive")
    if any(r < 0.0 or r > 1.0 for r in fracs):
        raise ValueError("local mass fractions must lie in [0, 1]")
    total = math.fsum(masses)
    rest = 1.0 - injected_oxidizer_mass_fraction
    deviation = 0.0
    for mass, frac in zip(masses, fracs):
        weight = mass / total
        if frac < injected_oxidizer_mass_fraction:
            deviation += weight * (injected_oxidizer_mass_fraction - frac) / injected_oxidizer_mass_fraction
        elif frac > injected_oxidizer_mass_fraction:
            deviation += weight * (frac - injected_oxidizer_mass_fraction) / rest
    return 100.0 * (1.0 - deviation)
