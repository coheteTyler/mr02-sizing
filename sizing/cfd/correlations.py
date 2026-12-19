"""Prior-art orifice and injector correlations for CFD validation.

References:
- Lichtarowicz, Duggins & Markland (1965), "Discharge coefficients for incompressible
  non-cavitating flow through long orifices", J. Mech. Eng. Sci. 7(2):210-219.
- NASA SP-8089 (1976), "Liquid Rocket Engine Injectors", Fig. 15 p. 43 (square-edged
  short tube flowing full).
"""
from __future__ import annotations

import math
from scipy.optimize import brentq


def lichtarowicz_cd(l_over_d: float, re_d: float) -> float:
    """Lichtarowicz et al. (1965) discharge coefficient for sharp-edged cylindrical orifices.

    Valid for 0.5 <= L/d <= 10 and 10 <= Re_d <= 1e5 (incompressible, non-cavitating,
    flowing full). Uses the standard high-Re asymptote Cd_u(L/d) and finite-Re correction:
        Cd_u = 0.827 - 0.0085 * (L/d)               for 2 <= L/d <= 10
        1 / Cd = 1 / Cd_u + (20 / Re_d) * (1 + 2.25 * (L/d))
                 - (0.005 * (L/d)) / (1 + 7.5 * (log10(Re_d) - 1.91)^2)
    For 0.5 <= L/d < 2, smoothly interpolates the sharp-edged short-tube reattachment
    curve from Lichtarowicz Fig. 5 / SP-8089 Fig. 15 (Cd_u ~ 0.61 at L/d=0, 0.75 at L/d=1,
    0.810 at L/d=2).
    """
    if re_d <= 0:
        raise ValueError("re_d must be positive")
    if l_over_d >= 2.0:
        cd_u = 0.827 - 0.0085 * l_over_d
    elif l_over_d >= 1.0:
        # Linear interpolation between L/d=1 (0.75) and L/d=2 (0.810) per SP-8089 Fig. 15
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


def sp8089_fig15_cd(l_over_d: float) -> float:
    """Digitized NASA SP-8089 Fig. 15 (p. 43) square-edged short tube Cd vs L/d (flowing full)."""
    pts = [(0.0, 0.61), (0.5, 0.68), (1.0, 0.75), (2.0, 0.81), (3.0, 0.82), (4.0, 0.82), (6.0, 0.81), (10.0, 0.78)]
    if l_over_d <= pts[0][0]:
        return pts[0][1]
    if l_over_d >= pts[-1][0]:
        return pts[-1][1]
    for (x0, y0), (x1, y1) in zip(pts[:-1], pts[1:]):
        if x0 <= l_over_d <= x1:
            t = (l_over_d - x0) / (x1 - x0)
            return y0 + t * (y1 - y0)
    return pts[-1][1]


def incompressible_cd(mdot: float, area: float, rho: float, dp: float) -> float:
    """Cd = mdot / (A * sqrt(2 * rho * dP))."""
    if dp <= 0:
        return float("nan")
    return mdot / (area * math.sqrt(2.0 * rho * dp))


def incompressible_dp(mdot: float, cd: float, area: float, rho: float) -> float:
    """dP = (mdot / (Cd * A))^2 / (2 * rho)."""
    return (mdot / (cd * area)) ** 2 / (2.0 * rho)


def gas_ideal_mass_flux(p0: float, pb: float, t0: float, gamma: float, R: float) -> float:
    """Ideal 1D isentropic mass flux G = mdot_ideal / A [kg/(s*m^2)]."""
    if pb >= p0:
        return 0.0
    r_crit = (2.0 / (gamma + 1.0)) ** (gamma / (gamma - 1.0))
    r = max(pb / p0, r_crit)
    return p0 * math.sqrt(
        (2.0 * gamma / ((gamma - 1.0) * R * t0)) * (r ** (2.0 / gamma) - r ** ((gamma + 1.0) / gamma))
    )


def compressible_cd(mdot: float, area: float, p0: float, pb: float, t0: float, gamma: float, R: float) -> float:
    """Compressible orifice discharge coefficient Cd = mdot / (A * G_ideal(P0, Pb, T0))."""
    g_ideal = gas_ideal_mass_flux(p0, pb, t0, gamma, R)
    if g_ideal <= 0:
        return float("nan")
    return mdot / (area * g_ideal)


def solve_gas_p0(mdot: float, cd: float, area: float, pb: float, t0: float, gamma: float, R: float) -> dict[str, float]:
    """Solve upstream total pressure P0 for given gas mass flow, Cd, and back pressure Pb."""
    f = lambda p0: cd * area * gas_ideal_mass_flux(p0, pb, t0, gamma, R) - mdot
    hi = pb * 2.0
    while f(hi) < 0:
        hi *= 2.0
    p0 = brentq(f, pb * 1.000001, hi)
    r_crit = (2.0 / (gamma + 1.0)) ** (gamma / (gamma - 1.0))
    r = max(pb / p0, r_crit)
    pe = r * p0
    te = t0 * (r ** ((gamma - 1.0) / gamma))
    me = math.sqrt(max(2.0 / (gamma - 1.0) * (r ** (-(gamma - 1.0) / gamma) - 1.0), 0.0))
    ue = me * math.sqrt(gamma * R * te)
    return {"P0_pa": p0, "dP_pa": p0 - pb, "M_ideal": me, "u_ideal": ue, "Te_k": te, "Pe_pa": pe}


def taylor_hasson_sheet_mass_fraction(phi_deg: float, half_angle_deg: float) -> float:
    """Inviscid impinging-jet sheet mass fraction within +/- phi_deg of bisector.

    From Taylor (1960) / Hasson & Peck (1964) thickness distribution:
        h(psi) * r / d^2 = (sin(theta)^3) / (4 * (1 - cos(psi) * cos(theta))^2)
    where theta is the impingement half-angle (30 deg for MR-02 60-deg doublet)
    and psi is azimuth in the sheet plane from the bisector.
    Integrates h(psi) from -phi to +phi normalized by integral over [-pi, pi].
    """
    import numpy as np

    th = math.radians(half_angle_deg)
    phi = math.radians(phi_deg)
    psi_all = np.linspace(-math.pi, math.pi, 4001)
    h_all = (math.sin(th) ** 3) / (4.0 * (1.0 - np.cos(psi_all) * math.cos(th)) ** 2)
    total = float(np.trapezoid(h_all, psi_all))
    psi_sub = np.linspace(-phi, phi, 2001)
    h_sub = (math.sin(th) ** 3) / (4.0 * (1.0 - np.cos(psi_sub) * math.cos(th)) ** 2)
    sub = float(np.trapezoid(h_sub, psi_sub))
    return sub / total


def taylor_hasson_half_angle_for_fraction(mass_frac: float, half_angle_deg: float) -> float:
    """Solve sheet half-angle phi [deg] enclosing mass_frac of inviscid sheet mass."""
    return float(
        brentq(
            lambda p: taylor_hasson_sheet_mass_fraction(p, half_angle_deg) - mass_frac,
            0.1,
            179.9,
        )
    )


def watson_radial_film(
    r_m: float,
    d_jet_m: float,
    u_jet_m_s: float,
    nu_m2_s: float,
) -> dict[str, float]:
    """Watson (1964) / Taylor radial liquid film thickness & velocity on a flat splash plate.

    - Inviscid continuity: h_inv(r) = d^2 / (8 * r), u_inv = u_jet.
    - Laminar boundary-layer transition radius (Watson 1964, J. Fluid Mech. 20:481-499):
      r_0 = 0.183 * d * Re_d^(1/3), where Q = (pi/4) * d^2 * u_jet, Re_d = u_jet * d / nu.
    - Developing Blasius estimate: h(r) = d^2 / (8 * r) + 0.56 * sqrt(nu * r / u_jet),
      u_mean(r) = Q / (2 * pi * r * h(r)).
    """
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
