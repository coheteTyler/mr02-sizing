"""Orifice laws for the MR-02 injector study. SI units. Derivations: D_injector.md."""
from __future__ import annotations
import math
from scipy.optimize import brentq

# GOX, from Tenkara GG_hardware_definition.yaml
GAMMA_GOX = 1.395
R_GOX = 259.84          # J/(kg K)
T_GOX = 293.15          # K, ASSUMED supply temperature

def hole_area(d_m: float, n: int = 1) -> float:
    return n * math.pi / 4 * d_m ** 2

# ------------------------------------------------------------------ liquid
def liquid_dp(mdot: float, cd: float, area_geom: float, rho: float) -> float:
    """dP = (mdot / (Cd A))^2 / (2 rho). Incompressible, steady, Cd lumps vena contracta and losses."""
    return (mdot / (cd * area_geom)) ** 2 / (2 * rho)

def liquid_velocity_vena(dp: float, rho: float) -> float:
    """Velocity at the vena contracta from Bernoulli: u = sqrt(2 dP / rho). Cd enters through area, not u."""
    return math.sqrt(2 * dp / rho)

def liquid_momentum_flux(dp: float) -> float:
    """rho u^2 = 2 dP at the vena contracta, exactly, for an incompressible liquid."""
    return 2 * dp

# ------------------------------------------------------------------ gas
def critical_ratio(gam: float = GAMMA_GOX) -> float:
    """Pc/P0 at which the throat reaches Mach 1."""
    return (2 / (gam + 1)) ** (gam / (gam - 1))

def gas_mass_flux(P0: float, Pb: float, T0: float = T_GOX, gam: float = GAMMA_GOX, R: float = R_GOX) -> float:
    """Ideal isentropic mass flux through an orifice, kg/(s m2), with exit static pressure = Pb if unchoked,
    = P* if choked. Multiply by Cd A for mass flow."""
    rc = critical_ratio(gam)
    if Pb >= P0:
        return 0.0          # no forward flow if back pressure is at or above supply pressure
    r = max(Pb / P0, rc)
    return P0 * math.sqrt(2 * gam / ((gam - 1) * R * T0) * (r ** (2 / gam) - r ** ((gam + 1) / gam)))

def gas_choked_mass_flux(P0: float, T0: float = T_GOX, gam: float = GAMMA_GOX, R: float = R_GOX) -> float:
    return P0 * math.sqrt(gam / (R * T0)) * (2 / (gam + 1)) ** ((gam + 1) / (2 * (gam - 1)))

def gas_orifice(mdot: float, cd: float, area_geom: float, pc: float, T0: float = T_GOX,
                gam: float = GAMMA_GOX, R: float = R_GOX) -> dict:
    """Upstream total pressure P0 needed to pass mdot, plus jet exit state.
    Unchoked: exit static pressure = Pc. Choked: exit is sonic at P*, jet underexpands outside the hole."""
    cda = cd * area_geom
    f = lambda p: cda * gas_mass_flux(p, pc, T0, gam, R) - mdot
    hi = pc * 2
    while f(hi) < 0:
        hi *= 2
    P0 = brentq(f, pc * 1.0000001, hi)
    rc = critical_ratio(gam)
    choked = pc / P0 < rc
    r = max(pc / P0, rc)
    Pe = r * P0
    Te = T0 * r ** ((gam - 1) / gam)
    Me = math.sqrt(max(2 / (gam - 1) * (r ** (-(gam - 1) / gam) - 1), 0.0))
    ue = Me * math.sqrt(gam * R * Te)
    rho_e = Pe / (R * Te)
    return dict(P0=P0, dP=P0 - pc, choked=choked, M=Me, u=ue, rho=rho_e, Pe=Pe, Te=Te,
                momentum_flux=rho_e * ue ** 2, rho0=P0 / (R * T0))

def gas_flow_at(P0: float, pc: float, cd: float, area_geom: float, T0: float = T_GOX,
                gam: float = GAMMA_GOX, R: float = R_GOX) -> float:
    return cd * area_geom * gas_mass_flux(P0, pc, T0, gam, R)

def gas_momentum_flux_axial(g: dict, mdot_per_hole: float, area_geom: float, cd: float) -> float:
    """Axial thrust per exit area: rho_e u_e^2 + (Pe - Pc). Equals rho_e u_e^2 when unchoked.
    Used for jet momentum; for a choked underexpanded jet the pressure term adds thrust."""
    return g["momentum_flux"] + (g["Pe"] - g.get("Pc", g["Pe"]))

# ------------------------------------------------------------------ ratios
def stiffness(dp: float, pc: float) -> float:
    return dp / pc

def momentum_flux_ratio(mf_gas: float, mf_liquid: float) -> float:
    return mf_gas / mf_liquid
