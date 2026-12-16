"""MR-02 injector option comparison. Point: 0.40 kg/s, O/F 0.282, Pc 4/5/6 bar, 1.25 in ID chamber.
Baseline diesel density 846.9 kg/m3 (eval/DIESEL_PROPERTIES.md). All outputs PREDICTED."""
from __future__ import annotations
import math
import orifice as o
import drills as dr

MDOT = 0.40
OF = 0.282
MDOT_F = MDOT / (1 + OF)
MDOT_O = MDOT - MDOT_F
RHO_D = 846.9
PCS = (4e5, 5e5, 6e5)
BORE_D = 1.25 * dr.IN
IN = dr.IN

def bar(p): return p / 1e5
def psi(p): return p / 6894.757

def diesel_side(d_m, n, cd, mdot=MDOT_F):
    A = o.hole_area(d_m, n)
    dp = o.liquid_dp(mdot, cd, A, RHO_D)
    return dict(dP=dp, u=o.liquid_velocity_vena(dp, RHO_D), A=A, mf=o.liquid_momentum_flux(dp))

def gox_side(d_m, n, cd, pc, mdot=MDOT_O):
    A = o.hole_area(d_m, n)
    g = o.gas_orifice(mdot, cd, A, pc)
    g["Pc"] = pc
    g["A"] = A
    # axial momentum flux including pressure thrust of an underexpanded jet
    g["mf_thrust"] = g["momentum_flux"] + (g["Pe"] - pc)
    return g

def ideal_d_for_J(J, dP_diesel, pc, n_gox, cd_g, mdot=MDOT_O):
    """Solve GOX hole diameter so that gas momentum flux (rho_e u_e^2) / diesel momentum flux = J.
    Uses exit-plane momentum flux; choked jets also carry pressure thrust (reported separately)."""
    target = J * o.liquid_momentum_flux(dP_diesel)
    def f(d):
        return gox_side(d, n_gox, cd_g, pc)["momentum_flux"] - target
    from scipy.optimize import brentq
    return brentq(f, 0.2e-3, 12e-3)

# ---------------- drop size, NASA SP-8089 eq. (4), like-impinging doublet, 60 deg included angle
def sp8089_like_doublet_D(u_m_s, d_m, pc_over_pj=1.0, kprop=1.0):
    """D_bar = 1.6e5 Vj^-1 (Pc/Pj)^-0.10 dj^0.57 Kprop ; Vj ft/s, dj in, D_bar microns (mass median).
    Pc/Pj = velocity profile parameter (dynamic pressure at jet centre / mean). Taken as 1 (flat profile) unless stated."""
    vj = u_m_s / 0.3048
    dj = d_m / IN
    return 1.6e5 * vj ** -1 * pc_over_pj ** -0.10 * dj ** 0.57 * kprop

def kprop_diesel(nu_40c=2.8e-6, rho=RHO_D, sigma_dyn_cm=27.9):
    """SP-8089 eq. (3): Kprop = [(mu sigma/rho)_prop / (mu sigma/rho)_Shellwax270]^(1/4).
    mu lbm/(ft s), sigma dyn/cm, rho lbm/ft3. Diesel mu from 40 C kinematic viscosity (approx, injection is cooler)."""
    mu = nu_40c * rho                      # Pa s
    mu_e = mu / 1.488164                   # lbm/(ft s)
    rho_e = rho / 16.01846
    ref = 2.69e-3 * 17.0 / 47.7
    return ((mu_e * sigma_dyn_cm / rho_e) / ref) ** 0.25

def weber_liquid(u, d, rho=RHO_D, sigma=0.0279):
    return rho * u * u * d / sigma

def weber_gas(rho_g, du, d, sigma=0.0279):
    return rho_g * du * du * d / sigma
