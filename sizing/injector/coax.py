"""Coaxial shear element sizing for MR-02 diesel/GOX. PREDICTED. Derivations in D_injector.md."""
from __future__ import annotations
import math
import orifice as o
import options as op
import drills as dr
from scipy.optimize import brentq

IN = dr.IN

def annulus_area(d_outer, d_inner):
    return math.pi / 4 * (d_outer ** 2 - d_inner ** 2)

def gap(d_outer, d_inner):
    return (d_outer - d_inner) / 2

def liquid_post(d_post, n, cd, mdot=op.MDOT_F):
    return op.diesel_side(d_post, n, cd, mdot)

def gas_annulus(d_outer, d_inner, n, cd, pc, mdot=op.MDOT_O):
    A = n * annulus_area(d_outer, d_inner)
    g = o.gas_orifice(mdot, cd, A, pc)
    g["Pc"] = pc
    g["A"] = A
    g["mf_thrust"] = g["momentum_flux"] + (g["Pe"] - pc)
    return g

def outer_for_J(J, d_inner, wall, n, cd_g, pc, dp_liq):
    """Outer diameter of annulus giving gas exit momentum flux / liquid momentum flux = J."""
    d_in_ann = d_inner + 2 * wall
    target = J * o.liquid_momentum_flux(dp_liq)
    f = lambda do: gas_annulus(do, d_in_ann, n, cd_g, pc)["momentum_flux"] - target
    lo = d_in_ann + 0.02e-3
    hi = d_in_ann + 30e-3
    if f(lo) < 0:
        return None
    return brentq(f, lo, hi)
