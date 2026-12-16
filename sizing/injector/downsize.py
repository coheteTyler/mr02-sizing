"""MR-02 downsize: largest flow one SR 700 regulator at 125 psig can supply, and the resized injector. PREDICTED.
Derivations: D_injector.md sections 9-15."""
from __future__ import annotations
import math
import numpy as np
from CoolProp.CoolProp import PropsSI
import feed as fd
import orifice as o
import drills as dr

OF = 0.282
CD = 0.738                      # SP-8089 Fig 15 standard 0.82 (L/d >= 3 assumed), derated 10 %
T_DESIGN = fd.f_to_k(91.3)       # Pittsburgh July mean monthly max, NOAA normals
PSI = fd.PSI
P_ATM = fd.P_ATM

# ---- SR 700 single stage, D range (125 psig static set), digitised from Victor "Regulator Flow Data (SCFH)"
# sources/victor_flow.pdf p.2, rendered at 400 dpi; grid calibrated on the chart gridlines. Reading uncertainty ~ +-2 psi, +-100 SCFH.
# Flow axis is SCFH of free air; oxygen SCFH = 0.95 x air SCFH (Victor correction factor).
SR700_D_2000 = [(0, 125.0), (250, 129.6), (500, 127.8), (750, 126.8), (1000, 125.8), (1250, 124.6), (1500, 123.4),
                (1750, 122.0), (2000, 120.6), (2250, 118.0), (2500, 117.2), (2750, 115.7), (3000, 113.7),
                (3250, 111.7), (3500, 109.3), (3750, 107.1), (4000, 104.5), (4250, 101.7), (4500, 98.7),
                (4750, 95.5), (5000, 92.3), (5250, 88.5), (5500, 84.3), (5750, 79.8), (6000, 74.8),
                (6250, 68.8), (6500, 62.0), (6750, 53.8), (7000, 43.9), (7250, 27.7)]
# 200 psig inlet, dashed curve (low bottle). Dashed, so fewer readable points; ends near 3000 SCFH.
SR700_D_200 = [(0, 129.2), (250, 127.2), (500, 124.0), (750, 121.8), (1250, 115.7), (1750, 108.3),
               (2250, 98.7), (2500, 90.3), (2750, 85.1), (3000, 70.8)]
O2_FACTOR = 0.95
RHO_O2_70F = PropsSI("D", "T", 294.261, "P", 101325.0, "Oxygen")


def o2_kg_s_to_air_scfh(mdot_o):
    scfh_o2 = mdot_o / RHO_O2_70F * 35.3146667 * 3600.0
    return scfh_o2 / O2_FACTOR


def regulator_delivery_psig(mdot_o, inlet="2000"):
    """Delivery pressure (psig) of the SR 700 D range. Returns None if the air-equivalent flow is beyond the digitised curve."""
    curve = SR700_D_2000 if inlet == "2000" else SR700_D_200
    f = o2_kg_s_to_air_scfh(mdot_o)
    fs = [p[0] for p in curve]
    if f > fs[-1]:
        return None
    # the static set point is 125 psig; readings above it at low flow are chart/digitising noise, so cap at 125
    return min(float(np.interp(f, fs, [p[1] for p in curve])), 125.0)


def manifold_pressure(mdot_total, line: fd.Line, inlet="2000", T=T_DESIGN, of=OF):
    """Regulator delivery -> line -> injector manifold. Returns dict or None if outside chart / line cannot pass flow."""
    mdot_o = mdot_total * of / (1 + of)
    psig = regulator_delivery_psig(mdot_o, inlet)
    if psig is None:
        return None
    P_reg = psig * PSI + P_ATM
    r = fd.line_profile(P_reg, line, T, mdot=mdot_o)
    if r["choked"] or r["P_out"] is None:
        return dict(P_reg=P_reg, P_man=None, mdot_o=mdot_o, reg_psig=psig)
    return dict(P_reg=P_reg, P_man=r["P_out"], mdot_o=mdot_o, reg_psig=psig)


def gox_required_P0(mdot_o, n, d_in, pc, T=T_DESIGN, cd=CD):
    return o.gas_orifice(mdot_o, cd, o.hole_area(d_in * dr.IN, n), pc, T)
