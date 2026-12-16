"""Two-stage geometry at the downsized design point. Parameterised by Zf, aim mode, diesel drill, chamber bore. PREDICTED."""
from __future__ import annotations
import math, sys
import numpy as np
import twostage as t
import downsize as D
import orifice as o, options as op, drills as dr, feed as fd

# ---------------- design point (baseline O/F 0.282)
MDOT = 0.10
OF = D.OF
MDOT_O = MDOT * OF / (1 + OF)
MDOT_F = MDOT - MDOT_O
PC = 4e5
DIESEL_DRILL = ("#75", 0.0210)       # chosen below
GOX_ONE = ("#37", 0.1040)            # 3 holes
GOX_TWO = ("#49", 0.0730)            # 6 holes


def set_geometry(d_diesel_in, bore_in=1.25, rc=None):
    t.D_DIESEL = d_diesel_in * t.IN
    t.L_FREE = 5.0 * t.D_DIESEL
    t.BORE_R = bore_in * t.IN / 2
    if rc is not None:
        t.RC = rc
        t.Element.rc = rc


def momenta(diesel=DIESEL_DRILL, gox_one=GOX_ONE, gox_two=GOX_TWO, pc=PC, mf=MDOT_F, mo=MDOT_O):
    dd = diesel[1] * dr.IN
    dpf = o.liquid_dp(mf, D.CD, o.hole_area(dd, 6), op.RHO_D)
    uf = o.liquid_velocity_vena(dpf, op.RHO_D)
    Pd = t.diesel_momentum(mf, uf)
    out = dict(dpf=dpf, uf=uf, Pd=Pd)
    for key, (lab, d), n in (("one", gox_one, 3), ("two", gox_two, 6)):
        g = D.gox_required_P0(mo, n, d, pc)
        out["Pg_" + key] = t.gox_jet_momentum(mo, g["u"], g["Pe"], pc, d * dr.IN, D.CD, n)
        out["g_" + key] = g
    return out


def classify_one(built):
    el, js = built[0]
    j = js[0]
    return "edge-on" if t.j_alpha(j, el) > 85.0 else "face-on"


def sweep(layout, d_gox, Pd, Pg, zfs=(0.5, 0.75, 1.0, 1.25, 1.5), alpha_face_only=False):
    rows = []
    for zf_in in zfs:
        zf = zf_in * t.IN
        sols = t.momentum_solutions(zf, layout, d_gox, Pd, Pg, n_rand=2500) if layout == "two_span" else \
            t.momentum_solutions(zf, layout, d_gox, Pd, Pg)
        feas = [s for s in sols if t.feasible(s[2])]
        # feasible if alpha limit ignored (edge-on allowed)
        feas_noalpha = [s for s in sols if all(v >= -1e-12 for k, v in s[2].items() if k != "alpha")]
        rows.append(dict(zf=zf_in, n_mom=len(sols), feas=feas, feas_noalpha=feas_noalpha, sols=sols))
    return rows
