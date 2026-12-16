"""Sweep the two-family layout (t31u). Solves r_I (doublet impingement radius) so the element resultant meets the axis at Zf
for a grid of r_ox (GOX hole radius), theta_d, theta_ox, GOX drill, Pc. PREDICTED."""
import math, pickle, sys
import numpy as np
import twofam as T
import orifice as o, options as op, downsize as D, twostage as t, feed as fd
import breakup as B

IN = 0.0254
MDOT = 0.10
OF = D.OF
MO = MDOT * OF / (1 + OF)
MF = MDOT - MO
D_D = T.D_DIESEL
CD = D.CD
DRILLS = [("1/8", 0.125), ("9/64", 9 / 64), ("5/32", 5 / 32), ("11/64", 11 / 64), ("3/16", 3 / 16)]
ZFS = (0.5, 0.625, 0.75, 0.875, 1.0)
HALF_ANGLES = (15, 30, 45)


def diesel_state():
    A = o.hole_area(D_D * IN, 4)
    dp = o.liquid_dp(MF, CD, A, op.RHO_D)
    u = o.liquid_velocity_vena(dp, op.RHO_D)
    Pd = 2 * (MF / 4) * u * math.cos(T.HALF)
    return dict(dP=dp, u=u, Pd=Pd, A=A)


def gox_state(d_in, pc):
    g = D.gox_required_P0(MO, 2, d_in, pc)
    P = t.gox_jet_momentum(MO, g["u"], g["Pe"], pc, d_in * IN, CD, 2)
    return g, P


def supply(inlet):
    r = D.manifold_pressure(MDOT, fd.Line("1 OD x 0.065", 6), inlet)
    return r["P_man"]


def bisect_roots(f, lo, hi, n=45):
    flo = f(lo)
    for _ in range(n):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        same = np.sign(fm) == np.sign(flo)
        lo = np.where(same, mid, lo); flo = np.where(same, fm, flo)
        hi = np.where(same, hi, mid)
    return 0.5 * (lo + hi)


def solve_family(td_deg, tox_deg, d_ox, Pd, Pox, zf, r_ox_grid, ri_grid, **kw):
    td, tox = math.radians(td_deg), math.radians(tox_deg)
    RO, RI = np.meshgrid(r_ox_grid, ri_grid, indexing="ij")
    g = T.geometry(RI, RO, td, tox, d_ox, **kw)
    res = T.momenta_resultant(g, Pd, Pox)
    valid = np.isfinite(res["z_axis"]) & (g["lam"] > 0) & (g["dn"] < 0)
    f = np.where(valid, res["z_axis"] - zf, np.nan)
    lo_i = np.where(np.isfinite(f[:, :-1]) & np.isfinite(f[:, 1:]) & (f[:, :-1] * f[:, 1:] < 0))
    if lo_i[0].size == 0:
        return None
    ro = r_ox_grid[lo_i[0]]
    lo = ri_grid[lo_i[1]]
    hi = ri_grid[lo_i[1] + 1]

    def ff(ri):
        gg = T.geometry(ri, ro, td, tox, d_ox, **kw)
        rr = T.momenta_resultant(gg, Pd, Pox)
        return rr["z_axis"] - zf
    ri = bisect_roots(ff, lo.copy(), hi.copy())
    ok = np.abs(ff(ri)) < 1e-6
    return ro[ok], ri[ok]


def full_rows(td_deg, tox_deg, lab, d_ox, pc, zf, ro, ri, Pd, Pox, ls_in, P0, M, choked, bore_r=T.BORE_R, **kw):
    td, tox = math.radians(td_deg), math.radians(tox_deg)
    g = T.geometry(ri, ro, td, tox, d_ox, **kw)
    res = T.momenta_resultant(g, Pd, Pox)
    w = T.webs(g, ro, tox, d_ox, bore_r=bore_r)
    gap = T.gox_edge_gap(g, d_ox)
    out = []
    for k in range(len(ro)):
        gk = {key: (val[k] if hasattr(val, "__len__") and np.ndim(val) > 0 else val) for key, val in g.items()}
        out.append(dict(
            pc=pc / 1e5, zf=zf, td=td_deg, tox=tox_deg, drill=lab, d_ox=d_ox, r_ox=float(ro[k]), r_i=float(ri[k]),
            r_in=float(g["r_in"][k]), r_out=float(g["r_out"][k]), z_i=float(g["z_i"][k]), a1=math.degrees(g["a1"][k]), a2=math.degrees(g["a2"][k]),
            L1_d=float(g["L1"][k] / T.D_DIESEL), L2_d=float(g["L2"][k] / T.D_DIESEL),
            C=(float(g["C"][k][0]), float(g["C"][k][1])), s=float(g["s"][k]), frac=float(g["s"][k] / ls_in),
            alpha=math.degrees(math.acos(min(1.0, abs(math.sin(tox - td))))),
            angle=float(res["angle"][k]), margin=float(res["margin"][k]), margin_frac=float(res["margin"][k] / (Pd * math.sin(td) + Pox * math.sin(tox))),
            web_gox_outer=float(w["gox_to_outer"][k]), web_gox_wall=float(w["gox_to_wall"][k]), web_outer_wall=float(w["outer_to_wall"][k]),
            web_inner_opp=float(w["inner_to_opposite"][k]), inner_over_axis=float(w["inner_over_axis"][k]),
            gap=float(gap[k]), Pd=Pd, Pox=Pox, P0=P0, M=M, choked=choked, gk=gk, res_z=float(res["z_axis"][k]),
        ))
    return out


def run(pc, ri_grid=np.linspace(0.02, 0.60, 581), r_ox_grid=np.arange(0.30, 0.6501, 0.0025), bore_r=T.BORE_R, drills=None, **kw):
    ds = diesel_state()
    ls_in = B.sheet_breakup(ds["u"], D_D * IN)["ls"] / IN
    rows = []
    for lab, d_ox in (drills or DRILLS):
        g0, Pox = gox_state(d_ox, pc)
        for td in range(-15, 46, 5):
            for tox in range(10, 61, 5):
                for zf in ZFS:
                    sol = solve_family(td, tox, d_ox, ds["Pd"], Pox, zf, r_ox_grid, ri_grid, **kw)
                    if sol is None:
                        continue
                    ro, ri = sol
                    rows += full_rows(td, tox, lab, d_ox, pc, zf, ro, ri, ds["Pd"], Pox, ls_in, g0["P0"], g0["M"], g0["choked"], bore_r=bore_r, **kw)
    return rows, ls_in


if __name__ == "__main__":
    pc = float(sys.argv[1])
    rows, ls_in = run(pc)
    pickle.dump(dict(rows=rows, ls_in=ls_in), open("twofam_pc%d.pkl" % round(pc / 1e5), "wb"))
    print("pc", pc / 1e5, "roots", len(rows), "ls mm %.2f" % (ls_in * 25.4))
