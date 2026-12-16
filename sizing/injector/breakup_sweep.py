"""Apply the t19u constraint: 0 < s_down < ls, and GOX jet edge clear of unmerged diesel jets.
For each GOX drill and Pc, re-solve rc for each (Zf, theta_d, theta_ox); r_ox is then the free placement that
sets s_down. Reports rows. PREDICTED."""
import math, pickle, sys
import numpy as np
from scipy.optimize import brentq
import radial_layout as R, radial_family as F, breakup as B
import downsize_geom as G, downsize as D, drills as dr

IN = R.IN
GOX_DRILLS = [("#45", .0820), ("#42", .0935), ("#40", .0980), ("#38", .1015), ("#37", .1040), ("#36", .1065),
              ("#35", .1100), ("#33", .1130), ("#31", .1200), ("1/8", .1250), ("#30", .1285)]


def gox_state(d_in, pc, mo=G.MDOT_O):
    g = D.gox_required_P0(mo, 3, d_in, pc)
    import twostage as t
    P = t.gox_jet_momentum(mo, g["u"], g["Pe"], pc, d_in * IN, D.CD, 3)
    return g, P


def solve_rox_for_sdown(zf, td, tox, s_target_in, Pd, Pox, d_d, d_ox):
    """Find r_ox such that s_down = s_target, with rc set so the resultant crosses the axis at zf."""
    def s_of(r_ox):
        e = F.solve_rc(zf, td, tox, r_ox, Pd, Pox, d_d=d_d, d_ox=d_ox)
        return None if e is None else e
    def f(r_ox):
        e = s_of(r_ox)
        return np.nan if e is None else e["s_down"] - s_target_in
    grid = np.arange(0.03, 0.45, 0.01)
    vals = [f(x) for x in grid]
    for a, b, fa, fb in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]):
        if np.isfinite(fa) and np.isfinite(fb) and fa * fb <= 0:
            r = brentq(f, a, b, xtol=1e-7)
            return s_of(r), r
    return None, None


if __name__ == "__main__":
    pc = float(sys.argv[1])
    uf = G.momenta(pc=pc)["uf"]
    lb = B.sheet_breakup(uf, 0.021 * IN)
    ls_in = lb["ls"] / IN
    print("ls %.3f mm (%.4f in), We %.0f, mode %s" % (lb["ls"] * 1e3, ls_in, lb["We"], lb["mode"]))
    res = []
    for lab, d_ox in GOX_DRILLS:
        g, Pox = gox_state(d_ox, pc)
        Pd = G.momenta(pc=pc)["Pd"]
        for zf in (0.5, 0.75, 1.0):
            for td in range(30, 71, 5):
                for tox in range(0, 16, 5):
                    for frac in (0.25, 0.5, 0.75):
                        e, r_ox = solve_rox_for_sdown(zf, td, tox, frac * ls_in, Pd, Pox, 0.021, d_ox)
                        if e is None or not e["ok"]:
                            continue
                        dz = R.Design(0.021 * IN, d_ox * IN, e["rc"] * IN, r_ox * IN)
                        cl = B.gox_edge_clearance(dz, math.radians(td), math.radians(tox))
                        e.update(gox=lab, d_ox=d_ox, frac=frac, r_ox_solved=r_ox, Pox=Pox, Pd=Pd,
                                 P0_gox=g["P0"], M_gox=g["M"], edge_gap=min(c["gap"] for c in cl) / IN,
                                 edge=cl, zf=zf)
                        res.append(e)
    pickle.dump(res, open("breakup_sweep_pc%d.pkl" % round(pc / 1e5), "wb"))
    print("rows", len(res), "edge clear", sum(r["edge_gap"] > 0 for r in res))
