"""Smallest GOX-crossing distance s_down (fraction of ls) reachable with the GOX jet edge clear of the unmerged
diesel jets, for each (Pc, GOX drill, Zf, theta_d, theta_ox). PREDICTED."""
import math, pickle, sys
import numpy as np
import radial_layout as R, radial_family as F, breakup as B
import downsize_geom as G, breakup_sweep as S

IN = R.IN


def row(zf, td, tox, frac, Pd, Pox, d_ox, ls_in):
    e, r_ox = S.solve_rox_for_sdown(zf, td, tox, frac * ls_in, Pd, Pox, 0.021, d_ox)
    if e is None:
        return None
    dz = R.Design(0.021 * IN, d_ox * IN, e["rc"] * IN, r_ox * IN)
    cl = B.gox_edge_clearance(dz, math.radians(td), math.radians(tox))
    e.update(frac=frac, r_ox_solved=r_ox, edge_gap=min(c["gap"] for c in cl) / IN, edge=cl)
    return e


def good(e):
    return e is not None and e["ok"] and e["edge_gap"] > 0 and e["r_ox_solved"] > 0.0


def min_frac(zf, td, tox, Pd, Pox, d_ox, ls_in, gap_min_in=0.0):
    fs = np.arange(0.05, 1.0, 0.025)
    best = None
    for f in fs:
        e = row(zf, td, tox, f, Pd, Pox, d_ox, ls_in)
        if good(e) and e["edge_gap"] >= gap_min_in:
            best = e
            break
    return best


if __name__ == "__main__":
    pc = float(sys.argv[1])
    Pd = G.momenta(pc=pc)["Pd"]
    uf = G.momenta(pc=pc)["uf"]
    ls_in = B.sheet_breakup(uf, 0.021 * IN)["ls"] / IN
    out = []
    for lab, d_ox in S.GOX_DRILLS:
        if lab not in ("#38", "#37", "#36", "#35", "#33"):
            continue
        g, Pox = S.gox_state(d_ox, pc)
        for zf in (0.5, 0.75, 1.0, 1.25):
            for td in range(30, 71, 5):
                for tox in range(0, 16, 5):
                    e = min_frac(zf, td, tox, Pd, Pox, d_ox, ls_in)
                    if e is None:
                        continue
                    e.update(gox=lab, d_ox=d_ox, zf=zf, Pox=Pox, Pd=Pd, P0_gox=g["P0"])
                    out.append(e)
    pickle.dump(out, open("breakup_limit_pc%d.pkl" % round(pc / 1e5), "wb"))
    print(len(out))
