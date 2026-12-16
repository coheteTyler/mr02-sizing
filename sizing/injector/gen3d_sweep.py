"""Sweep of the general 3D element (diesel tilt/lean/yaw, impingement radius, crossing distance s_b; GOX hole (rho, psi) solved). PREDICTED. Run: python gen3d_sweep.py [lmax]
Writes gen3d_rows_L<lmax>.pkl with every solved row (feasible flag included)."""
import json, pickle, sys, time, itertools
from multiprocessing import Pool
import numpy as np
import gen3d as G

ZF = 1.0
TDS = (-15, -10, -5, 0, 5)
LAMS = tuple(range(0, 31, 5))  # -lam is the mirror image (y -> -y), identical metrics
CHIS = (0, 15, 30, 45, 60, 75, 90)
RIS = tuple(np.round(np.arange(0.10, 0.341, 0.01), 3))
KEEP = ("r_i", "td", "lam", "chi", "lmax", "psi", "s_b", "rho", "s_over_ls", "tox", "beta", "graze", "tilt_max", "L1_d", "L2_d",
        "web_min", "web_pair_min", "web_wall_min", "gap", "gap_other", "miss", "z_axis", "angle", "plane_az",
        "clear20", "clear30", "clear35", "clear40", "cov20", "cov30", "on20", "on30", "hit30", "gapff30")


SBS = tuple(np.round(np.arange(0.10, 0.501, 0.01), 3))


def outboard_root(dd, sb, Pd, Pox, guesses):
    """Outboard GOX branch only: hole outside both diesel holes (radially), inside the bore."""
    rmin = max(np.hypot(*dd["H1"][:2]), np.hypot(*dd["H2"][:2]))
    for g in guesses:
        sol = G.solve_sb(dd, sb, ZF, Pd, Pox, g)
        if sol is not None and rmin < sol[0] < G.R and abs(sol[1]) < 90:
            return sol
    return None


def job(args):
    td, lam, chi, r_i, lmax = args
    Pd, Pox, ls = G.loads(5e5)
    dd = G.doublet(r_i, td, lam, chi, lmax)
    out, prev = [], None
    for sb in SBS:
        gs = ([prev] if prev else []) + [(0.48, 0.55 * lam), (0.55, 0.8 * lam), (0.42, 0.4 * lam), (0.6, 1.2 * lam)]
        sol = outboard_root(dd, sb, Pd, Pox, gs)
        if sol is None:
            prev = None
            continue
        prev = sol
        e = G.evaluate(r_i, td, lam, chi, lmax, sol[1], ZF, Pd, Pox, ls, sol=(sb, sol[0]))
        if e is None or not e["inward"]:
            continue
        r = {k: (bool(e[k]) if isinstance(e[k], (bool, np.bool_)) else float(e[k])) for k in KEEP}
        r["feasible"] = bool(G.feasible(e))
        out.append(r)
    return out

if __name__ == "__main__":
    lmax = float(sys.argv[1]) if len(sys.argv) > 1 else 4.0
    jobs = [(td, lam, chi, r, lmax) for td, lam, chi, r in itertools.product(TDS, LAMS, CHIS, RIS)]
    t = time.time()
    with Pool(8) as p:
        res = p.map(job, jobs, chunksize=4)
    rows = [r for rr in res for r in rr]
    pickle.dump(rows, open("gen3d_rows_L%g.pkl" % lmax, "wb"))  # large, rebuildable, not synced
    print("lmax", lmax, "rows", len(rows), "feasible", sum(r["feasible"] for r in rows), "time %.0f s" % (time.time() - t))
