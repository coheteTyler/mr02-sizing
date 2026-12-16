"""Refined sweep near the minimal-change tier (small lean). Keeps only rows passing the strict screen. PREDICTED."""
import json, pickle, sys, time, itertools
from multiprocessing import Pool
import numpy as np
import gen3d_sweep as S
import gen3d_pick as P

S.SBS = tuple(np.round(np.arange(0.15, 0.451, 0.005), 3))
TDS = tuple(range(-20, 6, 1))
LAMS = (0.0, 2.5, 5.0, 7.5, 10.0)
CHIS = tuple(range(0, 91, 5))
RIS = tuple(np.round(np.arange(0.10, 0.301, 0.005), 3))


def job(a):
    return [r for r in S.job(a) if P.strict_ok(r)]


if __name__ == "__main__":
    lmax = float(sys.argv[1]) if len(sys.argv) > 1 else 4.0
    jobs = [(td, lam, chi, r, lmax) for td, lam, chi, r in itertools.product(TDS, LAMS, CHIS, RIS)]
    t = time.time()
    with Pool(8) as p:
        res = p.map(job, jobs, chunksize=16)
    rows = [r for rr in res for r in rr]
    pickle.dump(rows, open("gen3d_refine_L%g.pkl" % lmax, "wb"))  # rebuildable, not synced
    print("lmax", lmax, "strict rows", len(rows), "time %.0f s" % (time.time() - t))
