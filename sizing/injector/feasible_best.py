"""Best geometrically feasible layout (constraints satisfied) and its resultant miss of the axis point Zf."""
import math, sys, pickle
import numpy as np
from scipy.optimize import differential_evolution
import twostage as t
import sweep_zf as S

def search(zf, layout, dg, Pd, Pg, seed=1):
    lo_hi = t.BOUNDS[layout]
    def f(x):
        p = t._pack(layout, x, None)
        built, miss, m = t.evaluate(p, dg, Pd, Pg, zf)
        pen = 0.0
        for k, v in m.items():
            if v < 0:
                pen += 1e-2 if k in ("plan", "nearest") else (abs(v) * math.pi / 180 * 0.05 if k == "alpha" else abs(v))
        return miss + 50 * pen
    r = differential_evolution(f, lo_hi, seed=seed, popsize=20, maxiter=300, tol=1e-12, polish=True)
    p = t._pack(layout, r.x, None)
    built, miss, m = t.evaluate(p, dg, Pd, Pg, zf)
    return dict(x=r.x, p=p, built=built, miss=miss, margins=m, feasible=t.feasible(m))

if __name__ == "__main__":
    Pd, Pg2, uf, g2 = S.momenta(6, 0.136)
    _, Pg1, _, g1 = S.momenta(3, 0.1875)
    out = []
    for lay, dg, Pg in (("two_span", 0.136 * t.IN, Pg2), ("one", 0.1875 * t.IN, Pg1)):
        for zf_in in (0.5, 0.75, 1.0, 1.25, 1.5):
            best = None
            for seed in (1, 2):
                r = search(zf_in * t.IN, lay, dg, Pd, Pg, seed)
                if best is None or (r["feasible"], -r["miss"]) > (best["feasible"], -best["miss"]):
                    best = r
            row = dict(layout=lay, zf_in=zf_in, feasible=best["feasible"], miss_mm=best["miss"] * 1e3,
                       beta_deg=math.degrees(best["p"].beta),
                       margins={k: (round(v * 1e3, 2) if abs(v) < 2 else v) for k, v in best["margins"].items()},
                       x={n: (round(math.degrees(v), 2) if n in ("beta", "da_in", "da_out") else round(v / t.IN, 3)) for n, v in zip(t.VARS[lay], best["x"])},
                       alpha=[round(t.j_alpha(j, el), 1) for el, js in best["built"] for j in js][:2],
                       built=best["built"])
            row.update(S.analyse(best["built"], zf_in * t.IN))
            out.append(row)
            print({k: v for k, v in row.items() if k != "built"}, flush=True)
    pickle.dump(out, open("feasible_best.pkl", "wb"))
