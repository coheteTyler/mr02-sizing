import math, pickle, sys, time
import numpy as np
sys.path.insert(0, ".")
import twostage as t
import downsize_geom as G

LAY = sys.argv[1]
DD = float(sys.argv[2]) if len(sys.argv) > 2 else G.DIESEL_DRILL[1]
BORE = float(sys.argv[3]) if len(sys.argv) > 3 else 1.25
G.set_geometry(DD, BORE)
m = G.momenta(diesel=("x", DD))
dg = (G.GOX_ONE[1] if LAY == "one" else G.GOX_TWO[1]) * t.IN
Pg = m["Pg_one"] if LAY == "one" else m["Pg_two"]
Pd = m["Pd"]
print("diesel d %.4f in bore %.3f Pd %.3f Pg %.3f ratio %.3f" % (DD, BORE, Pd, Pg, Pd / Pg), flush=True)
out = []
for zf_in in (0.5, 0.75, 1.0, 1.25, 1.5):
    t0 = time.time()
    zf = zf_in * t.IN
    sols = t.momentum_solutions(zf, LAY, dg, Pd, Pg, n_rand=3000) if LAY == "two_span" else t.momentum_solutions(zf, LAY, dg, Pd, Pg)
    feas = [s for s in sols if t.feasible(s[2])]
    noalpha = [s for s in sols if all(v >= -1e-12 for k, v in s[2].items() if k != "alpha")]
    face = [s for s in noalpha if max(t.j_alpha(j, el) for el, js in s[4] for j in js) <= 60.0]
    rec = dict(lay=LAY, zf=zf_in, dd=DD, bore=BORE, n_mom=len(sols), n_feas=len(feas), n_noalpha=len(noalpha), n_face=len(face),
               feas=feas, noalpha=noalpha, face=face, sols=sols, Pd=Pd, Pg=Pg)
    out.append(rec)
    betas = lambda L: sorted(round(math.degrees(s[3].beta), 1) for s in L)
    print("Zf %.2f mom %d feasible(all incl alpha<=60) %d  feasible ignoring alpha %d  of which face-on %d  %.0fs" %
          (zf_in, len(sols), len(feas), len(noalpha), len(face), time.time() - t0), flush=True)
    print("    betas feasible:", betas(feas)[:12], " betas noalpha:", betas(noalpha)[:3], "...", betas(noalpha)[-3:], flush=True)
    if not feas and not noalpha:
        def viol(s):
            return sum((1e-3 if v < 0 else 0) if k in ("plan", "nearest") else max(-v, 0) * (2e-5 if k == "alpha" else 1) for k, v in s[2].items())
        if sols:
            b = min(sols, key=viol)
            print("    best momentum sol binding:", sorted(k for k, v in b[2].items() if v < -1e-12), "beta %.1f" % math.degrees(b[3].beta), flush=True)
pickle.dump(out, open("downsize_%s_d%.4f_b%.2f.pkl" % (LAY, DD, BORE), "wb"))
