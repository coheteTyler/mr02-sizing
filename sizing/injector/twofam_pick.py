"""Pick the recommended two-family row for a given bore. PREDICTED."""
import sys, math, pickle
import numpy as np
import twofam as T, twofam_sweep as S
from twofam_filter import add_fan

def zaxis_at(r, pc):
    d_ox = r["d_ox"]; g0, Pox = S.gox_state(d_ox, pc)
    g = T.geometry(r["r_i"], r["r_ox"], math.radians(r["td"]), math.radians(r["tox"]), d_ox, **r.get("kw", {}))
    return float(T.momenta_resultant(g, r["Pd"], Pox)["z_axis"]), Pox

def main(tag, bore_in, lmax=5, halfdeg=30, drills=None):
    R = bore_in / 2
    kw = dict(lmax=lmax, half=math.radians(halfdeg))
    rows, ls = S.run(4e5, bore_r=R, drills=drills, **kw)
    W, G = T.WEB, T.GAP_MIN
    H = [r for r in rows if r["s"] > 0 and r["frac"] <= 0.6 and r["margin"] > 0 and r["C"][0] > 0 and r["r_i"] > 0
         and r["web_gox_outer"] >= W and r["web_gox_wall"] >= W and r["web_outer_wall"] >= W and r["web_inner_opp"] >= W and r["gap"] >= G]
    out = []
    for r in H:
        r["kw"] = kw
        e = {h: add_fan(r, h) for h in (15, 30, 45)}
        r["edge"] = {h: e[h][0] for h in e}; r["slabw"] = {h: 2 * e[h][2] for h in e}
        if r["edge"][30] > R - W:
            continue
        r["z5"], r["Pox5"] = zaxis_at(r, 5e5)
        r["dz"] = r["z5"] - r["zf"]
        out.append(r)
    print(tag, "bore", bore_in, "pc4 roots", len(rows), "hard", len(H), "after fan30", len(out))
    pickle.dump(dict(rows=out, ls=ls, R=R), open("twofam_pick_%s.pkl" % tag, "wb"))
    return out

if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]))
