"""How big a bore does the two-family layout need? Sweep with a large bore, then report the smallest bore (web + fan edge) per variant."""
import sys, math, pickle
import numpy as np
import twofam as T, twofam_sweep as S
from twofam_filter import add_fan

def need(r):
    r_web = 1.0 - min(r["web_gox_wall"], r["web_outer_wall"]) + T.WEB
    return r_web

def main(tag, pc, lmax, halfdeg):
    rows, ls = S.run(pc, bore_r=1.0, lmax=lmax, half=math.radians(halfdeg), ri_grid=np.linspace(0.02,0.6,291), r_ox_grid=np.arange(0.30,0.801,0.005))
    W, G = T.WEB, T.GAP_MIN
    H = [r for r in rows if r["s"] > 0 and r["frac"] <= 0.6 and r["margin"] > 0 and r["C"][0] > 0 and r["r_i"] > 0
         and r["web_gox_outer"] >= W and r["web_inner_opp"] >= W and r["gap"] >= G]
    for r in H:
        r["R_web"] = need(r)
        r["edge30"] = add_fan(r, 30)[0]
        r["edge15"] = add_fan(r, 15)[0]
        r["edge45"] = add_fan(r, 45)[0]
        r["R_need30"] = max(r["R_web"], r["edge30"])
    H.sort(key=lambda r: r["R_need30"])
    pickle.dump(H, open("twofam_fit_%s.pkl" % tag, "wb"))
    print(tag, "pc", pc/1e5, "feasible rows (any bore<=1in):", len(H))
    for r in H[:5]:
        print("  R_web %.3f edge30 %.3f edge15 %.3f | %s td %d tox %d zf %.3f r_ox %.3f r_i %.3f frac %.2f gap %.3f" % (r["R_web"], r["edge30"], r["edge15"], r["drill"], r["td"], r["tox"], r["zf"], r["r_ox"], r["r_i"], r["frac"], r["gap"]))
if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]))
