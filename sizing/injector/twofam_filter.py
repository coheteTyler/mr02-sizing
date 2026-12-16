import pickle, math, sys
import numpy as np
import twofam as T

WEB = T.WEB; GAP = T.GAP_MIN


def hard(r, frac_max=0.6):
    return (r["s"] > 0 and r["frac"] <= frac_max and r["margin"] > 0 and r["C"][0] > 0 and r["r_i"] > 0
            and r["web_gox_outer"] >= WEB and r["web_gox_wall"] >= WEB and r["web_outer_wall"] >= WEB and r["web_inner_opp"] >= WEB
            and r["inner_over_axis"] > 0 and r["gap"] >= GAP)


def add_fan(r, half):
    class R_: pass
    gk = r["gk"]
    res = dict(z_axis=r["res_z"])
    return T.fan_edge_distance(gk, res, half)


if __name__ == "__main__":
    pc = int(sys.argv[1])
    D_ = pickle.load(open("twofam_pc%d.pkl" % pc, "rb"))
    rows = D_["rows"]
    H = [r for r in rows if hard(r)]
    print("pc", pc, "roots", len(rows), "hard-feasible", len(H))
    from collections import Counter
    print(Counter(r["drill"] for r in H))
    for r in H:
        for h in (15, 30, 45):
            r["edge%d" % h] = add_fan(r, h)[0]
    ok30 = [r for r in H if r["edge30"] < T.BORE_R]
    ok15 = [r for r in H if r["edge15"] < T.BORE_R]
    ok45 = [r for r in H if r["edge45"] < T.BORE_R]
    print("fan clear 15/30/45:", len(ok15), len(ok30), len(ok45))
    pickle.dump(H, open("twofam_hard_pc%d.pkl" % pc, "wb"))
