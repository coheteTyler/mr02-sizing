import math, pickle, sys
import numpy as np
import twofam as T, twofam_sweep as S
S.ZFS = (0.5, 0.5625, 0.625, 0.6875, 0.75, 0.8125, 0.875, 0.9375, 1.0)
PC = float(sys.argv[1]); tag = sys.argv[2]
rows, ls = S.run(PC, bore_r=0.625, drills=[("5/32", 5 / 32)], lmax=4.0, ri_grid=np.linspace(0.02, 0.60, 1161), r_ox_grid=np.arange(0.30, 0.6201, 0.001))
pickle.dump(rows, open("fan_rows_%s.pkl" % tag, "wb"))
W, G = T.WEB, T.GAP_MIN
def base(r):
    return (r["s"] > 0 and r["frac"] <= 0.6 and r["margin"] > 0 and r["web_gox_outer"] >= W and r["web_gox_wall"] >= W
            and r["web_outer_wall"] >= W and r["web_inner_opp"] >= W and r["gap"] >= G)
H = [r for r in rows if base(r)]
print(tag, "roots", len(rows), "base", len(H))
for r in sorted(H, key=lambda r: (r["zf"], r["td"], r["tox"], r["r_ox"])):
    hw = r["d_ox"] / (2 * math.cos(math.radians(r["tox"])))
    print("td%3d tox%3d zf%.4f rox%.4f rI%.4f rC %.3f hw %.3f %s frac%.2f gap%.3f web %.3f/%.3f/%.3f" % (
        r["td"], r["tox"], r["zf"], r["r_ox"], r["r_i"], r["C"][0], hw, "ok " if r["C"][0] >= hw else "AX ", r["frac"], r["gap"], r["web_gox_outer"], r["web_gox_wall"], r["web_inner_opp"]))
