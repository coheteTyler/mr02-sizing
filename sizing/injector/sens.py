"""Sensitivity of the GOX-edge clearance to GOX jet spreading, and breakup length cases. PREDICTED."""
import math, pickle
import radial_layout as R, breakup as B, breakup_limit as L, breakup_sweep as S, downsize_geom as G
IN = R.IN


def spread_gap(e, d_ox, half_spread_deg):
    """GOX jet half-width at the nearest approach to the diesel jets, grown by spreading half-angle."""
    dz = R.Design(0.021 * IN, d_ox * IN, e["rc"] * IN, e["r_ox_solved"] * IN)
    lam = min(c["lam"] for c in e["edge"])
    w = d_ox / 2 + lam * math.tan(math.radians(half_spread_deg))
    cl = B.gox_edge_clearance(dz, math.radians(e["td"]), math.radians(e["tox"]), jet_radius_factor=1.0)
    # recompute gap with grown width: gap_nominal = dist - d_ox/2 - d_d/2 ; new gap = gap_nominal - (w - d_ox/2)
    return min(c["gap"] for c in cl) - (w - d_ox / 2), lam   # metres


if __name__ == "__main__":
    uf = G.momenta()["uf"]
    d = 0.021 * IN
    b = B.sheet_breakup(uf, d)
    print("breakup", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in b.items() if k != "Re"}, [round(x) for x in b["Re"]])
    print("impingement distance L = 5d = %.3f mm; lb/li = lb/(L/cos30?) check" % (5 * d * 1e3))
    for pc in (4, 5):
        out = pickle.load(open("breakup_limit_pc%d.pkl" % pc, "rb"))
        for zf, td, tox, lab in ((0.5, 50, 5, "#37"), (0.75, 40, 5, "#37"), (0.75, 40, 10, "#37")):
            c = [r for r in out if r["zf"] == zf and r["td"] == td and r["tox"] == tox and r["gox"] == lab]
            if not c:
                print(pc, zf, td, tox, "none"); continue
            e = c[0]
            s = ["pc %d zf %.2f td %d tox %d %s s %.2f mm (%.2f ls)" % (pc, zf, td, tox, lab, e["s_down"] * 25.4, e["frac"])]
            for sp in (0, 5, 10):
                gp, lam = spread_gap(e, e["d_ox"], sp); gp = gp / IN
                s.append("spread %d deg: gap %.3f in (%.2f mm)" % (sp, gp, gp * 25.4))
            print(" | ".join(s))
