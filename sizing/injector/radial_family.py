"""Family of solutions with a fixed GOX hole radius, over Zf. PREDICTED."""
import math, pickle, sys
import numpy as np
from scipy.optimize import brentq
import radial_layout as R
import radial_sweep as S

IN = R.IN


def solve_rc(zf, td, tox, r_ox, Pd, Pox, d_d=0.0210, d_ox=0.1040, bore=1.25):
    def f(rc):
        dz = R.Design(d_d * IN, d_ox * IN, rc, r_ox * IN, bore * IN / 2)
        e = S.evaluate(dz, math.radians(td), math.radians(tox), Pd, Pox, None)
        return np.nan if e is None or e["z_axis"] is None else e["z_axis"] - zf
    lo, hi = (r_ox + 0.06) * IN, 0.60 * IN
    try:
        flo, fhi = f(lo), f(hi)
    except Exception:
        return None
    if not (np.isfinite(flo) and np.isfinite(fhi)) or flo * fhi > 0:
        return None
    rc = brentq(f, lo, hi, xtol=1e-9)
    dz = R.Design(d_d * IN, d_ox * IN, rc, r_ox * IN, bore * IN / 2)
    e = S.evaluate(dz, math.radians(td), math.radians(tox), Pd, Pox, None)
    # incidence: angle between GOX direction and sheet normal
    g = R.diesel_geometry(dz, math.radians(td))
    d = np.array([math.sin(math.radians(tox)), math.cos(math.radians(tox))])
    e["alpha"] = math.degrees(math.acos(abs(float(d @ g["n"]))))
    for h in (15, 30, 45):
        se = R.sheet_edge_wall(dz, math.radians(td), h, zf * IN)
        e["edge_dist_%d" % h] = None if se["dist_at_check"] is None else se["dist_at_check"] / IN
        e["edge_wall_z_%d" % h] = None if se["z_wall"] is None else se["z_wall"] / IN
    e["bore_r"] = bore / 2
    return e


def family(Pd, Pox, r_ox=0.15, zfs=(0.5, 0.75, 1.0, 1.25, 1.5), tds=range(30, 71, 5), toxs=range(0, 16, 5), **kw):
    out = {}
    for zf in zfs:
        rows = []
        for td in tds:
            for tox in toxs:
                e = solve_rc(zf, td, tox, r_ox, Pd, Pox, **kw)
                if e and e["ok"]:
                    rows.append(e)
        out[zf] = rows
    return out


if __name__ == "__main__":
    Pd, Pox, r_ox, tag = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
    bore = float(sys.argv[5]) if len(sys.argv) > 5 else 1.25
    fam = family(Pd, Pox, r_ox, bore=bore)
    pickle.dump(fam, open("radial_family_%s.pkl" % tag, "wb"))
    for zf, rows in fam.items():
        print("== %s Zf %.2f solutions %d" % (tag, zf, len(rows)))
        for r in rows:
            print("  td %.0f tox %.0f rc %.3f r_in %.3f r_out %.3f r_ox %.2f | res angle %.1f margin %.2f N (%.0f%%) | z_imp %.3f z_cross %.3f r_cross %.3f s_down %.3f | alpha %.1f | webs d %.3f g %.3f wall %.3f | edge@Zf 15/30/45 %s | gox miss->wall z %s" % (
                r["td"], r["tox"], r["rc"], r["r_in"], r["r_out"], r["r_ox"], r["angle"], r["margin"], 100 * r["margin_frac"],
                r["z_imp"], r["z_cross"], r["r_cross"], r["s_down"], r["alpha"],
                r["clear"]["web_diesel"], r["clear"]["web_gox_inner"], r["clear"]["wall_web"],
                "/".join("%.3f" % r["edge_dist_%d" % h] if r["edge_dist_%d" % h] is not None else "-" for h in (15, 30, 45)),
                r["gox_wall_z"] and round(r["gox_wall_z"], 2)))
