"""Sweep theta_d, theta_ox, placement for Laser's radial-axial topology. PREDICTED."""
from __future__ import annotations
import math, pickle, sys
import numpy as np
import radial_layout as R

IN = R.IN


def downstream_of_impingement(res):
    g, c = res["diesel"], res["crossing"]
    s = float((c["point"] - g["imp"]) @ g["bis"])
    return s


def evaluate(dz, td, tox, Pd, Pox, zfs):
    res = R.resultant(dz, td, tox, Pd, Pox)
    if res is None:
        return None
    cl = R.clearances(dz, td, tox)
    s_down = downstream_of_impingement(res)
    out = dict(td=math.degrees(td), tox=math.degrees(tox), rc=dz.rc / IN, r_ox=dz.r_ox / IN,
               angle=res["angle_deg"], margin=res["margin"], margin_frac=res["margin"] / (Pd * math.sin(td)) if td > 0 else np.nan,
               z_axis=None if res["z_axis"] is None else res["z_axis"] / IN,
               z_imp=res["diesel"]["imp"][1] / IN, r_imp=res["diesel"]["imp"][0] / IN,
               z_cross=res["crossing"]["point"][1] / IN, r_cross=res["crossing"]["point"][0] / IN,
               s_down=s_down / IN, clear={k: v / IN for k, v in cl.items()},
               r_in=res["diesel"]["r_in"] / IN, r_out=res["diesel"]["r_out"] / IN)
    w = R.gox_wall_travel(dz, tox)
    out["gox_wall_z"] = None if w is None else w["z_wall"] / IN
    ok = (cl["web_diesel"] >= R.WEB_MIN and cl["web_gox_inner"] >= R.WEB_MIN and cl["wall_web"] >= R.WEB_MIN
          and s_down > 0 and res["margin"] > 0 and res["z_axis"] is not None and res["z_axis"] > res["crossing"]["point"][1])
    out["ok"] = ok
    return out


def sweep(Pd, Pox, d_d=0.0210, d_ox=0.1040, bore=1.25, rc_in=(0.22, 0.26, 0.30, 0.34, 0.38),
          rox_in=None, tds=range(30, 71, 2), toxs=range(0, 16, 1)):
    rows = []
    for rc in rc_in:
        for r_ox in (rox_in if rox_in is not None else np.arange(0.06, rc - 0.05, 0.02)):
            dz = R.Design(d_d * IN, d_ox * IN, rc * IN, r_ox * IN, bore * IN / 2)
            for td in tds:
                for tox in toxs:
                    e = evaluate(dz, math.radians(td), math.radians(tox), Pd, Pox, None)
                    if e:
                        rows.append(e)
    return rows


if __name__ == "__main__":
    Pd, Pox = float(sys.argv[1]), float(sys.argv[2])
    tag = sys.argv[3]
    rows = sweep(Pd, Pox)
    pickle.dump(rows, open("radial_%s.pkl" % tag, "wb"))
    ok = [r for r in rows if r["ok"]]
    print(tag, "rows", len(rows), "ok", len(ok))
    for zf in (0.5, 0.75, 1.0, 1.25, 1.5):
        c = [r for r in ok if abs(r["z_axis"] - zf) < 0.03]
        print(" Zf %.2f candidates %d" % (zf, len(c)))
        # prefer larger margin_frac, moderate tox
        c.sort(key=lambda r: -r["margin_frac"])
        for r in c[:4]:
            print("   td %.0f tox %.0f rc %.2f r_ox %.2f angle %.1f margin %.3f (%.0f%%) z_axis %.3f z_imp %.3f z_cross %.3f s_down %.3f webs d/g/w %.3f/%.3f/%.3f goxwall %s" % (
                r["td"], r["tox"], r["rc"], r["r_ox"], r["angle"], r["margin"], 100 * r["margin_frac"], r["z_axis"], r["z_imp"], r["z_cross"], r["s_down"],
                r["clear"]["web_diesel"], r["clear"]["web_gox_inner"], r["clear"]["wall_web"], r["gox_wall_z"] and round(r["gox_wall_z"], 2)))
