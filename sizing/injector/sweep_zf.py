"""Zf sweep for the two-stage impingement layout. Writes twostage_sweep.csv. PREDICTED."""
from __future__ import annotations
import math, sys, csv
import numpy as np
import twostage as t
import orifice as o, options as op, feed as fd, drills as dr

CD_STD = 0.82          # SP-8089 Fig. 15, square-edged short tube, L/d >= 3 (read from figure, approx)
CD = 0.9 * CD_STD      # Laser: "a bit worse than standard", -10 %
T_GOX = feed_T = fd.f_to_k(fd.T_JUL_MEAN_MONTHLY_MAX_F)
PC = 5e5
LINE = fd.Line("1 OD x 0.065", 6)


def momenta(n_gox, d_gox_in, pc=PC):
    dpf = o.liquid_dp(op.MDOT_F, CD, o.hole_area(dr.IN / 16, 6), op.RHO_D)
    uf = o.liquid_velocity_vena(dpf, op.RHO_D)
    Pd = t.diesel_momentum(op.MDOT_F, uf)
    dg = d_gox_in * dr.IN
    g = o.gas_orifice(fd.MDOT_O, CD, o.hole_area(dg, n_gox), pc, T_GOX)
    Pg = t.gox_jet_momentum(fd.MDOT_O, g["u"], g["Pe"], pc, dg, CD, n_gox)
    return Pd, Pg, uf, g


def centreline_seps(built):
    jets = [j for _, js in built for j in js]
    same, diff = np.inf, np.inf
    for i in range(len(jets)):
        for k in range(i + 1, len(jets)):
            d = t.seg_distance(jets[i].hole, jets[i].target, jets[k].hole, jets[k].target)
            if jets[i].elem == jets[k].elem:
                same = min(same, d)
            else:
                diff = min(diff, d)
    return same, diff


def sheet_edges(el, half_deg, z_end):
    """Sheet centreline and edges in the element radial plane, as rays from the diesel impingement point.
    Edge rays are the centreline rotated by +-half_deg within the sheet plane."""
    out = {}
    for name, dpsi in (("inner", -half_deg), ("centre", 0.0), ("outer", +half_deg)):
        a = math.radians(dpsi)
        d = math.cos(a) * el.bis + math.sin(a) * el.span
        out[name] = (el.imp, d)
    return out


def ray_radius_at_z(imp, d, z):
    if d[2] <= 1e-9:
        return None
    s = (z - imp[2]) / d[2]
    if s < 0:
        return None
    p = imp + s * d
    return math.hypot(p[0], p[1]), s, p


def ray_wall_z(imp, d):
    """z where the ray reaches r = BORE_R (outward), or None."""
    a = d[0] ** 2 + d[1] ** 2
    b = 2 * (imp[0] * d[0] + imp[1] * d[1])
    c = imp[0] ** 2 + imp[1] ** 2 - t.BORE_R ** 2
    disc = b * b - 4 * a * c
    if a < 1e-14 or disc < 0:
        return None
    s = (-b + math.sqrt(disc)) / (2 * a)
    return imp[2] + s * d[2] if s > 0 else None


def analyse(built, zf, halves=(15, 30, 45)):
    el = built[0][0]
    res = {}
    # sheet centreline reaches axis?
    imp, d = el.imp, el.bis
    r_imp = math.hypot(imp[0], imp[1])
    # radial component of bisector is -sin(beta) along er
    beta = el.beta
    if beta > 1e-6:
        s_ax = r_imp / math.sin(beta)
        res["z_centre_axis"] = imp[2] + s_ax * math.cos(beta)
    else:
        res["z_centre_axis"] = None
    for h in halves:
        edges = sheet_edges(el, h, zf)
        # outer edge vs wall
        zw = ray_wall_z(*edges["outer"])
        res[f"outer_wall_z_{h}"] = zw
        rr = ray_radius_at_z(*edges["outer"], zf)
        res[f"outer_r_at_zf_{h}"] = rr[0] if rr else None
        # inner edge reaches axis: radius of inner edge at zf
        ri = ray_radius_at_z(*edges["inner"], zf)
        res[f"inner_r_at_zf_{h}"] = ri[0] if ri else None
        # inner edge axis intercept
        di = edges["inner"][1]
        # inward if radial component along er negative
        rad_comp = float(di @ el.er)
        if rad_comp < -1e-9:
            s_ax = r_imp / (-rad_comp)
            res[f"inner_axis_z_{h}"] = imp[2] + s_ax * di[2]
        else:
            res[f"inner_axis_z_{h}"] = None
    return res


N_STARTS = int(sys.argv[1]) if len(sys.argv) > 1 else 0
ONLY = sys.argv[2].split(",") if len(sys.argv) > 2 else ["two", "one"]

if __name__ == "__main__":
    Pd, Pg2, uf, g2 = momenta(6, 0.136)
    _, Pg1, _, g1 = momenta(3, 0.1875)
    print("Pd %.3f Pg(6x#29) %.3f Pg(3x3/16) %.3f uf %.2f" % (Pd, Pg2, Pg1, uf))
    rows = []
    for lay, dg, Pg in [a for a in (("two", 0.136 * t.IN, Pg2), ("two_span", 0.136 * t.IN, Pg2), ("one", 0.1875 * t.IN, Pg1)) if a[0] in ONLY]:
        for zf_in in (0.5, 0.75, 1.0, 1.25, 1.5):
            zf = zf_in * t.IN
            if lay == "two_span":
                R = t.manifold_search(zf, dg, Pd, Pg, n_starts=N_STARTS) if N_STARTS > 0 else []
                sols = [(r[0], r[1], r[2], r[3], r[4]) for r in R if r[1] < 2e-5]
                feas_geo = [r for r in R if t.feasible(r[2])]
                bg = min(feas_geo, key=lambda r: r[1]) if feas_geo else None
            else:
                sols = t.momentum_solutions(zf, lay, dg, Pd, Pg)
                bg = None
            nfeas = sum(t.feasible(s[2]) for s in sols)
            # best = momentum solution with smallest total constraint violation (plan/nearest counted as 1 mm)
            def viol(s):
                v = 0.0
                for k, val in s[2].items():
                    if k in ("plan", "nearest"):
                        v += 1e-3 if val < 0 else 0
                    else:
                        v += max(-val, 0) * (math.pi / 180 * 1e-3 * 10 if k == "alpha" else 1)
                return v
            best = min(sols, key=viol) if sols else None
            row = dict(layout=lay, zf_in=zf_in, n_mom=len(sols), n_feas=nfeas)
            if bg is not None:
                row["best_feasible_miss_mm"] = bg[1] * 1e3
                row["best_feasible_beta_deg"] = math.degrees(bg[3].beta)
                row["best_feasible_x"] = list(map(float, bg[0]))
                row["best_feasible_built"] = bg[4]
            if best:
                p = best[3]
                same, diff = centreline_seps(best[4])
                row.update(beta_deg=math.degrees(p.beta), miss_mm=best[1] * 1e3,
                           sep_same_mm=same * 1e3, sep_diff_mm=diff * 1e3, d_gox_mm=dg * 1e3,
                           alpha=";".join("%.1f" % t.j_alpha(j, el) for el, js in best[4] for j in js[:2]),
                           binding=";".join(sorted(k for k, v in best[2].items() if v < -1e-12)))
                row.update({n: v for n, v in zip(t.VARS[lay], best[0])})
                row.update(analyse(best[4], zf))
                row["built"] = best[4]
            rows.append(row)
            print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items() if k != "built"}, flush=True)
    import pickle
    pickle.dump(rows, open("twostage_sweep_%s.pkl" % "_".join(ONLY), "wb"))
