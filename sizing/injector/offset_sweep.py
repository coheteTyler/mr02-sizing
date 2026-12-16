"""Sweep of the GOX azimuthal offset psi for the b40e1d7 row. PREDICTED. Run: python offset_sweep.py
Design Pc 5 bar. Diesel doublet fixed (theta_d -5, 1/16 in). GOX 5/32 in, theta_ox 30. Zf = 1.0 in.
Aim rule A (baseline, axis hit): beta = psi, GOX aimed in its own meridional plane, L_z = 0.
Aim rule B (parallel aim, beta = 0): GOX aimed parallel to the diesel plane; the resultant misses the axis.
Per psi: solve rho_ox so the axis crossing is at Zf (rule A), then solve rho for the largest wall margin; evaluate webs, clearances, fan, coverage."""
import math, json, sys
import numpy as np
from scipy.optimize import brentq
import offset3d as O, twofam as T, twofam_sweep as S, breakup as B

PC = 5e5
TD, TOX, ZF = -5, 30, 1.0
W, GMIN = T.WEB, T.GAP_MIN
LS_IN = None
PSIS = [0, 5, 10, 15, 20, 25, 30, 35, 40, 45]


def setup(lmax, pc=PC):
    ds = S.diesel_state()
    g0, Pox = S.gox_state(O.D_OX, pc)
    ls = B.sheet_breakup(ds["u"], O.D_D * 0.0254)["ls"] / 0.0254
    return ds["Pd"], Pox, ls


def element(r_i, rho, psi, beta, lmax, Pd, Pox):
    dd = O.diesel(r_i, TD, lmax)
    H = O.gox_hole(rho, psi)
    d = O.gox_dir(TOX, beta)
    c = O.cross(dd, H, d)
    r = O.resultant(dd, H, d, c["C"], Pd, Pox)
    return dd, H, d, c, r


def solve_rho(psi, lmax, Pd, Pox, r_i, rule="A", zf=ZF):
    beta = psi if rule == "A" else 0.0
    f = lambda rho: element(r_i, rho, psi, beta, lmax, Pd, Pox)[4]["z_axis"] - zf
    xs = np.linspace(0.30, 0.62, 65)
    vals = []
    for x in xs:
        try:
            vals.append(f(x))
        except Exception:
            vals.append(np.nan)
    roots = []
    for i in range(len(xs) - 1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] < 0:
            roots.append(brentq(f, xs[i], xs[i + 1]))
    return roots


def fan_metrics(dd, c, r, phi_deg):
    """Straight-ray fan (ASSUMED half-angle) along I -> C -> axis point. Edge distance from axis uses the centreline's distance from the axis."""
    I, C = dd["I"], c["C"]
    A = np.array([0.0, 0.0, r["z_axis"]])
    n = 200
    pts = np.vstack([np.linspace(I, C, n), np.linspace(C, A, n + 1)[1:]])
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    w = seg * math.tan(math.radians(phi_deg))
    # sheet width direction is y (tangential) before the crossing; after it the merged plume is taken to keep the same width direction
    e1 = np.sqrt(pts[:, 0] ** 2 + (pts[:, 1] + w) ** 2)
    e2 = np.sqrt(pts[:, 0] ** 2 + (pts[:, 1] - w) ** 2)
    edge = np.maximum(e1, e2)
    return dict(clear=float(O.R_BORE - edge.max()), w_zf=float(w[-1]), path=float(seg[-1]), edge=float(edge.max()))


def sheet_halfwidth_at_C(dd, c, phi_deg):
    dist = float(np.linalg.norm(c["C"] - dd["I"]))
    return dist * math.tan(math.radians(phi_deg))


def gox_on_sheet(c, halfw):
    """Fraction of the GOX jet's tangential width (D_OX) that overlaps the sheet's tangential span [-halfw, halfw] at the crossing."""
    lo, hi = c["y"] - O.D_OX / 2, c["y"] + O.D_OX / 2
    ov = max(0.0, min(hi, halfw) - max(lo, -halfw))
    return ov / O.D_OX


def evaluate(psi, lmax, rho, r_i, Pd, Pox, ls, rule="A", pc=PC):
    beta = psi if rule == "A" else 0.0
    dd, H, d, c, r = element(r_i, rho, psi, beta, lmax, Pd, Pox)
    w = O.webs3d(dd, rho, psi, TOX)
    gap = O.jet_clearance(dd, H, d, c["C"])
    out = dict(psi=psi, beta=beta, rule=rule, lmax=lmax, rho=rho, r_i=r_i, r_in=dd["r_in"], r_out=dd["r_out"],
               z_axis=r["z_axis"], hits_axis=r["hits_axis"], Lz=r["Lz"], miss=r["miss_distance"],
               plane_az=r["plane_azimuth"], angle=r["angle_in_plane"],
               C=c["C"].tolist(), s_b=c["s_b"], y=c["y"], s=c["s"], s_over_ls=c["s"] / ls, sb_over_ls=c["s_b"] / ls,
               webs={k: float(v) for k, v in w.items()}, gap=float(gap), Pd=Pd, Pox=Pox)
    for phi in (20, 30, 35, 40, 45):
        fm = fan_metrics(dd, c, r, phi)
        out["clear%d" % phi] = fm["clear"]
        out["cov%d" % phi] = 2 * fm["w_zf"] / (2 * O.R_BORE)
        hw = sheet_halfwidth_at_C(dd, c, phi)
        out["on%d" % phi] = gox_on_sheet(c, hw)
        out["sheetw%d" % phi] = 2 * hw
    out["axis_clear"] = math.hypot(c["C"][0], c["C"][1]) - O.D_OX / 2
    return out


def feasible(e):
    return (e["hits_axis"] and e["s_b"] > 0 and e["s_over_ls"] <= 0.6
            and min(e["webs"]["gox_to_outer"], e["webs"]["gox_to_wall"], e["webs"]["inner_to_opposite"]) >= W
            and e["gap"] >= GMIN and e["axis_clear"] >= 0)


def scan(psi, lmax, Pd, Pox, ls, rule="A"):
    """All (r_i, rho) with axis crossing at Zf; return feasible ones."""
    res = []
    for r_i in np.arange(0.06, 0.40, 0.002):
        for rho in solve_rho(psi, lmax, Pd, Pox, r_i, rule):
            e = evaluate(psi, lmax, rho, float(r_i), Pd, Pox, ls, rule)
            if feasible(e):
                res.append(e)
    return res


if __name__ == "__main__":
    lmax = float(sys.argv[1]) if len(sys.argv) > 1 else 4.0
    Pd, Pox, ls = setup(lmax)
    rows = []
    for psi in PSIS:
        f = scan(psi, lmax, Pd, Pox, ls)
        if not f:
            print("psi", psi, "no feasible"); continue
        # pick: max wall clearance at 30 deg, tie -> max gap
        best = max(f, key=lambda e: (round(e["clear30"], 5), e["gap"]))
        rows.append(best)
        print("psi %2d n%3d | r_i %.3f rho %.4f | z %.3f | webs GO %.2f GW %.2f II %.2f mm | gap %.2f mm | clear30 %+.2f 35 %+.2f 40 %+.2f mm | cov30 %.1f%% | s/ls %.2f (sb %.2f) | on30 %.2f | plane az %.1f" % (
            psi, len(f), best["r_i"], best["rho"], best["z_axis"], best["webs"]["gox_to_outer"] * 25.4, best["webs"]["gox_to_wall"] * 25.4, best["webs"]["inner_to_opposite"] * 25.4,
            best["gap"] * 25.4, best["clear30"] * 25.4, best["clear35"] * 25.4, best["clear40"] * 25.4, 100 * best["cov30"], best["s_over_ls"], best["sb_over_ls"], best["on30"], best["plane_az"]))
    json.dump(rows, open("offset_rows_L%g.json" % lmax, "w"), indent=1)
