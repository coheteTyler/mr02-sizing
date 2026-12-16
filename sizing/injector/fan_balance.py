"""Fan half-angle balance for Laser's pick: 1.25 in bore, L/d 4, 5/32 GOX, design Pc 5 bar. PREDICTED.
Step 1: candidate hardware rows solved at Pc 5 (twofam_sweep). Step 2: interaction metrics vs half-angle."""
import math, pickle
import numpy as np
import twofam as T, twofam_sweep as S, twofam_report as TR, breakup as B

BORE = 1.25
R = BORE / 2
LMAX = 4.0
D_OX = 5 / 32
PC = 5e5
HALVES = tuple(range(10, 46, 5))
WEB = T.WEB


def candidates():
    rows, ls = S.run(PC, bore_r=R, drills=[("5/32", D_OX)], lmax=LMAX, ri_grid=np.linspace(0.02, 0.60, 581), r_ox_grid=np.arange(0.30, 0.6201, 0.0025))
    out = []
    for r in rows:
        hw = r["d_ox"] / (2 * math.cos(math.radians(r["tox"])))
        ok = (r["s"] > 0 and r["frac"] <= 0.6 and r["margin"] > 0 and r["C"][0] >= hw
              and r["web_gox_outer"] >= WEB and r["web_gox_wall"] >= WEB and r["web_outer_wall"] >= WEB and r["web_inner_opp"] >= WEB
              and r["gap"] >= T.GAP_MIN)
        if ok:
            out.append(r)
    return out, ls


def path(r, n=300):
    g = r["gk"]
    I = np.asarray(g["I"], float); C = np.asarray(g["C"], float); A = np.array([0.0, r["res_z"]])
    pts = np.vstack([np.linspace(I, C, n // 2), np.linspace(C, A, n // 2 + 1)[1:]])
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    return pts, seg


def metrics(r, phi_deg, extra_depth=0.5):
    """Interaction metrics for one hardware row and one fan half-angle (ASSUMED straight-ray spread)."""
    phi = math.radians(phi_deg)
    pts, seg = path(r)
    w = seg * math.tan(phi)                       # tangential half-width of one fan
    edge = np.sqrt(pts[:, 0] ** 2 + w ** 2)        # fan edge distance from axis
    sep = 2 * pts[:, 0]                           # distance between the two fan centrelines (opposite elements)
    # beyond the axis point the two sprays have merged: the slab continues downstream with the half-width reached at Zf
    w_zf = w[-1]
    return dict(
        phi=phi_deg,
        wall_clear_in=float(R - edge.max()),
        edge_max_in=float(edge.max()),
        slab_w_in=float(2 * w_zf),
        coverage=float(2 * w_zf / BORE),
        min_sep_over_width=float(np.min(sep[:-1] / np.maximum(2 * w[:-1], 1e-9))),   # >1: fans separate before Zf
        sep_at_C=float(2 * r["C"][0]),
        sheet_w_at_C=float(2 * r["s"] * math.tan(phi)),
        gox_shear_frac=float(min(1.0, D_OX / (2 * r["s"] * math.tan(phi)))),
    )


if __name__ == "__main__":
    C, ls = candidates()
    print("candidates", len(C), "ls mm", ls * 25.4)
    pickle.dump(C, open("fan_candidates.pkl", "wb"))
    for r in sorted(C, key=lambda r: (r["zf"], r["td"], r["tox"], r["r_ox"])):
        pts, seg = path(r)
        print("td%3d tox%3d zf%.3f rox%.4f rI%.4f rC %.3f frac%.2f gap%.3f web %.3f/%.3f/%.3f path %.3f" % (
            r["td"], r["tox"], r["zf"], r["r_ox"], r["r_i"], r["C"][0], r["frac"], r["gap"], r["web_gox_outer"], r["web_gox_wall"], r["web_inner_opp"], seg[-1]))
