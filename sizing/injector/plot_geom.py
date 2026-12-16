"""Top-down and side-view plots of diesel fans and GOX aim. PREDICTED, geometric only."""
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import geometry as g
import geom_report as r

IN = g.IN
RC = r.RC
CASES = [
    ("Current: 6 x 3/16 in GOX as drawn (layout_A)", "hardware", 3/16 * IN, None),
    ("Current GOX 3/16 in, re-aimed to 50 deg", "solved", 3/16 * IN, 50.0),
    ("Choked GOX option: 6 x 1/8 in, aimed to 50 deg", "solved", 1/8 * IN, 50.0),
]

def rot(p, ang):
    c, s = math.cos(ang), math.sin(ang)
    return np.array([c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]])

def case_jets(kind, dg, alpha):
    """Return list of (hole, end) for GOX jets of all doublets, end = sheet crossing."""
    out = []
    if kind == "hardware":
        for c in r.hardware_current():
            out.append((c["hole"], c["cross"]))
    else:
        b = r.best_solution("chat", RC, dg, alpha)
        _, a, bb, *_ = b
        for k in range(3):
            for j in g.solve_gox_holes(g.Doublet(k, "chat", rc=RC), a, bb):
                out.append((j.hole, j.target))
    return out

fig, axs = plt.subplots(2, 3, figsize=(16, 10.5))
for col, (title, kind, dg, alpha) in enumerate(CASES):
    top, side = axs[0, col], axs[1, col]
    # ---------- top view
    top.add_patch(Circle((0, 0), g.BORE_R * 1e3, fill=False, lw=2, color="k"))
    for k in range(3):
        db = g.Doublet(k, "chat", rc=RC)
        for h in db.holes:
            top.add_patch(Circle((h[0] * 1e3, h[1] * 1e3), g.D_DIESEL / 2 * 1e3, color="tab:red", alpha=0.8))
            top.plot([h[0] * 1e3, db.imp[0] * 1e3], [h[1] * 1e3, db.imp[1] * 1e3], color="tab:red", lw=1)
        # sheet plane trace: radial line through impingement, from centre to wall
        er = db.imp[:2] / np.linalg.norm(db.imp[:2])
        top.plot([0, er[0] * g.BORE_R * 1e3], [0, er[1] * g.BORE_R * 1e3], "--", color="tab:red", lw=0.8, alpha=0.6)
        top.plot(db.imp[0] * 1e3, db.imp[1] * 1e3, "x", color="darkred", ms=7)
    for h, e in case_jets(kind, dg, alpha):
        top.add_patch(Circle((h[0] * 1e3, h[1] * 1e3), dg / 2 * 1e3, fill=False, color="tab:blue", lw=1.5))
        top.annotate("", xy=(e[0] * 1e3, e[1] * 1e3), xytext=(h[0] * 1e3, h[1] * 1e3),
                     arrowprops=dict(arrowstyle="->", color="tab:blue", lw=1.2))
    top.plot([], [], "o", color="tab:red", label="diesel 1/16 in holes, jet tracks to impingement (x)")
    top.plot([], [], "--", color="tab:red", label="diesel sheet plane (radial), top trace")
    top.plot([], [], "o", mfc="none", color="tab:blue", label="GOX holes, arrows to sheet hit")
    top.set_aspect("equal")
    top.set_xlim(-18, 18); top.set_ylim(-18, 18)
    top.set_title(title, fontsize=10)
    top.set_xlabel("x, mm"); top.set_ylabel("y, mm")
    top.grid(alpha=0.3)
    if col == 0:
        top.legend(fontsize=7, loc="lower left")
    # ---------- side view: project onto the plane of doublet 0 (radial plane y-z), looking along -x? 
    # Use coordinates: horizontal = distance along sheet tangent (radial, y for doublet 0), vertical = z down positive.
    db0 = g.Doublet(0, "chat", rc=RC)
    t = db0.sheet_tangent
    def proj(p):
        return float(p @ t) * 1e3, p[2] * 1e3
    # chamber walls in this section: radial coordinate +-R
    for sgn in (-1, 1):
        side.plot([sgn * g.BORE_R * 1e3] * 2, [0, 22], "k", lw=2)
    side.plot([-g.BORE_R * 1e3, g.BORE_R * 1e3], [0, 0], "k", lw=2)
    # diesel jets of doublet 0 lie in the tangential plane, perpendicular to this view: they project to one line at r = rc
    side.plot([RC * 1e3, RC * 1e3], [0, db0.imp[2] * 1e3], color="tab:red", lw=2.5)
    side.text(RC * 1e3 + 0.4, 3.2, "diesel jets\n(seen edge-on)", color="tab:red", fontsize=7)
    zi = db0.imp[2] * 1e3
    side.plot([RC * 1e3, RC * 1e3], [zi, 22], "--", color="tab:red", lw=1.2)
    side.plot(RC * 1e3, zi, "x", color="darkred", ms=8)
    tgt = db0.target()
    side.plot(proj(tgt)[0], proj(tgt)[1], "s", color="green", ms=6)
    # GOX jets of doublet 0 only
    for h, e in case_jets(kind, dg, alpha):
        # belongs to doublet 0 if its end lies in doublet 0 sheet plane (x ~ 0) and y > 0
        if abs(e[0]) < 1e-6 and e[1] > 0:
            side.annotate("", xy=proj(e), xytext=proj(h), arrowprops=dict(arrowstyle="->", color="tab:blue", lw=1.4))
            side.plot(*proj(h), "o", mfc="none", color="tab:blue", ms=9)
    side.invert_yaxis()
    side.set_xlim(-18, 18); side.set_ylim(22, -1)
    side.set_xlabel("radial distance along sheet plane, mm (doublet 0)")
    side.set_ylabel("depth below injector face, mm")
    side.set_title("Side view in the sheet plane of doublet 0\n(sheet = dashed red; green square = 5 mm target)", fontsize=9)
    side.grid(alpha=0.3)
fig.suptitle("MR-02 injector: diesel like-doublet sheets and GOX aim, 1.25 in ID bore. PREDICTED, straight-jet geometry only.", fontsize=12)
fig.tight_layout()
fig.savefig(__file__.replace("plot_geom.py", "impingement_geometry.png"), dpi=130)
print("saved")
