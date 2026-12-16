"""Top view (looking upstream at the face, +z into the page) of b40e1d7, the GOX-only 10 deg row and the angled rows. PREDICTED.
Writes top_angled.png. Holes drawn as their exit ellipses; lines are horizontal projections of the jets to I (diesel) and C (GOX),
arrow = resultant from C to the axis."""
import json, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Circle
import gen3d as G
import angled_report as AR

MM = 25.4


def draw_hole(ax, H, a, dia, color):
    tilt = math.acos(min(1.0, abs(a[2])))
    ang = math.degrees(math.atan2(a[1], a[0]))
    ax.add_patch(Ellipse((H[0] * MM, H[1] * MM), dia / math.cos(tilt) * MM, dia * MM, angle=ang, fc=color, ec="k", lw=0.6, alpha=0.8))


def element(ax, holes, I, C, axis_pt, color_d="tab:orange", color_g="tab:blue"):
    for rot in (False, True):
        tr = (lambda v: G.rot180(np.asarray(v, float))) if rot else (lambda v: np.asarray(v, float))
        for H, a, dia, kind in holes:
            H, a = tr(H), tr(a)
            draw_hole(ax, H, a, dia, color_d if kind == "d" else color_g)
            end = tr(I) if kind == "d" else tr(C)
            ax.plot([H[0] * MM, end[0] * MM], [H[1] * MM, end[1] * MM], color=color_d if kind == "d" else color_g, lw=1)
        c = tr(C)
        ax.annotate("", xy=(0, 0), xytext=(c[0] * MM, c[1] * MM), arrowprops=dict(arrowstyle="->", color="k", lw=1.2))
        i = tr(I)
        ax.plot(i[0] * MM, i[1] * MM, "k+", ms=6)


def panel(ax, title, holes, I, C, note):
    ax.add_patch(Circle((0, 0), G.R * MM, fill=False, lw=1.5))
    element(ax, holes, I, C, None)
    ax.set_aspect("equal")
    ax.set_xlim(-17, 17)
    ax.set_ylim(-17, 17)
    ax.set_title(title, fontsize=9)
    ax.text(-16.5, -16.5, note, fontsize=7, va="bottom")
    ax.set_xlabel("x (mm)", fontsize=7)
    ax.tick_params(labelsize=6)


def gen_holes(e):
    dd = G.doublet(e["r_i"], e["td"], e["lam"], e["chi"], e["lmax"])
    Gp, C, d = G.gox(dd, e["s_b"], e["rho"], e["psi"])
    return [(dd["H1"], dd["e1"], G.D_D, "d"), (dd["H2"], dd["e2"], G.D_D, "d"), (Gp, d, G.D_OX, "g")], dd["I"], C


if __name__ == "__main__":
    rows = {k: AR.full(s) for k, s in AR.SPECS.items()}
    fig, axs = plt.subplots(2, 3, figsize=(13, 9))
    axs = axs.ravel()
    names = list(rows)
    k0 = names[0]
    h, I, C = gen_holes(rows[k0])
    panel(axs[0], k0 + " (L/d 4)", h, I, C, "min web %.2f mm, GOX-jet gap %.2f mm" % (rows[k0]["web_min"] * MM, rows[k0]["gap"] * MM))
    r = [x for x in json.load(open("offset_fixed_L4_A.json")) if abs(x["psi"] - 10) < 1e-9][0]
    dd = G.doublet(0.22007692, -5, 0, 0, 4.0)
    p = math.radians(10)
    Gp = np.array([r["rho"] * math.cos(p), r["rho"] * math.sin(p), 0.0])
    C10 = np.array(r["C"])
    g10 = AR.gox_only_10()
    panel(axs[1], "GOX-only 10 deg (97f3d7a)", [(dd["H1"], dd["e1"], G.D_D, "d"), (dd["H2"], dd["e2"], G.D_D, "d"), (Gp, G.unit(C10 - Gp), G.D_OX, "g")],
          dd["I"], C10, "min web %.2f mm, GOX-jet gap %.2f mm" % (g10["web_min"] * MM, g10["gap"] * MM))
    for ax, k in zip(axs[2:], names[1:]):
        e = rows[k]
        h, I, C = gen_holes(e)
        panel(ax, "%s (L/d %g)\nth_d %g, lean %g, yaw %g, psi %.1f deg" % (k, e["lmax"], e["td"], e["lam"], e["chi"], e["psi"]), h, I, C,
              "min web %.2f mm, GOX-jet gap %.2f mm, max tilt %.1f deg" % (e["web_min"] * MM, e["gap"] * MM, e["tilt_max"]))
    fig.suptitle("MR-02 angled-element variants, top view, 1.25 in bore, PREDICTED. Orange diesel 1/16 in, blue GOX 5/32 in, + = diesel impingement point, arrow = element resultant to axis", fontsize=9)
    fig.tight_layout()
    fig.savefig("top_angled.png", dpi=150)
    print("top_angled.png")
