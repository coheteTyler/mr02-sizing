"""Top and side views of Laser's radial-axial topology at the downsized point. PREDICTED."""
import math, pickle
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import radial_layout as R
import radial_family as F

IN = R.IN
PD, POX = 2.096, 2.214


def draw(ax_top, ax_side, e, zf, half=30.0):
    dz = R.Design(0.0210 * IN, 0.1040 * IN, e["rc"] * IN, e["r_ox"] * IN)
    td, tox = math.radians(e["td"]), math.radians(e["tox"])
    th = np.linspace(0, 2 * np.pi, 200)
    ax_top.plot(0.625 * np.cos(th), 0.625 * np.sin(th), "k", lw=1.5)
    for k in range(3):
        phi = np.pi / 2 + k * 2 * np.pi / 3
        er = np.array([np.cos(phi), np.sin(phi)])
        et = np.array([-np.sin(phi), np.cos(phi)])
        g = R.diesel_geometry(dz, td)
        for h in g["holes"]:
            p = h[0] / IN * er
            ax_top.add_patch(plt.Circle(p, 0.0210 / 2, color="tab:red"))
        # sheet footprint: tangential spread +-half from impingement, projected: draw tangential line through impingement
        imp_r = g["imp"][0] / IN
        c = imp_r * er
        w = 0.12
        ax_top.plot([c[0] - w * et[0], c[0] + w * et[0]], [c[1] - w * et[1], c[1] + w * et[1]], "r-", lw=2, alpha=0.6)
        p = e["r_ox"] * er
        ax_top.add_patch(plt.Circle(p, 0.1040 / 2, fill=False, color="tab:blue", lw=1.5))
        tgt = e["r_cross"] * er
        ax_top.annotate("", xy=tgt, xytext=p, arrowprops=dict(arrowstyle="->", color="tab:blue"))
    ax_top.set_aspect("equal"); ax_top.set_xlim(-0.75, 0.75); ax_top.set_ylim(-0.75, 0.75)
    ax_top.set_title("top view, Zf %.2f in: diesel holes red, sheets tangential (red bars),\nGOX holes blue, GOX paths blue arrows" % zf, fontsize=8)
    ax_top.set_xlabel("x, in"); ax_top.set_ylabel("y, in"); ax_top.grid(alpha=0.3)

    for side in (1, -1):
        g = R.diesel_geometry(dz, td)
        for h, d in zip(g["holes"], g["jet_dirs"]):
            L = g["L"]
            ax_side.plot([side * h[0] / IN, side * g["imp"][0] / IN], [h[1] / IN, g["imp"][1] / IN], "r-", lw=0.8)
        # sheet centreline from impingement along bisector
        b = g["bis"]
        ss = np.linspace(0, 0.06, 10)
        pts = [g["imp"] + s * b for s in ss]
        ax_side.plot([side * p[0] / IN for p in pts], [p[1] / IN for p in pts], "r-", lw=1.2)
        # GOX
        c = R.gox_crossing(dz, td, tox)
        ax_side.plot([side * dz.r_ox / IN, side * c["point"][0] / IN], [0, c["point"][1] / IN], "b-", lw=1.2)
        ax_side.plot(side * c["point"][0] / IN, c["point"][1] / IN, "bs", ms=4)
        # resultant from crossing to axis point
        res = R.resultant(dz, td, tox, PD, POX)
        ax_side.annotate("", xy=(0, res["z_axis"] / IN), xytext=(side * c["point"][0] / IN, c["point"][1] / IN),
                         arrowprops=dict(arrowstyle="-|>", color="tab:green", lw=2))
    for sgn in (-1, 1):
        ax_side.axvline(sgn * 0.625, color="k", lw=1.5)
    ax_side.axvline(0, color="k", ls=":", lw=0.8)
    ax_side.plot(0, zf, "k*", ms=12)
    ax_side.set_ylim(max(1.7, zf * 1.3), -0.05); ax_side.set_xlim(-0.7, 0.7)
    ax_side.set_title("side view, section through one element (mirrored): theta_d %.0f°, theta_ox %.0f°\nresultant angle %.1f° inward, green arrows to axis point" % (e["td"], e["tox"], e["angle"]), fontsize=8)
    ax_side.set_xlabel("radial distance, in"); ax_side.set_ylabel("depth below face, in"); ax_side.grid(alpha=0.3)


if __name__ == "__main__":
    picks = {0.5: (55, 5), 1.0: (35, 5), 1.5: (30, 10)}
    fig, axs = plt.subplots(2, 3, figsize=(16, 10))
    for col, (zf, (td, tox)) in enumerate(picks.items()):
        e = F.solve_rc(zf, td, tox, 0.15, PD, POX)
        draw(axs[0, col], axs[1, col], e, zf)
    fig.suptitle("MR-02 downsized (0.10 kg/s, Pc 4 bar): Laser radial-axial topology, GOX hole r 0.15 in. PREDICTED", fontsize=11)
    fig.tight_layout()
    fig.savefig("radial_layout.png", dpi=130)
    print("saved")
