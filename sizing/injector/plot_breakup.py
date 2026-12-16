"""Top and side views of the recommended rows with the t19u breakup constraint, plus a zoom of the impingement region. PREDICTED."""
import math, pickle
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import radial_layout as R, breakup as B, downsize_geom as G
import plot_radial as P

IN = R.IN


def zoom(ax, e, d_ox, ls, pc_label):
    dz = R.Design(0.021 * IN, d_ox * IN, e["rc"] * IN, e["r_ox_solved"] * IN)
    td, tox = math.radians(e["td"]), math.radians(e["tox"])
    g = R.diesel_geometry(dz, td)
    b = g["bis"]
    n = np.array([-b[1], b[0]])
    imp = g["imp"]
    # diesel jets as strips
    for h, jd in zip(g["holes"], g["jet_dirs"]):
        nn = np.array([-jd[1], jd[0]]) * dz.d_diesel / 2
        for s in (-1, 1):
            ax.plot([(h + s * nn)[0] / IN, (imp + s * nn)[0] / IN], [(h + s * nn)[1] / IN, (imp + s * nn)[1] / IN], "r-", lw=0.8)
        ax.plot([h[0] / IN, imp[0] / IN], [h[1] / IN, imp[1] / IN], "r--", lw=0.5)
    # sheet centreline from impingement to 1.3 ls, breakup marked
    ss = np.linspace(0, 1.3 * ls, 10)
    pts = [imp + s * b for s in ss]
    ax.plot([p[0] / IN for p in pts], [p[1] / IN for p in pts], "r-", lw=2, label="diesel sheet centreline")
    pb = imp + ls * b
    tk = 0.025 * IN
    ax.plot([(pb[0] - tk * n[0]) / IN, (pb[0] + tk * n[0]) / IN], [(pb[1] - tk * n[1]) / IN, (pb[1] + tk * n[1]) / IN], "m-", lw=3)
    ax.annotate("sheet breakup\n(ls %.2f mm)" % (ls * 1e3), (pb[0] / IN, pb[1] / IN), textcoords="offset points", xytext=(6, 4), fontsize=7, color="m")
    # GOX strip
    c = R.gox_crossing(dz, td, tox)
    d = c["dir"]
    nn = np.array([-d[1], d[0]]) * dz.d_gox / 2
    end = c["hole"] + (c["dist"] * 1.15) * d
    for s in (-1, 1):
        ax.plot([(c["hole"] + s * nn)[0] / IN, (end + s * nn)[0] / IN], [(c["hole"] + s * nn)[1] / IN, (end + s * nn)[1] / IN], "b-", lw=0.8)
    ax.plot([c["hole"][0] / IN, end[0] / IN], [c["hole"][1] / IN, end[1] / IN], "b--", lw=0.6)
    ax.plot(imp[0] / IN, imp[1] / IN, "ro", ms=5)
    ax.plot(c["point"][0] / IN, c["point"][1] / IN, "bs", ms=5)
    ax.annotate("doublet impingement", (imp[0] / IN, imp[1] / IN), textcoords="offset points", xytext=(-30, -22), fontsize=7, color="r")
    ax.annotate("GOX crossing\n%.2f mm = %.2f ls" % (e["s_down"] * 25.4, e["frac"]), (c["point"][0] / IN, c["point"][1] / IN),
                textcoords="offset points", xytext=(8, -18), fontsize=7, color="b")
    cx, cz = imp[0] / IN, imp[1] / IN
    ax.set_xlim(cx + 0.20, cx - 0.20)   # r increases to the left as in side view? keep r decreasing right: inward is left
    ax.set_xlim(cx - 0.20, cx + 0.20)
    ax.set_ylim(cz + 0.32, -0.01)
    ax.set_aspect("equal")
    ax.set_title("%s: zoom, Zf %.2f in, theta_d %.0f, theta_ox %.0f\nGOX #37 strip (blue) vs unmerged diesel jets (red)" % (pc_label, e["zf"], e["td"], e["tox"]), fontsize=8)
    ax.set_xlabel("r, in"); ax.set_ylabel("depth, in"); ax.grid(alpha=0.3)


if __name__ == "__main__":
    ls = B.sheet_breakup(G.momenta()["uf"], 0.021 * IN)["ls"]
    fig, axs = plt.subplots(2, 3, figsize=(17, 11))
    for col, (pc, zf, td, tox) in enumerate(((4, 0.5, 50, 5), (4, 0.75, 40, 5), (5, 0.5, 50, 5))):
        out = pickle.load(open("breakup_limit_pc%d.pkl" % pc, "rb"))
        e = [r for r in out if r["zf"] == zf and r["td"] == td and r["tox"] == tox and r["gox"] == "#37"][0]
        e = dict(e); e["r_ox"] = e["r_ox_solved"]
        P.PD, P.POX = e["Pd"], e["Pox"]
        P.draw(axs[0, col], axs[1, col], e, zf)
    fig.suptitle("MR-02 downsized 0.10 kg/s: radial-axial topology with GOX crossing inside the sheet breakup length. PREDICTED", fontsize=11)
    fig.tight_layout()
    fig.savefig("radial_breakup_layout.png", dpi=120)

    fig, axs = plt.subplots(1, 3, figsize=(16, 6))
    for col, (pc, zf, td, tox) in enumerate(((4, 0.5, 50, 5), (4, 0.75, 40, 5), (5, 0.5, 50, 5))):
        out = pickle.load(open("breakup_limit_pc%d.pkl" % pc, "rb"))
        e = [r for r in out if r["zf"] == zf and r["td"] == td and r["tox"] == tox and r["gox"] == "#37"][0]
        zoom(axs[col], e, 0.104, ls, "Pc %d bar" % pc)
    fig.tight_layout()
    fig.savefig("radial_breakup_zoom.png", dpi=120)
    print("saved")
