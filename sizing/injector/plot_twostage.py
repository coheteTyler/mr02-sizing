"""Top and side views of the two-stage impingement candidates. PREDICTED."""
import math, pickle
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import twostage as t

IN = t.IN


def radial_coord(el, p):
    return float(p @ el.er)


def draw(ax_top, ax_side, built, zf, title, Pg, Pd, half_deg=30.0):
    th = np.linspace(0, 2 * math.pi, 200)
    ax_top.plot(t.BORE_R / IN * np.cos(th), t.BORE_R / IN * np.sin(th), "k", lw=1.5)
    for el, js in built:
        for h in el.holes:
            ax_top.add_patch(plt.Circle((h[0] / IN, h[1] / IN), t.D_DIESEL / 2 / IN, color="tab:red", alpha=0.8))
            ax_top.plot([h[0] / IN, el.imp[0] / IN], [h[1] / IN, el.imp[1] / IN], "r-", lw=0.6)
        ax_top.plot(el.imp[0] / IN, el.imp[1] / IN, "rx", ms=6)
        for j in js:
            ax_top.add_patch(plt.Circle((j.hole[0] / IN, j.hole[1] / IN), j.radius / IN, fill=False, color="tab:blue", lw=1.2))
            ax_top.annotate("", xy=(j.target[0] / IN, j.target[1] / IN), xytext=(j.hole[0] / IN, j.hole[1] / IN),
                            arrowprops=dict(arrowstyle="->", color="tab:blue", lw=1))
    ax_top.set_aspect("equal"); ax_top.set_xlim(-0.75, 0.75); ax_top.set_ylim(-0.75, 0.75)
    ax_top.set_title(title + "\ntop view: diesel holes red, GOX holes blue circles, GOX paths blue arrows", fontsize=8)
    ax_top.set_xlabel("x, in"); ax_top.set_ylabel("y, in"); ax_top.grid(alpha=0.3)

    # side view in the radial plane of element 0, plus element opposite projected: use signed radial coordinate
    ax_side.axvline(0, color="k", lw=0.8, ls=":")
    for sgn in (-1, 1):
        ax_side.axvline(sgn * t.BORE_R / IN, color="k", lw=1.5)
    cols = ["tab:red", "tab:green", "tab:purple"]
    views = [(built[0], cols[0], 1.0), (built[0], cols[0], -1.0)]
    for (el, js), c, side in views:
        radial_coord = (lambda side: (lambda el, p: side * float(p @ el.er)))(side)
        # signed radius: project onto element 0's radial axis? Use own radial coord, drawn positive for k=0,
        # and for display of convergence draw each element's radial plane unfolded: radius positive.
        imp_r = radial_coord(el, el.imp) / IN
        z_imp = el.imp[2] / IN
        M, L = t.momentum_system(el, js, Pd, Pg)
        # resultant line: point on line closest to origin -> use imp as start if line passes near it; draw from the
        # momentum-weighted point. Use the point on the line closest to the axis point.
        A = np.array([0, 0, zf])
        # closest point on line to A: line passes through... find point X0 on line nearest origin:
        # X0 = (M x L)/|M|^2
        X0 = np.cross(M, L) / (M @ M)
        d = M / np.linalg.norm(M)
        sA = (A - X0) @ d
        P_end = X0 + sA * d
        # start the arrow at the deepest GOX target or impingement, whichever is further downstream
        z_start = max([el.imp[2]] + [j.target[2] for j in js])
        s_start = (z_start - X0[2]) / d[2] if abs(d[2]) > 1e-9 else 0
        P_start = X0 + s_start * d
        rr = lambda P: radial_coord(el, P) / IN
        # sheet centreline and edges
        for name, dpsi, ls in (("c", 0, "-"), ("e", half_deg, "--"), ("e", -half_deg, "--")):
            a = math.radians(dpsi)
            dd = math.cos(a) * el.bis + math.sin(a) * el.span
            zs = np.linspace(el.imp[2], zf * 1.15, 20)
            pts = [el.imp + (z - el.imp[2]) / dd[2] * dd for z in zs if dd[2] > 0]
            ax_side.plot([radial_coord(el, p) / IN for p in pts], [p[2] / IN for p in pts], ls, color=c, lw=0.8, alpha=0.7)
        # diesel jets
        for h in el.holes:
            ax_side.plot([radial_coord(el, h) / IN, imp_r], [0, z_imp], color=c, lw=0.6)
        for j in js:
            ax_side.plot([radial_coord(el, j.hole) / IN, radial_coord(el, j.target) / IN], [0, j.target[2] / IN],
                         color="tab:blue", lw=0.8, alpha=0.8)
            ax_side.plot(radial_coord(el, j.target) / IN, j.target[2] / IN, "s", color="tab:blue", ms=3)
        ax_side.annotate("", xy=(rr(P_end), P_end[2] / IN), xytext=(rr(P_start), P_start[2] / IN),
                         arrowprops=dict(arrowstyle="-|>", color=c, lw=2))
    ax_side.plot(0, zf / IN, "k*", ms=12)
    ax_side.annotate("axis point Zf = %.2f in" % (zf / IN), xy=(0, zf / IN), xytext=(0.05, zf / IN + 0.08), fontsize=8)
    ax_side.set_ylim(max(1.7, zf / IN * 1.3), -0.05)
    ax_side.set_xlim(-0.7, 0.7)
    ax_side.set_xlabel("radial distance from axis, in (element section; left = mirror image, the 3 elements are 120 deg apart)")
    ax_side.set_ylabel("depth below face, in")
    ax_side.set_title("side view: sheets (solid centreline, dashed edges +-%d deg), thick arrows = element resultants" % half_deg, fontsize=8)
    ax_side.grid(alpha=0.3)


def pick_one(zf, Pd=3.786136042756665, Pg=8.757):
    sols = t.momentum_solutions(zf, "one", 0.1875 * IN, Pd, Pg)
    ok = [s for s in sols if all(v >= -1e-12 for k, v in s[2].items() if k != "alpha")]
    outb = []
    for s in ok:
        el, js = s[4][0]
        if float(js[0].hole @ el.er) >= float(js[0].target @ el.er):
            outb.append(s)
    pool = outb or ok
    # median cant
    pool.sort(key=lambda s: s[3].beta)
    return pool[len(pool) // 2] if pool else None


def pick_two(zf, Pd=3.786136042756665, Pg=4.218):
    sols = t.momentum_solutions(zf, "two", 0.136 * IN, Pd, Pg)
    def viol(s):
        v = 0.0
        for k, val in s[2].items():
            v += (1e-3 if val < 0 else 0) if k in ("plan", "nearest") else max(-val, 0) * (1e-3 if k == "alpha" else 1)
        return v
    return min(sols, key=viol) if sols else None


if __name__ == "__main__":
    fig, axs = plt.subplots(2, 3, figsize=(16, 10))
    for col, zf_in in enumerate((0.5, 1.0, 1.5)):
        s = pick_one(zf_in * IN)
        if s is None:
            continue
        draw(axs[0, col], axs[1, col], s[4], zf_in * IN,
             "Zf %.2f in: 3 x 3/16 GOX, one per element, cant %.1f deg" % (zf_in, math.degrees(s[3].beta)), 8.757, 3.786136042756665)
    fig.suptitle("MR-02 two-stage impingement, one GOX jet per element (edge-on, alpha 90 deg). PREDICTED, straight streams", fontsize=11)
    fig.tight_layout()
    fig.savefig("twostage_one_gox.png", dpi=130)
    fig, axs = plt.subplots(2, 3, figsize=(16, 10))
    for col, zf_in in enumerate((0.5, 1.0, 1.5)):
        s = pick_two(zf_in * IN)
        if s is None:
            continue
        bad = ",".join(sorted(k for k, v in s[2].items() if v < -1e-12))
        draw(axs[0, col], axs[1, col], s[4], zf_in * IN,
             "Zf %.2f in: 6 x #29 GOX, two per element, cant %.1f deg\nviolates: %s" % (zf_in, math.degrees(s[3].beta), bad), 4.218, 3.786136042756665)
    fig.suptitle("MR-02 two-stage impingement, two GOX jets per element: momentum solutions, constraints NOT met. PREDICTED", fontsize=11)
    fig.tight_layout()
    fig.savefig("twostage_two_gox.png", dpi=130)
    print("saved")
