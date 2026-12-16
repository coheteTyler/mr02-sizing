"""Panel c (A yaw only): predicted diesel like-doublet fan and GOX jet impingement on it. PREDICTED.
Fan = ASSUMED straight-ray spread, 30 deg half-angle (CORRELATIONS.md 5), with 20 deg dashed.
Writes c_fans.png. Views: top (looking upstream), face-on to the sheet plane, side along the sheet normal."""
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Circle, Polygon
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import gen3d as G
import angled_report as AR

MM = 25.4
SPEC = AR.SPECS["A yaw only (recommended)"]


def path_pts(dd, C, A, n=200):
    I = dd["I"]
    pts = np.vstack([np.linspace(I, C, n), np.linspace(C, A, n + 1)[1:]])
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    return pts, seg


def fan_edges(dd, C, A, phi):
    pts, seg = path_pts(dd, C, A)
    w = seg * math.tan(math.radians(phi))
    f = dd["f"]
    return pts + w[:, None] * f, pts - w[:, None] * f, pts, w


def main():
    e = AR.full(SPEC)
    dd = G.doublet(e["r_i"], e["td"], e["lam"], e["chi"], e["lmax"])
    Gp, C, d = G.gox(dd, e["s_b"], e["rho"], e["psi"])
    I = dd["I"]
    A = np.array([0.0, 0.0, e["z_axis"]])
    b, n, f = dd["b"], dd["n"], dd["f"]

    fig = plt.figure(figsize=(16, 6.2))
    ax1 = fig.add_subplot(1, 3, 1)
    ax2 = fig.add_subplot(1, 3, 2)
    ax3 = fig.add_subplot(1, 3, 3, projection="3d")

    # ---------- top view ----------
    ax1.add_patch(Circle((0, 0), G.R * MM, fill=False, lw=1.5))
    for rot in (False, True):
        tr = G.rot180 if rot else (lambda v: np.asarray(v, float))
        for H, a, dia, col in ((dd["H1"], dd["e1"], G.D_D, "tab:orange"), (dd["H2"], dd["e2"], G.D_D, "tab:orange"), (Gp, d, G.D_OX, "tab:blue")):
            Ht, at = tr(H), tr(a)
            tilt = math.acos(min(1.0, abs(at[2])))
            ax1.add_patch(Ellipse((Ht[0] * MM, Ht[1] * MM), dia / math.cos(tilt) * MM, dia * MM,
                                  angle=math.degrees(math.atan2(at[1], at[0])), fc=col, ec="k", lw=0.6, alpha=0.85))
        It = tr(I)
        for H in (dd["H1"], dd["H2"]):
            Ht = tr(H)
            ax1.plot([Ht[0] * MM, It[0] * MM], [Ht[1] * MM, It[1] * MM], color="tab:orange", lw=1.2)
        Gt, Ct, At = tr(Gp), tr(C), tr(A)
        ax1.plot([Gt[0] * MM, Ct[0] * MM], [Gt[1] * MM, Ct[1] * MM], color="tab:blue", lw=1.6)
        for phi, ls, al in ((30, "-", 0.35), (20, "--", 0.0)):
            ep, em, pts, w = fan_edges(dd, C, A, phi)
            ep, em, pts = np.array([tr(p) for p in ep]), np.array([tr(p) for p in em]), np.array([tr(p) for p in pts])
            if phi == 30:
                poly = np.vstack([ep, em[::-1]])
                ax1.add_patch(Polygon(poly[:, :2] * MM, closed=True, fc="tab:orange", ec="none", alpha=al))
            ax1.plot(ep[:, 0] * MM, ep[:, 1] * MM, color="darkorange", lw=1.0, ls=ls)
            ax1.plot(em[:, 0] * MM, em[:, 1] * MM, color="darkorange", lw=1.0, ls=ls)
            ax1.plot([ep[-1, 0] * MM, em[-1, 0] * MM], [ep[-1, 1] * MM, em[-1, 1] * MM], color="darkorange", lw=1.0, ls=ls)
        ax1.plot([It[0] * MM, At[0] * MM], [It[1] * MM, At[1] * MM], color="saddlebrown", lw=0.8, ls=":")
        ax1.plot(It[0] * MM, It[1] * MM, "k+", ms=8, mew=1.5)
        ax1.plot(Ct[0] * MM, Ct[1] * MM, "o", mfc="none", mec="tab:blue", ms=9, mew=1.5)
        ax1.annotate("", xy=(0, 0), xytext=(Ct[0] * MM, Ct[1] * MM), arrowprops=dict(arrowstyle="->", color="k", lw=1.1))
    ax1.plot(0, 0, "kx", ms=6)
    ax1.set_aspect("equal")
    ax1.set_xlim(-17, 17); ax1.set_ylim(-17, 17)
    ax1.set_title("Top view, looking upstream\n+ diesel impingement I,  blue circle = GOX hits sheet at C", fontsize=9)
    ax1.set_xlabel("x (mm)"); ax1.set_ylabel("y (mm)")

    # ---------- face-on to the sheet: coordinates (along b, along f) from I ----------
    def sheet_xy(P):
        v = np.asarray(P, float) - I
        return v @ b * MM, v @ f * MM

    # diesel holes projected onto sheet plane (they lie in the jet plane, which contains b and n, so their
    # in-plane projection is along b; draw the jets in the jet plane separately is not this view)
    for phi, ls in ((30, "-"), (20, "--")):
        ep, em, pts, w = fan_edges(dd, C, A, phi)
        E1 = np.array([sheet_xy(p) for p in ep])
        E2 = np.array([sheet_xy(p) for p in em])
        if phi == 30:
            ax2.add_patch(Polygon(np.vstack([E1, E2[::-1]]), closed=True, fc="tab:orange", ec="none", alpha=0.35))
        ax2.plot(E1[:, 0], E1[:, 1], color="darkorange", lw=1.2, ls=ls, label="fan edge, %d° half-angle" % phi)
        ax2.plot(E2[:, 0], E2[:, 1], color="darkorange", lw=1.2, ls=ls)
        ax2.plot([E1[-1, 0], E2[-1, 0]], [E1[-1, 1], E2[-1, 1]], color="darkorange", lw=1.0, ls=ls)

    # diesel jets: they lie in the plane of b and n. Face-on view is along n, so jets project onto b.
    for H in (dd["H1"], dd["H2"]):
        hx, hy = sheet_xy(H)
        ax2.plot([hx, 0], [hy, 0], color="tab:orange", lw=2.0)
        ax2.plot(hx, hy, "o", color="tab:orange", ms=5, mec="k")

    # GOX jet footprint on the sheet: intersection of the cylinder (axis G->C, radius D_OX/2) with the sheet plane.
    # Sheet plane through I with normal n. Parametrize the footprint.
    # Cylinder: points X = G + t d + r, r perpendicular to d, |r| <= D_OX/2.
    # Intersection with plane (X - I) . n = 0.
    # Build orthonormal basis perp to d.
    tmp = np.array([0.0, 0.0, 1.0]) if abs(d[2]) < 0.9 else np.array([1.0, 0, 0])
    u1 = G.unit(np.cross(d, tmp))
    u2 = np.cross(d, u1)
    foot = []
    for th in np.linspace(0, 2 * math.pi, 240):
        rvec = (G.D_OX / 2) * (math.cos(th) * u1 + math.sin(th) * u2)
        # (G + t d + rvec - I) . n = 0
        denom = float(d @ n)
        t = -float((Gp + rvec - I) @ n) / denom
        X = Gp + t * d + rvec
        foot.append(sheet_xy(X))
    foot = np.array(foot)
    ax2.add_patch(Polygon(foot, closed=True, fc="tab:blue", ec="tab:blue", alpha=0.45, label="GOX jet footprint on sheet"))
    s_f = []
    w_f = []
    for th in np.linspace(0, 2 * math.pi, 240):
        rvec = (G.D_OX / 2) * (math.cos(th) * u1 + math.sin(th) * u2)
        t = -float((Gp + rvec - I) @ n) / float(d @ n)
        X = Gp + t * d + rvec
        s_f.append(float((X - I) @ b)); w_f.append(float((X - I) @ f))
    s_f, w_f = np.array(s_f), np.array(w_f)
    out = np.abs(w_f) > s_f * math.tan(math.radians(30))
    ax2.plot(s_f[out] * MM, w_f[out] * MM, ".", color="crimson", ms=3, label="footprint edge outside 30° fan")

    Ix, Iy = sheet_xy(I)
    Cx, Cy = sheet_xy(C)
    Ax, Ay = sheet_xy(A)
    ax2.plot(Ix, Iy, "k+", ms=9, mew=1.6)
    ax2.annotate("I  diesel impingement", (Ix, Iy), textcoords="offset points", xytext=(6, -12), fontsize=8)
    ax2.plot(Cx, Cy, "o", mfc="none", mec="navy", ms=8, mew=1.4)
    ax2.annotate("C  GOX on sheet", (Cx, Cy), textcoords="offset points", xytext=(6, 6), fontsize=8, color="navy")
    ax2.plot(Ax, Ay, "kx", ms=6)
    ax2.annotate("axis crossing", (Ax, Ay), textcoords="offset points", xytext=(6, 4), fontsize=8)
    Gx, Gy = sheet_xy(Gp)
    ax2.set_aspect("equal")
    ax2.set_xlabel("along sheet centreline, from I (mm)")
    ax2.set_ylabel("across sheet, along spread direction f (mm)")
    ax2.set_title("Face-on to the diesel sheet plane\n30° fan solid, 20° fan dashed (both ASSUMED)", fontsize=9)
    ax2.legend(fontsize=7, loc="upper left")
    ax2.grid(alpha=0.25)

    # ---------- 3D ----------
    for rot in (False, True):
        tr = G.rot180 if rot else (lambda v: np.asarray(v, float))
        It = tr(I)
        for H in (dd["H1"], dd["H2"]):
            Ht = tr(H)
            ax3.plot([Ht[0] * MM, It[0] * MM], [Ht[1] * MM, It[1] * MM], [Ht[2] * MM, It[2] * MM], color="tab:orange", lw=1.6)
        Gt, Ct = tr(Gp), tr(C)
        ax3.plot([Gt[0] * MM, Ct[0] * MM], [Gt[1] * MM, Ct[1] * MM], [Gt[2] * MM, Ct[2] * MM], color="tab:blue", lw=2.0)
        ep, em, pts, w = fan_edges(dd, C, A, 30)
        ep = np.array([tr(p) for p in ep]); em = np.array([tr(p) for p in em])
        verts = [list(zip(np.r_[ep[:, 0], em[::-1, 0]] * MM, np.r_[ep[:, 1], em[::-1, 1]] * MM, np.r_[ep[:, 2], em[::-1, 2]] * MM))]
        ax3.add_collection3d(Poly3DCollection(verts, fc="tab:orange", ec="darkorange", alpha=0.35, lw=0.6))
        ax3.scatter(*[It[i] * MM for i in range(3)], c="k", marker="+", s=40)
        ax3.scatter(*[Ct[i] * MM for i in range(3)], facecolors="none", edgecolors="navy", s=40)
    # bore cylinder hint: circle at z=0
    th = np.linspace(0, 2 * math.pi, 200)
    ax3.plot(G.R * MM * np.cos(th), G.R * MM * np.sin(th), 0, color="k", lw=1.0)
    ax3.set_xlabel("x (mm)"); ax3.set_ylabel("y (mm)"); ax3.set_zlabel("z downstream (mm)")
    ax3.set_title("3D, both elements\norange = diesel fan 30°, blue = GOX jet", fontsize=9)
    ax3.view_init(elev=22, azim=-60)
    try:
        ax3.set_box_aspect((1, 1, 0.8))
    except Exception:
        pass

    fig.suptitle("Panel c, A yaw only (th_d −13°, lean 0°, yaw 40°, L/d 4), 1.25 in bore, Pc 5 bar, PREDICTED. "
                 "Fan spread is the ASSUMED straight-ray half-angle, not a measured fan.", fontsize=10)
    fig.tight_layout()
    fig.savefig("c_fans.png", dpi=150)
    print("c_fans.png")
    print("I", I * MM, "C", C * MM, "A", A * MM, "G", Gp * MM)
    print("s_b in", e["s_b"], "z_axis", e["z_axis"], "graze", e["graze"])
    hw30 = float(np.linalg.norm(C - I)) * math.tan(math.radians(30))
    print("sheet half-width at C, 30 deg, mm", hw30 * MM)
    print("footprint extent along f mm", foot[:, 1].min(), foot[:, 1].max())
    print("footprint extent along b mm", foot[:, 0].min(), foot[:, 0].max())
    print("on30", e["on30"], "hit30", e["hit30"], "on20", e["on20"])


if __name__ == "__main__":
    main()
