"""MR-02 two-family injector (t31u): regenerates one_element_2fam.png and top_2fam.png for the recommended row.
Needs only numpy, scipy, matplotlib.  Run:  python plot_2fam.py
Everything here is PREDICTED (see TWOFAM.md and D_injector.md section 18). Lengths in inches.

Layout: two identical elements 180 deg apart. Diesel (inboard) = two 1/16 in like-doublets stacked in the radial-axial
plane, flat-face holes at r_in and r_out, jets meet at I. GOX (outboard) = one hole per element at r_ox, angled inward
by theta_ox, hits the diesel fan face at C. The element resultant then runs from C to the axis point (0, Zf)."""
import math
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon

# ---- recommended row REC (twofam_report.py), Pc 4 bar -------------------------------------------------------------
D_D = 1 / 16                    # diesel drill, in (1.588 mm)
D_OX = 5 / 32                   # GOX drill, in (3.969 mm), 2 holes
TD, TOX = math.radians(-5), math.radians(30)  # inward positive (TD = -5: doublet tilted 5 deg outward)
HALF = math.radians(30)         # doublet half angle (60 deg included)
LMAX = 4.0                      # longest free jet length / d (Laser pick, outside SP-8089 5 to 7)
ZF = 1.0
R_OX = 0.488
BORE_R = 1.25 / 2
LS_IN = 29.58 / 25.4            # Sweeney sheet breakup length, in (PREDICTED, fully developed branch)
PD, POX = 0.5324, 1.9854        # N; diesel doublet momentum (2*mf/4*u*cos30) and GOX jet momentum at Pc 5 bar (design)
SPREAD = (20, 30, 35)           # ASSUMED fan half-angles, deg (tangential); 30 = chosen balance


def geometry(r_i):
    a1, a2 = TD - HALF, TD + HALF
    z_i = LMAX * D_D * math.cos(max(abs(a1), abs(a2)))
    r_in, r_out = r_i + z_i * math.tan(a1), r_i + z_i * math.tan(a2)
    n = np.array([math.cos(TD), math.sin(TD)]); b = np.array([-math.sin(TD), math.cos(TD)])
    d = np.array([-math.sin(TOX), math.cos(TOX)])
    I = np.array([r_i, z_i]); H = np.array([R_OX, 0.0])
    lam = np.dot(I - H, n) / np.dot(d, n)
    C = H + lam * d
    Md, Mo = PD * b, POX * d
    M = Md + Mo
    L = (I[0] * Md[1] - I[1] * Md[0]) + (C[0] * Mo[1] - C[1] * Mo[0])
    return dict(r_in=r_in, r_out=r_out, I=I, H=H, C=C, b=b, d=d, M=M, z_axis=-L / M[0], s=float(np.dot(C - I, b)),
                angle=math.degrees(math.atan2(-M[0], M[1])))


r_i = brentq(lambda x: geometry(x)["z_axis"] - ZF, 0.05, 0.45)
G = geometry(r_i)


def one_element(path="one_element_2fam.png"):
    f, ax = plt.subplots(figsize=(6, 7))
    ax.axvline(0, color="k", ls="-.", lw=0.8); ax.axvline(BORE_R, color="0.4", lw=3); ax.axvline(-BORE_R, color="0.4", lw=3)
    ax.text(0.01, -0.02, "centerline", fontsize=8); ax.text(BORE_R + 0.005, 0.1, "wall", fontsize=8, rotation=90)
    I, C, H = G["I"], G["C"], G["H"]
    for r in (G["r_in"], G["r_out"]):
        ax.plot([r, I[0]], [0, I[1]], color="tab:orange", lw=D_D * 72 * 0.9 + 0.5)
        ax.plot(r, 0, "s", color="tab:orange")
    sheet_end = I + min(LS_IN, 2.0) * G["b"]
    ax.plot([I[0], C[0]], [I[1], C[1]], color="tab:orange", lw=6, alpha=0.5, label="diesel sheet (fan face normal in this plane)")
    ax.plot([C[0], sheet_end[0]], [C[1], sheet_end[1]], color="tab:orange", lw=6, alpha=0.15)
    ax.plot(*H, "o", color="tab:blue")
    ax.annotate("", xy=C, xytext=H, arrowprops=dict(arrowstyle="->", color="tab:blue", lw=2.5))
    ax.plot([], [], color="tab:blue", lw=2.5, label="GOX 5/32 in at %d deg inward (drawn centreline)" % round(math.degrees(TOX)))
    # jet strip edges
    nrm = np.array([math.cos(TOX), math.sin(TOX)])
    for sgn in (-1, 1):
        e0 = H + sgn * nrm * D_OX / 2; e1 = C + sgn * nrm * D_OX / 2
        ax.plot([e0[0], e1[0]], [e0[1], e1[1]], color="tab:blue", lw=0.8, alpha=0.6)
    ax.annotate("", xy=(0, ZF), xytext=C, arrowprops=dict(arrowstyle="->", color="tab:green", lw=2.5, ls="--"))
    ax.plot([], [], color="tab:green", ls="--", label="element resultant, %.1f deg inward of axis" % G["angle"])
    ax.plot(0, ZF, "*", ms=14, color="tab:red", label="common axis point, Zf %.2f in" % ZF)
    ax.plot(*I, "x", color="k", ms=9, label="diesel impingement point")
    ax.plot(*C, "D", color="m", ms=5, label="GOX crosses sheet: s = %.1f mm = %.2f ls" % (G["s"] * 25.4, G["s"] / LS_IN))
    miss_end = H + (BORE_R + R_OX) / math.tan(TOX) * np.array([-math.sin(TOX), math.cos(TOX)]) / math.cos(TOX)
    ax.plot([C[0], miss_end[0]], [C[1], miss_end[1]], color="tab:blue", lw=0.8, ls=":", label="GOX if it misses the sheet")
    ax.set_xlim(-BORE_R - 0.05, BORE_R + 0.05); ax.set_ylim(2.2, -0.05); ax.set_aspect("equal")
    ax.set_xlabel("radius from centerline, in (mirror element not drawn)"); ax.set_ylabel("depth below injector face, in")
    ax.set_title("MR-02 two-family element (radial-axial plane), PREDICTED\nPc 5 bar, diesel 4x 1/16 in doublets at %d deg, GOX 2x 5/32 in at r %.3f in" % (round(math.degrees(TD)), R_OX), fontsize=9)
    ax.legend(fontsize=6.5, loc="lower center"); ax.grid(alpha=0.3)
    f.tight_layout(); f.savefig(path, dpi=130); plt.close(f)


def top_view(path="top_2fam.png"):
    f, ax = plt.subplots(figsize=(7.5, 7.5))
    ax.add_patch(Circle((0, 0), BORE_R, fill=False, lw=3, color="0.4"))
    I, C = G["I"], G["C"]
    A = np.array([0.0, ZF])
    t = np.linspace(0, 1, 60)
    pts = np.vstack([I + (C - I) * t[:, None], C + (A - C) * t[:, None]])
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    cols = {20: "tab:green", 30: "tab:orange", 35: "tab:red"}
    for sgn in (1, -1):                       # the two families, 180 deg apart (plan view: x radial, y tangential)
        for h in SPREAD:
            w = seg * math.tan(math.radians(h))
            xs = sgn * pts[:, 0]
            poly = np.vstack([np.c_[xs, w], np.c_[xs[::-1], -w[::-1]]])
            ax.add_patch(Polygon(poly, closed=True, fill=(h == 30), alpha=0.18 if h == 30 else 1.0, fc=cols[h], ec=cols[h], lw=1.2, ls="-" if h == 30 else "--",
                                 label="fan half-angle %d deg (ASSUMED), plan projection" % h if sgn == 1 else None))
        for r, c, m in ((G["r_in"], "tab:orange", "s"), (G["r_out"], "tab:orange", "s"), (R_OX, "tab:blue", "o")):
            ax.plot(sgn * r, 0, m, color=c, ms=6 if m == "s" else 9)
    ax.plot([], [], "s", color="tab:orange", label="diesel holes 1/16 in (inner, outer)"); ax.plot([], [], "o", color="tab:blue", ms=9, label="GOX holes 5/32 in")
    ax.plot(0, 0, "k+", ms=10)
    wf = {h: seg[-1] * math.tan(math.radians(h)) for h in SPREAD}
    ax.set_title("MR-02 two families, top view (looking down the bore), PREDICTED\n"
                 "slab at Zf %.2f in: width %s in at 20/30/35 deg; bore ID %.3f in" % (ZF, "/".join("%.2f" % (2 * wf[h]) for h in SPREAD), 2 * BORE_R), fontsize=9)
    ax.set_xlim(-BORE_R * 1.12, BORE_R * 1.12); ax.set_ylim(-0.85, 0.85); ax.set_aspect("equal")
    ax.set_xlabel("x, in (radial direction of the elements)"); ax.set_ylabel("y, in (fan spreads this way)")
    ax.legend(fontsize=7, loc="lower right"); ax.grid(alpha=0.3)
    f.tight_layout(); f.savefig(path, dpi=130); plt.close(f)


if __name__ == "__main__":
    print("r_I %.4f in, r_in %.4f, r_out %.4f, r_ox %.4f, C (%.3f, %.3f), s %.1f mm, Zf check %.4f in, resultant %.1f deg" % (
        r_i, G["r_in"], G["r_out"], R_OX, G["C"][0], G["C"][1], G["s"] * 25.4, G["z_axis"], G["angle"]))
    one_element(); top_view()
    print("wrote one_element_2fam.png top_2fam.png")
