"""Top view of the two-element injector with GOX ports offset azimuthally (Laser pt35u). PREDICTED.
Needs numpy, scipy, matplotlib only. Run: python plot_offset.py  -> top_offset.png
Left panel: b40e1d7 row (offset 0). Right panel: recommended offset 10 deg. Both elements shown, 180 deg rotational symmetry."""
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, Polygon

BORE_R = 0.625
D_D, D_OX = 1 / 16, 5 / 32
TOX = math.radians(30)
FAN = 30
# rows: (label, psi deg, rho_ox, r_in, r_out, r_I, C_xy, z_axis point, plane azimuth deg, path half width at Zf)
ROWS = [
    ("b40e1d7: offset 0 deg", 0.0, 0.4880, 0.0767, 0.3156, 0.2201, (0.2398, 0.0), 0.0),
    ("recommended: offset 10 deg", 10.0, 0.4866, 0.0767, 0.3156, 0.2201, (0.2391, 0.0422), -10.49),
]
SLAB_HALF = {0.0: 0.4875, 10.0: 0.4903}   # fan half-width at Zf, 30 deg fan, in (from offset_sweep output)


def rot(p, a):
    c, s = math.cos(a), math.sin(a)
    return np.array([c * p[0] - s * p[1], s * p[0] + c * p[1]])


def draw(ax, label, psi, rho, r_in, r_out, r_i, C, plane_az):
    ax.add_patch(Circle((0, 0), BORE_R, fill=False, lw=3, color="0.4"))
    p = math.radians(psi)
    for k, base in enumerate((0.0, math.pi)):
        # diesel holes on the element's radial line
        for rr in (r_in, r_out):
            q = rot(np.array([rr, 0.0]), base)
            ax.plot(*q, "s", color="tab:orange", ms=6)
        # diesel radial line
        q1 = rot(np.array([0.0, 0.0]), base); q2 = rot(np.array([BORE_R, 0.0]), base)
        ax.plot([q1[0], q2[0]], [q1[1], q2[1]], color="tab:orange", lw=0.7, ls=":", label="diesel doublet radial line" if k == 0 else None)
        # GOX hole offset by psi (same rotational sense for both elements)
        H = rot(np.array([rho * math.cos(p), rho * math.sin(p)]), base)
        ax.add_patch(Circle(H, D_OX / 2, fill=False, ec="tab:blue", lw=1.5))
        ax.plot(*H, "o", color="tab:blue", ms=4)
        # GOX jet projection: from H inward in its own meridional plane to the crossing C
        Cq = rot(np.array(C), base)
        ax.annotate("", xy=Cq, xytext=H, arrowprops=dict(arrowstyle="->", color="tab:blue", lw=2))
        # resultant projection from C to the axis
        ax.annotate("", xy=(0, 0), xytext=Cq, arrowprops=dict(arrowstyle="->", color="tab:green", lw=2, ls="--"))
        ax.plot(*Cq, "D", color="m", ms=4)
        # fan footprint at Zf: slab perpendicular to the resultant plane, half width SLAB_HALF
        az = base + math.radians(plane_az)
        w = SLAB_HALF[psi]
        n = np.array([-math.sin(az), math.cos(az)])
        ax.plot([-w * n[0], w * n[0]], [-w * n[1], w * n[1]], color="tab:red", lw=6, alpha=0.35, solid_capstyle="butt",
                label="slab at Zf, 30 deg fan (width)" if k == 0 else None)
    ax.plot([], [], "s", color="tab:orange", label="diesel holes 1/16 in")
    ax.plot([], [], "o", color="tab:blue", label="GOX holes 5/32 in")
    ax.plot([], [], color="tab:blue", lw=2, label="GOX jet projection, aimed in its own meridional plane")
    ax.plot([], [], color="tab:green", lw=2, ls="--", label="element resultant projection to axis")
    ax.plot([], [], "D", color="m", ms=4, label="GOX crosses diesel sheet")
    ax.plot(0, 0, "k+", ms=10)
    ax.set_xlim(-0.72, 0.72); ax.set_ylim(-0.72, 0.72); ax.set_aspect("equal")
    ax.set_title(label + ", PREDICTED", fontsize=10)
    ax.set_xlabel("x, in"); ax.set_ylabel("y, in")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=6.5, loc="lower left")


if __name__ == "__main__":
    f, axs = plt.subplots(1, 2, figsize=(14, 7.2))
    for ax, row in zip(axs, ROWS):
        draw(ax, *row)
    f.suptitle("MR-02 two elements, top view: GOX ports offset azimuthally, resultants kept anti-radial (miss distance 0)", fontsize=11)
    f.tight_layout(); f.savefig("top_offset.png", dpi=130)
    print("wrote top_offset.png")
