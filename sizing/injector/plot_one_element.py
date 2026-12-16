"""One element of Laser's radial-stack layout in its radial-axial plane. Example row: Pc 4 bar, Zf 0.75 in,
theta_d 40, theta_ox 5, GOX #37, rc 0.318 in, r_ox 0.161 in (breakup_limit_pc4 / limit.txt). PREDICTED."""
import math, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import radial_layout as R
IN = R.IN
dz = R.Design(0.021 * IN, 0.1040 * IN, 0.318 * IN, 0.161 * IN)
td, tox, zf, ls = math.radians(40), math.radians(5), 0.75, 3.33 / 0.575 / 25.4
g = R.diesel_geometry(dz, td); c = R.gox_crossing(dz, td, tox)
cross = c["point"] / IN
imp = g["imp"] / IN
f, ax = plt.subplots(figsize=(6, 7))
ax.axvline(0, color="k", ls="-.", lw=0.8); ax.axvline(0.625, color="0.4", lw=3)
ax.text(0.01, 0.98, "centerline", fontsize=8); ax.text(0.585, 0.98, "wall", fontsize=8, rotation=90)
for h in g["holes"]:
    h = h / IN; ax.plot([h[0], imp[0]], [h[1], imp[1]], color="tab:orange", lw=2)
    ax.plot(*h, "s", color="tab:orange")
sheet_end = imp + ls * g["bis"]
ax.plot([imp[0], sheet_end[0]], [imp[1], sheet_end[1]], color="tab:orange", lw=5, alpha=0.5, label="diesel sheet to breakup (Ls about 5.8 mm)")
gh = np.array([dz.r_ox / IN, 0]); ax.plot(*gh, "o", color="tab:blue")
ax.annotate("", xy=cross, xytext=gh, arrowprops=dict(arrowstyle="->", color="tab:blue", lw=2.5))
ax.plot([], [], color="tab:blue", lw=2.5, label="GOX jet #37, 5 deg outward")
ax.annotate("", xy=(0, zf), xytext=cross, arrowprops=dict(arrowstyle="->", color="tab:green", lw=2.5, ls="--"))
ax.plot([], [], color="tab:green", ls="--", label="element resultant, 16.9 deg inward")
ax.plot(0, zf, "*", ms=14, color="tab:red", label="common point, Zf 0.75 in")
ax.plot(*imp, "x", color="k", ms=9, label="diesel impingement point")
ax.set_xlim(-0.05, 0.7); ax.set_ylim(1.0, -0.05); ax.set_aspect("equal")
ax.set_xlabel("radius from centerline, in"); ax.set_ylabel("depth below injector face, in")
ax.set_title("MR-02, one injector element (radial-axial plane), PREDICTED\nPc 4 bar, diesel 2x #75 at 40 deg, GOX #37 at r 0.161 in")
ax.legend(fontsize=7, loc="lower right"); ax.grid(alpha=0.3)
f.tight_layout(); f.savefig("one_element.png", dpi=130)
print(imp, cross, g["holes"][0] / IN, g["holes"][1] / IN)
