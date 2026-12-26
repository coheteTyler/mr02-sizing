"""Summary figure for exact-area panels and mixing rings (PREDICTED)."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

CFD = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CFD / "mse13"))
import ring_post as rp

d = json.loads((CFD / "results/tier3_exact_and_ring_summary.json").read_text())
fig, ax = plt.subplots(3, 2, figsize=(12, 12))
pc = {"a": "#1b4f72", "c": "#b9770e", "e": "#196f3d"}
rc = {"bare": "#333333", "ring_1p5in": "#c0392b", "ring_2p0in": "#2471a3"}
labels = {
    "bare": "bare, 140 mm chamber",
    "ring_1p5in": "ring at 1-1/2 in (38.1 mm)",
    "ring_2p0in": "ring at 2 in (50.8 mm)",
}
ofd = d["operating_point"]["OF_design"]

for p, color in pc.items():
    a = d["panels"][p]["axial"]
    w = d["panels"][p]["wall_of"]
    ax[0, 0].plot([x["z_mm"] for x in a], [x["mixing_index"] for x in a], "o-", color=color, label=f"panel {p}")
    ax[0, 1].plot([x["z_mm"] for x in w], [x["mean_OF"] for x in w], "o-", color=color, label=f"{p} wall mean")
    ax[0, 1].plot([x["z_mm"] for x in w], [x["max_OF"] for x in w], "--", color=color, label=f"{p} wall max")
ax[0, 0].set_title("Exact-area panels: axial mixing")
ax[0, 1].set_title("Exact-area panels: wall-adjacent O/F")

for tag, color in rc.items():
    a = d["rings"][tag]["axial"]
    w = d["rings"][tag]["wall_of"]
    pr = d["rings"][tag]["pressure_profile"]
    ax[1, 0].plot([x["z_mm"] for x in a], [x["mixing_index"] for x in a], color=color, label=labels[tag])
    ax[1, 1].plot([x["z_mm"] for x in w], [x["mean_OF"] for x in w], color=color, label=labels[tag] + ", mean")
    ax[1, 1].plot([x["z_mm"] for x in w], [x["max_OF"] for x in w], "--", color=color, alpha=.7)
    ax[2, 0].plot([x["z_mm"] for x in pr], [x["p0_forward_flux_Pa"] for x in pr], color=color, label=labels[tag])
for tag in ("ring_1p5in", "ring_2p0in"):
    z0 = d["rings"][tag]["ring_z0_m"] * 1000
    for a in (ax[1, 0], ax[1, 1], ax[2, 0]):
        a.axvspan(z0, z0 + rp.T_RING * 1000, color=rc[tag], alpha=.12)
ax[1, 0].set_title("Panel c, long chamber: axial mixing")
ax[1, 1].set_title("Long chamber wall O/F (solid: mean; dashed: max)")
ax[2, 0].set_title("Forward-flux-weighted total pressure, cold model")
ax[2, 0].set_ylabel("Total pressure relative to outlet [Pa]")

for a in (ax[0, 1], ax[1, 1]):
    a.axhline(ofd, color="k", ls=":", lw=1, label=f"design O/F {ofd:.5f}")
    a.set_ylabel("O/F")
for a in (ax[0, 0], ax[1, 0]):
    a.set_ylabel("Mixing index")
    a.set_ylim(0, 1.02)

sec = np.load(CFD / "mse13/section_ring_1p5in.npz")
a = ax[2, 1]
import matplotlib.tri as mtri
x, z, uz = sec["x"] * 1000, sec["z"] * 1000, sec["uz"]
tri = mtri.Triangulation(z, x)
z0 = d["rings"]["ring_1p5in"]["ring_z0_m"] * 1000
z1 = z0 + rp.T_RING * 1000
zc = z[tri.triangles].mean(axis=1)
xc = x[tri.triangles].mean(axis=1)
tri.set_mask((zc > z0) & (zc < z1) & (np.abs(xc) > rp.R_HOLE * 1000))
lim = float(np.percentile(np.abs(uz), 98))
im = a.tricontourf(tri, uz, levels=np.linspace(-lim, lim, 21), cmap="RdBu_r", extend="both")
for sign in (-1, 1):
    y = rp.R_HOLE * 1000 if sign > 0 else -rp.R_CHAMBER * 1000
    a.add_patch(Rectangle((z0, y), z1 - z0, (rp.R_CHAMBER - rp.R_HOLE) * 1000, color="0.2"))
fig.colorbar(im, ax=a, label="Axial velocity [m/s]")
a.set_ylabel("x [mm]")
a.set_title("Ring at 1-1/2 in (38.1 mm): axial velocity near y = 0")
a.set_xlim(0, 140)

for row in ax:
    for a in row:
        a.set_xlabel("z [mm]")
        if a is not ax[2, 1]:
            a.grid(alpha=.25)
            a.legend(fontsize=7, frameon=False)
fig.suptitle("MR-02 exact-area Tier 3 and 15/16 in (23.812 mm) mixing ring — PREDICTED cold-flow CFD", fontsize=13)
fig.tight_layout(rect=(0, 0, 1, .97))
out = CFD / "results/tier3_exact_and_ring.png"
fig.savefig(out, dpi=150)
print(out)
