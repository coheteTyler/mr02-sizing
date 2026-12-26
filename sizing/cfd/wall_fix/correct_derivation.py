from pathlib import Path
p=Path("/workspace/mr02/work/sizing/cfd/wall_fix/write_derivation.py")
s=p.read_text()
def rep(a,b):
 global s
 assert a in s,a
 s=s.replace(a,b)

rep(r"""$$\frac{P_d}{2}(\mathbf e_1+\mathbf e_2)=P_d\cos\theta\,\mathbf b.$$

Thus the net diesel momentum follows **b**.""",
r"""$$J(\mathbf e_1+\mathbf e_2)=2J\cos\theta\,\mathbf b=P_d(\theta)\,\mathbf b.$$

Here J is the momentum flux of one diesel jet. The original injector code stores P_d for θ = 30°. For another doublet angle at the same mass flow and speed,

$$P_d(\theta)=P_d(30^\circ)\frac{\cos\theta}{\cos 30^\circ}.$$

The analytic results below use this correction. Thus the net diesel momentum follows **b**.""")

rep("At the GOX crossing, approximate the centerline deflection by conservation of momentum:",
"""Each fan edge reaches the distance s_b from I at **p**_± = **I** + s_b **v**_±. From there, approximate its deflection using the centerline momentum balance:""")

rep("The maximum uses cell centers. Its spatial resolution is therefore of order one cell.",
"""The maximum uses cell centers. Its spatial resolution is therefore of order one cell. The liquid percentage beyond the wall is weighted by the volume of each cell.""")

rep("Two initial C coarse attempts used a reversed domain orientation, leaving the GOX inlet incomplete or absent. Those runs were discarded.",
"""The first C coarse pilot was stopped because it was too slow. A second C coarse attempt used a reversed domain orientation and omitted the GOX inlet. Both were discarded.""")

rep('add("## 10.3 Derivation: injector momentum and ray–wall intersection\\n")',
    'add("## 10.3 Derivation: injector momentum and ray–wall intersection\\n")')

rep('add("## 10.8 Analytic ray–wall check versus 3D VOF — PREDICTED\\n")',
'''add("## 10.8 Analytic ray–wall check versus 3D VOF — PREDICTED\\n")''')

# Add per-grid transient details.
marker='add("\\nThreshold and boundary sensitivity for E (PREDICTED):\\n")'
extra = r"""add("\nOutermost liquid locations for E (PREDICTED):\n")
add("| Grid | Averaged outermost cell (x, y, z), mm | Averaged clearance over all z (mm) | Worst late snapshot time (ms) | Worst late cell (x, y, z), mm |\n|---|---|---:|---:|---|")
for k in ("coarse","medium","fine"):
 d=fixed[k]
 worst=min((h for h in d["history"] if h["t_ms"]>=1.2-1e-6),key=lambda h:h["clearance_mm"])
 xyz=lambda v:", ".join(f"{q:.3f}" for q in v)
 add(f"| {k} | {xyz(d['max_radius_xyz_mm'])} | {d['clearance_all_z_mm']:.3f} | {worst['t_ms']:.2f} | {xyz(worst['max_radius_xyz_mm'])} |")

"""
rep(marker,extra+marker)

rep('(ROOT/"D_cfd_sec10_wall_fix.md").write_text("\\n".join(L))',
    '(ROOT/"D_cfd_sec10_wall_fix.md").write_text("\\n".join(L))')
p.write_text(s)
