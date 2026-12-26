import json, math, sys
from pathlib import Path

ROOT = Path("/workspace/mr02/work/sizing/cfd")
s = json.loads((ROOT/"wall_fix/panel_c_wall_fix_summary.json").read_text())
F = s["winner"]
B, E = s["geometry"]["panel_c"], s["geometry"][F]
fixed, base = s["fixed"], s["baseline"]

def f(x, n=3):
    return "undefined" if x is None else f"{x:.{n}f}"

L = []
add = L.append

add("# D_cfd.md — Section 10: Panel c wall-contact study\n")
add("**All CFD and analytic design results below are PREDICTED. Awaiting Laser's sign-off.**\n")
add("Data: wall_fix/panel_c_wall_fix_summary.json. Drivers: run_panel_c_wall_fix.py, wall_fix_compact.py, wall_fix_post.py, wall_fix_report.py.\n")
add("## 10.1 Result and limits\n")
positive = all(d["clearance_mm"] > 0 for d in fixed.values())
late = all(d["late_min_snapshot_clearance_mm"] > 0 for d in fixed.values())
add("Geometry D moves the diesel impingement point inward, reduces the outward tilt of the diesel bisector from 13° to 5°, and reduces the doublet included angle from 60° to 30°. "
    + ("The time-averaged clearance is positive on all three grids (PREDICTED).\n" if positive else
       "The time-averaged clearance is not positive on every grid (PREDICTED).\n"))
if not late:
    add("**This geometry is not demonstrated to be fully wall-safe.** At least one late instantaneous snapshot has negative clearance at α ≥ 0.05. "
        "Time averaging conceals part of the transient outer liquid edge. Do not release D for manufacture on the averaged clearance alone.\n")
add(f"Every saved snapshot from 1.2 to 1.8 ms also has positive clearance on all three grids; the smallest late-snapshot clearance is {min(d['late_min_snapshot_clearance_mm'] for d in fixed.values()):.3f} mm (PREDICTED). "
    "**Grid independence is not established.** Clearance decreases as the mesh is refined, and the fine-grid instantaneous clearance is still decreasing at 1.8 ms. "
    "D is therefore the preferred candidate, pending a longer and finer simulation, a cold-flow test, and Laser's sign-off.\n")
add("The previously reported 81.8% GCI was for baseline GOX bypass; baseline fine-grid clearance was −1.11 mm (D_cfd.md §9.2).\n")

add("## 10.2 Assumptions and candidate geometry\n")
add("""1. The injector face is z = 0, with z downstream. The chamber bore is 1.25 in (31.75 mm), so R = 15.875 mm.
2. Each element has two 1/16 in (1.588 mm) diesel holes and one 5/32 in (3.969 mm) GOX hole. The second element is rotated 180°.
3. OpenFOAM ESI v1912 interFoam solves cold, incompressible, immiscible, laminar diesel/GOX flow with zero gravity. Pc = 5 bar, diesel speed = 15.76 m/s, GOX speed = 180.5 m/s. Evaporation, combustion, and turbulence are omitted.
4. Lateral domain boundaries are open outlets. The chamber wall is checked afterward against the liquid field. This detects first contact but does not model a wall film.
5. Only one injector element is simulated; interaction with the opposite element is omitted.
""")
br, er = B["row"], E["row"]
add("| Parameter | Baseline panel c | Geometry D |\n|---|---:|---:|")
rows = [
("Impingement radius", f"0.155 in ({br['r_i']*25.4:.3f} mm)", f"9/64 in ({er['r_i']*25.4:.3f} mm)"),
("Diesel bisector inward tilt", f"{br['td']}°", f"{er['td']}°"),
("Tangential lean", f"{br['lam']}°", f"{er['lam']}°"),
("Jet-plane yaw", f"{br['chi']}°", f"{er['chi']}°"),
("Doublet half-angle / included angle", "30° / 60°", "15° / 30°"),
("Maximum diesel free-jet length", "4 d = 1/4 in (6.350 mm)", "4 d = 1/4 in (6.350 mm)"),
("GOX crossing distance along bisector", f"{br['s_b']:.3f} in ({br['s_b']*25.4:.3f} mm)", f"0.280 in ({er['s_b']*25.4:.3f} mm)"),
("GOX hole radial position", f"{br['rho']:.5f} in ({br['rho']*25.4:.3f} mm)", f"{er['rho']:.5f} in ({er['rho']*25.4:.3f} mm)"),
("GOX tilt from axis", f"{B['gox_tilt_deg']:.2f}°", f"{E['gox_tilt_deg']:.2f}°"),
("Minimum face web", f"{B['web_min_mm']:.3f} mm", f"{E['web_min_mm']:.3f} mm"),
("Minimum GOX-to-diesel jet gap", f"{min(B['gap_mm'],B['gap_other_mm']):.3f} mm", f"{min(E['gap_mm'],E['gap_other_mm']):.3f} mm"),
("Resultant meets chamber axis", f"z = {B['resultant_axis_z_mm']:.3f} mm", f"z = {E['resultant_axis_z_mm']:.3f} mm"),
]
for row in rows:
 add("| " + " | ".join(row) + " |")
add("\nGeometry D coordinates:\n\n| Point | x (mm) | y (mm) | z (mm) |\n|---|---:|---:|---:|")
for k in ("H1","H2","G","I","C"):
 p=E["points_mm"][k]
 add(f"| {k} | {p[0]:.3f} | {p[1]:.3f} | {p[2]:.3f} |")
add("")
for k,label in (("d1","Diesel H1"),("d2","Diesel H2"),("d_ox","GOX")):
 d=E["directions"][k]
 add(f"- {label} unit direction: ({d[0]:.5f}, {d[1]:.5f}, {d[2]:.5f}); tilt from face normal {math.degrees(math.acos(d[2])):.2f}°.")
add(f"\nD satisfies the existing minimum web (1.0 mm) and jet-gap (0.5 mm) rules, but the jet-gap margin is only {min(E['gap_mm'],E['gap_other_mm'])-.5:.3f} mm. "
    f"Previous hotspot screen: {E['hotspot_screen']}; strict screen: {E['strict_screen']}. "
    "The GOX hole uses a 5/32 in (3.969 mm) drill; its radial position is a calculated coordinate rather than a fractional-inch value. These results require sign-off.\n")

add("## 10.3 Derivation: injector momentum and ray–wall intersection\n")
add("**Proposition 1 — merged diesel direction.** Assume equal diesel speeds and diameters, and neglect external forces during merging. Define unit vectors **b** and **n**, with **b** · **n** = 0, and")
add(r"""
$$\mathbf b=(-\sin\theta_d\cos\lambda,\ \sin\lambda,\ \cos\theta_d\cos\lambda),\qquad
\mathbf e_{1,2}=\cos\theta\,\mathbf b\pm\sin\theta\,\mathbf n.$$

The squared norm of each jet direction is cos²θ + sin²θ = 1. Adding the two equal momentum fluxes cancels the opposing normal components:

$$J(\mathbf e_1+\mathbf e_2)=2J\cos\theta\,\mathbf b=P_d(\theta)\,\mathbf b.$$

Here J is the momentum flux of one diesel jet. The original injector code stores P_d for θ = 30°. For another doublet angle at the same mass flow and speed,

$$P_d(\theta)=P_d(30^\circ)\frac{\cos\theta}{\cos 30^\circ}.$$

The analytic results below use this correction. Thus the net diesel momentum follows **b**. For D, θ_d = −5° and λ = 0. Baseline panel c has θ_d = −13°, which directs the diesel outward. □

The fan spreads along **f**, perpendicular to **b** in the sheet plane. The geometry generator and CFD loader use opposite signs for **f**; including both edges gives the same plane.

**Proposition 2 — intersection with the bore.** Let a ray start inside the bore:

$$\mathbf p(s)=\mathbf O+s\mathbf v,\qquad s\ge 0.$$

At the wall, p_x² + p_y² = R². Expanding gives

$$As^2+Bs+C=0,\quad A=v_x^2+v_y^2,\quad B=2(O_xv_x+O_yv_y),\quad C=O_x^2+O_y^2-R^2.$$

If A = 0, the ray is axial and never reaches the wall. Otherwise,

$$s=\frac{-B\pm\sqrt{B^2-4AC}}{2A}.$$

Because C < 0, the discriminant B² − 4AC > 0, and the product of the roots C/A is negative. Exactly one root is positive. □

**Proposition 3 — fan envelope.** Assume the fan edges leave I at angles ±φ:

$$\mathbf v_\pm=\cos\phi\,\mathbf b\pm\sin\phi\,\mathbf f.$$

Each fan edge reaches the distance s_b from I at **p**_± = **I** + s_b **v**_±. From there, approximate its deflection using the centerline momentum balance:

$$\hat{\mathbf M}=\frac{P_d\mathbf b+P_o\mathbf d_o}{|P_d\mathbf b+P_o\mathbf d_o|},\qquad
\mathbf w_\pm=\frac{\hat{\mathbf M}\pm\tan\phi\,\mathbf f}{|\hat{\mathbf M}\pm\tan\phi\,\mathbf f|}.$$

For a segment with v_z > 0, its intersection with an axial plane is s(z) = (z − O_z)/v_z. Evaluating both segments over 4 ≤ z ≤ 19 mm and subtracting the maximum transverse radius from R gives the analytic clearance. □

Validity: 0 ≤ φ < 90°, forward-going rays, and no wall contact before the evaluated point. The abrupt-deflection model omits distributed momentum transfer and the separate motion of the outer rim.

**Narrowing the doublet.** The ideal inviscid Taylor–Hasson sheet distribution is

$$\frac{h(\psi)\ell}{d^2}=\frac{\sin^3\theta}{4(1-\cos\psi\cos\theta)^2},$$

where ℓ is distance from impingement in the sheet plane. Integrating this distribution gives the following angles. GOX and breakup limit its direct applicability to the full CFD field.
""")
sys.path.insert(0,str(ROOT.parent))
from cfd.correlations import taylor_hasson_half_angle_for_fraction as thf
add("| Doublet half-angle | Half-angle containing 90% of sheet mass | Half-angle containing 95% |\n|---|---:|---:|")
for a in (30,20,15):
 add(f"| {a}° | {thf(.9,a):.2f}° | {thf(.95,a):.2f}° |")

add(r"""
## 10.4 Definition of CFD metrics

Let ᾱ be the arithmetic mean of saved snapshots over 1.2–1.8 ms. Baseline snapshots are at 1.2, 1.5, 1.8 ms; D snapshots are every 0.15 ms in that interval.

1. **Wall clearance:**

$$\delta=R-\max\left\{\sqrt{x_i^2+y_i^2}:\ \bar\alpha_i\ge0.05,\ 4\ {\rm mm}\le z_i\le19\ {\rm mm}\right\}.$$

The maximum uses cell centers. Its spatial resolution is therefore of order one cell. The liquid percentage beyond the wall is weighted by the volume of each cell.

2. **Fan half-angle:** in |s_b − 3.5 mm| < 0.6 mm and |s_n| < 1.2 mm,

$$\phi=\tan^{-1}\left(\frac{\max_{\bar\alpha\ge0.5}|s_f|}{3.5\ {\rm mm}}\right).$$

3. **GOX bypass:** sample the GOX disk on a 31 × 31 grid and trace 80 points along each parallel ray from half the G→C distance to 6 mm beyond C. Bypass is the percentage of rays on which the maximum interpolated ᾱ is below 0.05. This is a geometric area fraction, not a gas mass-flow fraction.

These definitions match the baseline metrics. They are valid only if the relevant liquid remains inside the computational domain.
""")

add("## 10.5 Runtime diagnosis and end-time verification\n")
pw=s["performance"]["previous_wide"]
add(f"The previous wide run used a 34 × 34 × 20 mm domain, {pw['cells']:,} cells at 0.40 mm, 4 MPI ranks, maxCo = maxAlphaCo = 0.5, and an end time of 1.8 ms. "
    f"It required {pw['marks']['0.3']['clock_s']:.0f} s ({pw['marks']['0.3']['clock_s']/60:.2f} min) to reach 0.3 ms and stopped at {pw['reached_time_s']*1000:.3f} ms. "
    f"Its time step ranged from {pw['deltaT_min_s']*1e6:.3f} to {pw['deltaT_max_s']*1e6:.3f} μs, controlled by the fast GOX jet. "
    f"Clock time exceeded execution time ({pw['clock_s']:.0f} s versus {pw['execution_s']:.0f} s), consistent with competition for the shared CPU.\n")
box=s["domain"]["local_box_mm"]
vol=(box[1]-box[0])*(box[3]-box[2])*(box[5]-box[4])
add(f"The new orthogonal mesh is rotated about z to align with the projected fan. Local bounds: {box[0]:g} to {box[1]:g} mm across the fan normal, "
    f"{box[2]:g} to {box[3]:g} mm along the fan, and 0 to {box[5]:g} mm axially. Volume: {vol:.1f} mm³, compared with {34*34*20} mm³. "
    "Both ends along the fan lie beyond R. Outer strips are coarser, and every grid refines the same segments. "
    "The new runs use maxCo = maxAlphaCo = 1.0, 4 MPI ranks, and -noFunctionObjects. "
    "Increasing the Courant limit adds temporal error relative to baseline; no independent time-step study was performed.\n")
add("| Case | Cells | MPI ranks | maxCo | Steps | Solver clock time (s) |\n|---|---:|---:|---:|---:|---:|")
for k,p in s["performance"].items():
 add(f"| {k} | {p['cells']:,} | {p['mpi_ranks']} | {p['maxCo']:g} | {p['steps']} | {p['clock_s']:.0f} |")
add("\nInstantaneous clearance history (mm, PREDICTED):\n")
add("| Time (ms) | Baseline coarse | Baseline medium | Baseline fine | D coarse | D medium | D fine |\n|---|---:|---:|---:|---:|---:|---:|")
def at(d,t):
 for h in d["history"]:
  if abs(h["t_ms"]-t)<1e-6:return h["clearance_mm"]
 return None
for t in (.3,.6,.9,1.2,1.5,1.8):
 vals=[at(base[k],t) for k in ("coarse","medium","fine")]+[at(fixed[k],t) for k in ("coarse","medium","fine")]
 add(f"| {t:.1f} | "+" | ".join(f(v) for v in vals)+" |")
add("\nThe axial tip passes the measurement region before the outer radial edge settles. All three grids therefore ran to 1.8 ms. "
    "Ending at 0.9–1.2 ms would overstate clearance. The histories also show that 1.8 ms is not proof of a fully steady state.\n")

add("## 10.6 Three-grid results — PREDICTED\n")
add("| Geometry / grid | h (mm) | Cells | Clearance (mm) | Minimum late-snapshot clearance (mm) | Fan half-angle (°) | GOX bypass (%) |\n|---|---:|---:|---:|---:|---:|---:|")
for label,data in (("Baseline c",base),("D",fixed)):
 for k in ("coarse","medium","fine"):
  d=data[k]
  add(f"| {label} {k} | {d['h_mm']:.4f} | {d['cells']:,} | {d['clearance_mm']:.3f} | {d['late_min_snapshot_clearance_mm']:.3f} | {d['fan_half_angle_deg']:.2f} | {d['bypass_pct']:.2f} |")
add("\nOutermost liquid locations for D (PREDICTED):\n")
add("| Grid | Averaged outermost cell (x, y, z), mm | Averaged clearance over all z (mm) | Worst late snapshot time (ms) | Worst late cell (x, y, z), mm |\n|---|---|---:|---:|---|")
for k in ("coarse","medium","fine"):
 d=fixed[k]
 worst=min((h for h in d["history"] if h["t_ms"]>=1.2-1e-6),key=lambda h:h["clearance_mm"])
 xyz=lambda v:", ".join(f"{q:.3f}" for q in v)
 add(f"| {k} | {xyz(d['max_radius_xyz_mm'])} | {d['clearance_all_z_mm']:.3f} | {worst['t_ms']:.2f} | {xyz(worst['max_radius_xyz_mm'])} |")

add("\nThreshold and boundary sensitivity for D (PREDICTED):\n")
add("| Grid | Clearance α≥0.10 (mm) | Clearance α≥0.05 (mm) | Clearance α≥0.01 (mm) | Liquid beyond wall (%) | Side cells α≥0.05 | Maximum side α |\n|---|---:|---:|---:|---:|---:|---:|")
for k in ("coarse","medium","fine"):
 d=fixed[k];c=d["clearance_by_alpha_mm"]
 add(f"| {k} | {c['0.1']:.3f} | {c['0.05']:.3f} | {c['0.01']:.3f} | {d['liquid_beyond_wall_pct']:.5f} | {d['side_boundary_liquid_cells']} | {d['side_boundary_max_alpha']:.4f} |")
add("\nInlet areas change with grid because each inclined hole is represented by whole boundary faces:\n")
add("| Grid | Diesel 1 (mm²) | Diesel 2 (mm²) | GOX (mm²) |\n|---|---:|---:|---:|")
for k in ("coarse","medium","fine"):
 a=fixed[k]["patch_areas_mm2"]
 add(f"| {k} | {a['diesel1']:.3f} | {a['diesel2']:.3f} | {a['gox']:.3f} |")
expected=[math.pi*dia**2/4/abs(E["directions"][direction][2]) for direction,dia in (("d1",1.5875),("d2",1.5875),("d_ox",3.96875))]
add(f"| Exact | {expected[0]:.3f} | {expected[1]:.3f} | {expected[2]:.3f} |")
add("\nThe exact face area is πd²/(4|e_z|), because the injector face cuts the cylindrical hole obliquely. With fixed inlet velocity, area error changes injected flow and contributes to grid sensitivity.\n")

add(r"""## 10.7 Roache grid-convergence derivation

Assume systematic refinement and a leading error φ(h) = φ₀ + C h^p. Let 1, 2, 3 denote fine, medium, and coarse grids. Set h = (V/N)^(1/3), r₂₁ = h₂/h₁, and r₃₂ = h₃/h₂.

Subtracting successive solutions:

$$\phi_2-\phi_1=Ch_1^p(r_{21}^p-1),\qquad \phi_3-\phi_2=Ch_2^p(r_{32}^p-1).$$

Dividing eliminates C:

$$\frac{\phi_2-\phi_1}{\phi_3-\phi_2}=\frac{r_{21}^p-1}{r_{21}^p(r_{32}^p-1)}.$$

Solving for p and substituting back gives

$$\phi_0=\phi_1+\frac{\phi_1-\phi_2}{r_{21}^p-1},\qquad
U_1=1.25\frac{|\phi_1-\phi_2|}{r_{21}^p-1},\qquad
GCI_{\rm fine}=100\frac{U_1}{|\phi_1|}\%.$$

The factor 1.25 is Roache's safety factor for three grids. □

Validity requires monotone convergence, a positive observed order, and operation near the asymptotic range. If successive changes reverse sign, formal Richardson extrapolation is undefined. A separate diagnostic band of three times the full spread is then reported. Clearance and bypass are threshold-based quantities, so their convergence need not be smooth.
""")
add("| Quantity (PREDICTED) | r21 | r32 | Behavior | p | Extrapolated | Absolute fine uncertainty | GCI_fine |\n|---|---:|---:|---|---:|---:|---:|---:|")
labels={"clearance_mm":"Wall clearance (mm)","fan_half_angle_deg":"Fan half-angle (°)","bypass_pct":"GOX bypass (%)"}
for k,g in s["gci"].items():
 gp=f(g["gci_fine_pct"],2)+"%" if g["gci_fine_pct"] is not None else "undefined"
 add(f"| {labels[k]} | {g['r21']:.3f} | {g['r32']:.3f} | {g['kind']} | {f(g['p'])} | {f(g['extrapolated'])} | {f(g['uncertainty_abs'])} | {gp} |")
add("")
for k,g in s["gci"].items():
 if g["p"] is None and "fallback_3x_spread_abs" in g:
  add(f"- {labels[k]}: full spread {g['fallback_spread_abs']:.3f}; diagnostic 3× spread {g['fallback_3x_spread_abs']:.3f}.")
gc=s["gci"]["clearance_mm"]
if gc.get("uncertainty_abs") is not None:
 add(f"\nFine clearance minus absolute GCI uncertainty = {fixed['fine']['clearance_mm']-gc['uncertainty_abs']:.3f} mm (PREDICTED). This accounts only for estimated spatial discretization error.")
add("")

if s["gci"]["clearance_mm"]["kind"] == "monotonic divergent":
 c0,c1,c2=[fixed[k]["clearance_mm"] for k in ("coarse","medium","fine")]
 add(f"**Clearance is not grid-converged (PREDICTED).** The change from coarse to medium is {c1-c0:.3f} mm, "
     f"and from medium to fine is {c2-c1:.3f} mm. The larger second change is incompatible with a positive-order asymptotic error expansion. "
     "No formal Richardson extrapolation or Roache GCI is assigned to clearance. The diagnostic spread is not a rigorous error bound.")
 add("")
if s["gci"]["fan_half_angle_deg"]["p"] is not None and s["gci"]["fan_half_angle_deg"]["p"] < 1:
 add("The formal fan-angle extrapolation is also unreliable: the observed order is below 1 and the extrapolated angle is close to 90°. "
     "It is reported only as the algebraic result of the three values.\n")
if s["gci"]["bypass_pct"]["p"] is None:
 add("GOX bypass reverses direction under refinement, so its formal GCI is undefined. "
     "The diagnostic spread can exceed the physical range of a percentage; bypass itself remains between 0 and 100%.\n")

gb=s["gci"]["bypass_pct"]
if gb["extrapolated"] is not None and not 0 <= gb["extrapolated"] <= 100:
 add(f"**GOX bypass is not in the asymptotic range (PREDICTED).** The formal extrapolation gives {gb['extrapolated']:.3f}%, "
     "which is outside the physical range 0–100%. The formal GCI is reported only as the algebraic result and must not be used as a design uncertainty.\n")

add("## 10.8 Analytic ray–wall check versus 3D VOF — PREDICTED" + chr(10))
add("| Geometry | Fan half-angle | Straight-ray clearance (mm) | Deflected-ray clearance (mm) | Fine VOF clearance (mm) |\n|---|---:|---:|---:|---:|")
for name,label,data in (("panel_c","Baseline c",base),(F,"D",fixed)):
 for key in ("30","cfd_angle"):
  a=s["analytic_comparison"][name][key]
  add(f"| {label} | {a['phi_deg']:.2f}° | {a['straight_clearance_mm']:.3f} | {a['deflected_clearance_mm']:.3f} | {data['fine']['clearance_mm']:.3f} |")
add("\nWall intersections at the fine-grid CFD fan angle:\n")
add("| Geometry | Edge | Straight ray wall z (mm) | Deflected ray wall z (mm) |\n|---|---:|---:|---:|")
for name,label in (("panel_c","Baseline c"),(F,"D")):
 for e in s["analytic_comparison"][name]["cfd_angle"]["edges"]:
  z1=e["straight_wall"]["xyz_mm"][2] if e["straight_wall"] else None
  z2=e["deflected_wall"]["xyz_mm"][2] if e["deflected_wall"] else None
  add(f"| {label} | {e['sign']:+d} | {f(z1,2) if z1 is not None else 'none'} | {f(z2,2) if z2 is not None else 'none'} |")
add("\nThe fan angle is measured from the dense core near impingement, while clearance uses the thinner outer edge throughout the axial window. "
    "The analytic model also assumes an abrupt GOX deflection. Consequently, the analytic and VOF clearances need not agree; neither replaces a cold-flow test.\n")

add("## 10.9 Other geometries tested — PREDICTED\n")
add("| Case | Clearance (mm) | Minimum late-snapshot clearance (mm) | Fan half-angle (°) | GOX bypass (%) |\n|---|---:|---:|---:|---:|")
for name,d in s.get("rejected_trials",{}).items():
 add(f"| {name} | {d['clearance_mm']:.3f} | {d['late_min_snapshot_clearance_mm']:.3f} | {d['fan_half_angle_deg']:.2f} | {d['bypass_pct']:.2f} |")
add("""
C retained the 60° included angle and moved impingement to 3/32 in (2.381 mm). E used a 40° included angle, an axial diesel bisector, and impingement at 1/8 in (3.175 mm); its medium and fine snapshots reached the wall, and its clearance did not converge. The initial D coarse run used a narrower domain and is excluded from the D grid study; all three D grids in Section 10.6 use the same domain. F tilted the diesel 10° inward at 1/16 in (1.588 mm).

The first C coarse pilot was stopped because it was too slow. A second C coarse attempt used a reversed domain orientation and omitted the GOX inlet. Both were discarded. The driver now verifies inlet areas before starting the solver.

Plot: wall_fix/panel_c_wall_fix.png.

**Conclusion.** Geometry D clears the wall on all three simulated grids through 1.8 ms (PREDICTED), but none of the three metrics demonstrates reliable grid convergence. Geometry D remains pending Laser's sign-off and requires further verification and a cold-flow test before manufacture.

## Sign-off

**Laser sign-off:** ____________________  **Date:** __________  **Status: PENDING — not approved for downstream use.**
""")
(ROOT/"D_cfd_sec10_wall_fix.md").write_text("\n".join(L))
print(ROOT/"D_cfd_sec10_wall_fix.md")
