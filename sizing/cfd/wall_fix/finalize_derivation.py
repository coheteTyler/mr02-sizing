from pathlib import Path
p=Path("/workspace/mr02/work/sizing/cfd/wall_fix/write_derivation.py")
s=p.read_text()
def rep(a,b):
 global s
 assert a in s,a
 s=s.replace(a,b)

rep("# D_cfd.md — Section 10: Panel c wall-contact fix","# D_cfd.md — Section 10: Panel c wall-contact study")
rep("## 10.2 Assumptions and fixed geometry","## 10.2 Assumptions and candidate geometry")

rep('add("## 10.8 Analytic ray–wall check versus 3D VOF — PREDICTED\\n")',
r'''if s["gci"]["clearance_mm"]["kind"] == "monotonic divergent":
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

add("## 10.8 Analytic ray–wall check versus 3D VOF — PREDICTED\\n")''')

rep("D used a 30° included angle at 9/64 in (3.572 mm); liquid moved back toward the injector face and reached a lateral domain boundary.",
    "D used a 30° included angle at 9/64 in (3.572 mm); its outermost liquid moved back toward the injector face during the averaging interval.")

rep("Plot: wall_fix/panel_c_wall_fix.png.",
r'''**Conclusion.** Geometry E improves the time-averaged clearance relative to baseline panel c on corresponding grids, but the fine-grid margin is small and the medium and fine snapshots reach the wall. E is therefore a candidate improvement, not a verified wall-safe design. Resolving this requires a further geometry change or wall protection, followed by a new grid study and a cold-flow test. This section remains pending Laser's sign-off.

Plot: wall_fix/panel_c_wall_fix.png.''')
p.write_text(s)
