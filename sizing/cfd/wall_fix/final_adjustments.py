from pathlib import Path
root=Path("/workspace/mr02/work/sizing/cfd")
NL=chr(10)

p=root/"wall_fix_report.py"
s=p.read_text()
a='            if g.get("extrapolated") is not None and label=="Candidate D":'+NL
assert a in s
b=a+'''                if m == "bypass_pct" and not (0 <= g["extrapolated"] <= 100):
                    ax.text(.03, .95, "Formal bypass extrapolation is unphysical" + chr(10) +
                            f"({g['extrapolated']:.1f}%); not grid-converged",
                            transform=ax.transAxes, va="top", fontsize=8, color=color)
                    continue
'''
s=s.replace(a,b)
a='        if m=="clearance_mm":'+NL+'            ax.axhline(0,color="k",lw=1)'
assert a in s
s=s.replace(a,a+NL+'''            if s["gci"]["clearance_mm"]["p"] is None:
                ax.text(.03,.95,"Candidate D: formal GCI undefined" + chr(10) +
                        "(" + s["gci"]["clearance_mm"]["kind"] + ")",
                        transform=ax.transAxes,va="top",fontsize=8,color="tab:blue")''')
p.write_text(s)

p=root/"wall_fix/write_derivation.py"
s=p.read_text()
lines=s.splitlines()
for i,l in enumerate(lines):
 if "## 10.8 Analytic" in l:
  print("before:",repr(l))
  lines[i]='add("## 10.8 Analytic ray–wall check versus 3D VOF — PREDICTED" + chr(10))'
s=NL.join(lines)+NL

a='add("The previously reported 81.8% GCI'
assert a in s
insert='''add(f"Every saved snapshot from 1.2 to 1.8 ms also has positive clearance on all three grids; the smallest late-snapshot clearance is {min(d['late_min_snapshot_clearance_mm'] for d in fixed.values()):.3f} mm (PREDICTED). "
    "**Grid independence is not established.** Clearance decreases as the mesh is refined, and the fine-grid instantaneous clearance is still decreasing at 1.8 ms. "
    "D is therefore the preferred candidate, pending a longer and finer simulation, a cold-flow test, and Laser's sign-off.\\n")
'''
# Use an explicit newline character in generated source.
insert=insert.replace("\\\\n","\\n")
s=s.replace(a,insert+a)

a='add("## 10.8 Analytic ray–wall check versus 3D VOF — PREDICTED" + chr(10))'
insert2='''gb=s["gci"]["bypass_pct"]
if gb["extrapolated"] is not None and not 0 <= gb["extrapolated"] <= 100:
 add(f"**GOX bypass is not in the asymptotic range (PREDICTED).** The formal extrapolation gives {gb['extrapolated']:.3f}%, "
     "which is outside the physical range 0–100%. The formal GCI is reported only as the algebraic result and must not be used as a design uncertainty.\\n")

'''
insert2=insert2.replace("\\\\n","\\n")
s=s.replace(a,insert2+a)

s=s.replace("**Conclusion.** See Section 10.1 for the wall-clearance result. Geometry D remains pending Laser's sign-off and requires a cold-flow test before manufacture.",
            "**Conclusion.** Geometry D clears the wall on all three simulated grids through 1.8 ms (PREDICTED), but none of the three metrics demonstrates reliable grid convergence. Geometry D remains pending Laser's sign-off and requires further verification and a cold-flow test before manufacture.")
p.write_text(s)
