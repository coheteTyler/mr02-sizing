from pathlib import Path
root=Path("/workspace/mr02/work/sizing/cfd")

def edit(name, pairs):
 p=root/name
 s=p.read_text()
 for a,b in pairs:
  assert a in s,(name,a)
  s=s.replace(a,b)
 p.write_text(s)

edit("wall_fix_compact.py",[
 ('FIXED = "E_inward_early_gox"','FIXED = "D_narrow_inward"'),
 ('FIXED_SPEC = dict(r_i=1 / 8, td=0, lam=0, chi=40, lmax=4.0, s_b=0.24, half_angle=20.0)',
  'FIXED_SPEC = dict(r_i=9 / 64, td=-5, lam=0, chi=40, lmax=4.0, s_b=0.28, half_angle=15.0)'),
 ('wallfix_E_compact_{grid}','wallfix_D_recheck_{grid}'),
 ('rho, psi = 7.0 / 16.0, 0.0',
  'rho, psi = json.loads(ROWS_PATH.read_text())[FIXED]["rho"], json.loads(ROWS_PATH.read_text())[FIXED]["psi"]'),
])

edit("wall_fix_report.py",[
 ('("wallfix_D_compact_coarse", "D_narrow_inward"),',
  '("wallfix_D_compact_coarse", "D_narrow_inward"),\n'
  '        ("wallfix_E_compact_coarse", "E_inward_early_gox"),\n'
  '        ("wallfix_E_compact_medium", "E_inward_early_gox"),\n'
  '        ("wallfix_E_compact_fine", "E_inward_early_gox"),'),
 ('Candidate geometry E','Candidate geometry D'),
 ('Candidate E','Candidate D'),
])

edit("wall_fix/write_derivation.py",[
 ("Geometry E moves the diesel impingement point inward, removes the outward tilt of the diesel bisector, and reduces the doublet included angle from 60° to 40°.",
  "Geometry D moves the diesel impingement point inward, reduces the outward tilt of the diesel bisector from 13° to 5°, and reduces the doublet included angle from 60° to 30°."),
 ("Geometry E","Geometry D"),
 ("release E for","release D for"),
 ('f"1/8 in ({er[\'r_i\']*25.4:.3f} mm)"','f"9/64 in ({er[\'r_i\']*25.4:.3f} mm)"'),
 ('"20° / 40°"','"15° / 30°"'),
 ('f"0.240 in ({er[\'s_b\']*25.4:.3f} mm)"','f"0.280 in ({er[\'s_b\']*25.4:.3f} mm)"'),
 ('f"7/16 in ({er[\'rho\']*25.4:.3f} mm)"','f"{er[\'rho\']:.5f} in ({er[\'rho\']*25.4:.3f} mm)"'),
 (r'\nE satisfies',r'\nD satisfies'),
 ("The combined momentum reaches the axis earlier than the baseline target of 1 in (25.4 mm). These tradeoffs require sign-off.",
  "The GOX hole uses a 5/32 in (3.969 mm) drill; its radial position is a calculated coordinate rather than a fractional-inch value. These results require sign-off."),
 ("For E, θ_d = λ = 0 and **b** = (0,0,1).","For D, θ_d = −5° and λ = 0."),
 ("E snapshots are every","D snapshots are every"),
 ("E coarse | E medium | E fine","D coarse | D medium | D fine"),
 ('("E",fixed)','("D",fixed)'),
 ("for E (PREDICTED)","for D (PREDICTED)"),
 ('(F,"E",fixed)','(F,"D",fixed)'),
 ('(F,"E")','(F,"D")'),
 ("for a in (30,20):","for a in (30,20,15):"),
 ("C retained the 60° included angle and moved impingement to 3/32 in (2.381 mm). D used a 30° included angle at 9/64 in (3.572 mm); its outermost liquid moved back toward the injector face during the averaging interval. F tilted the diesel 10° inward at 1/16 in (1.588 mm) and gave less coarse-grid clearance than E.",
  "C retained the 60° included angle and moved impingement to 3/32 in (2.381 mm). "
  "E used a 40° included angle, an axial diesel bisector, and impingement at 1/8 in (3.175 mm); its medium and fine snapshots reached the wall, and its clearance did not converge. "
  "The initial D coarse run used a narrower domain and is excluded from the D grid study; all three D grids in Section 10.6 use the same domain. "
  "F tilted the diesel 10° inward at 1/16 in (1.588 mm)."),
])

p=root/"wall_fix/write_derivation.py"
s=p.read_text()
a=s.index("**Conclusion.**")
b=s.index("Plot: wall_fix/panel_c_wall_fix.png.",a)
s=s[:a]+s[b:]
insert=r'''
if positive and late:
 add("**Conclusion.** Geometry D has positive time-averaged clearance and positive clearance in every saved late snapshot on all three grids (PREDICTED). "
     "This supports D as the preferred candidate within the simulated interval. It does not establish a steady state or replace a cold-flow test. This section remains pending Laser's sign-off.\n")
else:
 add("**Conclusion.** Geometry D is not demonstrated to be fully wall-safe (PREDICTED). This section remains pending Laser's sign-off.\n")

'''
marker='(ROOT/"D_cfd_sec10_wall_fix.md").write_text'
assert marker in s
# Insert conclusion immediately before the final sign-off section.
idx=next(i for i,l in enumerate(s.splitlines()) if l.startswith("## Sign-off"))
lines=s.splitlines()
lines.insert(idx, "**Conclusion.** See Section 10.1 for the wall-clearance result. Geometry D remains pending Laser's sign-off and requires a cold-flow test before manufacture.\n")
s="\n".join(lines)+"\n"
p.write_text(s)

edit("tests/test_panel_c_wall_fix.py",[
 ('assert row["r_i"] == pytest.approx(1 / 8)','assert row["r_i"] == pytest.approx(9 / 64)'),
 ('assert row["td"] == 0 and row["lam"] == 0 and row["chi"] == 40','assert row["td"] == -5 and row["lam"] == 0 and row["chi"] == 40'),
 ('assert g["theta_half_deg"] == pytest.approx(20.0)','assert g["theta_half_deg"] == pytest.approx(15.0)'),
])
p=root/"tests/test_panel_c_wall_fix.py"
s=p.read_text()
a=s.index('@pytest.mark.parametrize("grid", [\n    "coarse",')
b=s.index("def test_instantaneous_wall_safety")
s=s[:a]+'@pytest.mark.parametrize("grid", GRID_NAMES)\n'+s[b:]
p.write_text(s)
print("switched to D")
