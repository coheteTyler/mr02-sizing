"""Write geometry_tables.md. PREDICTED, geometric only."""
import math
import numpy as np
import geometry as g
import geom_solve as s
import geom_report as r

IN = g.IN
L = []
def w(t=""): L.append(t)

def hole_rows(rows):
    out = []
    for i, h in enumerate(rows):
        wh = "none before target" if h["wall_hit"] is None or h["wall_hit"] > 0 and False else ""
        out.append(f"| {i+1} | {h['x']/IN:+.3f} ({h['x']*1e3:+.2f}) | {h['y']/IN:+.3f} ({h['y']*1e3:+.2f}) | {h['r']/IN:.3f} ({h['r']*1e3:.2f}) | {h['az_pos']:.1f} | {h['tilt']:.1f} | {h['az_dir']:.1f} | {h['alpha']:.1f} | {h['length']/IN:.3f} ({h['length']*1e3:.2f}) |")
    return out

def block(title, orientation, rc, dg, alpha, ds):
    b = r.best_solution(orientation, rc, dg, alpha, ds)
    w(f"### {title}")
    w()
    if b is None:
        w("No placement satisfies the wall-web, hole-web and jet-to-wall checks.")
        w()
        return None
    score, a, bb, cc, mc, js = b
    rows, mc, cc = r.describe(js, dg, orientation, rc, a, bb, ds)
    db = js[0].doublet
    tgt = db.target(ds)
    w(f"Doublet 0 (centred on +y): target on sheet centreline at z = {tgt[2]/IN:.3f} in ({tgt[2]*1e3:.2f} mm), {ds*1e3:.0f} mm below the diesel impingement. Hole offsets in the doublet frame: a = {a/IN:.3f} in ({a*1e3:.2f} mm) each side of the sheet plane, b = {bb/IN:+.3f} in ({bb*1e3:+.2f} mm) along the sheet tangent.")
    w()
    w("| GOX hole | x in (mm) | y in (mm) | r in (mm) | position azimuth deg | drill tilt from plate normal deg | tilt direction azimuth deg | angle to sheet normal deg | hole-to-target length in (mm) |")
    w("|---|---|---|---|---|---|---|---|---|")
    for line in hole_rows(rows):
        w(line)
    w()
    w(f"Clearances (edge to edge, face plane): wall web {mc['wall']/IN:.3f} in ({mc['wall']*1e3:.2f} mm); GOX-to-diesel {mc['diesel']/IN:.3f} in ({mc['diesel']*1e3:.2f} mm); GOX pair {mc['pair']/IN:.3f} in ({mc['pair']*1e3:.2f} mm); nearest GOX of another doublet {cc/IN:.3f} in ({cc*1e3:.2f} mm). Minimum acceptable web assumed 0.039 in (1.0 mm).")
    w()
    return b

w("# MR-02 diesel-fan / GOX impingement geometry: computed tables")
w()
w("PREDICTED, geometric only: straight jets, sheet = plane through the diesel impingement point, perpendicular to the plane of the two diesel jets, containing the chamber-axis direction. No sheet-spread or sheet-thickness correlation is applied. Bore 1.25 in ID (R 0.625 in, 15.875 mm). Diesel holes 1/16 in (1.588 mm). 2 theta = 60 deg, free length 5d = 0.3125 in (7.94 mm), impingement 0.271 in (6.87 mm) below the face.")
w()
w("## 1. Diesel doublet orientation")
w()
w("| orientation | diesel hole spacing | hole radii | outer diesel wall web | sheet plane | sheet plane to centreline |")
w("|---|---|---|---|---|---|")
for o, name in (("chat", "as drawn (hardware layout_A): holes spaced tangentially"), ("radial", "circumferential fans as worded in chat turn 36: holes spaced radially")):
    hs = [h for k in range(3) for h in g.Doublet(k, o).holes]
    rr = sorted(set(round(math.hypot(*h[:2]) * 1e3, 2) for h in hs))
    web = min((g.BORE_R - math.hypot(*h[:2]) - g.D_DIESEL / 2) for h in hs)
    db = g.Doublet(0, o)
    dist = abs(db.imp[:2] @ db.sheet_normal[:2])
    plane = "radial plane (contains the centreline)" if o == "chat" else "tangential plane (parallel to wall)"
    w(f"| {name} | {g.Doublet(0,o).spacing/IN:.3f} in ({g.Doublet(0,o).spacing*1e3:.2f} mm) | {', '.join(f'{x/25.4:.3f} in ({x:.2f} mm)' for x in rr)} | {web/IN:.3f} in ({web*1e3:.2f} mm) | {plane} | {dist/IN:.3f} in ({dist*1e3:.2f} mm) |")
w()
rcr = s.element_circle_for_radial()
w(f"Radial-pair orientation: to keep a 0.039 in (1.0 mm) wall web on the outer hole, the element circle must shrink from 0.866 in (22.0 mm) diameter to {2*rcr/IN:.3f} in ({2*rcr*1e3:.2f} mm) diameter.")
w()

w("## 2. Current layout as drawn by Hardware (layout_A): 6 x 3/16 in GOX on r 0.299 in (7.60 mm), aimed at (0, 0.354 in) / ..., z 0.469 in (11.9 mm)")
w()
w("| GOX hole x, y in (mm) | doublet | sheet crossing downstream of diesel impingement | lateral offset of crossing from sheet centreline | angle to sheet normal deg | drill tilt deg |")
w("|---|---|---|---|---|---|")
for c in r.hardware_current():
    h = c["hole"]
    w(f"| {h[0]/IN:+.3f}, {h[1]/IN:+.3f} ({h[0]*1e3:+.2f}, {h[1]*1e3:+.2f}) | {c['db']+1} | {c['downstream']/IN:.3f} in ({c['downstream']*1e3:.2f} mm) | {c['lateral']/IN:+.3f} in ({c['lateral']*1e3:+.2f} mm) | {c['alpha']:.1f} | {c['tilt']:.1f} |")
w()
w("Chat turn 36 asks for 4-6 mm downstream and 40-50 deg to the sheet normal. The drawn aim meets the station but hits 0.079 in (2.0 mm) inboard of the sheet centreline, and the angle to the sheet normal is 71.7 deg, not 40-50 deg.")
w()

w("## 3. GOX aim solutions, as-drawn diesel orientation (radial sheets), 1.25 in bore")
w()
for dg, lab in ((3/16, "3/16 in (4.762 mm), current GOX"), (1/8, "1/8 in (3.175 mm), choked GOX option")):
    rng = r.feasible_alpha_range("chat", r.RC, dg * IN)
    w(f"**{lab}**: feasible angle-to-sheet-normal range with all clearance checks: {rng[0]:.1f} to {rng[1]:.1f} deg." if rng else f"**{lab}**: no feasible angle.")
    w()
    for alpha in (50.0,):
        for ds, dsl in ((5e-3, "5 mm"),):
            block(f"{lab}, angle {alpha:.0f} deg, target {dsl} downstream", "chat", r.RC, dg * IN, alpha, ds)
    # sensitivity to target station
    for ds in (4e-3, 6e-3):
        rng2 = r.feasible_alpha_range("chat", r.RC, dg * IN, ds)
        w(f"Target {ds*1e3:.0f} mm downstream: feasible angle range {rng2[0]:.1f} to {rng2[1]:.1f} deg." if rng2 else f"Target {ds*1e3:.0f} mm downstream: none feasible.")
        w()

w("## 4. Circumferential-fan orientation (radial diesel pairs), 1.25 in bore")
w()
for dg, lab in ((3/16, "3/16 in (4.762 mm)"), (1/8, "1/8 in (3.175 mm)")):
    rng = r.feasible_alpha_range("radial", rcr, dg * IN)
    w(f"- GOX {lab}, element circle {2*rcr/IN:.3f} in ({2*rcr*1e3:.2f} mm): feasible angle range " + (f"{rng[0]:.1f} to {rng[1]:.1f} deg." if rng else "none; no placement passes the clearance checks at any angle."))
w()

w("## 5. Larger bores (Hardware phase-1 candidates), as-drawn diesel orientation, element circle 22 mm")
w()
for bore_mm, lab in ((40.90, "NPS 1-1/2 Sch 40S, ID 1.610 in (40.90 mm)"), (52.51, "NPS 2 Sch 40S, ID 2.067 in (52.51 mm)")):
    for dg, dl in ((3/16, "3/16"), (1/8, "1/8")):
        rng = r.feasible_alpha_range("chat", r.RC, dg * IN, bore_r=bore_mm / 2e3)
        w(f"- {lab}, GOX {dl} in: feasible angle range " + (f"{rng[0]:.1f} to {rng[1]:.1f} deg." if rng else "none."))
w()
open(__file__.replace("geom_tables.py", "geometry_tables.md"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
