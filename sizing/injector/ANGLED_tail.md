
## Recommendation: A, yaw only (th_d -13 deg, lam 0, chi 40 deg, r_I 0.155 in, s_b 0.24 in), PREDICTED
- Spacing: the minimum web goes from 1.19 to 2.48 mm and the GOX-jet gap from 0.51 to 1.25 mm, a 2.4x spacing score. Every web is now >= 2.48 mm, above b40e1d7's largest web (1.96 mm).
- Hotspot drivers, all equal or better than b40e1d7: GOX 100% on the sheet at 30 and 20 deg fans (GOX-only 10 deg: 75% at 20 deg); centred shear (GOX-only 10 deg: 0.33 half-widths off); fan wall clearance 3.49 / 0.86 / -2.12 mm at 30 / 35 / 40 deg (same); coverage 78.0% (same); sheet width hit by GOX 62% (60%).
- No lean, so the resultant meets the axis at every Pc: miss 0 and swirl 0 at Pc 4 too (Lemma 10). The GOX hole stays on the element line (Lemma 9); only the diesel holes move off it.
- Costs: maximum hole tilt 40.7 deg (b40e1d7: 35 deg) on compound-angle diesel holes; GOX grazing angle 30.4 deg (35.0); resultant 19.9 deg from the axis (22.8), so Zf moves to 0.963 in at Pc 4 (b40e1d7: 0.972 in).
- How much is yaw: re-optimizing the in-line layout alone (lam = chi = 0, th_d -7 deg, refined table) gives 1.27 mm web and 0.60 mm gap. Yaw at chi 40 takes it to 2.48 / 1.25 mm. Past chi 45 the web falls again, as the diesel holes crowd the GOX and the wall.
- B (5 deg lean, chi 50) adds a little spacing (2.85 mm web, 1.40 mm gap) and moves the GOX 7.2 deg off the line, at 43.5 deg tilt and a small Pc 4 miss (0.036 mm, swirl -0.0008). The gain over A is small, and A has no Pc dependence, so A is the pick unless the GOX must move off the line.

## L/d 5
Yes, angling makes L/d 5 fit in the 1.25 in bore, which the in-line layout could not do. It needs a lean: no L/d 5 row passes the base screen with lam < 10 deg. Under the strict screen the best row is C (lam 20, chi 90, th_d -5): web 3.26 mm, gap 1.66 mm, GOX 31.6 deg off the line, but 50.3 deg hole tilt and a Pc 4 miss of 0.155 mm (swirl -0.0035). Only 56 coarse rows pass the strict screen at L/d 5, against 404 at L/d 4.

## Larger webs everywhere
Yes, at L/d 4: A keeps every web >= 2.48 mm, and the GOX-jet gap goes from 0.51 to 1.25 mm, with no hotspot driver worse. The extra space could instead buy L/d 5 (C), but not both together with tilt below about 50 deg.

## D, the spacing ceiling
Under the base screen alone (no grazing or sheet-hit limit), the most spacing at L/d 4 is D: web 3.81 mm, gap 3.07 mm. The GOX then hits only 36% of the sheet width (b40e1d7: 60%), leaving wider unsheared sheet edges. Not recommended.

## Flags
- Yaw rotates the doublet's fan so it spreads partly radially. The fan model is the same straight-ray ASSUMED half-angle (CORRELATIONS.md 5). No correlation here says whether a yawed doublet behaves differently; physically it is the same two-jet impingement in a rotated frame.
- Compound-angle holes up to 40.7 deg (A) need Hardware & Test to confirm drilling and exit-ellipse webs on the real face. Drill passage length in the plate is not modeled.
- The 5 deg grazing tolerance and the tilt ladder are screening choices for you to change, not physics.
- "GOX L/d 4" in the briefs is the diesel free-jet impingement distance, kept at 4 d. L/d 4 stays outside SP-8089's 5-7 guideline unless C is taken.
- The GOX-only 10 deg column is from 97f3d7a. Its GOX-on-sheet fractions used width d_ox, not the section 20.8 chord, so they are not exactly comparable.
- Diesel stiffness (21.0% / 26.3% at Pc 5 / 4) and GOX supply (P0 6.17 bar, unchoked) are unchanged, because orifice sizes and flows are unchanged.
