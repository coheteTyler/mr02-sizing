# MR-02 two-family injector: design point (t31u) - PREDICTED, awaiting Laser's sign-off

Point: 0.100 kg/s, O/F 0.282 (diesel 0.0780, GOX 0.0220 kg/s), Pc 4 and 5 bar, 125 psig GOX supply (SR700 + 1 in OD x 0.065 line, 6 ft). Derivations: `D_injector.md` section 18. Correlations: `CORRELATIONS.md` 3, 4, 6, 12. Code: `twofam.py` (geometry), `twofam_sweep.py`, `twofam_report.py` (this table: `python twofam_report.py`). Tests: `test_twofam.py`. Plots: `one_element_2fam.png`, `top_2fam.png`, `plot_2fam.py` (standalone).

Layout: two elements 180 deg apart. Per element: a diesel like-doublet of 2 holes at 1/16 in (1.588 mm) (4 diesel holes total), 60 deg included, longest free jet 5 d (SP-8089 5 to 7 d); diesel inboard, GOX (2 holes total, one per element) outboard angled inward onto the diesel fan face. Positive angles inward. Hole radii solved so that the element resultant meets the axis at Zf.

Why the bore changed from 1.25 in (necessary condition, D_injector 18.8): footprint stacking of 4 diesel + 1 GOX hole with 1 mm webs needs R >= 0.632 in (ID >= 1.264 in) for 9/64 GOX before any clearance. The sweep with all constraints (webs >= 1 mm, GOX-edge-to-diesel-jet >= 0.5 mm, GOX crossing 0 < s <= 0.6 l_s, GOX strip not across the axis at C, 30 deg fan edge clear of wall by >= 1 mm) finds the minimum bore at L/d 5, 60 deg included: 1/8 in 1.22 in (fails the 200 psig supply), 9/64 1.34 in, 5/32 1.35 in, 11/64 1.41 in, 3/16 1.43 in. So at 1.25 in only L/d 4 (outside SP-8089's 5 to 7) or a narrower doublet angle (outside the 60 deg correlation) fits, or a bigger bore.

| item | REC (1.375 bore) | B (1.375 bore) | D (1.25 bore, L/d 4) | E (1.25 bore, L/d 4) |
|---|---|---|---|---|
| GOX drill (2 holes) | 9/64 in (3.572 mm) | 5/32 in (3.969 mm) | 9/64 in (3.572 mm) | 5/32 in (3.969 mm) |
| diesel drill (4 holes) | 1/16 in (1.588 mm) | 1/16 in (1.588 mm) | 1/16 in (1.588 mm) | 1/16 in (1.588 mm) |
| theta_d / theta_ox (deg, inward +) | 5 / 30 | 5 / 30 | 5 / 35 | 5 / 30 |
| Zf at Pc 4 / at Pc 5 (in) | 1.000 / 1.008 | 1.000 / 1.011 | 0.750 / 0.758 | 0.875 / 0.884 |
| r_in / r_I / r_out (in) | 0.062 / 0.181 / 0.360 | 0.073 / 0.192 / 0.372 | 0.074 / 0.170 / 0.313 | 0.062 / 0.158 / 0.301 |
| r_in / r_I / r_out (mm) | 1.57 / 4.60 / 9.15 | 1.85 / 4.89 / 9.44 | 1.89 / 4.32 / 7.96 | 1.58 / 4.01 / 7.65 |
| r_ox (in) (mm) | 0.5525 (14.03) | 0.5450 (13.84) | 0.4975 (12.64) | 0.4800 (12.19) |
| jet angles a1 / a2 (deg), L1/d, L2/d | -25 / 35, 4.52, 5.00 | -25 / 35, 4.52, 5.00 | -25 / 35, 3.62, 4.00 | -25 / 35, 3.62, 4.00 |
| GOX crossing (r, z) in | (0.141, 0.712) | (0.156, 0.674) | (0.144, 0.505) | (0.121, 0.621) |
| s from I (mm) ; s/ls ; ls (mm) | 11.6 ; 0.39 ; 29.6 | 10.7 ; 0.36 ; 29.6 | 7.7 ; 0.26 ; 29.6 | 10.6 ; 0.36 ; 29.6 |
| GOX incidence on sheet face (deg from face) | 25 | 25 | 30 | 25 |
| webs: GOX-outer / GOX-wall / inner-inner (mm) | 1.85 / 1.37 / 1.39 | 1.14 / 1.33 / 1.96 | 1.53 / 1.06 / 2.03 | 1.28 / 1.39 / 1.41 |
| GOX edge to unmerged diesel jet (mm) | 1.65 | 1.04 | 1.25 | 1.16 |
| P_d / P_ox ; resultant angle from axis (deg)  [Pc 4 / Pc 5] | 0.186 ; 26.1 / 0.223 ; 25.5 | 0.221 ; 25.6 / 0.268 ; 24.8 | 0.186 ; 30.4 / 0.223 ; 29.7 | 0.221 ; 25.6 / 0.268 ; 24.8 |
| diesel dP (bar) ; u (m/s) ; dP/Pc [Pc 4 / Pc 5] | 1.052 ; 15.76 ; 26.3% / 1.052 ; 15.76 ; 21.0% | 1.052 ; 15.76 ; 26.3% / 1.052 ; 15.76 ; 21.0% | 1.052 ; 15.76 ; 26.3% / 1.052 ; 15.76 ; 21.0% | 1.052 ; 15.76 ; 26.3% / 1.052 ; 15.76 ; 21.0% |
| GOX P0 (bar) ; Mach ; choked [Pc 4 / Pc 5] | 6.29 ; 0.83 ; no / 6.81 ; 0.68 ; no | 5.48 ; 0.69 ; no / 6.17 ; 0.56 ; no | 6.29 ; 0.83 ; no / 6.81 ; 0.68 ; no | 5.48 ; 0.69 ; no / 6.17 ; 0.56 ; no |
| manifold margin at 200 psig / full bottle (bar) [Pc 4 / Pc 5] | 1.55 / 2.87 / 1.04 / 2.35 | 2.36 / 3.68 / 1.67 / 2.99 | 1.55 / 2.87 / 1.04 / 2.35 | 2.36 / 3.68 / 1.67 / 2.99 |
| fan edge from axis 15/30/45 deg (in), wall at R | 0.21 / 0.45 / 0.78, R 0.688 | 0.21 / 0.45 / 0.78, R 0.688 | 0.17 / 0.34 / 0.59, R 0.625 | 0.19 / 0.40 / 0.70, R 0.625 |
| slab width / bore at Zf, 15/30/45 deg | 30% / 65% / 113% | 30% / 66% / 114% | 25% / 54% / 94% | 30% / 65% / 112% |
| GOX miss: axis crossing / far-wall depth (in) | 0.96 / 2.15 | 0.94 / 2.13 | 0.71 / 1.60 | 0.83 / 1.91 |
| SP-8089 eq 4 D (um, indicative) ; Lefebvre SMD (um, EXTRAPOLATED) | 616 ; 4.2 | 616 ; 6.0 | 616 ; 4.1 | 616 ; 6.0 |
| sheet width / GOX strip width at crossing | 3.8 | 3.1 | 2.5 | 3.1 |

Rows: REC = recommended (1.375 in bore, SP-8089 L/d 5, 60 deg). B = same with 5/32 GOX (larger supply margin, lower GOX momentum). D, E = keep the 1.25 in bore by cutting free length to L/d 4 (outside SP-8089's 5 to 7). Hole radii solved at Pc 4 bar; the Pc 5 column is the same hardware (Zf shifts only because the GOX momentum falls). All dimensions: radii from the axis, depth from the injector face.

Flags (all PREDICTED):
- Flat slab: after the head-on collision at Zf the spray is a slab in the y-z plane, not axisymmetric. Slab width / bore ID at Zf: REC 30% / 65% / 113% for 15 / 30 / 45 deg assumed fan half-angles. At 45 deg the fan edge (0.78 in) is past the wall (0.688 in).
- Fan half-angles are ASSUMED; no spread correlation used (CORRELATIONS 5).
- GOX hits the sheet at 25 deg from its face (65 deg from the normal), s = 11.6 mm = 0.39 l_s; the sheet at the crossing is 3.8 GOX-strip widths wide, so only part of the sheet sees the GOX shear. Unvalidated.
- A missed GOX jet crosses the axis at 0.96 in (about Zf) and would reach the far wall at 2.15 in; it does not go to the near wall.
- Sweeney l_s (29.6 mm) is an extrapolation (We 1.2e4 vs tested 350 to 6600); the 0.6 l_s limit is a margin choice, not a derived number.
- Lefebvre SMD (4 to 6 um) is outside its tested range (U_A 248 vs 33 to 60 m/s, ALR 0.28); not a prediction. SP-8089 eq. 4 (616 um) covers the doublet alone and is indicative.
- GOX is unchoked at both pressures (REC M 0.83 at Pc 4, 0.68 at Pc 5); GOX dP/Pc = 57% / 36%.
- Webs (1 mm), jet clearance (0.5 mm), L/d 5 and r_C >= GOX strip half-width are ASSUMED, not derived.

**Update (Dec 15, 10:27 PM):** Laser picked the 1.25 in bore, L/d 4, 5/32 GOX, design Pc 5 bar. The final row and the fan half-angle balance are in `FINAL.md`.
