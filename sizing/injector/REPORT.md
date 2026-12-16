# MR-02 injector: current layout, options, and diesel-fan / GOX aim geometry

Laser asked: "okay lets go on about the injector; what is the current layout and how can we improve", then about diesel-fan / GOX impingement geometry.
All numbers PREDICTED. Derivations in `D_injector.md` are **awaiting Laser's sign-off**. Pressures in bar (psi). Sizes in inches (mm). Cd 0.75 unless stated. GOX supply 293.15 K ASSUMED.
Full tables: `options_tables.md`, `geometry_tables.md`. Plot: `impingement_geometry.png`. Tests: `../../venv/bin/python -m pytest sizing/injector -q` gives 12 passed.

## 1. Current layout (Option 0)

Three diesel like-doublets, six 1/16 in (1.588 mm) holes, plus six 3/16 in (4.762 mm) GOX holes, in a 1.25 in ID chamber. As drawn by Hardware (`hardware/calc/layout_A`), the diesel holes of each doublet are spaced tangentially, so each sheet lies in a radial plane and the three sheets cross on the axis. Doublets sit on a 0.866 in (22 mm) circle; diesel holes at r 0.460 in (11.69 mm), wall web 0.133 in (3.39 mm). GOX holes on r 0.299 in (7.60 mm), tilted 21.9 deg.

| Pc bar | diesel dP | diesel dP/Pc | diesel u m/s | GOX dP | GOX P0 abs | GOX choked | GOX u m/s | J |
|---|---|---|---|---|---|---|---|---|
| 4 | 7.24 (105) | 1.81 | 41.4 | 1.17 (17) | 5.17 (75) | no | 194 | 0.147 |
| 5 | 7.24 (105) | 1.45 | 41.4 | 0.93 (13) | 5.93 (86) | no | 159 | 0.121 |
| 6 | 7.24 (105) | 1.21 | 41.4 | 0.77 (11) | 6.77 (98) | no | 135 | 0.102 |

Problems:
- Diesel dP is 7.24 bar, not the chat's 4.5. Diesel dP/Pc is 1.2-1.8, far above SP-8089's typical 15-25 % for like-impinging elements. That is stiff, but it is not free: feed is 12.24 bar abs (178 psi) at Pc 5.
- Diesel Cd 0.45 raises dP to 20.12 bar (292 psi).
- GOX is unchoked, so GOX flow follows Pc. J is 0.10-0.15, not the chat's 0.8.
- If Pc rises to 6 bar with the feed pressures set for Pc 5, the current GOX supply (5.93 bar abs) is below Pc: no GOX flows. See the O/F table in `options_tables.md`.

## 2. Options at Pc 5 bar (details for 4 and 6 bar in `options_tables.md`)

| option | diesel | GOX | diesel dP | GOX P0 abs | GOX choked | J | notes |
|---|---|---|---|---|---|---|---|
| 0 current | 6 x 1/16 | 6 x 3/16 | 7.24 | 5.93 (86) | no | 0.12 | baseline |
| 1a choked GOX | 6 x 1/16 | 6 x 1/8 (3.175) | 7.24 | 9.97 (145) | yes at 4 and 5, no at 6 | 0.51 (0.46 at 6) | fractional drill, area -1.5 % vs ideal for J 0.5 |
| 1b choked GOX, J 0.8 | 6 x 1/16 | 6 x #39 (2.527) | 7.24 | 15.73 (228) | yes | 0.80 | 3/32 fractional is -11.4 % in area, so number drill listed |
| 1c choked GOX, 3 holes | 6 x 1/16 | 3 x 9/64 (3.572) | 7.24 | 15.75 (228) | yes | 0.80 | one GOX per doublet |
| 2 diesel re-pick | 6 x 7/64 (2.778) | as option 1 | 0.77 at Cd 0.75; 2.15 at Cd 0.45 | | | | dP/Pc 0.15 at 5 bar for Cd 0.75; diesel u drops to 13.5 m/s |
| 2 more holes | 12 x 5/64 (1.984) | | 0.74 | | | | dP/Pc 0.15; u 13.2 m/s |
| 3a coax, liquid centre | 1 post 3/16 ID | GOX annulus, OD 13/32 | 3.22 | 9.12 (132) | no | 1.02 | gap 0.078 in (1.98 mm) |
| 3a coax, 3 elements | post 3/32 ID | annulus OD #4 (5.309) | 5.72 | 16.17 (234) | yes | 1.04 | gap 0.026 in (0.67 mm) |
| 3b coax, gas centre | diesel annulus | GOX 3/16 centre, 1 element | 5.0 | 26.58 (385) | yes | 1.96 | annulus gap 0.026 in (0.65 mm); GOX feed very high |

Drop size, SP-8089 eq. (4), indicative only: current 1/16 in diesel at 41.4 m/s gives about 235 micron; 6 x 7/64 at 13.5 m/s gives about 990 micron. Lowering diesel dP to the SP-8089 stiffness band coarsens the diesel spray a lot. Since MR-02 is fuel rich and mixing-limited, I would not enlarge the diesel holes just to reach dP/Pc 0.15-0.25.

Coax fit in the 1.25 in bore (envelope = annulus OD + 2 x 1/32 in lip, 1 mm webs, ASSUMED): envelope 0.234 in (5.95 mm) fits 7; 0.312 in (7.94 mm) fits 5; 0.406 in (10.32 mm) fits 3. So 7 small elements fit, but small elements drive gaps below 0.5 mm (flagged in the table).

Option 4, element count and wall uniformity: qualitative only. Three elements leave large gaps between fans around the wall; more, smaller elements spread fuel and GOX more evenly, which should reduce local hot spots like MR-01's, but no cited method quantifies wall O/F for this layout. Coax elements are circumferentially symmetric (SP-8089), so a ring of them gives more even wall coverage than three doublets. Not quantified.

## 3. Diesel-fan / GOX impingement geometry

![geometry](impingement_geometry.png)

Model: straight jets; sheet = plane perpendicular to the plane of the two diesel jets, through the impingement point (chat's rule). **Geometric only**: no sheet spread or breakup correlation applied. Target: sheet centreline, 0.197 in (5 mm) below the diesel impingement.

Orientation check:
- As drawn (tangential hole spacing): sheets radial, contain the centreline, cross on axis. Consistent with "fans cross near the centreline".
- Chat wording "circumferential fans, edge toward the wall": needs radial hole spacing. Outer diesel hole r 0.589 in (14.97 mm), wall web 0.004 in (0.11 mm). These sheets are 0.433 in (11.0 mm) from the centreline and do not cross there. With the element circle shrunk to 0.796 in (20.23 mm) for a 1 mm wall web, 3/16 in GOX has **no** feasible placement at any angle, and 1/8 in GOX only at 78.5-80.5 deg to the sheet normal. **Circumferential fans do not work in the 1.25 in bore with aimed GOX.**

Current GOX as drawn (layout_A): crosses the sheet 0.198 in (5.03 mm) below impingement, but 0.079 in (2.00 mm) inboard of the sheet centreline, at **71.7 deg** to the sheet normal. The station matches the chat's 4-6 mm; the angle does not match 40-50 deg.

Solved placements, as-drawn diesel orientation, target on centreline, 1.25 in bore:

| GOX | feasible angle to sheet normal | chosen | doublet-0 holes x, y in (mm) | hole r | drill tilt from plate normal | clearances: wall / GOX-diesel / other-doublet GOX |
|---|---|---|---|---|---|---|
| 6 x 3/16 in (current) | 49.5-83.5 deg (4 mm target: from 47.5; 6 mm: from 51.5) | 50 deg | (-0.467, +0.132) and (+0.467, +0.132) = (-11.85, +3.36), (+11.85, +3.36) mm | 0.485 in (12.32 mm) | 49.9 deg | 0.046 in (1.18) / 0.089 in (2.25) / 0.050 in (1.28) mm |
| 6 x 1/8 in (choked option) | 47.5-85.5 deg (4 mm: from 45.5; 6 mm: from 49.5) | 50 deg | (-0.461, +0.145) and (+0.461, +0.145) = (-11.70, +3.69), (+11.70, +3.69) mm | 0.483 in (12.27 mm) | 49.3 deg | 0.079 in (2.02) / 0.133 in (3.38) / 0.084 in (2.13) mm |

The other two doublets follow by 120 deg rotation. Each doublet gets two GOX holes, one on each face of its sheet. Minimum web 0.039 in (1.0 mm) ASSUMED.

Findings:
- In the 1.25 in bore the chat's 40-50 deg band is only reachable at its top edge: 50 deg for 3/16 in, 47.5 deg and up for 1/8 in. The holes needed sit near the wall.
- Larger bores open the band: NPS 1-1/2 Sch 40S (ID 1.610 in, 40.90 mm) allows 39.5-84.5 deg for 3/16 in and 39.0-86.0 deg for 1/8 in; NPS 2 Sch 40S (ID 2.067 in, 52.51 mm) allows 39.0-85.0 and 39.0-86.5 deg. So 45 deg is reachable in either larger bore.
- The solved holes are outboard, at r about 0.48 in, not on a smaller circle as the drawn layout has them.

Does the gas jet reach the sheet? Straight-line hits are geometric only. Current J is 0.12, but each 3/16 in GOX jet carries about 2.34 N, about the same as one diesel jet (2.15 N); J is low because the gas is spread over a big hole. Gas-on-liquid impingement studies tie spray structure and deviation to momentum ratio (Prabhakaran, IJIRSET 2013; Prabhakaran and Basavanahalli, AIAA 2013-3706, abstract), and Avulapati and Rayavarapu (Int. J. Multiphase Flow 57, 2013) report a critical gas-to-liquid ratio for a gas jet aimed at impinging liquid jets (abstract only). **No correlation was found that says whether a gas jet at a given J reaches or is deflected by a liquid sheet.** At J ~0.12 the gas dynamic pressure is about one eighth of the diesel's, so deflection is likely; unquantified, PREDICTED. Cold flow is the check.

## 4. Recommendation (pending Laser sign-off)

1. Keep the as-drawn diesel orientation (tangential hole pairs, radial sheets). It is drillable and the sheets cross on axis. Drop the circumferential-fan wording.
2. Keep the 1/16 in diesel holes for now. They give high jet speed and finer drops; enlarging them to the SP-8089 stiffness band coarsens drops.
3. Change GOX to 6 x 1/8 in (choked at Pc 4-5 bar, J about 0.5). GOX flow then stops following Pc, at the cost of GOX feed about 9.97 bar abs (145 psi) instead of 5.93. At Pc 6 bar it is just unchoked; 6 x 7/64 in stays choked to 6 bar but needs 13.02 bar abs (189 psi) and gives J 0.66.
4. Re-aim the GOX to 50 deg in the 1.25 in bore using the solved positions, or 45 deg if a larger bore is chosen.
5. Coax shear is a real alternative for wall uniformity but needs small gaps and, for gas-centred, high GOX feed. Not recommended before cold-flow data.

Open: measured Cd for drilled holes; GOX supply temperature; whether the sheet is intact 5 mm below impingement; chamber Pc with the open exit (Hardware's phase-1 pipe gives about 1.1-1.4 bar bare, which changes every GOX number).

## Update: supply, Cd, temperature, two-stage impingement
See `SUPPLY_twostage.md` for the full tables, and `D_injector.md` sections 9-14 for derivations (awaiting sign-off).
Plots: `twostage_one_gox.png`, `twostage_two_gox.png`. Tests: `pytest sizing/injector -q` gives 22 passed.
