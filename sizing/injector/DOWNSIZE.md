# MR-02 downsize: one SR 700 regulator at 125 psig, radial-axial injector with the breakup-length constraint

All values **PREDICTED**. Derivations: `D_injector.md` sections 9-17 (awaiting Laser's sign-off). Correlations and their ranges: `CORRELATIONS.md`. Tests: `../../venv/bin/python -m pytest -q` -> 39 passed.
Plots: `radial_breakup_layout.png` (top and side views), `radial_breakup_zoom.png` (impingement region, GOX strip, breakup mark).

## Design point
| item | value | source |
|---|---|---|
| total flow | 0.100 kg/s | largest flow with usable regulator margin, see supply rows |
| O/F | 0.282 (baseline) | Laser t13u; side check below |
| diesel / GOX flow | 0.0780 / 0.0220 kg/s | split at O/F 0.282 |
| GOX flow | 2109 SCFH O2 (2220 SCFH air-equivalent) | `downsize.py` |
| Pc | 4 bar baseline; 5 bar also solved | |
| T0, equilibrium, pump-diesel card | 1036 K (Pc 4), 1049 K (Pc 5) | RocketCEA, `eval/mr02_adapter.py` |
| c* equilibrium | 1075 m/s (Pc 4), 1077 m/s (Pc 5) | same |
| condensed carbon mass fraction | 0.502 (Pc 4), 0.498 (Pc 5) | same |
| turbine power | scales with mass flow if T0 and pressure ratio hold: 0.10/0.40 = 0.25 of the full-scale value. Old target (5.75 in rotor, 12.5k rpm) flagged, not resized | ratio only |
| chamber | 1.25 in (31.75 mm) ID kept; see verdict | |

## GOX supply (SR 700, 125 psig set, 6 ft line)
| line | bottle inlet | regulator delivery | manifold pressure | GOX P0 needed, 3 x #37, Pc 4 | margin |
|---|---|---|---|---|---|
| 1 in OD x 0.065 | 2000 psig | 118.3 psig (9.17 bar abs) | 9.16 bar | 7.48 bar | 1.68 bar |
| 1 in OD x 0.065 | 200 psig | 99.3 psig (7.86 bar) | 7.85 bar | 7.48 bar | 0.37 bar |
| 1/2 in OD x 0.035 | 2000 psig | 118.3 psig | 8.97 bar | 7.48 bar | 1.49 bar |
| 1/2 in OD x 0.035 | 200 psig | 99.3 psig | 7.62 bar | 7.48 bar | 0.14 bar |
At Pc 5 the #37 holes need 7.72 bar. GOX holes are unchoked at Pc 4 (M 0.99) and Pc 5 (M 0.81). The 0.40 kg/s full-scale flow is beyond the chart. Low bottle (200 psig inlet) with the 1/2 in line leaves only 0.14 bar: use the 1 in line, or accept a smaller flow.

## Holes (standard drills, actual diameters)
| holes | drill | diameter | notes |
|---|---|---|---|
| diesel, 6 (3 doublets x 2) | #75 | 0.0210 in (0.533 mm) | dP 36.69 bar, u 93.1 m/s, dP/Pc 9.2 at Pc 4 (very stiff; SP-8089 like-impinging guideline is 15-25 %) |
| GOX, 3 (one per element) | #37 | 0.1040 in (2.642 mm) | P0 7.48 bar at Pc 4; #36 (0.1065 in, 2.705 mm) needs 7.14 bar and gives more supply margin |
Momentum per element: diesel sheet P_d 2.096 N; GOX jet P_ox 2.214 N (Pc 4), 1.870 N (Pc 5). P_d/P_ox = 0.95 (Pc 4), 1.12 (Pc 5).

## Sheet breakup length (Laser t19u)
Sweeney (2016) fully developed branch: l_s = 5.78 mm (0.228 in). Jet We_j = 1.40e5, Re_j 1.6e4 to 2.3e4. **Outside** the correlation range (tested We up to about 6600 in Ryan et al. 1995; Sweeney 5-20 m/s water). Used as an estimate with margin; see `D_injector.md` section 17.

## Recommended row (Pc 4 bar)
| quantity | value |
|---|---|
| Zf, common axis point | 0.50 in (12.7 mm) below face |
| theta_d (diesel bisector inward tilt) | 50 deg |
| theta_ox (GOX outward tilt) | 5 deg |
| doublet centre radius r_c | 0.298 in (7.57 mm); inner hole 0.245 in, outer hole 0.350 in |
| GOX hole radius r_ox | 0.138 in (3.51 mm) |
| resultant angle, inward from axis | 21.7 deg |
| inward radial momentum margin P_d sin th_d - P_ox sin th_ox | 1.41 N, 88 % of P_d sin th_d |
| net exit angle | 0 deg by 3-fold symmetry |
| diesel impingement depth | 0.058 in (1.48 mm) |
| GOX crossing | depth 0.124 in (3.15 mm), r 0.149 in |
| **GOX crossing distance from impingement, s** | **2.60 mm = 0.45 l_s**, downstream of impingement and inside breakup |
| GOX incidence to sheet normal, alpha | 35 deg |
| GOX edge gap to unmerged diesel jets | 0.54 mm (0 spread), 0.40 mm (5 deg spread), 0.25 mm (10 deg spread) |
| web GOX to inner diesel hole | 0.044 in (1.12 mm) |
| sheet edge distance from axis at Zf, half-angle 15 / 30 / 45 deg | 0.351 / 0.496 / 0.749 in (wall at 0.625 in): clear at 15 and 30, hits wall at 45 |
| GOX miss to wall | reaches wall at depth 5.56 in |

## Small table (#37 GOX)
| Pc | Zf in | th_d | th_ox | r_c in | r_ox in | resultant angle | margin | s mm | s / l_s | edge gap mm | edge at Zf 30 deg half-angle, in |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 0.50 | 50 | 5 | 0.298 | 0.138 | 21.7 | 88 % | 2.60 | 0.45 | 0.54 | 0.496 |
| 4 | 0.50 | 55 | 0 | 0.354 | 0.196 | 26.7 | 100 % | 2.60 | 0.45 | 0.54 | 0.577 |
| 4 | 0.75 | 40 | 5 | 0.318 | 0.161 | 16.9 | 86 % | 3.33 | 0.58 | 0.76 | 0.600 |
| 4 | 0.75 | 40 | 10 | 0.280 | 0.125 | 14.3 | 71 % | 2.75 | 0.48 | 0.52 | 0.620 |
| 5 | 0.50 | 50 | 5 | 0.317 | 0.158 | 24.2 | 90 % | 2.60 | 0.45 | 0.54 | 0.485 |
| 5 | 0.50 | 55 | 0 | 0.376 | 0.217 | 29.2 | 100 % | 2.60 | 0.45 | 0.54 | 0.564 |
| 5 | 0.75 | 40 | 5 | 0.341 | 0.183 | 18.9 | 88 % | 3.33 | 0.58 | 0.76 | 0.588 |
| 5 | 0.75 | 40 | 10 | 0.305 | 0.150 | 16.5 | 76 % | 2.75 | 0.48 | 0.52 | 0.607 |
Each row is the smallest s reachable for that angle pair with webs >= 1 mm and edge gap >= 0.5 mm. Zf 1.00 and 1.25 in: every feasible row has the 30 deg sheet edge beyond the 0.625 in wall at Zf, so excluded in the 1.25 in bore.

## Answers to Laser
- **How far downstream does the GOX hit?** Not "very close" in the sense of a fraction of a millimetre. The closest placement that keeps the GOX jet edge off the unmerged diesel jets and the webs >= 1 mm is about 2.6 mm (0.45 of l_s) at Zf 0.50. Pushing closer runs the GOX strip into the converging diesel jets. 2.6 mm is about 4.9 diesel-hole diameters.
- **What sets r_ox and theta_ox:** the breakup window plus the edge-gap and web limits. Larger theta_ox allows smaller s but cuts the inward margin.
- **Chamber ID:** 1.25 in is acceptable for Zf 0.50-0.75 if the sheet half-angle is <= 30 deg. At 45 deg half-angle the edge is outside the wall at Zf (0.749 in at Zf 0.50). No sheet-spread correlation was found, so this is assumption-limited. If Laser wants margin for wide fans, a larger bore is the lever (Hardware owns the choice).

## O/F side check (t17u), total 0.10 kg/s, Pc 4, fixed holes 6 x #75 and 3 x #37
| O/F | T0 K | carbon fraction | GOX SCFH (air-equiv) | P_d/P_ox |
|---|---|---|---|---|
| 0.25 | 1016 | 0.525 | 2018 | 1.17 |
| 0.282 | 1036 | 0.502 | 2220 | 0.95 |
| 0.30 | 1047 | 0.489 | 2329 | 0.85 |
| 0.35 | 1076 | 0.450 | 2616 | 0.65 |
| 0.40 | 1104 | 0.410 | 2883 | 0.52 |
| 0.45 | 1133 | 0.371 | 3132 | 0.43 |
| 0.50 | 1163 | 0.333 | 3364 | 0.37 |
T0 = 1100 K falls near O/F 0.40; T0 = 1300 K is above O/F 0.5 (not reached in this range). Higher O/F means more GOX flow, so more regulator droop (200 psig inlet curve ends near 3000 SCFH), and a worse momentum balance with these holes. Lower O/F helps supply and balance slightly but lowers T0 and raises carbon. No meaningful gain from shifting O/F; keep 0.282.

## Open decisions for Laser
1. Sign-off on `D_injector.md` sections 16-17.
2. Pc 4 vs 5 bar; Zf 0.50 vs 0.75 in.
3. Sheet spread half-angle (sets the chamber ID verdict).
4. GOX #37 vs #36 (supply margin).

**Update t31u:** the two-family layout in `TWOFAM.md` is now the primary layout (replaces the three-element radial layout rows above). Hole radii in the older rows are approximate for th_d != 0 (see D_injector.md 18.1).
