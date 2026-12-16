# MR-02 injector: GOX supply, Cd, temperature, and two-stage impingement

All numbers PREDICTED unless labelled otherwise. Derivations: `D_injector.md` sections 9-14, **awaiting Laser's sign-off**.
Pressures bar (psi). Sizes inches (mm). Code: `feed.py`, `twostage.py`, `sweep_zf.py`, `feasible_best.py`, `plot_twostage.py`.

## 1. Supply and line losses
"125" is taken as a regulator setting of **125 psig = 9.632 bar abs (139.7 psia)**. GOX 0.0880 kg/s, gas at 91.3 F.
Line: 1 ball valve, 1 check valve, 2 elbows, entrance and exit (sum K = 5.35, ASSUMED K values).

| tube | length ft | manifold pressure bar abs (psig) | line loss bar | exit Mach | note |
|---|---|---|---|---|---|
| 1/4 OD x 0.035 | 0-20 | - | - | - | cannot pass 0.088 kg/s; max 0.019 kg/s at 0 ft, 0.014 at 6 ft |
| 3/8 OD x 0.035 | 0-20 | - | - | - | cannot pass; max 0.055 kg/s at 0 ft, 0.045 at 6 ft |
| 1/2 OD x 0.035 | 0 | 7.16 (89.2) | 2.47 | 0.31 | |
| 1/2 OD x 0.035 | 3 | 6.40 (78.2) | 3.23 | 0.35 | |
| 1/2 OD x 0.035 | 6 | 5.49 (64.9) | 4.14 | 0.41 | |
| 1/2 OD x 0.035 | 10 | 3.49 (35.9) | 6.15 | 0.64 | |
| 1/2 OD x 0.035 | 20 | - | - | - | cannot pass; max 0.076 kg/s |
| 1 OD x 0.065 | 0 | 9.52 (123.3) | 0.12 | 0.06 | fittings only |
| 1 OD x 0.065 | 6 | 9.49 (122.9) | 0.15 | 0.06 | Hardware baseline line |
| 1 OD x 0.065 | 20 | 9.42 (121.9) | 0.21 | 0.06 | |

Temperature sensitivity, 6 ft: 1/2 OD gives 5.61 bar at 82.9 F and 5.32 bar at 103 F; 1 OD gives 9.49 bar at both.
Conclusion: only the 1 in OD line keeps the manifold near 125 psig. Hardware/Controls own the real line.

## 2. GOX holes at the available manifold pressure (1 in line, 6 ft, 9.486 bar abs)
Cd = 0.738 (SP-8089 Fig. 15 standard 0.82 for L/d >= 3, derated 10 %). Choking needs P0 > 1.890 Pc: 7.56 bar at Pc 4, 9.45 at Pc 5, 11.34 at Pc 6.
**Pc 6 cannot be choked from 125 psig even with zero line loss.** Pc 5 needs 9.45 bar, only 0.04 bar below the manifold pressure, so choking at Pc 5 has essentially no margin.

| GOX holes | Pc 4 | Pc 5 | Pc 6 |
|---|---|---|---|
| 6 x #29 (0.1360 in, 3.454 mm) | P0 8.74 (112 psig), choked, dP/Pc 1.19, J 0.47 | 8.78, unchoked, 0.76, J 0.41 | 9.09, unchoked, 0.52, J 0.35 |
| 6 x 9/64 (0.1406 in, 3.572 mm) | 8.18, choked, 1.04, J 0.43 | 8.28, unchoked, 0.66, J 0.36 | 8.69, unchoked, 0.45, J 0.31 |
| 6 x 1/8 (0.1250 in, 3.175 mm) | 10.35, **supply short** by 0.86 bar | 10.35, short | 10.40, short |
| 3 x 3/16 (0.1875 in, 4.762 mm) | 9.20, choked, 1.30, J 0.51 | 9.20, unchoked, 0.84, J 0.45 | 9.44, unchoked, 0.57, J 0.39 |
| 3 x #11 (0.1910 in, 4.851 mm) | 8.87, choked, 1.22, J 0.48 | 8.89, unchoked, 0.78, J 0.42 | 9.19, unchoked, 0.53, J 0.36 |
| 6 x 3/16 (current) | 5.27, unchoked, 0.32, J 0.15 | 6.00, unchoked, 0.20, J 0.13 | 6.83, unchoked, 0.14, J 0.11 |

P0 is the injector manifold pressure needed, bar abs. Supply margin = 9.486 - P0.
Diesel, 6 x 1/16, Cd 0.738: dP 7.48 bar (109 psi), dP/Pc 1.50 at Pc 5, u 42.0 m/s, diesel feed 12.48 bar abs.
At Cd 0.82: 6 x #29 needs 7.87 / 8.03 / 8.49 bar; 3 x 3/16 needs 8.28 / 8.37 / 8.76 bar; diesel dP 6.06 bar.
Recommendation (PREDICTED): 6 x #29 for two GOX per element, or 3 x 3/16 for one per element. Both are choked only at Pc 4. At Pc 5 and 6 they are unchoked, so GOX flow follows Pc and J falls to 0.35-0.45.

## 3. Regulator and bottle
O2 flow 0.088 kg/s = 137.9 SCFM (8275 SCFH) at 60 F/1 atm, 140.6 SCFM (8435 SCFH) at 70 F. Victor charts are in air SCFH; oxygen factor 0.95, so air-equivalent is about 8710-8880 SCFH.
Victor flow charts (read from the figure, approximate): SR 350 at a 125 psig setting falls to about 90 psig near 2000 SCFH and is far below. SR 450 falls to about 90 psig at 4000 SCFH and ends near 6000 SCFH. SR 700 (extra heavy duty) is about 92 psig at 5000 SCFH, about 45 psig at 7000 SCFH, and reaches zero near 7400 SCFH. **One welding regulator set to 125 psig cannot hold that setting at this flow.** Harris 425 charts end at 5000 SCFH. Options for Laser/Controls, not decided here: parallel regulators, a high-flow regulator, or accepting a lower delivery pressure. The line-loss table assumes the regulator holds 125 psig, so real manifold pressure is lower.
Bottles (General Air capacities), usable down to 200 psig bottle pressure: #1/T 300 cf about 117 s; K 251 cf about 97 s; 125 cf about 48 s. Full contents: 128, 107, 53 s.
Joule-Thomson (CoolProp, isenthalpic, bottle at 91.3 F): regulator outlet about 27 F from a 2400 psig bottle, 50 F from 1500 psig, 80 F from 500 psig. Surfaces below 32 F can frost. Cold GOX needs less pressure for the same mass flow but carries less momentum.

## 4. Two-stage impingement
Momenta at Pc 5, Cd 0.738: diesel sheet P_d = 3.79 N; each GOX jet 4.22 N for 6 x #29, 8.76 N for 3 x 3/16.
Constraints checked: webs >= 1 mm (ASSUMED), 3D GOX centreline gap minus jet diameters > 0.5 mm (ASSUMED), no plan-view crossing, nearest-sheet assignment, GOX angle to sheet normal <= 60 deg (ASSUMED grazing limit), GOX jet reaches target before wall.

**Two GOX per element (6 x #29), staggered targets.** Momentum solutions exist at every Zf (miss < 0.001 mm), but **none is feasible**:

| Zf in | cant beta deg | GOX alpha deg | centreline separation within pair, mm (hole dia 3.45) | binding |
|---|---|---|---|---|
| 0.50 | 40.9 | 79.3 / 51.4 | 3.82 | alpha, 3D gap, hole web, nearest sheet |
| 0.75 | 30.0 | 64.1 / 59.2 | 0.63 | alpha, 3D gap, hole web, nearest, wall web |
| 1.00 | 23.5 | 67.7 / 64.9 | 0.67 | alpha, 3D gap, hole web, wall web |
| 1.25 | 19.1 | 83.1 / 75.7 | 2.45 | alpha, 3D gap, hole web, wall web |
| 1.50 | 16.1 | 67.2 / 66.1 | 0.41 | alpha, 3D gap, hole web, nearest, wall web |

With spanwise stagger and hole azimuth offsets free, the best layouts found still miss the axis point by 1.0-1.5 mm and violate hole web by about 0.9 mm. This search is not exhaustive.
Why: each GOX jet carries more momentum than the diesel sheet, so aiming the resultant at the axis forces the GOX jets to run nearly along the sheet (alpha 60-83 deg). Such jets run close together, and #29 jets are 3.45 mm wide.

**One GOX per element (3 x 3/16).** The out-of-plane momentum of a single GOX jet can only be zero if the jet lies in the sheet plane, so alpha = 90 deg: edge-on impact. With that, solutions exist that meet every other constraint:

| Zf in | cant beta deg | diesel hole tilt from axis deg | GOX hole r in | GOX target r / z in | resultant angle from axis deg | sheet centreline reaches axis at in |
|---|---|---|---|---|---|---|
| 0.50 | 50.0 | 56.2 | 0.206 | 0.124 / 0.260 | 27.3 | 0.364 |
| 0.75 | 40.4 | 48.7 | 0.258 | 0.184 / 0.292 | 21.9 | 0.509 |
| 1.00 | 32.4 | 43.0 | 0.335 | 0.267 / 0.261 | 19.9 | 0.683 |
| 1.25 | 27.4 | 39.8 | 0.262 | 0.197 / 0.455 | 13.9 | 0.834 |
| 1.50 | 24.6 | 38.1 | 0.263 | 0.210 / 0.487 | 11.7 | 0.946 |

Diesel holes stay at (+-0.156, 0.433) in for element 0; the cant is set by the drill angle. Each row is the median-cant member of the feasible family; other members exist.
If alpha <= 60 is enforced (face impact), the best feasible one-GOX layouts miss the axis point by 2.8, 4.9, 7.2, 9.5 mm at Zf 0.5, 0.75, 1.0, 1.25 in.
**Sheet clipping:** in every row the sheet centreline reaches the axis before Zf (e.g. 0.683 in vs Zf 1.00 in). The diesel sheets meet each other upstream of the common point. Whether that is acceptable is Laser's call; it matches "diesel fans hitting each other at the center" only if the meeting point can be upstream.
Wall: outer sheet edge radius at Zf stays below the 0.625 in bore radius for 15 and 30 deg half-angles in these rows; at 45 deg and Zf 1.25-1.5 in it exceeds it (0.628, 0.787 in). No sheet-spread correlation was found; half-angles are ASSUMED.

Plot: `twostage_one_gox.png` (top views and side views with resultant arrows converging on the axis point).
