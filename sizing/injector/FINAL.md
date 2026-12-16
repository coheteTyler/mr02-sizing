# MR-02 final two-element row (Laser's pick), PREDICTED, awaiting sign-off

Pick: bore 1.25 in ID, L/d 4, GOX 2 x 5/32 in (3.969 mm), design Pc 5 bar, Pc 4 bar off-design. Diesel 4 x 1/16 in (1.588 mm) like-doublets inboard, GOX outboard. Derivations: D_injector.md 18 and 18.11. Code: `fan_cand2.py`, `fan_final.py`. Tests: `test_fan_final.py`. Plots: `one_element_2fam.png`, `top_2fam.png` (`plot_2fam.py`).

## Fan half-angle tradeoff (design Pc 5 bar)
### A. Best hardware per half-angle (largest coverage, fan edge >= 1 mm from the wall)

| half-angle | best family (td, tox, Zf in) | r_ox in | coverage at Zf | wall clearance | sheet/GOX width at crossing | GOX width on sheet | GOX width past sheet |
|---|---|---|---|---|---|---|---|
| 10 deg | -5, 30, 1.0000 | 0.488 | 23.8% | +9.70 mm | 0.51 | 100% | 49% |
| 15 deg | -5, 30, 1.0000 | 0.488 | 36.2% | +9.59 mm | 0.78 | 100% | 22% |
| 20 deg | -5, 30, 1.0000 | 0.488 | 49.2% | +8.07 mm | 1.05 | 95% | 0% |
| 25 deg | -5, 30, 1.0000 | 0.488 | 63.0% | +5.87 mm | 1.35 | 74% | 0% |
| 30 deg | -5, 30, 1.0000 | 0.488 | 78.0% | +3.49 mm | 1.67 | 60% | 0% |
| 35 deg | +0, 30, 0.9375 | 0.483 | 85.2% | +2.35 mm | 2.64 | 38% | 0% |
| 40 deg | +5, 30, 0.8750 | 0.476 | 93.6% | +1.01 mm | 4.50 | 22% | 0% |
| 45 deg | +5, 35, 0.7500 | 0.486 | 93.3% | +1.07 mm | 3.67 | 27% | 0% |

### B. Each feasible family across half-angles: coverage % / wall clearance mm (best r_ox in the family)

| family (td, tox, Zf in) | 10 deg | 15 deg | 20 deg | 25 deg | 30 deg | 35 deg | 40 deg | 45 deg |
|---|---|---|---|---|---|---|---|---|
| -5, 30, 1.0000 | 23.8 / +9.70 | 36.2 / +9.59 | 49.2 / +8.07 | 63.0 / +5.87 | 78.0 / +3.49 | wall margin fails (+0.90), cov 95% | wall margin fails (-2.07), cov 113% | wall margin fails (-5.51), cov 135% |
| +0, 30, 0.9375 | 21.5 / +10.92 | 32.6 / +10.69 | 44.3 / +8.84 | 56.7 / +6.87 | 70.3 / +4.72 | 85.2 / +2.35 | wall margin fails (-0.31), cov 102% | wall margin fails (-3.41), cov 122% |
| +5, 30, 0.8750 | 19.7 / +11.82 | 30.0 / +11.12 | 40.7 / +9.41 | 52.2 / +7.59 | 64.6 / +5.62 | 78.3 / +3.44 | 93.6 / +1.01 | wall margin fails (-1.82), cov 112% |
| +5, 35, 0.7500 | 16.4 / +11.61 | 25.0 / +11.61 | 33.9 / +10.49 | 43.5 / +8.97 | 53.9 / +7.33 | 65.3 / +5.51 | 78.3 / +3.45 | 93.3 / +1.07 |

Reading the tradeoff:
- Fan against fan: the two fans sit on opposite sides of one plane and only meet at the axis point Zf, for every half-angle (D_injector 18.11, Lemma 4). No merging before Zf and no shadowing between fans.
- Fan against wall: coverage = 1 - clearance/R for these rows, so the two move together (Lemma 5). 35 deg and above fails the 1 mm wall margin on the Zf 1.0 hardware.
- Fan against GOX: below about 20 deg the sheet at the crossing is narrower than the GOX jet, so part of the GOX passes beside the sheet (49% of GOX width at 10 deg, 22% at 15 deg). Above 20 deg the GOX lands on the sheet but spans a shrinking fraction of it (60% at 30 deg, 38% at 35 deg).
- Balance: 30 deg is the largest half-angle that keeps the wall margin on the Zf 1.0 hardware, and it has no GOX passing beside the sheet. Coverage 78.0%, wall clearance 3.49 mm.

## Final row (fan half-angle 30 deg, design Pc 5 bar)

| item | Pc 5 bar (design) | Pc 4 bar (off-design) |
|---|---|---|
| diesel drill | 4 x 1/16 in (1.588 mm) | same |
| GOX drill | 2 x 5/32 in (3.969 mm) | same |
| theta_d / theta_ox (deg, inward +) | -5 / 30 | same |
| Zf, resultant meets axis (in) | 1.000 | 0.972 |
| r_in / r_I / r_out (in) | 0.0767 / 0.2201 / 0.3156 | same |
| r_in / r_I / r_out (mm) | 1.95 / 5.59 / 8.02 | same |
| r_ox (in) (mm) | 0.488 (12.40) | same |
| jet angles a1 / a2 (deg); L1/d, L2/d | -35 / 25; 4.00, 3.62 | same |
| GOX crossing (r, z) in | (0.240, 0.430) | same |
| s from impingement (mm); s/l_s; l_s (mm) | 5.7; 0.19; 29.6 | same |
| GOX incidence on sheet (deg from face) | 35 | same |
| diesel dP (bar); velocity (m/s) | 1.052; 15.76 | 1.052; 15.76 |
| diesel stiffness dP/Pc | 21.0% | 26.3% |
| GOX P0 (bar); dP (bar); exit Mach; choked | 6.17; 1.17; 0.56; no | 5.48; 1.48; 0.69; no |
| GOX velocity (m/s) | 180.5 | 219.1 |
| manifold margin at 200 psig / full bottle, with line losses (bar) | 1.67 / 2.99 | 2.36 / 3.68 |
| P_d / P_ox | 0.268 | 0.221 |
| resultant angle from axis (deg, inward) | 22.8 | 23.9 |
| webs GOX-outer / GOX-wall / inner-inner (mm) | 1.21 / 1.19 / 1.96 | same |
| GOX edge to unmerged diesel jet (mm) | 0.51 | same |
| fan edge from axis, 20 / 30 / 35 deg (in), wall at 0.625 | 0.307 / 0.488 / 0.591 | 0.298 / 0.473 / 0.573 |
| wall clearance at 30 deg (mm) | 3.49 | 3.87 |
| slab width / bore at Zf, 20 / 30 / 35 deg | 49% / 78% / 95% | 48% / 76% / 92% |
| sheet width at crossing / GOX diameter, 30 deg | 1.67 | same |
| GOX miss: axis crossing / far wall depth (in) | 0.845 / 1.93 | same |
| SP-8089 eq 4 drop size, doublet alone (um, indicative) | 616 | 616 |
| Lefebvre eq 10 SMD (um, extrapolated, not a prediction) | 8.9 | 5.9 |

## Flags
- L/d 4 is outside SP-8089's 5 to 7 d impingement-distance guideline (CORRELATIONS 4). It is the price of the 1.25 in bore.
- Diesel stiffness 26.3% at Pc 4 is just above SP-8089's 15-25% like-impinging band; 21.0% at Pc 5 is inside.
- GOX is unchoked at both pressures, so GOX flow depends on Pc.
- s/l_s = 0.19 is low: the GOX hits the sheet close to the impingement point, where the sheet is narrow. GOX edge to the unmerged diesel jets is 0.51 mm, just over the ASSUMED 0.5 mm clearance.
- theta_d = -5 deg: the doublet bisector is tilted 5 deg outward, so the diesel sheet alone would go outward; the GOX turns the resultant inward.
- Fan half-angle is ASSUMED (no correlation). If the real fan opens to 35 deg the wall margin is 0.90 mm; at 40 deg it hits the wall.
- Sweeney l_s is an extrapolation (We 1.2e4 vs tested 350-6600). Lefebvre SMD is far outside its tested range.
- Webs 1 mm, clearance 0.5 mm, L/d 4 are ASSUMED or picked, not derived.
