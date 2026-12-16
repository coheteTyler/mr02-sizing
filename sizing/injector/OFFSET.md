# MR-02 offset GOX ports variant (Laser pt35u), PREDICTED, awaiting sign-off

Base: b40e1d7 row (1.25 in bore, L/d 4, GOX 2 x 5/32 in = 3.969 mm, diesel 4 x 1/16 in = 1.588 mm, design Pc 5 bar, fan 30 deg). Variant: each GOX port moved by an azimuth psi off its diesel doublet's radial line; GOX aimed in its own meridional plane (beta = psi) so each element's resultant is anti-radial and meets the axis. Element 2 is element 1 rotated 180 deg. Derivations: D_injector.md section 19. Code: `offset3d.py`, `offset_fixed.py`, `offset_sweep.py`, `offset_hotspot.py`. Tests: `test_offset.py`. Plot: `top_offset.png` (`plot_offset.py`).

Diesel doublet fixed at the b40e1d7 row; GOX radius rho solved so the resultant meets the axis at Zf = 1.0 in at Pc 5 bar.

## Offset sweep, hotspot drivers (design Pc 5 bar)
| offset psi | r_ox in | web GOX-outer diesel mm | web GOX-wall mm | web inner-inner mm | GOX edge to diesel jet mm | fan wall clearance 30 / 35 / 40 deg mm | coverage at Zf, 30 deg | s/l_s (3D) | GOX width on sheet, fan 30 deg | GOX width past sheet, fan 30 deg | sheet width hit by GOX, fan 30 deg | GOX on sheet, fan 20 deg | resultant miss from axis in | resultant plane azimuth deg |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 deg | 0.4880 | 1.21 | 1.19 | 1.96 | 0.51 | +3.49 / +0.86 / -2.12 | 78.0% | 0.194 | 100% | 0% | 60% | 100% | 0.0e+00 | 0.0 |
| 5 deg | 0.4877 | 1.30 | 1.20 | 1.96 | 0.56 | +3.48 / +0.84 / -2.15 | 78.1% | 0.193 | 100% | 0% | 60% | 89% | 0.0e+00 | -5.2 |
| 10 deg | 0.4866 | 1.55 | 1.22 | 1.96 | 0.70 | +3.42 / +0.77 / -2.22 | 78.4% | 0.191 | 100% | 0% | 61% | 75% | 0.0e+00 | -10.5 |
| 15 deg | 0.4848 | 1.94 | 1.27 | 1.96 | 0.91 | +3.33 / +0.66 / -2.35 | 79.0% | 0.187 | 90% | 10% | 56% | 60% | 0.0e+00 | -15.7 |
| 20 deg | 0.4823 | 2.41 | 1.33 | 1.96 | 1.17 | +3.19 / +0.49 / -2.56 | 79.9% | 0.183 | 73% | 27% | 47% | 44% | 0.0e+00 | -21.0 |
| 25 deg | 0.4788 | 2.94 | 1.42 | 1.96 | 1.48 | +2.98 / +0.23 / -2.87 | 81.2% | 0.178 | 56% | 44% | 37% | 28% | 0.0e+00 | -26.2 |
| 30 deg | 0.4742 | 3.50 | 1.54 | 1.96 | 1.81 | +2.66 / -0.15 / -3.33 | 83.2% | 0.174 | 38% | 62% | 26% | 11% | 0.0e+00 | -31.4 |
| 35 deg | 0.4683 | 4.07 | 1.69 | 1.96 | 2.14 | +2.19 / -0.72 / -4.01 | 86.2% | 0.172 | 21% | 79% | 14% | 0% | 0.0e+00 | -36.6 |
| 40 deg | 0.4607 | 4.63 | 1.88 | 1.96 | 2.47 | +1.49 / -1.57 / -5.03 | 90.6% | 0.177 | 4% | 96% | 3% | 0% | 0.0e+00 | -41.8 |
| 45 deg | 0.4510 | 5.16 | 2.13 | 1.96 | 2.93 | +0.45 / -2.83 / -6.54 | 97.2% | 0.193 | 0% | 100% | 0% | 0% | 0.0e+00 | -47.0 |

Columns: "GOX width on sheet" = fraction of the GOX jet's tangential width that overlaps the sheet at the crossing. "GOX past sheet" = the rest, which continues as an oxidiser-rich stream and crosses the axis (closest approach r = 0). "sheet width hit by GOX" = fraction of the sheet width directly covered by the GOX. Fan half-angles are ASSUMED.

Reading:
- Spacing: offset raises the GOX-to-outer-diesel web (1.21 mm at 0 deg to 1.55 mm at 10 deg) and the GOX-edge-to-diesel-jet clearance (0.51 to 0.70 mm at 10 deg). GOX-to-wall web rises slightly (1.19 to 1.22 mm) because rho falls slightly.
- Hotspot driver, GOX past the sheet: at the 30 deg fan, the GOX lands fully on the sheet up to 11 deg offset; at 15 deg 10% of the GOX width passes beside the sheet, at 20 deg 27%. If the real fan is narrower (20 deg), even 5 deg offset lets 11% of the GOX width pass beside the sheet, and 10 deg lets 25% pass.
- Wall: fan clearance at 30 deg falls slowly with offset (3.49 to 3.42 mm at 10 deg). At 35 deg it is below the 1 mm margin already at 0 deg (0.86 mm). At 40 deg the fan reaches the wall at every offset.
- Coverage at Zf rises slightly with offset (78.0% to 78.4% at 10 deg).
- Resultant miss distance from the axis is 0 at every offset (below 1e-9 in).

## GOX L/d back to 5 in the 1.25 in bore?
With L/d 5 and the diesel doublet re-placed, feasible rows exist only for offsets 22 to 39 deg. At 22 deg: GOX on sheet 40% (30 deg fan), s/l_s 0.13, inner-inner web 1.05 mm, jet clearance 0.50 mm. So L/d 5 becomes geometrically possible, but only where most of the GOX passes beside the sheet. Not recommended for hotspots.

## Recommended offset: 10 deg
Largest offset on a 5 deg step that keeps 100% of the GOX width on the sheet at the 30 deg design fan, while raising the tight clearances.

| item | b40e1d7 (offset 0) | recommended offset 10 deg |
|---|---|---|
| offset psi | 0 | 10 deg |
| GOX hole radius rho_ox (in) | 0.4880 | 0.4866 |
| diesel holes r_in / r_I / r_out (in), unchanged | 0.0767 / 0.2201 / 0.3156 | same |
| GOX aim | in diesel plane | in its own meridional plane, beta = psi |
| resultant miss distance from axis (in) | 0 | 0 (< 1e-9) |
| resultant plane azimuth from diesel line (deg) | 0 | -10.5 |
| Zf at Pc 5 / Pc 4 (in) | 1.000 / 0.972 | 1.000 / 0.971 |
| resultant angle from axis, Pc 5 / Pc 4 (deg) | 22.8 / 23.9 | 22.8 / 23.9 |
| P_d / P_ox, Pc 5 / Pc 4 | 0.268 / 0.221 | 0.268 / 0.221 |
| diesel dP (bar), u (m/s), dP/Pc Pc 5 / Pc 4 | 1.052, 15.76, 21.0% / 26.3% | same |
| GOX P0 (bar), exit Mach, choked, Pc 5 / Pc 4 | 6.17, 0.56, no / 5.48, 0.69, no | same |
| GOX margin at 200 psig / full bottle (bar), Pc 5 | 1.67 / 2.99 | same |
| web GOX to outer diesel hole (mm) | 1.21 | 1.55 |
| web GOX to wall (mm) | 1.19 | 1.22 |
| web inner diesel to opposite inner diesel (mm) | 1.96 | 1.96 |
| GOX jet edge to unmerged diesel jet (mm) | 0.51 | 0.70 |
| GOX crossing (x, y, z) in | (0.240, 0.000, 0.430) | (0.239, 0.042, 0.422) |
| s from I in sheet (mm); s/l_s | 5.7; 0.194 | 5.6; 0.191 |
| GOX width on sheet, fan 30 deg | 100% | 100% |
| GOX width on sheet, fan 20 deg | 100% | 75% |
| sheet width hit by GOX, fan 30 deg | 60% | 61% |
| GOX hit offset from sheet centreline / sheet half-width, fan 30 deg | 0 | 0.33 |
| fan wall clearance, 30 / 35 / 40 deg (mm) | +3.49 / +0.86 / -2.12 | +3.42 / +0.77 / -2.22 |
| coverage at Zf, fan 30 deg | 78.0% | 78.4% |
| GOX miss path: axis crossing depth (in) | 0.845 | 0.843 |
| SP-8089 eq 4 drop size (um, indicative) | 616 | 616 (offset not in correlation) |
| Lefebvre eq 10 SMD (um, extrapolated) | 8.9 | not recomputed for offset |

## Hotspot comparison
- GOX on sheet: equal at the 30 deg design fan (100% both). Worse for the offset if the fan is narrower than about 25 deg (at 20 deg, 75% on sheet vs 100%).
- Spacing: offset improves the GOX-to-outer-diesel web and the jet clearance.
- Wall: fan wall clearance nearly unchanged; GOX bypass stream, if any, crosses the axis and does not reach the wall.
- Asymmetry: the GOX hits the sheet 0.33 half-widths off its centreline at 10 deg, so the two sides of the fan are not sheared equally. Not quantified beyond geometry.
- Local O/F distribution around the bore: no mixing model; only geometric overlap is reported.

## Flags
- The recommendation depends on the ASSUMED 30 deg fan. Narrower fans make the offset worse for GOX bypass.
- Relief is modest: jet clearance 0.51 to 0.70 mm, GOX-outer web 1.21 to 1.55 mm.
- L/d 4 remains outside SP-8089's 5 to 7 guideline.
- Mirror-symmetric offsets give net lateral momentum; use 180 deg rotational placement.
- Diesel stiffness 26.3% at Pc 4 is just above SP-8089's 15-25% band (unchanged from b40e1d7).
