# D_cfd.md — Section 10: Panel c wall-contact study

**All CFD and analytic design results below are PREDICTED. Awaiting Laser's sign-off.**

Data: wall_fix/panel_c_wall_fix_summary.json. Drivers: run_panel_c_wall_fix.py, wall_fix_compact.py, wall_fix_post.py, wall_fix_report.py.

## 10.1 Result and limits

Geometry D moves the diesel impingement point inward, reduces the outward tilt of the diesel bisector from 13° to 5°, and reduces the doublet included angle from 60° to 30°. The time-averaged clearance is positive on all three grids (PREDICTED).

Every saved snapshot from 1.2 to 1.8 ms also has positive clearance on all three grids; the smallest late-snapshot clearance is 1.758 mm (PREDICTED). **Grid independence is not established.** Clearance decreases as the mesh is refined, and the fine-grid instantaneous clearance is still decreasing at 1.8 ms. D is therefore the preferred candidate, pending a longer and finer simulation, a cold-flow test, and Laser's sign-off.

The previously reported 81.8% GCI was for baseline GOX bypass; baseline fine-grid clearance was −1.11 mm (D_cfd.md §9.2).

## 10.2 Assumptions and candidate geometry

1. The injector face is z = 0, with z downstream. The chamber bore is 1.25 in (31.75 mm), so R = 15.875 mm.
2. Each element has two 1/16 in (1.588 mm) diesel holes and one 5/32 in (3.969 mm) GOX hole. The second element is rotated 180°.
3. OpenFOAM ESI v1912 interFoam solves cold, incompressible, immiscible, laminar diesel/GOX flow with zero gravity. Pc = 5 bar, diesel speed = 15.76 m/s, GOX speed = 180.5 m/s. Evaporation, combustion, and turbulence are omitted.
4. Lateral domain boundaries are open outlets. The chamber wall is checked afterward against the liquid field. This detects first contact but does not model a wall film.
5. Only one injector element is simulated; interaction with the opposite element is omitted.

| Parameter | Baseline panel c | Geometry D |
|---|---:|---:|
| Impingement radius | 0.155 in (3.937 mm) | 9/64 in (3.572 mm) |
| Diesel bisector inward tilt | -13° | -5° |
| Tangential lean | 0° | 0° |
| Jet-plane yaw | 40° | 40° |
| Doublet half-angle / included angle | 30° / 60° | 15° / 30° |
| Maximum diesel free-jet length | 4 d = 1/4 in (6.350 mm) | 4 d = 1/4 in (6.350 mm) |
| GOX crossing distance along bisector | 0.240 in (6.096 mm) | 0.280 in (7.112 mm) |
| GOX hole radial position | 0.43688 in (11.097 mm) | 0.40537 in (10.296 mm) |
| GOX tilt from axis | 28.30° | 25.01° |
| Minimum face web | 2.478 mm | 1.588 mm |
| Minimum GOX-to-diesel jet gap | 1.245 mm | 0.779 mm |
| Resultant meets chamber axis | z = 25.400 mm | z = 25.809 mm |

Geometry D coordinates:

| Point | x (mm) | y (mm) | z (mm) |
|---|---:|---:|---:|
| H1 | 1.783 | -1.056 | 0.000 |
| H2 | 4.266 | 1.019 | 0.000 |
| G | 10.296 | 0.000 | 0.000 |
| I | 3.572 | 0.000 | 6.001 |
| C | 4.192 | 0.000 | 13.085 |

- Diesel H1 unit direction: (0.28170, 0.16637, 0.94497); tilt from face normal 19.10°.
- Diesel H2 unit direction: (-0.11333, -0.16637, 0.97953); tilt from face normal 11.61°.
- GOX unit direction: (-0.42278, 0.00000, 0.90623); tilt from face normal 25.01°.

D satisfies the existing minimum web (1.0 mm) and jet-gap (0.5 mm) rules, but the jet-gap margin is only 0.279 mm. Previous hotspot screen: False; strict screen: False. The GOX hole uses a 5/32 in (3.969 mm) drill; its radial position is a calculated coordinate rather than a fractional-inch value. These results require sign-off.

## 10.3 Derivation: injector momentum and ray–wall intersection

**Proposition 1 — merged diesel direction.** Assume equal diesel speeds and diameters, and neglect external forces during merging. Define unit vectors **b** and **n**, with **b** · **n** = 0, and

$$\mathbf b=(-\sin\theta_d\cos\lambda,\ \sin\lambda,\ \cos\theta_d\cos\lambda),\qquad
\mathbf e_{1,2}=\cos\theta\,\mathbf b\pm\sin\theta\,\mathbf n.$$

The squared norm of each jet direction is cos²θ + sin²θ = 1. Adding the two equal momentum fluxes cancels the opposing normal components:

$$J(\mathbf e_1+\mathbf e_2)=2J\cos\theta\,\mathbf b=P_d(\theta)\,\mathbf b.$$

Here J is the momentum flux of one diesel jet. The original injector code stores P_d for θ = 30°. For another doublet angle at the same mass flow and speed,

$$P_d(\theta)=P_d(30^\circ)\frac{\cos\theta}{\cos 30^\circ}.$$

The analytic results below use this correction. Thus the net diesel momentum follows **b**. For D, θ_d = −5° and λ = 0. Baseline panel c has θ_d = −13°, which directs the diesel outward. □

The fan spreads along **f**, perpendicular to **b** in the sheet plane. The geometry generator and CFD loader use opposite signs for **f**; including both edges gives the same plane.

**Proposition 2 — intersection with the bore.** Let a ray start inside the bore:

$$\mathbf p(s)=\mathbf O+s\mathbf v,\qquad s\ge 0.$$

At the wall, p_x² + p_y² = R². Expanding gives

$$As^2+Bs+C=0,\quad A=v_x^2+v_y^2,\quad B=2(O_xv_x+O_yv_y),\quad C=O_x^2+O_y^2-R^2.$$

If A = 0, the ray is axial and never reaches the wall. Otherwise,

$$s=\frac{-B\pm\sqrt{B^2-4AC}}{2A}.$$

Because C < 0, the discriminant B² − 4AC > 0, and the product of the roots C/A is negative. Exactly one root is positive. □

**Proposition 3 — fan envelope.** Assume the fan edges leave I at angles ±φ:

$$\mathbf v_\pm=\cos\phi\,\mathbf b\pm\sin\phi\,\mathbf f.$$

Each fan edge reaches the distance s_b from I at **p**_± = **I** + s_b **v**_±. From there, approximate its deflection using the centerline momentum balance:

$$\hat{\mathbf M}=\frac{P_d\mathbf b+P_o\mathbf d_o}{|P_d\mathbf b+P_o\mathbf d_o|},\qquad
\mathbf w_\pm=\frac{\hat{\mathbf M}\pm\tan\phi\,\mathbf f}{|\hat{\mathbf M}\pm\tan\phi\,\mathbf f|}.$$

For a segment with v_z > 0, its intersection with an axial plane is s(z) = (z − O_z)/v_z. Evaluating both segments over 4 ≤ z ≤ 19 mm and subtracting the maximum transverse radius from R gives the analytic clearance. □

Validity: 0 ≤ φ < 90°, forward-going rays, and no wall contact before the evaluated point. The abrupt-deflection model omits distributed momentum transfer and the separate motion of the outer rim.

**Narrowing the doublet.** The ideal inviscid Taylor–Hasson sheet distribution is

$$\frac{h(\psi)\ell}{d^2}=\frac{\sin^3\theta}{4(1-\cos\psi\cos\theta)^2},$$

where ℓ is distance from impingement in the sheet plane. Integrating this distribution gives the following angles. GOX and breakup limit its direct applicability to the full CFD field.

| Doublet half-angle | Half-angle containing 90% of sheet mass | Half-angle containing 95% |
|---|---:|---:|
| 30° | 48.34° | 69.05° |
| 20° | 29.37° | 40.90° |
| 15° | 21.29° | 29.29° |

## 10.4 Definition of CFD metrics

Let ᾱ be the arithmetic mean of saved snapshots over 1.2–1.8 ms. Baseline snapshots are at 1.2, 1.5, 1.8 ms; D snapshots are every 0.15 ms in that interval.

1. **Wall clearance:**

$$\delta=R-\max\left\{\sqrt{x_i^2+y_i^2}:\ \bar\alpha_i\ge0.05,\ 4\ {\rm mm}\le z_i\le19\ {\rm mm}\right\}.$$

The maximum uses cell centers. Its spatial resolution is therefore of order one cell. The liquid percentage beyond the wall is weighted by the volume of each cell.

2. **Fan half-angle:** in |s_b − 3.5 mm| < 0.6 mm and |s_n| < 1.2 mm,

$$\phi=\tan^{-1}\left(\frac{\max_{\bar\alpha\ge0.5}|s_f|}{3.5\ {\rm mm}}\right).$$

3. **GOX bypass:** sample the GOX disk on a 31 × 31 grid and trace 80 points along each parallel ray from half the G→C distance to 6 mm beyond C. Bypass is the percentage of rays on which the maximum interpolated ᾱ is below 0.05. This is a geometric area fraction, not a gas mass-flow fraction.

These definitions match the baseline metrics. They are valid only if the relevant liquid remains inside the computational domain.

## 10.5 Runtime diagnosis and end-time verification

The previous wide run used a 34 × 34 × 20 mm domain, 361,250 cells at 0.40 mm, 4 MPI ranks, maxCo = maxAlphaCo = 0.5, and an end time of 1.8 ms. It required 1490 s (24.83 min) to reach 0.3 ms and stopped at 0.548 ms. Its time step ranged from 0.568 to 0.779 μs, controlled by the fast GOX jet. Clock time exceeded execution time (2319 s versus 1430 s), consistent with competition for the shared CPU.

The new orthogonal mesh is rotated about z to align with the projected fan. Local bounds: -8.4 to 11.4 mm across the fan normal, -16.2 to 16.2 mm along the fan, and 0 to 19.8 mm axially. Volume: 12702.1 mm³, compared with 23120 mm³. Both ends along the fan lie beyond R. Outer strips are coarser, and every grid refines the same segments. The new runs use maxCo = maxAlphaCo = 1.0, 4 MPI ranks, and -noFunctionObjects. Increasing the Courant limit adds temporal error relative to baseline; no independent time-step study was performed.

| Case | Cells | MPI ranks | maxCo | Steps | Solver clock time (s) |
|---|---:|---:|---:|---:|---:|
| previous_wide | 361,250 | 4 | 0.5 | 786 | 2319 |
| baseline_coarse | 56,160 | 6 | 0.5 | 1927 | 246 |
| baseline_medium | 148,500 | 8 | 0.5 | 2770 | 346 |
| baseline_fine | 352,152 | 6 | 0.5 | 3864 | 1500 |
| fixed_coarse | 36,960 | 4 | 1 | 889 | 45 |
| fixed_medium | 87,320 | 4 | 1 | 1204 | 142 |
| fixed_fine | 202,566 | 4 | 1 | 1627 | 484 |

Instantaneous clearance history (mm, PREDICTED):

| Time (ms) | Baseline coarse | Baseline medium | Baseline fine | D coarse | D medium | D fine |
|---|---:|---:|---:|---:|---:|---:|
| 0.3 | 11.219 | 11.054 | 10.862 | 11.211 | 11.010 | 11.163 |
| 0.6 | 10.117 | 9.827 | 9.652 | 10.699 | 10.344 | 10.403 |
| 0.9 | 7.688 | 6.277 | 6.337 | 10.699 | 8.673 | 7.346 |
| 1.2 | 4.188 | 2.895 | 2.696 | 7.888 | 6.192 | 4.682 |
| 1.5 | 3.956 | 0.877 | 0.228 | 6.455 | 3.964 | 3.527 |
| 1.8 | 3.436 | -1.424 | -1.339 | 6.455 | 3.076 | 1.758 |

The axial tip passes the measurement region before the outer radial edge settles. All three grids therefore ran to 1.8 ms. Ending at 0.9–1.2 ms would overstate clearance. The histories also show that 1.8 ms is not proof of a fully steady state.

## 10.6 Three-grid results — PREDICTED

| Geometry / grid | h (mm) | Cells | Clearance (mm) | Minimum late-snapshot clearance (mm) | Fan half-angle (°) | GOX bypass (%) |
|---|---:|---:|---:|---:|---:|---:|
| Baseline c coarse | 0.5523 | 56,160 | 4.188 | 3.436 | 51.38 | 23.76 |
| Baseline c medium | 0.3994 | 148,500 | 1.181 | -1.424 | 51.16 | 30.87 |
| Baseline c fine | 0.2995 | 352,152 | -1.108 | -1.339 | 50.03 | 35.99 |
| D coarse | 0.7005 | 36,960 | 7.821 | 6.455 | 44.80 | 42.96 |
| D medium | 0.5259 | 87,320 | 6.668 | 3.076 | 35.75 | 21.62 |
| D fine | 0.3973 | 202,566 | 3.553 | 1.758 | 44.38 | 3.56 |

Outermost liquid locations for D (PREDICTED):

| Grid | Averaged outermost cell (x, y, z), mm | Averaged clearance over all z (mm) | Worst late snapshot time (ms) | Worst late cell (x, y, z), mm |
|---|---|---:|---:|---|
| coarse | 4.063, -6.954, 6.930 | 7.821 | 1.50 | 4.395, -8.332, 6.930 |
| medium | 4.879, -7.808, 7.672 | 6.668 | 1.65 | 4.167, -12.101, 5.693 |
| fine | 8.448, -8.969, 10.647 | 3.553 | 1.80 | 8.508, -11.265, 14.009 |

Threshold and boundary sensitivity for D (PREDICTED):

| Grid | Clearance α≥0.10 (mm) | Clearance α≥0.05 (mm) | Clearance α≥0.01 (mm) | Liquid beyond wall (%) | Side cells α≥0.05 | Maximum side α |
|---|---:|---:|---:|---:|---:|---:|
| coarse | 9.839 | 7.821 | 3.805 | 0.00000 | 0 | 0.0130 |
| medium | 8.194 | 6.668 | 2.816 | 0.00000 | 0 | 0.0004 |
| fine | 4.722 | 3.553 | 1.758 | 0.00004 | 0 | 0.0091 |

Inlet areas change with grid because each inclined hole is represented by whole boundary faces:

| Grid | Diesel 1 (mm²) | Diesel 2 (mm²) | GOX (mm²) |
|---|---:|---:|---:|
| coarse | 1.997 | 1.597 | 13.872 |
| medium | 2.037 | 2.037 | 14.235 |
| fine | 2.183 | 2.312 | 13.542 |
| Exact | 2.095 | 2.021 | 13.651 |

The exact face area is πd²/(4|e_z|), because the injector face cuts the cylindrical hole obliquely. With fixed inlet velocity, area error changes injected flow and contributes to grid sensitivity.

## 10.7 Roache grid-convergence derivation

Assume systematic refinement and a leading error φ(h) = φ₀ + C h^p. Let 1, 2, 3 denote fine, medium, and coarse grids. Set h = (V/N)^(1/3), r₂₁ = h₂/h₁, and r₃₂ = h₃/h₂.

Subtracting successive solutions:

$$\phi_2-\phi_1=Ch_1^p(r_{21}^p-1),\qquad \phi_3-\phi_2=Ch_2^p(r_{32}^p-1).$$

Dividing eliminates C:

$$\frac{\phi_2-\phi_1}{\phi_3-\phi_2}=\frac{r_{21}^p-1}{r_{21}^p(r_{32}^p-1)}.$$

Solving for p and substituting back gives

$$\phi_0=\phi_1+\frac{\phi_1-\phi_2}{r_{21}^p-1},\qquad
U_1=1.25\frac{|\phi_1-\phi_2|}{r_{21}^p-1},\qquad
GCI_{\rm fine}=100\frac{U_1}{|\phi_1|}\%.$$

The factor 1.25 is Roache's safety factor for three grids. □

Validity requires monotone convergence, a positive observed order, and operation near the asymptotic range. If successive changes reverse sign, formal Richardson extrapolation is undefined. A separate diagnostic band of three times the full spread is then reported. Clearance and bypass are threshold-based quantities, so their convergence need not be smooth.

| Quantity (PREDICTED) | r21 | r32 | Behavior | p | Extrapolated | Absolute fine uncertainty | GCI_fine |
|---|---:|---:|---|---:|---:|---:|---:|
| Wall clearance (mm) | 1.324 | 1.332 | monotonic divergent | undefined | undefined | undefined | undefined |
| Fan half-angle (°) | 1.324 | 1.332 | oscillatory | undefined | undefined | undefined | undefined |
| GOX bypass (%) | 1.324 | 1.332 | monotonic convergent | 0.511 | -113.614 | 146.463 | 4118.54% |

- Wall clearance (mm): full spread 4.268; diagnostic 3× spread 12.803.
- Fan half-angle (°): full spread 9.051; diagnostic 3× spread 27.152.

**Clearance is not grid-converged (PREDICTED).** The change from coarse to medium is -1.153 mm, and from medium to fine is -3.114 mm. The larger second change is incompatible with a positive-order asymptotic error expansion. No formal Richardson extrapolation or Roache GCI is assigned to clearance. The diagnostic spread is not a rigorous error bound.

**GOX bypass is not in the asymptotic range (PREDICTED).** The formal extrapolation gives -113.614%, which is outside the physical range 0–100%. The formal GCI is reported only as the algebraic result and must not be used as a design uncertainty.

## 10.8 Analytic ray–wall check versus 3D VOF — PREDICTED

| Geometry | Fan half-angle | Straight-ray clearance (mm) | Deflected-ray clearance (mm) | Fine VOF clearance (mm) |
|---|---:|---:|---:|---:|
| Baseline c | 30.00° | 0.844 | 5.624 | -1.108 |
| Baseline c | 50.03° | -10.736 | -5.680 | -1.108 |
| D | 30.00° | 4.459 | 6.703 | 3.553 |
| D | 44.38° | -1.081 | 1.181 | 3.553 |

Wall intersections at the fine-grid CFD fan angle:

| Geometry | Edge | Straight ray wall z (mm) | Deflected ray wall z (mm) |
|---|---:|---:|---:|
| Baseline c | -1 | 23.83 | 20.68 |
| Baseline c | +1 | 12.49 | 14.42 |
| D | -1 | 26.14 | 22.84 |
| D | +1 | 18.00 | 20.38 |

The fan angle is measured from the dense core near impingement, while clearance uses the thinner outer edge throughout the axial window. The analytic model also assumes an abrupt GOX deflection. Consequently, the analytic and VOF clearances need not agree; neither replaces a cold-flow test.

## 10.9 Other geometries tested — PREDICTED

| Case | Clearance (mm) | Minimum late-snapshot clearance (mm) | Fan half-angle (°) | GOX bypass (%) |
|---|---:|---:|---:|---:|
| wallfix_C_compact_coarse | 3.692 | 1.686 | 56.49 | 23.04 |
| wallfix_C_compact_medium | 4.268 | -0.298 | 51.57 | 37.84 |
| wallfix_D_compact_coarse | 6.532 | 1.823 | 32.42 | 8.82 |
| wallfix_E_compact_coarse | 5.733 | 4.021 | 33.97 | 50.36 |
| wallfix_E_compact_medium | 4.254 | -0.058 | 40.61 | 6.97 |
| wallfix_E_compact_fine | 0.428 | -0.683 | 46.29 | 11.52 |
| wallfix_F_compact_coarse | 3.041 | 1.652 | 40.50 | 32.86 |

C retained the 60° included angle and moved impingement to 3/32 in (2.381 mm). E used a 40° included angle, an axial diesel bisector, and impingement at 1/8 in (3.175 mm); its medium and fine snapshots reached the wall, and its clearance did not converge. The initial D coarse run used a narrower domain and is excluded from the D grid study; all three D grids in Section 10.6 use the same domain. F tilted the diesel 10° inward at 1/16 in (1.588 mm).

The first C coarse pilot was stopped because it was too slow. A second C coarse attempt used a reversed domain orientation and omitted the GOX inlet. Both were discarded. The driver now verifies inlet areas before starting the solver.

Plot: wall_fix/panel_c_wall_fix.png.

**Conclusion.** Geometry D clears the wall on all three simulated grids through 1.8 ms (PREDICTED), but none of the three metrics demonstrates reliable grid convergence. Geometry D remains pending Laser's sign-off and requires further verification and a cold-flow test before manufacture.

## Sign-off

**Laser sign-off:** ____________________  **Date:** __________  **Status: PENDING — not approved for downstream use.**
