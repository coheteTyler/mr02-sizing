# D_cfd.md — First-Principles Derivations & Verification for MR-02 Injector CFD Pipeline

**Status:** PREDICTED (Milestone 1 verified against Lichtarowicz 1965 & NASA SP-8089 Fig. 15; awaiting Laser's sign-off).
**Scope:** Modular Python -> OpenFOAM CFD pipeline (/workspace/mr02/work/sizing/cfd/) supporting three injector families: MR-02 diesel like-doublet + GOX, splash-plate, and etched platelet. Every generated case includes portable Allrun/Allclean scripts for this Linux box (OpenFOAM ESI v1912) or Laser's WSL computadora (ESI v2312/v2412 or Foundation 11/12).

---

## 1. Governing Equations (First Principles)

### 1.1 Steady Incompressible RANS (Diesel Orifice, Splash-Plate, Platelet)
Assumptions: Newtonian fluid, constant density rho and kinematic viscosity nu = mu/rho, isothermal, non-cavitating (P_min > P_vap), statistically steady turbulent flow.
- Mass conservation: div(u) = 0
- Momentum (RANS): div(u u) = -grad(p/rho) + div((nu + nu_t)(grad(u) + grad(u)^T))
- Turbulence closure: k-omega SST (Menter 1994), blending near-wall k-omega with free-stream k-epsilon and SST limiter on nu_t for sharp-corner adverse-pressure-gradient separation. Wall functions (nutkWallFunction, kqRWallFunction, omegaWallFunction) applied on walls. Axisymmetric 5-deg wedge assumes zero swirl.
- Solver: simpleFoam (SIMPLEC consistent coupling, bounded linearUpwindV for U, bounded limitedLinear for k and omega).

### 1.2 Steady Compressible RANS (GOX 5/32 in Orifice, M ~ 0.55)
Assumptions: thermally and calorically perfect ideal gas O2 (R = 259.84 J/(kg*K), gamma = 1.395, Cp = 917.66 J/(kg*K), mu = 2.08e-5 Pa*s, Pr = 0.71), adiabatic walls, k-omega SST.
- Continuity: div(rho u) = 0
- Momentum: div(rho u u) = -grad(p) + div(tau_eff)
- Sensible enthalpy: div(rho u h) + div(rho u K) = div(alpha_eff grad(h)), K = 0.5*|u|^2, dh = Cp dT
- EOS: p = rho R T
- Solver: rhoPimpleFoam with localEuler local time stepping (transonic yes, maxCo 1.5), marching directly to steady state while preserving hyperbolicity above M = 0.3.

---

## 2. Discharge Coefficient Definitions & Prior-Art Validation Targets

- Incompressible Cd: Cd = mdot / (A_o * sqrt(2 * rho * (p0_in - p_out))), where p0_in = p_in + 0.5 * rho * u_in^2 and A_o = (pi/4) * d^2.
- Compressible Cd: Cd = mdot / (A_o * G_ideal(P0, Pb, T0)), with 1D isentropic ideal-gas mass flux G_ideal using r = max(Pb/P0, (2/(gamma+1))^(gamma/(gamma-1))).
- Lichtarowicz, Duggins & Markland (1965), J. Mech. Eng. Sci. 7(2):210-219 (0.5 <= L/d <= 10, 10 <= Re_d <= 1e5, non-cavitating, flowing full): Cd_u = 0.827 - 0.0085*(L/d) for L/d >= 2, with finite-Re correction 1/Cd = 1/Cd_u + (20/Re_d)*(1 + 2.25*L/d) - 0.005*(L/d)/(1 + 7.5*(log10(Re_d)-1.91)^2).
- NASA SP-8089 (1976), Fig. 15 p. 43: square-edged short tube flowing full (Cd ~ 0.75 at L/d=1, 0.81 at L/d=2, 0.82 at L/d=3-4, 0.81 at L/d=6).

---

## 3. Milestone 1 Results (PREDICTED, OpenFOAM ESI v1912)

### 3.1 Validation 1: Sharp-Edged Circular Orifice (d = 1/16 in = 1.588 mm, Diesel Re_d = 6595)

| L/d | Re_d | Cells | CFD Cd | Lichtarowicz (1965) | Diff vs Licht. | SP-8089 Fig. 15 | Mass Error |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.0 | 6595 | 4440 | 0.6878 | 0.7446 | -7.62% | 0.7500 | 0.015% |
| 2.0 | 6595 | 4824 | 0.7330 | 0.7994 | -8.31% | 0.8100 | 0.006% |
| 4.0 | 6595 | 5592 | 0.7448 | 0.7748 | -3.87% | 0.8200 | 0.025% |
| 6.0 | 6595 | 6360 | 0.7367 | 0.7510 | -1.90% | 0.8100 | 0.016% |

CFD reproduces the non-monotonic reattachment peak near L/d = 4 and wall-friction roll-off at L/d = 6, matching Lichtarowicz (1965) within 1.9% to 3.9% at L/d >= 4. The 7.6% to 8.3% under-prediction at L/d = 1-2 reflects steady k-omega SST's known over-prediction of sharp-corner separation-bubble reattachment length.

### 3.2 MR-02 Tier 1 Orifices (Pc = 5.0 bar)
- Diesel 1/16 in (1.588 mm), L/d = 4, mdot = 0.0195 kg/s per hole: CFD Cd = 0.7448, dP = 1.031 bar (20.6% stiffness at Pc = 5 bar), vena contracta peak u = 18.45 m/s at x/d = 0.38, exit centerline u = 15.55 m/s, mass error 0.025%. Sizing assumption was Cd = 0.738, dP = 1.052 bar, u_vena = 15.76 m/s (agreement within 0.9% on Cd and 2.0% on dP).
- GOX 5/32 in (3.969 mm), L/d = 4, Pc = 5.0 bar, T0 = 306.1 K, mdot_target = 0.0110 kg/s per hole: CFD Cd = 0.7727 (vs sizing 0.738, +4.7%), required P0 = 6.070 bar (dP = 1.070 bar vs sizing 1.175 bar), exit centerline M = 0.549, u = 178.5 m/s (vs sizing ideal M = 0.558, 180.5 m/s), mass error 0.80%.

### 3.3 Splash-Plate & Platelet Tier 1 Smoke Runs
- Splash-Plate (1/16 in = 1.588 mm diesel jet, L/d = 4, H/d = 2, D/d = 8): p_stag = 0.741 bar (Cp = 1.294, consistent with turbulent pipe centerline overshoot u_cl/u_bulk ~ 1.14), max radial wall-jet exit speed 4.20 m/s, mass error 0.0000%.
- Platelet (3-port side-fed etched manifold, w_o = 0.8 mm, L/w = 4, pitch 3.2 mm): overall Cd = 0.6717, dP = 0.799 bar, port flow split [29.37%, 34.31%, 36.32%] (20.86% maldistribution toward dead end due to header static pressure recovery per Bajura & Jones 1976), mass error 0.0002%.

---

## 4. Running Locally or on WSL computadora
- Run all Milestone 1 cases + plots on this box: PYTHONPATH=/workspace/mr02/work/sizing python3 /workspace/mr02/work/sizing/cfd/run_milestone1.py
- Run any generated case on WSL computadora: cd runs/<case_name> && ./Allclean && ./Allrun


---

## 5. Milestone 2 Governing Equations: Multiphase VOF (interFoam & compressibleInterFoam)

### 5.1 Algebraic Volume-of-Fluid (VOF) Formulation
Assumptions: Two immiscible isothermal Newtonian fluids (liquid No. 2 diesel: rho_l = 846.9 kg/m^3, nu_l = 2.8e-6 m^2/s, sigma = 0.0279 N/m; ambient 5-bar GOX: rho_g = 6.286 kg/m^3, nu_g = 3.31e-6 m^2/s), zero gravity (g = 0, Froude number Fr = u^2/(g*d) > 1.5e4), no phase change or reaction (cold-flow atomization / sheet-formation stage).
- Phase fraction alpha in [0, 1] (alpha = 1 diesel, alpha = 0 gas):
  d(alpha)/dt + div(alpha * u) + div(u_r * alpha * (1 - alpha)) = 0
  where u_r = min(c_alpha * |u|, max|u|) * (grad(alpha)/|grad(alpha)|) is the MULES artificial interface compression velocity (c_alpha = 1, vanLeer divergence, 2 alpha sub-cycles).
- Mixture density and viscosity:
  rho = alpha * rho_l + (1 - alpha) * rho_g,   mu = alpha * mu_l + (1 - alpha) * mu_g
- Momentum with Continuum Surface Force (CSF, Brackbill et al. 1992):
  d(rho u)/dt + div(rho u u) = -grad(p_rgh) + div(mu * (grad(u) + grad(u)^T)) + sigma * kappa * grad(alpha)
  where curvature kappa = -div(grad(alpha) / |grad(alpha)|).
- Solver: interFoam (PIMPLE, nCorrectors = 3, adaptive time step maxCo = 0.5, maxAlphaCo = 0.5), parallelized across 8 cores via hierarchical (2 x 2 x 2) decomposePar + mpirun.

### 5.2 Momentum Flux Ratio Matching & Compressibility / Grid-Resolution Caveats
- **Exact momentum flux ratio J:** Setting gas density in interFoam to the 5-bar GOX density (rho_g = 6.286 kg/m^3) with v_g = 180.5 m/s and v_l = 15.76 m/s matches J = (rho_g * v_g^2) / (rho_l * v_l^2) = 0.973 identically.
- **Incompressible-gas M = 0.55 approximation:** At M = 0.55, stagnation-to-static density ratio is (1 + 0.5*(gamma-1)*M^2)^(1/(gamma-1)) = 1.160 (16% peak compressibility at stagnation on the liquid sheet). Treating GOX as constant-density rho_g = 6.286 kg/m^3 captures bulk jet momentum J exactly but omits local stagnation compression and acoustic waves. A portable compressible_toggle=True option in geometries/mr02_vof.py generates compressibleInterFoam case decks for finer compressible runs on WSL computadora.
- **Sub-cell sheet-thickness grid caveat (3D Tier 2):** On the 0.40 mm uniform 3D grid (148.5k–159.3k cells), the undisturbed diesel sheet thickness at s_b ~ 6 mm is ~0.15–0.25 mm (~0.5 cells thick). Numerical VOF diffusion smears alpha across ~2 cells, making absolute GOX bypass percentages and center punch-through depth grid-sensitive. Relative panel rankings driven by resolved 3D jet momentum vectors (oblique cross-sheet sweep vs normal impingement) are physically robust; finer AMR / compressibleInterFoam runs on computadora are required to lock absolute bypass numbers.

---

## 6. Milestone 2 Results (PREDICTED, OpenFOAM ESI v1912)

### 6.1 Validation 2 — Like-Doublet VOF Sheet Benchmark (Sweeney 2016 / Ryan 1995 / Taylor 1960)
Quarter-domain symmetric 60-deg included-angle (theta = 30 deg) diesel like-doublet (d = 1/16 in = 1.588 mm, u = 15.76 m/s, Re_d = 8935, We_d = 11,950, z_imp = 5.20 mm) in 5-bar quiescent gas.
- Mesh: 119,808 hex cells (0.0 deg non-orthogonality, max skewness 6.1e-14), 8 cores, endTime = 3.0 ms (750 steps), maxCo = 0.553, maxAlphaCo = 0.525, wall time = 70.5 s. Time-averaged over [2.0, 2.5, 3.0] ms.
- Result: Real sheet is leaf-shaped (oval with surface-tension rims), NOT a 30-deg straight-ray wedge. At MR-02 GOX hit stations (s = 5.74–6.35 mm), measured half-angle is **phi_CFD = 38.3 deg** (alpha >= 0.5) and **38.8 deg** (90% axial mass flux) — ~8 deg wider than our assumed 30 deg fan — then contracts via surface-tension rims to 30.6 deg at s = 10 mm and 26.2 deg at s = 12 mm. Taylor (1960) / Hasson & Peck (1964) inviscid theory predicts 77.6% of mass within +/-30 deg and 90% within +/-48.3 deg; finite-We rims pull the 90% flux boundary inward to 38.3 deg (mean over s = 4–10 mm).

### 6.2 MR-02 Tier 2 — Single-Element Doublet + Aimed GOX 3D VOF (Panels a, c, e)
All three panels run on uniform 0.40 mm Cartesian hex grids with exact angled_rows.json inlets (H1, H2, G, I, C), 8 cores, endTime = 1.8 ms, time-averaged over [1.2, 1.5, 1.8] ms, Pc = 5 bar, J = 0.973.

| Panel | Cells | Max Co | Wall [s] | Geometric 30-deg bypass | VOF GOX bypass (alpha<0.05) | Spray deflection | Sheet normal shift | Diesel wall clear (R=15.88 mm) | GOX wall clear |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| a (b40e1d7) | 148,500 | 0.526 | 345 | 0.0% | 51.8% | 31.6 deg | -2.17 mm | 3.54 mm | 3.53 mm |
| c (yaw 40 deg) | 148,500 | 0.513 | 346 | 3.0% | 30.9% | 49.2 deg | -1.51 mm | 1.18 mm | 4.32 mm |
| e (L/d 5, 20 deg lean) | 159,300 | 0.521 | 455 | 0.3% | 24.0% | 46.8 deg | -1.99 mm | 0.30 mm (borderline) | 5.04 mm |

Key physical finding vs geometric 30-deg prior-art table:
- **Panel a** suffers dead-center sheet punch-through from normal-symmetric 180.5 m/s GOX impingement, splitting the thin sheet into two side wings and yielding the highest VOF GOX bypass (51.8%), while maintaining the largest wall clearance (3.54 mm).
- **Panel c** and **Panel e** sweep the GOX jet obliquely across the yawed sheet width, cutting VOF GOX bypass sharply (30.9% for c, 24.0% for e). However, **Panel e**'s 20-deg lean + oblique shear pushes the outer diesel wing to r = 15.58 mm (0.30 mm wall clearance — borderline fuel-on-wall impingement).
- **Panel c** is the best 3D VOF compromise among the three: nearly halves VOF bypass vs panel a while keeping both diesel (1.18 mm) and GOX (4.32 mm) off the chamber wall.
- Plot: plots/mr02_tier2_vof_sheets.png

### 6.3 Splash-Plate Tier 2 — Axisymmetric VOF Liquid Film & Rim Detachment
Axisymmetric 5-deg wedge interFoam run: 1/16 in (1.588 mm) diesel jet at 15.76 m/s (Re_d = 8935, We_d = 11,950), H/d = 2 (3.175 mm), D/d = 8 (R_p = 6.35 mm) in 5-bar gas.
- Mesh: 10,656 cells (0.0 deg non-orthogonality, max skewness 0.331, ~0.015 mm axial cells at plate face), 4 cores, endTime = 2.5 ms (2,101 steps), maxCo = 0.544, maxAlphaCo = 0.514, wall time = 48.2 s.

| Radius r [mm] | h_CFD [mm] | h_inviscid d^2/(8r) [mm] | h_Watson (1964) [mm] | Diff vs Watson | u_r CFD [m/s] | u_r Watson [m/s] |
|---:|---:|---:|---:|---:|---:|---:|
| 2.04 | 0.160 | 0.155 | 0.165 | -3.0% | 14.10 | 14.74 |
| 3.00 | 0.118 | 0.105 | 0.118 | 0.0% | 12.75 | 14.03 |
| 3.99 | 0.094 | 0.079 | 0.094 | 0.0% | 11.65 | 13.26 |
| 5.01 | 0.081 | 0.063 | 0.080 | +1.3% | 10.53 | 12.45 |
| 5.97 | 0.074 | 0.053 | 0.071 | +4.2% | 9.59 | 11.71 |

- Rim detachment past R_p = 6.35 mm: detachment angle = -0.03 deg (clean horizontal tangent detachment, zero Coanda wrap-around), mean free-sheet radial speed u_r = 10.96 m/s (u_x = 0.01 m/s).
- Plot: plots/splash_plate_tier2_vof.png

---

## 7. Milestone 3 Results (PREDICTED, OpenFOAM ESI v1912)

All numbers below are read from `results/tier3_mixing_summary.json`, `results/platelet_splash_sweep.json`, and `results/lean25_avulapati_summary.json`. Every CFD value is PREDICTED (cold flow, not validated against MR-01 hot-fire data).

### 7.1 Tier 3 full-chamber cold-flow mixing and wall O/F (panels a, c, e)
Model: two elements (0 deg and 180 deg) in the 1.25 in (31.75 mm) ID chamber, 75 mm long, Pc = 5 bar, design O/F = 0.2821 (0.078 kg/s diesel, 0.022 kg/s GOX). Constant-density simpleFoam with k-omega SST; jet speeds scaled by sqrt(rho_stream / rho_ref) so the momentum-flux ratio J = 1.097 is the physical one. Two passive mass-flux markers give Yf = s_f / (s_f + s_o), O/F = (1 - Yf) / Yf, DT = max(<nut>, nu) / 0.7. Mesh: 34,560 cells per panel, 2 ranks, `-noFunctionObjects`.

| Panel | Flow solution | Flow converged | Exit mixing index (z = 70 mm) | Wall mean O/F z = 5 mm | Wall mean O/F exit | Peak wall mean O/F | Peak wall max O/F | Imposed O/F (mesh inlet patches) |
|---|---|---|---:|---:|---:|---:|---:|---:|
| a (b40e1d7) | steady simpleFoam | yes | 0.9982 | 0.2474 | 0.2761 | 0.2761 | 0.4414 (at z = 5 mm) | 0.2800 |
| c (yaw 40 deg) | steady simpleFoam | yes | 0.9957 | 0.1842 | 0.2563 | 0.2563 | 0.2599 | 0.2552 |
| e (L/d 5, 20 deg lean) | transient pimpleFoam, mean over 10-30 ms | yes (time-mean stationarity) | 0.9964 | 0.2300 | 0.2608 | 0.2608 | 0.2642 | 0.2645 |

**Panel e convergence.** Steady simpleFoam with the same linearUpwindV scheme as a and c did not converge for panel e. At 2000 iterations the residuals were p 1.97e-2, Ux 3.84e-3, Uy 4.78e-3, Uz 2.79e-3, k 2.75e-3, omega 1.76e-3, against limits p 2.5e-3 and 1e-3 for the others. Continuing to 4000 iterations made them worse (p 3.50e-2). The velocity field changed by 58% (relative RMS) between iterations 2000 and 4000. Lower relaxation (p 0.2, U/k/omega 0.4), limitedLinearV 1, and LUST did not converge either. First-order upwind did converge, but it adds numerical diffusion and is not comparable with a and c. A transient pimpleFoam run (Euler, maxCo 0.8, 2 ranks, started from the iteration-2000 field, run to 30 ms) shows a self-sustained oscillation with a period of about 5.5-6 ms and intermittent backflow through up to about 23% of the outlet faces. Panel e is therefore reported from the time-averaged fields over 10-30 ms (80 snapshots), with the same scalarTransportFoam marker passes. Window sensitivity of the averaged result: exit mixing index 0.9959-0.9964, exit wall mean O/F 0.2607-0.2610, peak wall p95 O/F 0.2635-0.2645 across windows 10-30, 18.5-30, 7.5-24.5, and 20-30 ms. The earlier summary entry for panel e (exit mixing index 0.9915) came from an unconverged steady iterate and is superseded.

**Caveat on panel ranking.** The staircased inlet patches do not match the geometric hole areas (for example panel e diesel1 patch area is 1.768 times the geometric area), so the imposed mass flow and O/F differ by panel: imposed O/F is 0.2800 (a), 0.2552 (c), 0.2645 (e), against the design 0.2821. Each panel's exit wall mean O/F sits close to its own imposed O/F, so wall O/F differences between panels partly reflect the inlet discretization, not only the element geometry. Treat the Tier 3 panel ranking as PREDICTED and provisional until the inlet patches are corrected to the design mass flows.

Plot: `plots/mr02_tier3_wall_of.png`.

### 7.2 Platelet header taper optimizer and splash-plate VOF sweep
Source: `results/platelet_splash_sweep.json`. 3-port platelet header, diesel, 0.015 kg/s total. Maldistribution is the port-to-port spread.

| Case | Feed | Taper ratio | Maldistribution % | Cd overall | dP bar |
|---|---|---:|---:|---:|---:|
| opt_platelet_side_r1000 | side | 1.000 | 24.411 | 0.6716 | 0.799 |
| opt_platelet_side_r0700 | side | 0.700 | 24.682 | 0.6635 | 0.819 |
| opt_platelet_side_r0500 | side | 0.500 | 22.866 | 0.6525 | 0.846 |
| opt_platelet_side_r0350 | side | 0.350 | 18.872 | 0.6390 | 0.883 |
| opt_platelet_side_r0250 | side | 0.250 | 12.729 | 0.6253 | 0.922 |
| opt_platelet_side_r0200 | side | 0.200 | 7.064 | 0.6156 | 0.951 |
| opt_platelet_side_r0175 | side | 0.175 | 5.602 | 0.6102 | 0.968 |
| opt_platelet_side_r0150 | side | 0.150 | 5.808 | 0.6040 | 0.988 |
| opt_platelet_side_r0120 | side | 0.120 | 11.563 | 0.5957 | 1.015 |
| opt_platelet_center_r1000 | center | 1.000 | 34.405 | 0.6466 | 0.862 |
| opt_platelet_center_r0175 | center | 0.175 | 36.060 | 0.6450 | 0.866 |
| opt_platelet_dual_r1000 | dual-end | 1.000 | 2.871 | 0.7381 | 0.661 |

All 12 runs converged. The best side-fed taper (0.175) gives 5.602%, just above the 5% target. Dual-end feed with a uniform header gives 2.871% and meets the target (stored optimum `opt_platelet_dual_r1000`).

Splash-plate axisymmetric VOF, 1/16 in (1.588 mm) diesel jet at 15.76 m/s, 2.5 ms:

| Case | H/d | Cone half-angle | GOX co-flow | Rim detachment angle deg | Mean Watson error % |
|---|---:|---:|---:|---:|---:|
| sweep_splash_Hd15_a0 | 1.5 | 0 | 0 | 0.081 | 13.63 |
| sweep_splash_Hd20_a0 | 2.0 | 0 | 0 | 0.092 | 13.64 |
| sweep_splash_Hd30_a0 | 3.0 | 0 | 0 | -1.373 | 13.03 |
| sweep_splash_Hd20_a15 | 2.0 | 15 | 0 | 13.249 | 14.61 |
| sweep_splash_Hd20_coflow | 2.0 | 0 | 20 m/s | 19.923 | 11.35 |

Flat plates release the sheet nearly tangent; the 15 deg cone and the 20 m/s annular co-flow turn the sheet downstream. No case wraps around the plate back face.

### 7.3 2.5 deg lean candidate and Avulapati 2012 GOX-assisted doublet benchmark
Source: `results/lean25_avulapati_summary.json`. 3D VOF, 148,500 cells, 0.40 mm grid, 1.8 ms, J = 0.974.

| Panel | GOX bypass alpha<0.05 % | GOX bypass alpha<0.10 % | Spray deflection deg | Diesel wall clearance mm | Diesel wall contact |
|---|---:|---:|---:|---:|---|
| e | 24.04 | 34.57 | 46.8 | 0.30 | yes |
| c | 30.87 | 43.53 | 49.2 | 1.18 | no |
| lean25 | 41.54 | 56.90 | 39.7 | -1.12 | yes |
| a | 51.78 | 64.44 | 31.6 | 3.54 | no |

The 2.5 deg lean candidate has more GOX bypass than panel c and puts diesel on the wall, so panel c stays the best of the four in this coarse-grid VOF comparison (PREDICTED; sheet thickness is sub-cell on the 0.40 mm grid).

Avulapati, Anand and Ravikrishna (ICLASS 2012) 90 deg GOX-assisted doublet, quarter domain, 16,128 cells, 1.5 ms. Sheet thickness at s = 1.5 mm: at u_l = 5.0 m/s (J = 1.484) h_CFD = 0.1492 mm versus Taylor 0.3967 mm (ratio 0.376); at u_l = 15.76 m/s (J = 0.1494) h_CFD = 0.3862 mm (ratio 0.973). Normal deflection 8.54 deg and 21.32 deg. The low-speed case is far from the inviscid Taylor thickness on this grid. A 0.20 mm compressibleInterFoam deck for WSL is exported under `wsl_export/` but has not been solved.

## 8. Tracks 4-9 Modules

- **Track 4, coax shear and pintle generators** (`geometries/coax_shear.py`, `geometries/pintle.py`): axisymmetric wedge case generators. Default coax shear element: post ID 1/16 in (1.587 mm), lip 1/64 in (0.397 mm), GOX gap 1/16 in (1.587 mm); J = 0.429, VR = 7.60, We_g = 8433, Lasheras-Hopfinger L_b/d_i = 9.16 (14.55 mm). Default pintle: OD 1/4 in (6.350 mm), slot 1/64 in (0.397 mm), TMR = 0.467, predicted spray half-angle 47.0 deg. Mesh-verified only at the time of writing.
- **Track 5, prior-art correlations and benchmarks** (`correlations_prior_art.py`, `literature_benchmarks.py`): cited correlations (SP-8089, Lichtarowicz 1965, Taylor/Hasson-Peck, Ryan, Sweeney, Lefebvre, Avulapati, Xia, Watson 1964, Bajura-Jones, Rupe 1953) with stated validity bounds.
- **Track 6, 3D platelet and splash-plate generators** (`geometries/platelet_3d.py`, `geometries/splash_plate_3d.py`): 3-shim platelet stack (default slot hydraulic diameter 0.762 mm, Re_dh = 2075) and a 3D splash plate with 4 outer GOX ports of 3/32 in (2.381 mm). Mesh-verified only at the time of writing.
- **Track 7, mesh convergence and AMR** (`mesh_convergence.py`, `amr_templates.py`): Roache/Celik GCI and `dynamicRefineFvMesh` templates for the alpha.diesel interface.
- **Track 8, Tenkara bridge and comparison report** (`tenkara_bridge.py`, `dashboard_report.py`): read-only Tenkara YAML bridge. `results/cfd_comparison_report.md` is the cross-injector report. Fix in this milestone: the Tier 3 `panels` key was being filed under the Tier 2 panel section, which left section 9 empty and put `bypass None` in the Tier 2 matrix row. Tier 3 panels now render in section 9.
- **Track 9, stability, acoustics, wall audit** (`stability_and_acoustic.py`, `prior_art_audit.py`): SP-8089 stiffness band, Helmholtz chug, Hewitt d_o/v, 1.25 in bore Bessel modes, Rupe E_m, SP-8089 fuel-near-wall rule, Tenkara film-cooling screen.
- Test import fix: `tests/conftest.py` puts the sizing root on `sys.path`, so `pytest sizing/cfd/tests/` collects every module from any working directory.

## 9. Multi-injector CFD comparison and panel c GCI / off-design sweep (PREDICTED, OpenFOAM ESI v1912)

All numbers in this section are read from `results/multi_injector_cfd_summary.json` and `results/panel_c_gci_offdesign_summary.json`. Every CFD value is PREDICTED: cold flow, not validated against MR-01 hot-fire data. All solver logs for these runs record `-noFunctionObjects`.

### 9.1 Four alternative injector architectures (`run_multi_injector_cfd.py`)

| Architecture | Geometry (drill sizes) | Solver / cells | Key PREDICTED result | Comparison |
|---|---|---|---|---|
| Coax shear | post ID 1/16 in (1.587 mm), lip 1/64 in (0.397 mm), GOX gap 1/16 in (1.587 mm) | tier 1 simpleFoam 1,536 cells; tier 2 interFoam 1,536 cells, 2.0 ms | VOF intact core L_b/d_i = 11.57 (18.36 mm); spray half-angle 0.00 deg; dP fuel 2.49 bar, Cd fuel 0.9585; dP ox 0.970 bar | Lasheras-Hopfinger L_b/d_i = 9.16 (14.55 mm); J = 0.429, VR = 7.60, We_g = 8433 |
| Pintle | OD 1/4 in (6.350 mm), slot 1/64 in (0.397 mm), GOX annulus 1/16 in (1.587 mm), skip 1/8 in (3.175 mm) | tier 1 simpleFoam 1,512 cells; tier 2 interFoam 1,512 cells, 2.0 ms | VOF spray half-angle 53.55 deg; max liquid radius 8.33 mm; dP fuel 10.75 bar, Cd fuel 0.9237; dP ox 6.13 bar, Cd ox 0.8006 | Cheng/Sakaki half-angle 47.01 deg (TMR = 0.467), difference 6.54 deg |
| Platelet 3D | 3 slots 0.020 x 0.060 in (0.508 x 1.524 mm), D_h 0.762 mm | simpleFoam 6,744 cells, converged | dP 0.7375 bar, Cd 0.5779; slot flows 3.750, 5.528, 5.854 g/s; maldistribution 41.7% | expected dP 0.533 bar; 2D side-fed 24.4%, 2D tapered optimum 5.6%, 2D dual-end 2.87% |
| Splash plate 3D | diesel 1/16 in (1.587 mm), 4 GOX ports 3/32 in (2.381 mm), H/d 2.0, plate width 4 d, GOX cant 15 deg | interFoam 13,764 cells, 4 ranks, 1.5 ms | plate film wetted fraction 0.633; rim detachment 29.72 deg; max liquid radius 7.44 mm; wall clearance 8.44 mm; interfacial mix cell fraction 0.0381; Cd diesel 1.0002, Cd GOX 1.0024 | none stored |

Caveats (PREDICTED):
- The coax shear and pintle meshes have about 1,500 cells, so they are screening runs, not grid-converged results.
- The coax tier 1 steady run reports dP fuel = -15.90 bar and Cd fuel = 0.0, which is not physical for an orifice. Use the tier 2 VOF values for coax.
- Pintle tier 1 steady gives dP fuel 43.43 bar and Cd 0.4595, against 10.75 bar and 0.9237 in tier 2 VOF. The two tiers disagree by a factor of about 4 in dP.
- Splash plate 3D Cd values of 1.0002 and 1.0024 sit at or slightly above the ideal 1.0, so the pressure-drop extraction is not resolving losses on that mesh.
- The 3D platelet maldistribution of 41.7% is far above the 2D results and above the 5% target.

Plot: `plots/multi_injector_cfd.png`.

### 9.2 Panel c 3-grid GCI (Pc = 5 bar, interFoam, 1.8 ms, averaged over 1.2, 1.5, 1.8 ms)

Roache/Celik procedure (`mesh_convergence.grid_convergence`), refinement ratios r21 = 1.334, r32 = 1.383, Fs = 1.25.

| Grid | h mm | cells | GOX bypass alpha<0.05 % | Diesel wall clearance mm | Pre-hit half-angle (alpha>=0.5) deg | diesel2 patch area mm2 |
|---|---:|---:|---:|---:|---:|---:|
| coarse | 0.55 | 56,160 | 23.76 | 4.19 | 51.38 | 1.516 |
| medium (baseline panel c) | 0.40 | 148,500 | 30.87 | 1.18 | 51.16 | 2.070 |
| fine | 0.30 | 352,152 | 35.99 | -1.11 | 50.03 | 2.160 |

| Quantity | Convergence | Observed order p | Richardson phi_ext | GCI_fine | In asymptotic range | GCI reliable |
|---|---|---:|---:|---:|---|---|
| GOX bypass | monotonic | 0.684 | 59.54 % | 81.79 % | no | yes (per code flag) |
| Diesel wall clearance | monotonic | 0.505 | -15.76 mm | 1650.03 % | yes | yes (per code flag) |
| Pre-hit half-angle | divergent (fine-pair change 1.13 deg exceeds coarse-pair change 0.22 deg) | 6.65 | 49.83 deg | 0.49 % | no | no |

What the GCI shows (PREDICTED):
- GOX bypass rises with every refinement (23.76, 30.87, 35.99%) and has not reached an asymptote. The extrapolated 59.5% is far outside the computed range, and GCI_fine = 81.8%. The bypass values reported for panels a, c, e and lean25 on the 0.40 mm grid are therefore grid dependent; compare panels only on the same grid.
- Diesel wall clearance falls with refinement (4.19, 1.18, -1.11 mm). On the fine grid the outermost diesel cell (alpha >= 0.05, z = 4-19 mm) is at r = 16.98 mm, past the 15.875 mm chamber radius, at (x, y, z) = (13.07, -10.85, 9.70) mm with alpha = 0.068, and 51 such cells lie beyond 15.875 mm. The relative GCI of 1650% and phi_ext = -15.76 mm are artifacts of dividing by a fine value near zero; the absolute fine-medium change is 2.29 mm. The medium-grid statement "panel c, no wall contact, 1.18 mm" does not hold on the fine grid.
- The clearance metric is also sensitive to time and threshold. Per snapshot at 1.2, 1.5, 1.8 ms, medium gives 2.90, 0.88, -1.42 mm and fine gives 2.70, 0.23, -1.34 mm. At alpha >= 0.10 the fine clearance is +1.84 mm; at alpha >= 0.50 it is +9.25 mm.
- Pre-hit half-angle is stable in absolute terms (51.38, 51.16, 50.03 deg, spread 1.35 deg), but the fine-pair change exceeds the coarse-pair change, so the code marks the GCI unreliable.
- Inlet discretization changes with the grid: the diesel2 patch area is 1.516, 2.070, 2.160 mm2 against the geometric 1.979 mm2 of a 1/16 in hole. The three grids therefore do not impose identical diesel inlet conditions, which adds to the grid dependence above.

### 9.3 Panel c off-design Pc = 4-6 bar (0.40 mm grid, constant mass flows)

At constant GOX mass flow and temperature, rho_GOX scales with Pc, u_GOX with 1/Pc, and J with 1/Pc.

| Pc bar | rho_GOX kg/m3 | u_GOX m/s | J | GOX bypass alpha<0.05 % | GOX bypass alpha<0.10 % | Diesel wall clearance mm | Pre-hit half-angle deg | Spray deflection deg | dP_diesel/Pc | Stiffness screen | Helmholtz chug Hz | Hewitt |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---|
| 4.0 | 5.029 | 225.6 | 1.217 | 28.88 | 46.37 | 2.70 | 51.16 | 51.29 | 1.125 | warn (above 25% band) | 2.93 | pass |
| 5.0 | 6.287 | 180.5 | 0.974 | 30.87 | 43.53 | 1.18 | 51.16 | 49.22 | 0.900 | warn (above 25% band) | 3.28 | pass |
| 6.0 | 7.544 | 150.4 | 0.811 | 7.68 | 13.09 | 1.74 | 47.29 | 44.37 | 0.750 | warn (above 25% band) | 3.59 | pass |

The stiffness screen "warn" means dP/Pc is above the SP-8089 like-impinging 15-25% band, not that it is unstable. Given the grid dependence in 9.2, the bypass drop at Pc = 6 bar (30.87% to 7.68%) is larger than the grid spread between 0.40 and 0.30 mm (5.12 points), but it is on the 0.40 mm grid only. Treat the off-design trend as PREDICTED.

Plot: `plots/panel_c_gci_and_offdesign.png`. The first run of the driver finished all five solves but crashed while drawing this plot because the legend used the mathtext command for >= written as \ge, which matplotlib mathtext does not accept. The label was changed to \geq, and the driver was rerun with all solved cases reused (no new solves). The summary JSON is the one written by the first run, which keeps the solver wall times.

`results/cfd_comparison_report.md` now has section 10a for this GCI and off-design data. Before this change the dashboard filed the GCI file under the Tier 2 panels because its name contains "panel".
