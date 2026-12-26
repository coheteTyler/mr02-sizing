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

---

<!-- BEGIN SEC10 WALL FIX -->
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

---

<!-- BEGIN SEC11 TIER3 RING -->
# D_cfd section 11: exact-area Tier 3 panels and 3D mixing ring

**Status: PREDICTED.** Cold-flow, single-phase CFD. Not validated against MR-01 hot-fire data or a cold-flow test. **Awaiting Laser's sign-off; do not use for hardware or other models before sign-off.**

Data: `results/tier3_exact_and_ring_summary.json`. Figure: `results/tier3_exact_and_ring.png`. Tests: `tests/test_tier3_exact_and_ring.py`.

## 11.1 Model and assumptions

All cases use 0.078000 kg/s diesel and 0.022000 kg/s GOX, so O/F = 0.022/0.078 = 0.28205, at a reference pressure of 5 bar. The chamber ID is 1-1/4 in (31.750 mm). Two injector elements are represented. Panels a, c, and e are compared in the 75 mm chamber on 34,560-cell hexahedral meshes. The ring study uses panel c in a 140 mm chamber on tetrahedral meshes.

The flow solver is incompressible RANS with k-omega SST and wall functions. Panels a and c and the ring cases use simpleFoam. Panel e uses the time average of pimpleFoam because its steady solution does not converge. Every solver invocation used `-noFunctionObjects`, and parallel runs used at most 3 ranks.

Assumptions:
1. Constant density rho_ref = 6.2865 kg/m3 (GOX at 5 bar), Newtonian fluid, no gravity.
2. Diesel is represented by a momentum-equivalent single-phase jet. Droplets, evaporation, combustion, heat transfer, and soot are absent.
3. Walls are no-slip and impermeable to the markers.
4. The ring is a sharp-edged central orifice sealed to the chamber wall. The 1D note allows a 1/32 in (0.794 mm) cold diametral slip clearance; leakage through that clearance is not modeled.

## 11.2 Exact-area inlet correction

**Proposition.** For an inlet patch of area A_p, the velocity scale that delivers the design marker mass flow is lambda = mdot_design / (s U_z A_p), and the marker inlet value remains s.

**Proof.**
1. A hole of normal area A_g whose axis makes an angle with the injector face, with axial direction cosine d_z > 0, cuts the face in an ellipse of area A_e = A_g / d_z. Its face-normal velocity is U_z = |U| d_z. Hence U_z A_e = |U| A_g.
2. The model velocity is |U| = |U_stream| sqrt(rho_stream / rho_ref). Then rho_ref |U|^2 = rho_stream |U_stream|^2, which preserves the jet momentum flux. Set the marker to s = sqrt(rho_stream rho_ref). Then s |U| A_g = rho_stream |U_stream| A_g = mdot_design.
3. On the mesh, the patch area A_p differs from A_e. Replacing U by lambda U changes the convective marker flux to lambda s U_z A_p. Setting this equal to mdot_design gives lambda = mdot_design / (s U_z A_p).
4. The corrected momentum flux is rho_ref lambda^2 |U|^2. Thus matching mass flow by changing velocity changes each jet's momentum flux by lambda^2. This is a discretization error, reported through the range of lambda below.

**Correction made in this run.** The previous marker writer also multiplied the inlet marker by lambda, giving marker flux proportional to lambda^2. The reported inlet-flow diagnostics did not read the written marker values and therefore hid this error. The writer now leaves the marker unchanged, and all three panel scalar solutions were rerun. The superseded panel a and c summaries are retained as `exact_result_double_corrected_markers.json`. The gmsh meshes also labeled the chamber wall, injector face, and ring as generic patches; these were changed to wall patches so that the wall functions apply.

Validity: d_z > 0; uniform velocity and marker over each patch; lambda close to 1 so that the momentum error remains small.

## 11.3 Marker transport, mixing index, and wall O/F

**Proposition.** If both markers obey the same transport equation and the inlet values are pure fuel or pure oxidizer, Y_f = s_f/(s_f+s_o) is the local fuel mass fraction.

**Proof.**
1. For a control volume, conservation of marker j gives d/dt integral(s_j dV) + integral_boundary (s_j u - D grad(s_j)) . dA = 0. With D uniform, the steady equation is div(u s_j) = D laplacian(s_j). Here D = max(volume-mean nu_t, nu)/Sc_t, with Sc_t = 0.7. Using one volume-mean diffusivity is an approximation; local diffusivity near the ring is not applied to the scalar.
2. At a fuel inlet s_o = 0, so Y_f = 1. At a GOX inlet s_f = 0, so Y_f = 0. The ratio cancels a common positive factor, and O/F = (1-Y_f)/Y_f = s_o/s_f. Small negative numerical values are clipped to zero before forming the ratio.
3. For a slab, define the volume-weighted mean m = sum(V_i Y_i)/sum(V_i) and variance v = sum(V_i (Y_i-m)^2)/sum(V_i). For a completely segregated mixture with Y in {0,1}, Y^2 = Y, so v_0 = m-m^2 = m(1-m). The mixing index is MI = 1 - sqrt(v/v_0). MI = 1 for a uniform slab and MI = 0 for complete segregation, provided 0 < m < 1.
4. Wall O/F is evaluated in cells adjacent to the chamber wall. Panel wall means are volume-weighted, as in the earlier Tier 3 report. Ring and long-chamber wall-region means are weighted by wall-face area. Peak wall O/F is the maximum over the stated set of wall cells.

Validity: passive markers with identical diffusivity; no reaction or phase change. The ratio of two markers is not itself a solution of the linear transport equation, so Y_f is a mixture indicator.

**Diffusive inlet flux.** A fixed marker value at an inlet also permits diffusion. The total inward marker flux is
m_total = sum_inlet [ -s phi + D (s_boundary - s_cell) A / delta ],
where phi is outward-positive. The exact-area correction fixes only the convective part. Both parts are reported below. The diffusive estimate uses the normal distance from the cell center to the face.

**Panel e averaging.** The transient run reached 0.030001219 s and was reconstructed. Fields U, p, phi, k, omega, and nut were averaged over 10 to 30 ms (81 snapshots) by the trapezoidal rule:
mean(f) = 1/(t_N-t_0) sum_i (t_{i+1}-t_i)(f_i+f_{i+1})/2.
Averaging is linear, so the mean flux remains divergence-free if every snapshot is divergence-free. Scalar transport on the mean flux omits the resolved turbulent marker flux mean(u' s'). This is an additional approximation for panel e.

## 11.4 Ring pressure loss

**Proposition.** For steady incompressible flow, the total-pressure loss across the ring scales with the upstream dynamic pressure.

**Proof.**
1. Define p_0 = rho_ref (p_kin + |u|^2/2), where p_kin is the kinematic pressure solved by OpenFOAM. Take the dot product of the steady momentum equation with u. For div(u)=0, u . (u . grad)u = u . grad(|u|^2/2), and therefore u . grad(p_0) = u . div(tau). Integrating along a streamline, total pressure decreases through viscous and turbulent dissipation.
2. Continuity gives u_c = Q/A_c and beta = A_h/A_c = (15/16 / 1.25)^2 = 0.5625. The hole velocity for uniform flow is u_c/beta.
3. Consider sudden expansion from a jet of velocity u_j to a duct of velocity u_2. If the pressure on the expansion face equals the jet pressure p_j, axial momentum gives (p_j-p_2) A_c = rho A_c u_2 (u_2-u_j), hence p_2-p_j = rho u_2 (u_j-u_2). Subtracting Bernoulli quantities,
p_0,j - p_0,2 = rho/2 (u_j^2-u_2^2) - rho u_2 (u_j-u_2) = rho/2 (u_j-u_2)^2.
Thus K = (u_j/u_c - 1)^2 for this idealization. `D_turbulence_gen.md` uses the Idelchik thick-orifice correlation, K = 1.465, which adds inlet and thickness effects.
4. CFD pressure is sampled 6 mm upstream of the ring's upstream face and 60 mm downstream of its downstream face, using 3 mm thick slabs. The primary average weights cells by V max(u_z,0). An area-type volume average and the static-pressure difference are also reported.
5. To remove the loss of the straight chamber, compute the same difference in the bare case between the same planes:
Delta P_net = Delta P_ring - Delta P_bare, K_CFD = Delta P_net / (rho_ref u_c^2/2).
6. The 1D value 10,768 Pa is for hot gas (rho = 1.0855 kg/m3, u_c = 116.4 m/s). The CFD is a cold momentum-scaled model. Compare K directly, and convert by
Delta P_hot,scaled = K_CFD (rho_hot u_hot^2/2).
This conversion assumes K is independent of Reynolds number and compressibility.

Validity: incompressible flow, low Mach number; downstream plane sufficiently far for pressure recovery; high Reynolds number. The 1D correlation assumes stabilized approach flow and Re_h >= 1e5. The CFD approach flow contains injector jets, and its Reynolds number differs.

## 11.5 Recirculation and mixing length

The downstream recirculation length is measured from the ring's downstream face. In 1 mm steps, compute the volume-weighted mean axial velocity of cells with r > 0.90 R_c within +/-0.75 mm. Follow the negative-velocity interval connected to the ring and linearly interpolate its first zero crossing. The upstream interval is measured the same way, walking upstream from the ring's upstream face. This is a near-wall estimate; it depends on the chosen radial band.

Two mixing lengths are reported: the axial position z, measured from the injector, after which MI remains >= 0.95 or >= 0.99 at every sampled station, with linear interpolation between stations. These thresholds are not the same definition as the 1D mixing length, which is the jet-spreading distance plus one variance-decay length. Compare them only as separate indicators.


## 11.6 Exact-area panel comparison (PREDICTED)

The comparison station is z = 70 mm, the last sampled station in the 75 mm chamber. Outlet values are weighted by forward outlet flux at z = 75 mm.

**Panel comparison, PREDICTED**

| Panel | Flow | MI at 70 mm | Outlet MI | Wall mean O/F at 70 mm | Wall mean O/F, all walls | Peak wall O/F, all walls | z at MI 0.95 [mm] | z at MI 0.99 [mm] |
|---|---|---|---|---|---|---|---|---|
| a | steady RANS | 0.99721 | 0.99776 | 0.2743 | 0.2593 | 0.5201 (z = 0.57 mm) | 21.1 | 50.3 |
| c | steady RANS | 0.99677 | 0.99756 | 0.2748 | 0.2411 | 0.2790 (z = 52.26 mm) | 28.5 | 55.4 |
| e | URANS, 10-30 ms | 0.99474 | 0.99567 | 0.2726 | 0.2573 | 0.2776 (z = 55.96 mm) | 19.6 | 55.5 |

**Axial mixing index, PREDICTED**

| z [mm] | a | c | e |
|---|---|---|---|
| 5 | 0.79941 | 0.77649 | 0.78303 |
| 10 | 0.86708 | 0.84252 | 0.87574 |
| 20 | 0.94736 | 0.92601 | 0.95284 |
| 30 | 0.97040 | 0.95433 | 0.96951 |
| 40 | 0.98244 | 0.97433 | 0.97996 |
| 50 | 0.98985 | 0.98564 | 0.98737 |
| 60 | 0.99508 | 0.99373 | 0.99214 |
| 70 | 0.99721 | 0.99677 | 0.99474 |

**Axial wall O/F, mean / maximum, PREDICTED**

| z [mm] | a | c | e |
|---|---|---|---|
| 5 | 0.2501 / 0.4263 | 0.1937 / 0.2416 | 0.2380 / 0.2672 |
| 10 | 0.2407 / 0.2706 | 0.1941 / 0.2474 | 0.2400 / 0.2698 |
| 20 | 0.2418 / 0.2723 | 0.2104 / 0.2598 | 0.2477 / 0.2733 |
| 30 | 0.2521 / 0.2762 | 0.2364 / 0.2725 | 0.2535 / 0.2756 |
| 40 | 0.2620 / 0.2785 | 0.2551 / 0.2776 | 0.2597 / 0.2770 |
| 50 | 0.2703 / 0.2789 | 0.2687 / 0.2790 | 0.2671 / 0.2776 |
| 60 | 0.2735 / 0.2785 | 0.2736 / 0.2787 | 0.2711 / 0.2775 |
| 70 | 0.2743 / 0.2778 | 0.2748 / 0.2781 | 0.2726 / 0.2771 |

**Inlet velocity correction**

| Panel | Velocity scale lambda | Momentum-flux factor lambda^2 | D [m2/s] |
|---|---|---|---|
| a | 0.8075 to 1.3807 | 0.652 to 1.906 | 0.010245 |
| c | 0.9729 to 1.0873 | 0.947 to 1.182 | 0.010902 |
| e | 0.8848 to 0.9623 | 0.783 to 0.926 | 0.011312 |


Ranking by mixing index at 70 mm: **a > c > e**. The difference between a and c is only 0.00043. Panel a has the highest exit mixing index but also by far the highest local wall O/F, near the injector. Panel c has a much lower peak wall O/F and nearly the same exit mixing. Panel e has the lowest peak wall O/F and the lowest exit mixing index. **Panel c is the preferred compromise** between mixing and wall exposure (PREDICTED).

Panel a has the largest inlet-area mismatch. Its convective mass flow matches the design, but the velocity correction nearly doubles the momentum flux of one diesel jet. Panel a needs a better inlet mesh before its ranking is treated as final.

Panel e stationarity: the volume-weighted RMS difference between the mean velocity fields over 10-20 ms and 20-30 ms is 3.92 m/s, or 20.0% of the RMS mean velocity (19.59 m/s). The 20 ms average is therefore not demonstrated to be stationary.

## 11.7 Ring cases and convergence (PREDICTED)

The prepared fine meshes had 623,176 cells (1-1/2 in ring), 623,651 cells (2 in ring), and 473,685 cells (bare). The fine 1-1/2 in case ran at about 0.8 s per iteration on 3 ranks and was still far from converged after about 408 iterations. It was stopped. The fine cases are preserved in the corresponding runs directories with the suffix _fine. All three reported cases use a coarser member of the same tetrahedral mesh family: bulk size 2.0 mm, injector-face size 0.8 mm, and ring size 1.0 mm. The fine mesh used 1.1, 0.55, and 0.6 mm respectively. All reported meshes passed checkMesh. The coarse cases use one non-orthogonal corrector; the prepared fine cases had two. No grid-convergence study was completed.

**Long-chamber convergence**

| Case | Cells | Flow iterations | p | max U | k | omega | Meets flow limits | Scalar residual fuel / ox | D [m2/s] |
|---|---|---|---|---|---|---|---|---|---|
| Bare | 102,107 | 1200 | 3.94e-03 | 1.06e-03 | 6.75e-04 | 2.18e-03 | **no** | 1.44e-03 / 1.42e-03 | 0.005366 |
| Ring 1-1/2 in (38.1 mm) | 135,321 | 1800 | 4.10e-03 | 6.63e-04 | 4.48e-04 | 1.18e-03 | **no** | 1.05e-03 / 1.05e-03 | 0.006058 |
| Ring 2 in (50.8 mm) | 135,160 | 1200 | 5.55e-03 | 1.08e-03 | 6.37e-04 | 1.27e-03 | **no** | 8.25e-04 / 8.29e-04 | 0.005429 |


Flow limits are 2.5e-3 for p and 1e-3 for U, k, and omega. **None of the three long-chamber flow solutions met every limit.** The ring results are preliminary. Between iterations 600 and 1800 of the 1-1/2 in case, the forward-flux-weighted total-pressure difference changed from 2,665 Pa to 1,757 Pa. Each case uses its own volume-mean diffusivity, consistent with the earlier Tier 3 method.

## 11.8 Ring pressure drop versus 1D (PREDICTED)

CFD bulk velocity is 5.7703 m/s and CFD dynamic pressure is 104.66 Pa. The CFD hole Reynolds number is about 73,829, below the 1e5 range of the 1D correlation. Hot dynamic pressure is 7,353.7 Pa. The 1D prediction is K = 1.465 and 10,768 Pa = 0.10768 bar = 2.15% of 5 bar for hot gas. At the CFD dynamic pressure, the same K gives 153.3 Pa.

**Pressure differences, PREDICTED**

| Case | Definition | Ring CFD [Pa] | Bare CFD [Pa] | Net CFD [Pa] | Net CFD [bar] | Net CFD / 5 bar | K net | Hot-scaled [Pa] | Hot-scaled [bar] | Hot-scaled / 5 bar | Hot-scaled vs 1D |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Ring 1-1/2 in (38.1 mm) | Forward-flux total | 1756.6 | 869.8 | 886.8 | 0.00887 | 0.177% | 8.47 | 62311 | 0.623 | 12.46% | +479% |
| Ring 1-1/2 in (38.1 mm) | Volume-averaged total | -682.2 | -926.4 | 244.2 | 0.00244 | 0.049% | 2.33 | 17157 | 0.172 | 3.43% | +59% |
| Ring 1-1/2 in (38.1 mm) | Volume-averaged static | -2223.3 | -2310.3 | 87.0 | 0.00087 | 0.017% | 0.83 | 6113 | 0.061 | 1.22% | -43% |
| Ring 2 in (50.8 mm) | Forward-flux total | 543.2 | 197.3 | 345.9 | 0.00346 | 0.069% | 3.31 | 24306 | 0.243 | 4.86% | +126% |
| Ring 2 in (50.8 mm) | Volume-averaged total | 285.2 | -174.4 | 459.6 | 0.00460 | 0.092% | 4.39 | 32291 | 0.323 | 6.46% | +200% |
| Ring 2 in (50.8 mm) | Volume-averaged static | -30.0 | -515.0 | 485.0 | 0.00485 | 0.097% | 4.63 | 34080 | 0.341 | 6.82% | +216% |

**Injector-face static pressure relative to outlet, PREDICTED**

| Case | Ring [Pa] | Bare [Pa] | Difference [Pa] | K | Hot-scaled [Pa] | Hot-scaled / 5 bar |
|---|---|---|---|---|---|---|
| Ring 1-1/2 in (38.1 mm) | -4078.2 | -4099.5 | 21.3 | 0.20 | 1497 | 0.30% |
| Ring 2 in (50.8 mm) | -3754.7 | -4099.5 | 344.8 | 3.29 | 24224 | 4.84% |


Negative raw differences mean that the averaged pressure increases between the two planes as static pressure recovers while the injector jets spread. Subtracting the bare chamber removes part of this effect, but the ring itself changes jet development. The injector-face comparison is an additional measure; the injector face also contains strong local pressure variations.

**Disagreement with the 1D model.** The CFD pressure loss depends strongly on the averaging definition and on ring position. The forward-flux values give larger losses than the 1D correlation for both positions. The 1D model assumes uniform, stabilized approach flow, whereas the CFD ring sits among high-speed injector jets whose kinetic energy is much larger than the bulk dynamic pressure. The different Reynolds number, incomplete iterative convergence, and the coarse mesh add uncertainty. These runs neither confirm the 10,768 Pa value nor establish a replacement for hot-gas design. A cold-flow measurement, or a converged and grid-checked simulation, is needed.

## 11.9 Ring mixing and wall O/F (PREDICTED)

**Ring mixing, PREDICTED**

| Case | MI at 70 mm | MI at 130 mm | Outlet MI at 140 mm | z at MI 0.95 [mm] | z at MI 0.99 [mm] | Common downstream wall mean O/F | Common downstream wall peak O/F |
|---|---|---|---|---|---|---|---|
| Bare | 0.97948 | 0.99033 | 0.99097 | 37.3 | 127.4 | 0.2769 | 0.2938 |
| Ring 1-1/2 in (38.1 mm) | 0.98930 | 0.99458 | 0.99472 | 35.2 | 79.3 | 0.2832 | 0.2953 |
| Ring 2 in (50.8 mm) | 0.98008 | 0.99288 | 0.99390 | 35.8 | 107.9 | 0.2797 | 0.2946 |

- Ring 1-1/2 in (38.1 mm): outlet unmixed fraction (1-MI) is reduced by 41.5% relative to bare.
- Ring 2 in (50.8 mm): outlet unmixed fraction (1-MI) is reduced by 32.4% relative to bare.

**Axial mixing index, long chamber, PREDICTED**

| z [mm] | Bare | Ring 1-1/2 in (38.1 mm) | Ring 2 in (50.8 mm) |
|---|---|---|---|
| 5 | 0.74352 | 0.73858 | 0.72982 |
| 10 | 0.82418 | 0.81470 | 0.80669 |
| 20 | 0.91725 | 0.89070 | 0.90715 |
| 30 | 0.93796 | 0.93463 | 0.93685 |
| 35 | 0.94665 | 0.94922 | 0.94840 |
| 40 | 0.95396 | 0.96534 | 0.95884 |
| 45 | 0.96168 | 0.98130 | 0.96489 |
| 50 | 0.96730 | 0.98466 | 0.96686 |
| 55 | 0.97212 | 0.98688 | 0.97214 |
| 60 | 0.97511 | 0.98815 | 0.97563 |
| 70 | 0.97948 | 0.98930 | 0.98008 |
| 80 | 0.98217 | 0.99005 | 0.98379 |
| 100 | 0.98610 | 0.99176 | 0.98868 |
| 120 | 0.98908 | 0.99376 | 0.99171 |
| 130 | 0.99033 | 0.99458 | 0.99288 |


The common downstream wall region starts at 55.5625 mm, the downstream face of the 2 in ring, for all three cases. A slab intersecting a ring contains only fluid cells. The long-chamber tetrahedral baseline differs from the short hexahedral panel c because of mesh, length, and diffusivity; the rings are compared with the long bare baseline.

Both rings improve downstream mixing. The ring at 1-1/2 in (38.1 mm) gives the higher outlet mixing index and the shorter distance to MI = 0.99.

The 1D report gives a ring mixing length of 2.08 D = 66.1 mm, mostly jet spreading (62.9 mm), independent of ring position. In the CFD, all three cases reach MI = 0.95 near or before the ring locations. The 1D length and the CFD threshold lengths use different criteria.

## 11.10 Recirculation and ring-face O/F (PREDICTED)

**Recirculation, PREDICTED**

| Case | Ring extent z [mm] | Downstream recirculation [mm] | Length / D | Length / radial step | Upstream connected reverse flow [mm] |
|---|---|---|---|---|---|
| Ring 1-1/2 in (38.1 mm) | 38.1 to 42.862 | 10.70 | 0.337 | 2.70 | 35.50 |
| Ring 2 in (50.8 mm) | 50.8 to 55.562 | 9.31 | 0.293 | 2.34 | 0.00 |

**Local wall and ring-face O/F, PREDICTED**

| Case | Surface | Mean O/F | Peak O/F | Bare mean O/F | Bare peak O/F |
|---|---|---|---|---|---|
| Ring 1-1/2 in (38.1 mm) | Chamber wall, 5 mm upstream | 0.2269 | 0.2588 | 0.2458 | 0.2858 |
| Ring 1-1/2 in (38.1 mm) | Chamber wall, 10 mm downstream | 0.2802 | 0.2946 | 0.2646 | 0.2922 |
| Ring 1-1/2 in (38.1 mm) | Chamber wall, all downstream | 0.2828 | 0.2953 | 0.2754 | 0.2938 |
| Ring 1-1/2 in (38.1 mm) | Ring upstream face | 0.2365 | 0.2802 | - | - |
| Ring 1-1/2 in (38.1 mm) | Ring bore | 0.2662 | 0.2919 | - | - |
| Ring 1-1/2 in (38.1 mm) | Ring downstream face | 0.2792 | 0.2922 | - | - |
| Ring 2 in (50.8 mm) | Chamber wall, 5 mm upstream | 0.2642 | 0.2853 | 0.2653 | 0.2918 |
| Ring 2 in (50.8 mm) | Chamber wall, 10 mm downstream | 0.2760 | 0.2942 | 0.2729 | 0.2937 |
| Ring 2 in (50.8 mm) | Chamber wall, all downstream | 0.2797 | 0.2946 | 0.2769 | 0.2938 |
| Ring 2 in (50.8 mm) | Ring upstream face | 0.2650 | 0.2877 | - | - |
| Ring 2 in (50.8 mm) | Ring bore | 0.2686 | 0.2919 | - | - |
| Ring 2 in (50.8 mm) | Ring downstream face | 0.2740 | 0.2925 | - | - |


For the 1-1/2 in ring, near-wall reverse flow extends upstream almost to the injector. This is part of the injector-driven outer recirculation and is not solely a ring-induced bubble. For the 2 in ring, the first near-wall sample immediately upstream has forward mean flow, although reverse flow exists elsewhere upstream.

No ring-surface cell reaches O/F = 1 in either case. This does not establish ring temperature or survival, because the model has no combustion or heat transfer.

## 11.11 Marker conservation (PREDICTED)

**Marker balance, PREDICTED**

| Case | Convective diesel in [kg/s] | Convective GOX in [kg/s] | Convective O/F | O/F including inlet diffusion | Diesel outlet vs convective inlet | Diesel outlet vs total inlet | GOX outlet vs total inlet |
|---|---|---|---|---|---|---|---|
| Panel a | 0.078000 | 0.022000 | 0.28205 | 0.27488 | +1.98% | -0.01% | +0.00% |
| Panel c | 0.078000 | 0.022000 | 0.28205 | 0.27576 | +1.77% | +0.04% | -0.00% |
| Panel e | 0.078000 | 0.022000 | 0.28205 | 0.27394 | +2.23% | -0.02% | +0.01% |
| Bare | 0.078000 | 0.022000 | 0.28205 | 0.27858 | +1.07% | +0.12% | -0.03% |
| Ring 1-1/2 in (38.1 mm) | 0.078000 | 0.022000 | 0.28205 | 0.28053 | -0.15% | -0.56% | +0.18% |
| Ring 2 in (50.8 mm) | 0.078000 | 0.022000 | 0.28205 | 0.28028 | +0.40% | -0.09% | +0.04% |


**Remaining limitation:** the convective inlet fluxes equal the design flows, but diffusion through the fixed-value inlet patches adds fuel marker and removes some oxidizer marker. On the hexahedral panels this lowers the total inlet O/F to about 0.274-0.276. Including the estimated diffusive flux closes most of the balance. The comparison is therefore exact in convective inlet flow, while the transported mixture is slightly richer than 0.28205. A future correction should adjust the inlet markers for the diffusive flux or impose the total marker flux directly.

The panel scalar solutions used 600 iterations; the long-chamber scalar solutions used 300. The linear solver was GAMG with equation relaxation 0.9. The earlier 120-iteration panel e solution was not converged and was discarded. Some long-chamber scalar residuals remain slightly above 1e-3 (maximum 1.44e-3 for the bare fuel marker), although the outlet marker balances are within about 1%.

## 11.12 Reproduction

Run from /workspace/mr02/work/sizing/cfd with /workspace/mr02/work/venv/bin/python, in this order:

1. mse13/finish_panels.py: panel e average (reused if present) and panel scalar transport.
2. mse13/stationarity.py: panel e half-window comparison.
3. mse13/build_coarse.py: rebuild coarse ring and bare cases; deletes existing cases of those names.
4. mse13/run_rings.py all: sequential 3-rank flow and scalar runs.
5. mse13/summarize.py, mse13/extra_checks.py, mse13/plot_summary.py, mse13/write_report.py.
6. /workspace/mr02/work/venv/bin/pytest -q tests/test_tier3_exact_and_ring.py

The reported 1-1/2 in flow was run for 600 iterations and continued to 1800. A fresh run of run_rings.py uses a maximum of 1200 iterations for each case.

---

**Sign-off:** Laser (Tyler Lazar) ______________________    Date: ______________    Status: **PENDING**. All results in this section are PREDICTED.
