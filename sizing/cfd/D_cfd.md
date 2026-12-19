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
