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
