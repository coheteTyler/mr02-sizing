# D_phase1_trade: MR-02 Phase 1 exit trade, open exit vs bolt-on choke plates

**Status:** PREDICTED. No MR-02 hot-fire or cold-flow data backs these numbers. Every derivation below waits for Laser's sign-off (checklist in section 10).
**Code:** `model.py`, results in `results.json`, plot `phase1_trade.png`, tests `test_phase1_trade.py` (19 passed).
**Scope:** MR-02 is Laser's diesel/GOX gas generator. This compares Phase 1 exit hardware only. No hardware is bought, flowed, or fired by this work.

Baseline: 0.100 kg/s total (0.0780 diesel, 0.0220 GOX, O/F = 0.2821), chamber 18 in (457.2 mm) of NPS 1-1/4 Sch 80S, ID 1.278 in (32.461 mm). Injector panel c: 4 x 1/16 in (1.588 mm) diesel like-doublets, Cd 0.738; 2 x 5/32 in (3.969 mm) GOX, Cd 0.75. Turbulence ring R2: central 15/16 in (23.812 mm) hole in 3/16 in (4.762 mm) plate. Ambient 1.01325 bar.

---

## 1. Gas model and the meaning of eta_c*

Equilibrium products come from `thermo/diesel_gox.py` (Cantera, DieselTyp card, condensed carbon carried). Properties vary with Pc: at 1.2 bar, T0 = 971 K, gamma_fr = 1.192, c*_fr = 1039 m/s; at 5 bar, T0 = 1048 K, gamma_fr = 1.180, c*_fr = 1060 m/s. The code tabulates equilibrium from 0.95 to 8 bar on a 0.1 bar grid and interpolates with a cubic spline (checked against direct Cantera to < 5e-5 relative).

**Definition.** c* = sqrt(R T0) / Gamma(gamma), Gamma = sqrt(gamma) [2/(gamma+1)]^((gamma+1)/(2(gamma-1))).

**eta_c*.** Real c* is lower than equilibrium c* when combustion is incomplete. We set c*_eff = eta_c* c*_fr and keep gamma. Because c* is proportional to sqrt(R T0), this is the same as replacing R T0 by eta_c*^2 R T0 in every isentropic relation. Then the sonic mass flux Pc / c* scales correctly for both choked and unchoked exits.

*Assumptions:* frozen composition through the exit; soot travels with the gas (no slip); adiabatic. *Validity:* eta_c* = 0.90 is an assumption carried from `D_throat.md`, not a measurement. eta_c* = 1.00 is the ideal bound.

## 2. Exit flow: choked plate or unchoked open pipe

### 2.1 Isentropic mass flux

**Claim.** A gas expanding isentropically from stagnation (P0, T0) to exit static pressure Pe has mass flux

G = P0 sqrt{ 2 gamma / [(gamma - 1) R T0] [ r^(2/gamma) - r^((gamma+1)/gamma) ] }, r = Pe/P0.

**Proof.**
1. Energy, adiabatic, no shaft work: h0 = h + u^2/2, so u = sqrt(2 cp (T0 - Te)). With cp = gamma R/(gamma - 1) and Te/T0 = r^((gamma-1)/gamma): u^2 = 2 gamma R T0/(gamma-1) [1 - r^((gamma-1)/gamma)].
2. Exit density: rho_e = Pe/(R Te) = P0 r / (R T0 r^((gamma-1)/gamma)) = P0/(R T0) r^(1/gamma).
3. G = rho_e u. Squaring and multiplying gives G^2 = P0^2 * 2 gamma /[(gamma-1) R T0] * [r^(2/gamma) - r^((gamma+1)/gamma)]. Take the positive root.

*Assumptions:* isentropic (reversible, adiabatic), ideal gas with constant gamma, uniform exit state. *Validity:* Pe <= P0.

### 2.2 Sonic limit

**Claim.** G is maximum at r = r* = [2/(gamma+1)]^(gamma/(gamma-1)), where M = 1, and lowering Pe below r* P0 does not raise G.

**Proof.** d/dr [r^(2/gamma) - r^((gamma+1)/gamma)] = (2/gamma) r^(2/gamma - 1) - ((gamma+1)/gamma) r^(1/gamma). Set to zero: r^((gamma-1)/gamma) = 2/(gamma+1), so r = [2/(gamma+1)]^(gamma/(gamma-1)). At that r, u = sqrt(gamma R Te) from step 1, i.e. M = 1. For r < r* the exit cannot go below r* P0 without a diverging section, so the throat stays at r*.

### 2.3 Discharge coefficient

Real flow through an opening is mdot = Cd A G_ideal. Cd accounts for contraction of the stream (vena contracta) and losses.
- Flat sharp plate: Cd = 0.85 (task value).
- Contoured insert: Cd = 0.97 (`D_throat.md`).
- Sharp thin-edged orifice sensitivity: Cd = 0.61 (vena contracta coefficient of a sharp edge; same value hardware uses in `chamber-spec.md` Q3).
- Open pipe end: Cd = 1.00, because the exit plane is the full bore and nothing contracts the stream downstream.

### 2.4 Chamber pressure for a given exit

**Procedure (proof of the branch choice).**
1. Try the unchoked branch: Pe = P_amb. Solve mdot = Cd A_e G(P0, P_amb) for P0.
2. If P_amb/P0 > r*, the exit is subsonic and step 1 is the solution. M_exit = sqrt{ 2/(gamma-1) [(P0/P_amb)^((gamma-1)/gamma) - 1] } < 1.
3. If P_amb/P0 <= r*, the exit is sonic. Then mdot = Cd A_e P0 / c*_eff, so **P0 = mdot c*_eff / (Cd A_e)**, and exit static = r* P0 >= P_amb (underexpanded).
4. Iterate because c* and gamma depend on P0 (section 1).

At the boundary P_amb/P0 = r*, both branches give the same mdot, so the solution is continuous.

**Open-exit choking test.** The open pipe exit is sonic only if its mass flux reaches the sonic flux evaluated with exit static = ambient:
G*_amb = P_amb/(R T*) sqrt(gamma R T*), T* = 2 T0/(gamma+1).
At 0.100 kg/s, G = 120.8 kg/m2/s in the Sch 80S bore, against G*_amb of about 168 kg/m2/s. So the open exit is **unchoked**, M_exit = 0.65 (eta 0.90) to 0.72 (eta 1.00). The Fanno solution puts the sonic onset at **0.158 kg/s** (Sch 80S, eta 0.90).

### 2.5 Face static vs stagnation, and friction in the open pipe

The injector discharges into the **static** pressure at the face. With a choked plate the chamber Mach number is 0.09 to 0.38, so static is within about 1 to 8% of stagnation. With the open exit the chamber Mach number is 0.65 to 0.75, and static and stagnation differ by about 20%.

**Frictionless constant-area limit.** Isentropic flow in a constant-area duct keeps M constant, so face static = exit static = P_amb = 1.013 bar. The stagnation pressure is P_amb [1 + (gamma-1)/2 M^2]^(gamma/(gamma-1)) = 1.30 to 1.40 bar. This limit ignores the acceleration from the injector face.

**Fanno model (used for open-exit face pressure).** Adiabatic flow with wall friction in a constant-area duct. The Fanno parameter from M to the sonic point is

4 f L*/D = (1 - M^2)/(gamma M^2) + (gamma+1)/(2 gamma) ln[ (gamma+1) M^2 / (2 + (gamma-1) M^2) ].

Between inlet M1 and exit M2: f_D L/D = F(M1) - F(M2), with f_D the Darcy friction factor (4 f_Fanning = f_Darcy). Friction drives subsonic flow toward M = 1, so M1 < M2 and face static > exit static. Same convention as hardware `calc/p1b/open_exit_b.py`.

*Assumptions:* adiabatic wall, fully developed friction, Darcy f from Haaland with roughness 0.046 mm (hardware assumption), combustion complete before the face (equilibrium gas from the face on). *Validity:* subsonic throughout unless the exit chokes.

**Where "~1.24 bar" comes from.** Treating the open pipe as a sonic throat, Pc = mdot c*/A_pipe, gives 1.255 bar (Sch 80S, eta 1, Cd 1). That formula assumes a sonic exit, which the flux check in 2.4 rules out. The Fanno face static for the 18 in Sch 80S pipe is **1.145 bar (eta 0.90)** to **1.192 bar (eta 1.00)**; face stagnation is 1.390 to 1.486 bar. Hardware's Fanno check (`chamber-spec.md` Q2, open item S-Q21) reaches face static 1.249 bar only for a 0.60 m pipe. So the open exit at 0.100 kg/s is unchoked, and the face static pressure is about 1.15 to 1.19 bar, not a choked 1.24 bar.

## 3. Injector coupling

**Diesel (incompressible Bernoulli).** mdot_f = Cd_f A_f sqrt(2 rho_f dP_f), so dP_f = [mdot_f/(Cd_f A_f)]^2 / (2 rho_f). dP_f does not depend on Pc, so stiffness dP_f/Pc rises as Pc falls. Result: dP_f = 1.052 bar at every exit.

**GOX (compressible orifice).** mdot_o = Cd_o A_o G(P0_o, Pc) with G from 2.1, capped at the sonic value. Solve for P0_o. Choked when Pc/P0_o <= r*(gamma_GOX = 1.395) = 0.528.

**GOX choke threshold.** At fixed 0.0220 kg/s the 2 x 5/32 in (3.969 mm) GOX orifices choke when the chamber back pressure falls below **2.532 bar**. Below that, P0_GOX stays at 4.785 bar whatever Pc is.

**Momentum ratios.** J = (rho u^2)_GOX / (rho u^2)_diesel at the exit planes (D_injector.md section 3). VR = u_GOX / u_diesel. We_g = rho_GOX (u_GOX - u_diesel)^2 d_diesel / sigma, sigma = 0.0279 N/m.

## 4. Residence time, L*, droplet evaporation

**Residence.** tau_res = (mass of gas in chamber)/mdot = A_c integral rho dz / mdot. Plates: rho nearly uniform, tau = rho_c V_c/mdot. Open pipe: rho falls along the pipe, so use the mean of face and exit density (same as hardware).

**L*.** L* = V_c / A_exit,geometric.

**Evaporation (Godsave-Spalding d^2 law, `chamber/chamber.py`).** t_evap = d0^2 / K, K = 8 k_g/(rho_l cp_g) ln(1 + B_T) (1 + 0.3 Re_d^(1/2) Pr^(1/3)). The largest droplet that fully evaporates in tau_res is d = sqrt(K tau_res).

Drop-size brackets from `injector/FINAL.md` panel c: SP-8089 eq. (4) doublet alone 616 um (indicative, no GOX shear); Lefebvre eq. (10) with GOX shear 5.9 um (extrapolated far outside its fitted range). Neither is validated.

## 5. Turbulence ring R2

**Incompressible.** dP = K (1/2 rho u_c^2), K from Idelchik (`turbulence_gen/model.py`). In the 1.25 in bore K = 1.465 (matches `turbulence_gen/results.json`). In the Sch 80S bore 1.278 in (32.461 mm), beta = A_h/A_c = 0.538 and K = 1.718. Valid only for hole Mach < 0.3.

**Why dP/Pc grows at low Pc.** rho ~ Pc, u_c = mdot/(rho A_c) ~ 1/Pc, so q = rho u_c^2/2 ~ 1/Pc and dP ~ 1/Pc. Then dP/Pc ~ 1/Pc^2 until compressibility takes over.

**Compressible ring.** Treat the hole as an orifice with Cd_ring discharging to the downstream static pressure, using 2.4. Bracket Cd_ring = 0.61 (sharp thin edge) to 0.80 (thick or rounded edge), from hardware `chamber-spec.md` Q3. If the ring chokes, P_up = mdot c*_eff/(Cd_ring A_h), independent of downstream pressure, and **the ring, not the exit, sets the injector-face pressure**.

*Assumption:* the ring discharges to the downstream static pressure; pressure recovery downstream of the vena contracta is not credited separately. Ring position for residence: 3 in (76.2 mm) from the face (ASSUMED, `D_chamber.md` section 5).

## 6. Igniter

Torch: propane/GOX, 5/64 in (1.984 mm) throat, design Pc,ign = 6.51 bar at 1 atm back pressure. `igniter/model.py::solve_with_back_pressure` gives torch Pc and flow at each main-chamber back pressure. Torch throat is choked when Pc,ign/Pc >= r*(gamma_ign). Plume momentum = mdot_ign u_e + (Pe - Pc) A_t, compared with the diesel jet momentum mdot_f u_f.

If the main chamber back pressure approaches the propane feed (8.00 bar), forward torch flow stops. That happens for the 5/8 in plate if its Cd is 0.61.

## 7. Transients

**Fill time.** Isothermal chamber: m = P V/(R T0). tau_c = [V/(R T0)] / (d mdot_out/d P0). For a choked exit mdot_out = Cd A P0/c*, so tau_c = V c*_eff/(Cd A R T0). For an unchoked exit the derivative is taken numerically on the unchoked flux.

**Hard-start bound** (from `D_transients.md` 2.1): dP = (gamma - 1) eta_mix min(m_pool, m_O2,avail/3.42) LHV / V_c, eta_mix = 0.50 ASSUMED, LHV 43.2 MJ/kg. m_O2,avail = P_init V_c/(R_GOX 293 K) + 0.0220 x 0.050. Pools: GOX-lead 75 ms 0.39 g, diesel-lead 75 ms 10.34 g (`transients/results.json`). This is a constant-volume bound; it assumes burning is faster than venting. With open-exit tau_c about 0.6 ms that assumption is weaker, so the bound is conservative there.

## 8. Results (PREDICTED)

### 8.1 Exit state, pressures, residence

| Exit | eta_c* | Cd,exit | Exit state | Pc stagnation (bar) | Face static, bare (bar) | Face stagnation, Fanno (bar) | M exit | tau_res bare (ms) | tau_res with R2 (ms) | L* (m) | Face static with R2 (bar) | R2 choked? (Cd 0.61 / 0.80) |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 5/8 in (15.875 mm) plate | 0.90 | 0.85 | choked | 5.678 | 5.629 | - | 1.000 | 4.56 | 4.57 | 1.91 | 5.713 | no / no |
| 5/8 in (15.875 mm) plate | 0.90 | 0.97 | choked | 4.967 | 4.910 | - | 1.000 | 3.99 | 4.00 | 1.91 | 5.007 | no / no |
| 5/8 in (15.875 mm) plate | 1.00 | 0.85 | choked | 6.318 | 6.263 | - | 1.000 | 5.06 | 5.07 | 1.91 | 6.357 | no / no |
| 5/8 in (15.875 mm) plate | 1.00 | 0.97 | choked | 5.526 | 5.464 | - | 1.000 | 4.43 | 4.44 | 1.91 | 5.571 | no / no |
| 5/8 in (15.875 mm) plate | 0.90 | 0.61 | choked | 7.947 | 7.911 | - | 1.000 | 6.36 | 6.37 | 1.91 | 7.972 | no / no |
| 3/4 in (19.050 mm) plate | 0.90 | 0.85 | choked | 3.923 | 3.852 | - | 1.000 | 3.15 | 3.20 | 1.33 | 4.247 | no / no |
| 3/4 in (19.050 mm) plate | 0.90 | 0.97 | choked | 3.432 | 3.350 | - | 1.000 | 2.75 | 2.81 | 1.33 | 3.807 | no / no |
| 3/4 in (19.050 mm) plate | 1.00 | 0.85 | choked | 4.366 | 4.286 | - | 1.000 | 3.50 | 3.55 | 1.33 | 4.726 | no / no |
| 3/4 in (19.050 mm) plate | 1.00 | 0.97 | choked | 3.819 | 3.727 | - | 1.000 | 3.05 | 3.12 | 1.33 | 4.236 | no / no |
| 3/4 in (19.050 mm) plate | 0.90 | 0.61 | choked | 5.492 | 5.441 | - | 1.000 | 4.41 | 4.42 | 1.33 | 5.528 | no / no |
| 7/8 in (22.225 mm) plate | 0.90 | 0.85 | choked | 2.870 | 2.771 | - | 1.000 | 2.29 | 2.36 | 0.98 | 3.331 | no / no |
| 7/8 in (22.225 mm) plate | 0.90 | 0.97 | choked | 2.510 | 2.396 | - | 1.000 | 1.99 | 2.07 | 0.98 | 3.053 | no / no |
| 7/8 in (22.225 mm) plate | 1.00 | 0.85 | choked | 3.194 | 3.083 | - | 1.000 | 2.54 | 2.62 | 0.98 | 3.706 | no / no |
| 7/8 in (22.225 mm) plate | 1.00 | 0.97 | choked | 2.794 | 2.666 | - | 1.000 | 2.21 | 2.30 | 0.98 | 3.397 | no / no |
| 7/8 in (22.225 mm) plate | 0.90 | 0.61 | choked | 4.018 | 3.948 | - | 1.000 | 3.23 | 3.28 | 0.98 | 4.334 | no / no |
| 1 in (25.400 mm) plate | 0.90 | 0.85 | choked | 2.189 | 2.055 | - | 1.000 | 1.71 | 1.82 | 0.75 | 2.838 | no / no |
| 1 in (25.400 mm) plate | 0.90 | 0.97 | choked | 1.915 | 1.758 | - | 1.000 | 1.48 | 1.60 | 0.75 | 2.701 | yes / no |
| 1 in (25.400 mm) plate | 1.00 | 0.85 | choked | 2.436 | 2.287 | - | 1.000 | 1.90 | 2.02 | 0.75 | 3.158 | no / no |
| 1 in (25.400 mm) plate | 1.00 | 0.97 | choked | 2.131 | 1.956 | - | 1.000 | 1.64 | 1.78 | 0.75 | 3.006 | yes / no |
| 1 in (25.400 mm) plate | 0.90 | 0.61 | choked | 3.065 | 2.972 | - | 1.000 | 2.45 | 2.52 | 0.75 | 3.492 | no / no |
| 1-1/4 in (31.750 mm) open | 0.90 | 1.00 | unchoked | 1.324 | 1.166 | 1.430 | 0.676 | 0.91 | 1.11 | 0.46 | 2.654 | yes / yes |
| 1-1/4 in (31.750 mm) open | 1.00 | 1.00 | unchoked | 1.403 | 1.222 | 1.536 | 0.748 | 0.94 | 1.17 | 0.46 | 2.953 | yes / yes |
| 1.278 in (32.461 mm) Sch 80S open | 0.90 | 1.00 | unchoked | 1.295 | 1.145 | 1.390 | 0.647 | 0.94 | 1.15 | 0.46 | 2.654 | yes / yes |
| 1.278 in (32.461 mm) Sch 80S open | 1.00 | 1.00 | unchoked | 1.367 | 1.192 | 1.486 | 0.717 | 0.96 | 1.21 | 0.46 | 2.953 | yes / yes |
Notes on 8.1:
- "Face static with R2" is the incompressible sum when ring hole M < 0.3, otherwise the compressible ring result at Cd_ring 0.80.
- Open-exit rows: face static is the Fanno value. The frictionless stagnation Pc0 is listed for reference.

### 8.2 Injector coupling

| Exit | eta_c* | Cd,exit | Injector back pressure bare / with R2 (bar) | Diesel dP/Pc bare / with R2 (%) | GOX P0 bare (bar) | GOX exit M bare / with R2 | GOX choked bare / with R2 | GOX dP/Pc bare / with R2 (%) | J bare / with R2 | VR bare | We_g bare |
|---|---:|---:|---|---|---:|---|---|---|---|---:|---:|
| 5/8 in (15.875 mm) plate | 0.90 | 0.85 | 5.629 / 5.713 | 18.7 / 18.4 | 6.592 | 0.481 / 0.475 | no / no | 17.1 / 16.6 | 0.86 / 0.85 | 9.7 | 8333 |
| 5/8 in (15.875 mm) plate | 0.90 | 0.97 | 4.910 / 5.007 | 21.4 / 21.0 | 6.019 | 0.548 / 0.538 | no / no | 22.6 / 21.7 | 0.98 / 0.96 | 11.0 | 9682 |
| 5/8 in (15.875 mm) plate | 1.00 | 0.85 | 6.263 / 6.357 | 16.8 / 16.6 | 7.127 | 0.434 / 0.428 | no / no | 13.8 / 13.4 | 0.78 / 0.77 | 8.8 | 7372 |
| 5/8 in (15.875 mm) plate | 1.00 | 0.97 | 5.464 / 5.571 | 19.3 / 18.9 | 6.457 | 0.495 / 0.486 | no / no | 18.2 / 17.5 | 0.89 / 0.87 | 10.0 | 8615 |
| 5/8 in (15.875 mm) plate | 0.90 | 0.61 | 7.911 / 7.972 | 13.3 / 13.2 | 8.592 | 0.346 / 0.344 | no / no | 8.6 / 8.5 | 0.63 / 0.62 | 7.1 | 5546 |
| 3/4 in (19.050 mm) plate | 0.90 | 0.85 | 3.852 / 4.247 | 27.3 / 24.8 | 5.281 | 0.688 / 0.628 | no / no | 37.1 / 30.4 | 1.21 / 1.11 | 13.6 | 12416 |
| 3/4 in (19.050 mm) plate | 0.90 | 0.97 | 3.350 / 3.807 | 31.4 / 27.6 | 5.007 | 0.781 / 0.695 | no / no | 49.5 / 38.0 | 1.36 / 1.22 | 15.3 | 14174 |
| 3/4 in (19.050 mm) plate | 1.00 | 0.85 | 4.286 / 4.726 | 24.5 / 22.3 | 5.563 | 0.623 / 0.568 | no / no | 29.8 / 24.4 | 1.10 / 1.01 | 12.4 | 11161 |
| 3/4 in (19.050 mm) plate | 1.00 | 0.97 | 3.727 / 4.236 | 28.2 / 24.8 | 5.206 | 0.709 / 0.630 | no / no | 39.7 / 30.5 | 1.24 / 1.11 | 14.0 | 12819 |
| 3/4 in (19.050 mm) plate | 0.90 | 0.61 | 5.441 / 5.528 | 19.3 / 19.0 | 6.438 | 0.497 / 0.490 | no / no | 18.3 / 17.8 | 0.89 / 0.88 | 10.0 | 8655 |
| 7/8 in (22.225 mm) plate | 0.90 | 0.85 | 2.771 / 3.331 | 38.0 / 31.6 | 4.808 | 0.925 / 0.785 | no / no | 73.5 / 50.1 | 1.57 / 1.36 | 17.7 | 16743 |
| 7/8 in (22.225 mm) plate | 0.90 | 0.97 | 2.396 / 3.053 | 43.9 / 34.5 | 4.785 | 1.000 / 0.849 | yes / no | 99.7 / 60.0 | 1.68 / 1.46 | 18.9 | 18025 |
| 7/8 in (22.225 mm) plate | 1.00 | 0.85 | 3.083 / 3.706 | 34.1 / 28.4 | 4.896 | 0.842 / 0.713 | no / no | 58.8 / 40.1 | 1.45 / 1.25 | 16.3 | 15272 |
| 7/8 in (22.225 mm) plate | 1.00 | 0.97 | 2.666 / 3.397 | 39.5 / 31.0 | 4.792 | 0.956 / 0.771 | no / no | 79.8 / 48.1 | 1.62 / 1.34 | 18.2 | 17288 |
| 7/8 in (22.225 mm) plate | 0.90 | 0.61 | 3.948 / 4.334 | 26.6 / 24.3 | 5.340 | 0.672 / 0.617 | no / no | 35.3 / 29.1 | 1.18 / 1.09 | 13.3 | 12119 |
| 1 in (25.400 mm) plate | 0.90 | 0.85 | 2.055 / 2.838 | 51.2 / 37.1 | 4.785 | 1.000 / 0.906 | yes / no | 132.8 / 69.9 | 1.68 / 1.54 | 18.9 | 18025 |
| 1 in (25.400 mm) plate | 0.90 | 0.97 | 1.758 / 2.701 | 59.9 / 39.0 | 4.785 | 1.000 / 0.946 | yes / no | 172.2 / 77.6 | 1.68 / 1.60 | 18.9 | 18025 |
| 1 in (25.400 mm) plate | 1.00 | 0.85 | 2.287 / 3.158 | 46.0 / 33.3 | 4.785 | 1.000 / 0.824 | yes / no | 109.2 / 55.9 | 1.68 / 1.42 | 18.9 | 18025 |
| 1 in (25.400 mm) plate | 1.00 | 0.97 | 1.956 / 3.006 | 53.8 / 35.0 | 4.785 | 1.000 / 0.861 | yes / no | 144.6 / 62.0 | 1.68 / 1.48 | 18.9 | 18025 |
| 1 in (25.400 mm) plate | 0.90 | 0.61 | 2.972 / 3.492 | 35.4 / 30.1 | 4.859 | 0.869 / 0.752 | no / no | 63.5 / 45.4 | 1.49 / 1.31 | 16.8 | 15771 |
| 1-1/4 in (31.750 mm) open | 0.90 | 1.00 | 1.166 / 2.654 | 90.2 / 39.6 | 4.785 | 1.000 / 0.960 | yes / no | 310.3 / 80.5 | 1.68 / 1.62 | 18.9 | 18025 |
| 1-1/4 in (31.750 mm) open | 1.00 | 1.00 | 1.222 / 2.953 | 86.1 / 35.6 | 4.785 | 1.000 / 0.874 | yes / no | 291.5 / 64.3 | 1.68 / 1.50 | 18.9 | 18025 |
| 1.278 in (32.461 mm) Sch 80S open | 0.90 | 1.00 | 1.145 / 2.654 | 91.9 / 39.6 | 4.785 | 1.000 / 0.960 | yes / no | 317.8 / 80.5 | 1.68 / 1.62 | 18.9 | 18025 |
| 1.278 in (32.461 mm) Sch 80S open | 1.00 | 1.00 | 1.192 / 2.953 | 88.2 / 35.6 | 4.785 | 1.000 / 0.874 | yes / no | 301.3 / 64.3 | 1.68 / 1.50 | 18.9 | 18025 |

GOX choke threshold: **2.532 bar** chamber back pressure. Bare (no ring), the GOX is choked for the 1 in (25.400 mm) plate at Cd 0.97 (face 1.76 to 1.96 bar), for the 7/8 in plate at eta 0.90, Cd 0.97 (2.396 bar), and for both open exits. With the R2 ring installed, the injector back pressure is above 2.53 bar in every case (lowest 2.654 bar, open exit, eta 0.90, Cd_ring 0.80), so the GOX is unchoked everywhere, though at M 0.96 for that open-exit case.

### 8.3 Residence, evaporation, ring, igniter, transients

| Exit | eta_c* | Cd,exit | Pc,ign bare (bar) | Pc,ign/Pc bare | Torch throat choked | Plume / diesel-jet momentum | Pc,ign/Pc with R2 | R2 hole M (incompressible) | R2 dP/Pc incompressible (%) | d_evap in tau_res (um) | tau_res/t_evap 50 um | tau_c fill (ms) | Hard-start bound GOX-lead / diesel-lead (bar) | Ignition confirm Pc>=2 bar bare / with R2 |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| 5/8 in (15.875 mm) plate | 0.90 | 0.85 | 7.20 | 1.28 | no | 0.77 | 1.27 | 0.23 | 1.5 | 91 | 2.75 | 5.75 | 45.3 / 121.7 | yes / yes |
| 5/8 in (15.875 mm) plate | 0.90 | 0.97 | 6.86 | 1.40 | no | 0.93 | 1.38 | 0.26 | 2.0 | 83 | 2.31 | 5.04 | 44.9 / 111.1 | yes / yes |
| 5/8 in (15.875 mm) plate | 1.00 | 0.85 | 7.49 | 1.20 | no | 0.62 | 1.19 | 0.23 | 1.5 | 97 | 3.16 | 5.17 | 45.8 / 130.9 | yes / yes |
| 5/8 in (15.875 mm) plate | 1.00 | 0.97 | 7.12 | 1.30 | no | 0.81 | 1.29 | 0.26 | 2.0 | 89 | 2.65 | 4.53 | 45.2 / 119.2 | yes / yes |
| 5/8 in (15.875 mm) plate | 0.90 | 0.61 | 8.00 | 1.01 | no | 0.05 | n/a | 0.16 | 0.8 | 114 | 4.26 | 7.99 | 46.9 / 155.0 | yes / yes |
| 3/4 in (19.050 mm) plate | 0.90 | 0.85 | 6.53 | 1.70 | no | 1.17 | 1.56 | 0.33 | 3.2 | 72 | 1.74 | 4.00 | 44.3 / 95.3 | yes / yes |
| 3/4 in (19.050 mm) plate | 0.90 | 0.97 | 6.51 | 1.94 | yes | 1.30 | 1.71 | 0.38 | 4.2 | 66 | 1.47 | 3.51 | 44.1 / 87.8 | yes / yes |
| 3/4 in (19.050 mm) plate | 1.00 | 0.85 | 6.63 | 1.55 | no | 1.07 | 1.44 | 0.33 | 3.2 | 77 | 1.99 | 3.60 | 44.6 / 101.8 | yes / yes |
| 3/4 in (19.050 mm) plate | 1.00 | 0.97 | 6.52 | 1.75 | no | 1.21 | 1.56 | 0.38 | 4.2 | 71 | 1.69 | 3.16 | 44.3 / 93.5 | yes / yes |
| 3/4 in (19.050 mm) plate | 0.90 | 0.61 | 7.11 | 1.31 | no | 0.81 | 1.29 | 0.23 | 1.6 | 89 | 2.64 | 5.56 | 45.2 / 118.9 | yes / yes |
| 7/8 in (22.225 mm) plate | 0.90 | 0.85 | 6.51 | 2.35 | yes | 1.44 | 1.95 | 0.45 | 6.1 | 59 | 1.18 | 2.95 | 43.9 / 79.1 | yes / yes |
| 7/8 in (22.225 mm) plate | 0.90 | 0.97 | 6.51 | 2.72 | yes | 1.54 | 2.13 | 0.52 | 8.1 | 54 | 1.00 | 2.59 | 43.8 / 73.5 | yes / yes |
| 7/8 in (22.225 mm) plate | 1.00 | 0.85 | 6.51 | 2.11 | yes | 1.37 | 1.76 | 0.45 | 6.1 | 63 | 1.35 | 2.65 | 44.0 / 83.8 | yes / yes |
| 7/8 in (22.225 mm) plate | 1.00 | 0.97 | 6.51 | 2.44 | yes | 1.47 | 1.92 | 0.52 | 8.1 | 58 | 1.14 | 2.33 | 43.8 / 77.5 | yes / yes |
| 7/8 in (22.225 mm) plate | 0.90 | 0.61 | 6.55 | 1.66 | no | 1.15 | 1.53 | 0.32 | 3.0 | 73 | 1.79 | 4.10 | 44.4 / 96.8 | yes / yes |
| 1 in (25.400 mm) plate | 0.90 | 0.85 | 6.51 | 3.17 | yes | 1.62 | 2.29 | 0.60 | 10.9 | 50 | 0.85 | 2.26 | 43.7 / 68.3 | yes / yes |
| 1 in (25.400 mm) plate | 0.90 | 0.97 | 6.51 | 3.70 | yes | 1.69 | 2.41 | 0.70 | 14.8 | 46 | 0.72 | 1.99 | 43.7 / 63.8 | NO / yes |
| 1 in (25.400 mm) plate | 1.00 | 0.85 | 6.51 | 2.85 | yes | 1.56 | 2.06 | 0.60 | 10.9 | 53 | 0.97 | 2.04 | 43.7 / 71.8 | yes / yes |
| 1 in (25.400 mm) plate | 1.00 | 0.97 | 6.51 | 3.33 | yes | 1.64 | 2.17 | 0.70 | 14.8 | 49 | 0.82 | 1.79 | 43.7 / 66.7 | NO / yes |
| 1 in (25.400 mm) plate | 0.90 | 0.61 | 6.51 | 2.19 | yes | 1.40 | 1.86 | 0.42 | 5.3 | 61 | 1.28 | 3.15 | 44.0 / 82.2 | yes / yes |
| 1-1/4 in (31.750 mm) open | 0.90 | 1.00 | 6.51 | 5.58 | yes | 1.84 | 2.45 | 1.15 | 37.6 | 36 | 0.44 | 0.66 | 45.7 / 56.4 | NO / yes |
| 1-1/4 in (31.750 mm) open | 1.00 | 1.00 | 6.51 | 5.33 | yes | 1.82 | 2.20 | 1.09 | 34.2 | 37 | 0.47 | 0.68 | 45.6 / 57.2 | NO / yes |
| 1.278 in (32.461 mm) Sch 80S open | 0.90 | 1.00 | 6.51 | 5.68 | yes | 1.84 | 2.45 | 1.17 | 41.8 | 36 | 0.45 | 0.62 | 43.8 / 54.5 | NO / yes |
| 1.278 in (32.461 mm) Sch 80S open | 1.00 | 1.00 | 6.51 | 5.46 | yes | 1.83 | 2.20 | 1.12 | 38.5 | 37 | 0.48 | 0.64 | 43.7 / 55.2 | NO / yes |

### 8.4 Throttled Phase 1 open exit (bare pipe, no ring)

Flow that holds the Fanno face static pressure at 1.05 or 1.10 bar, same O/F:

| Bore | Target face static (bar) | eta_c* | mdot (kg/s) | diesel / GOX (kg/s) | M exit | tau_res (ms) | GOX choked | Diesel dP/Pc (%) |
|---|---:|---:|---:|---|---:|---:|---|---:|
| 1.278 in | 1.05 | 0.90 | 0.0596 | 0.0465 / 0.0131 | 0.390 | 1.47 | yes | 36 |
| 1.278 in | 1.05 | 1.00 | 0.0534 | 0.0417 / 0.0118 | 0.389 | 1.64 | yes | 29 |
| 1.278 in | 1.10 | 0.90 | 0.0855 | 0.0667 / 0.0188 | 0.556 | 1.07 | yes | 70 |
| 1.278 in | 1.10 | 1.00 | 0.0768 | 0.0599 / 0.0169 | 0.555 | 1.19 | yes | 56 |
| 1.25 in | 1.05 | 0.90 | 0.0564 | 0.0440 / 0.0124 | 0.386 | 1.49 | yes | 32 |
| 1.25 in | 1.05 | 1.00 | 0.0505 | 0.0394 / 0.0111 | 0.384 | 1.66 | yes | 26 |
| 1.25 in | 1.10 | 0.90 | 0.0810 | 0.0632 / 0.0178 | 0.551 | 1.08 | yes | 63 |
| 1.25 in | 1.10 | 1.00 | 0.0727 | 0.0567 / 0.0160 | 0.549 | 1.20 | yes | 51 |

Throttling the bare open exit to 1.05 to 1.10 bar needs 0.051 to 0.086 kg/s. Residence stays 1.1 to 1.7 ms, and the GOX stays choked. Diesel dP falls with mdot^2, so diesel stiffness drops to 26 to 70%. If the R2 ring is installed, it chokes and sets the face pressure, so this throttled bare-pipe point does not apply with the ring.

## 9. Findings and recommendation

**Showstoppers for a bare open exit at 0.100 kg/s (PREDICTED):**
1. Residence 0.91 to 0.96 ms. Only droplets up to about 36 um evaporate in that time; a 50 um droplet gets tau/t_evap = 0.45. Raw diesel blow-through is likely unless the spray is very fine.
2. GOX orifices are choked (face 1.15 to 1.22 bar < 2.53 bar), and diesel stiffness dP/Pc is 88 to 92%, far above the SP-8089 15 to 25% band. Feed pressures are low, but the injector operates far from its design regime.
3. The ignition-confirm threshold Pc >= 2.0 bar (`D_transients.md` controls handoff) cannot be reached.
4. With the R2 ring installed, the ring hole Mach is about 1.1 to 1.2 in the incompressible estimate, and the compressible model says the ring chokes for Cd_ring 0.61 and 0.80. The ring then sets face pressure at 2.65 bar (Cd 0.80) to 3.49 bar (Cd 0.61). The open exit stops being an open-exit test point. Hardware flagged this in `chamber-spec.md` Q3.

**Choke plates:**
- 5/8 in (15.875 mm): choked, face static 4.91 bar (eta 0.90, Cd 0.97) to 6.26 bar (eta 1.00, Cd 0.85). Matches the 5 bar design point. Residence 3.99 to 5.06 ms. GOX unchoked. Diesel stiffness 17 to 21%. Ring unchoked, hole M < 0.3. If the flat plate behaves like a sharp thin orifice (Cd 0.61), face static rises to 7.91 bar and the torch barely flows (Pc,ign/Pc = 1.01).
- 3/4 in (19.050 mm): choked, face static 3.35 to 4.29 bar. Residence 2.75 to 3.50 ms. GOX unchoked. Diesel stiffness 25 to 31%. Lower pressure and lower residence than 5/8.
- 7/8 in (22.225 mm): face static 2.40 to 3.08 bar, near the GOX choke threshold. Residence about 2.0 to 2.5 ms.
- 1 in (25.400 mm): face static 1.76 to 2.29 bar. GOX choked when bare. Residence 1.5 to 1.9 ms. Ignition confirm fails for Cd 0.97.

**Recommendation (PREDICTED, for Laser's decision):** For Phase 1 hot fire, use a bolt-on flat **5/8 in (15.875 mm)** choke plate, not the open exit. It puts the chamber at the 5 bar design point the injector, feed, igniter and ring were sized for, gives 4 to 5 ms residence, keeps GOX unchoked, and lets the existing 2.0 bar ignition-confirm check work. Measure the plate Cd with a cold flow before hot fire, because Cd 0.61 would push Pc to about 7.9 bar and starve the torch. The **3/4 in (19.050 mm)** plate is the fallback if Laser wants a lower-pressure first fire (3.4 to 4.3 bar), at the cost of 2.8 to 3.5 ms residence. Keep the open exit only as a cold-flow or low-flow check, and only without the R2 ring, or accept that the ring sets Pc.

Plate thickness, bolting and flange loads belong to Hardware & Test. Feed pressures and sensor ranges for Controls follow from the face pressures above: diesel manifold = face pressure + 1.052 bar (bare) at design flow.

## 10. Sign-off checklist for Laser

- [ ] Section 1: eta_c* applied as R T0 -> eta^2 R T0 for unchoked as well as choked exits.
- [ ] Section 2.4: branch choice between unchoked (Pe = P_amb) and choked (P0 = mdot c*/(Cd A)).
- [ ] Section 2.5: open exit is unchoked; face static 1.145 to 1.192 bar (Fanno, 18 in Sch 80S); the 1.24 bar figure is the sonic-throat formula and does not apply.
- [ ] Section 2.3: Cd 0.85 flat plate, 0.97 contoured, 0.61 sharp-thin sensitivity, 1.00 open pipe end.
- [ ] Section 3: GOX choke threshold 2.532 bar for 2 x 5/32 in (3.969 mm).
- [ ] Section 5: compressible ring model and Cd_ring bracket 0.61 to 0.80; ring chokes at open exit.
- [ ] Section 7: fill-time definition and constant-volume hard-start bound.
- [ ] Section 9: recommendation of the 5/8 in (15.875 mm) flat choke plate for Phase 1.
