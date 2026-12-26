# D_uncertainty: MR-02 Monte-Carlo uncertainty and sensitivity

**Status:** PREDICTED. Awaiting Laser's sign-off. MR-02 is Laser's own diesel/GOX gas generator.
**Code:** model.py, fast.py, fast_kernel.c. **Results:** results.json, uncertainty_summary.png. **Tests:** test_uncertainty.py.

## 1. Configuration and global assumptions

The modeled hardware is the current downsized design point (../design_point/DESIGN_POINT.md):
4 x 1/16 in (1.588 mm) diesel holes, 2 x 5/32 in (3.969 mm) GOX holes,
5/8 in (15.875 mm) throat, 18 in (457.2 mm) NPS 1-1/4 Sch 80S chamber,
15/16 in (23.812 mm) turbulence ring, and a 5-3/4 in (146.05 mm) impulse rotor at 12,500 rpm.
The earlier Grok chat point (0.40 kg/s) is superseded because its GOX flow exceeds the SR 700 regulator capacity.

Assumptions used throughout:
1. Steady, uniform chamber state during a 30 s burn; fixed hardware and fixed regulator outlets.
2. All pressures are absolute. Gravity and manifold approach velocities are neglected.
3. Diesel is incompressible. GOX is a calorically perfect gas. Chamber products are an ideal gas plus condensed carbon with negligible solid volume.
4. The wall is a one-way heat sink: heat absorbed by the wall does not change the gas state.
5. The turbulence ring loss is evaluated as a diagnostic and is not fed back into the chamber-pressure balance.
6. Diesel temperature and batch density change only the feed properties. Thermochemistry remains that of the DieselTyp card at its reference reactant temperatures.

## 2. Input uncertainty

Each input is independent and uniform between its bounds. Uniformity is an assumption: only bounds, not measured distributions, are available. One diameter error applies to every hole of the same propellant.

| Input | Lower | Nominal | Upper | Source |
|---|---:|---:|---:|---|
| diesel hole dia. err (in) | -0.002 | 0 | 0.003 | 1/16 in (1.588 mm) twist drill: +/-0.002 in and ANSI B94.11M oversize bias +0.003/-0.001 in (task brief; ANSI table not independently read, hardware/open-items.md L-list) |
| GOX hole dia. err (in) | -0.002 | 0 | 0.003 | 5/32 in (3.969 mm) twist drill, same tolerance band as diesel (task brief) |
| throat dia. err (in) | -0.002 | 0 | 0.003 | 5/8 in (15.875 mm) drill/bore, same tolerance band (task brief) |
| throat thermal/soot eff. dia. (mm) | -0.25 | 0 | 0.25 | +/-0.25 mm effective diameter, thermal expansion / soot fouling (task brief, ASSUMED band) |
| diesel Cd | 0.688 | 0.738 | 0.788 | 0.738 +/- 0.05 (SP-8089 derated 10%, task brief) |
| GOX Cd | 0.723 | 0.773 | 0.823 | 0.773 +/- 0.05 (task brief; feed_budget.py uses 0.75) |
| throat Cd | 0.95 | 0.97 | 0.99 | 0.97 +/- 0.02 (task brief; design_point cd_t sweep 0.95-0.99) |
| diesel regulator P (bar abs) | 6.442 | 6.692 | 6.942 | 6.692 bar abs +/- 0.25 bar setpoint + droop (task brief; feed_budget.py) |
| GOX regulator P (bar abs) | 6.425 | 6.725 | 7.025 | 6.725 bar abs +/- 0.30 bar setpoint + droop (task brief; SR 700 droop injector/DOWNSIZE.md) |
| diesel temperature (C) | 15 | 15 | 35 | Pittsburgh summer ambient 15-35 C (task brief); density basis 15 C |
| diesel density at 15 C (kg/m3) | 830.6 | 846.9 | 858 | Range of eight measured US No. 2-D diesel samples, eval/DIESEL_PROPERTIES.md; affects feed density only |
| eta_c* | 0.85 | 0.9 | 0.96 | 0.85-0.96, nominal 0.90 (task brief; design_point eta_cstar 0.90) |

Several bounds were inherited from the previous modeling brief and are marked "task brief" above. They are modeling assumptions, not measured hardware statistics. In particular, the drill band is the union of +/-0.002 in and +0.003/-0.001 in, and the ANSI table was not independently checked. For the 1/16 in (1.588 mm) diesel drill, +/-0.002 in is a relatively large area change; measure the drilled holes.

## Derivation 1: feed lines and diesel injection

**Claim.** For a given chamber pressure Pc, the diesel flow is the root of the residual below.

1. Momentum balance on a steady pipe segment gives the Darcy-Weisbach loss. Wall shear and fitting losses scale with dynamic pressure:
   ΔP_line = [f L/D + ΣK] ρ u²/2, with u = ṁ/(ρ A_line).
   For laminar flow f = 64/Re; for Re >= 2300, f follows Haaland's explicit approximation. Both lines are 6 ft long.
2. Subtracting line loss and the check-valve cracking pressure from the regulator pressure gives
   P_man = P_reg - ΔP_check - ΔP_line(ṁ).
3. Steady incompressible Bernoulli from the manifold to the vena contracta gives
   P_man - Pc = ρ_f u_f²/2, hence u_f = sqrt(2(P_man-Pc)/ρ_f).
   With effective area Cd A, ṁ_f = Cd,f A_f sqrt(2 ρ_f (P_man-Pc)), where A_f = N π d²/4.
4. Therefore F(ṁ_f) = Cd,f A_f sqrt(2 ρ_f max(P_man(ṁ_f)-Pc, 0)) - ṁ_f = 0.
   If P_reg - ΔP_check <= Pc, forward flow is zero.
5. Linear interpolation of the measured density slope gives ρ_f = ρ_15 - 0.697 (T_f - 15 C).
   Viscosity is the feed-budget value scaled by the NREL ULSD-A viscosity ratio.

**Validity:** forward flow, no cavitation model, constant Cd at a given sample, and small GOX density change along its feed line. The line model uses one density for GOX.

## Derivation 2: GOX injection and momentum flux ratio

**Claim.** GOX flow follows the isentropic compressible-orifice equation, limited by choking.

1. Steady adiabatic energy balance: cp T0 = cp T + u²/2. With c² = γ R T,
   T0/T = 1 + (γ-1)M²/2.
2. Isentropy gives P/P0 = (T/T0)^(γ/(γ-1)) and ρ/ρ0 = (P/P0)^(1/γ).
   Eliminating M with r = P/P0 yields
   u = sqrt{ 2γ/(γ-1) R T0 [1 - r^((γ-1)/γ)] }.
3. Multiplying by ρ = (P0/(R T0)) r^(1/γ) and effective area gives
   ṁ_o = Cd,o A_o P0 sqrt{ 2γ/((γ-1) R T0) [r^(2/γ) - r^((γ+1)/γ)] }.
4. The flux is maximal at M = 1, where r* = [2/(γ+1)]^(γ/(γ-1)).
   A converging orifice cannot increase its mass flow when Pc/P0 falls below r*, so use r = max(Pc/P0, r*).
5. GOX manifold pressure is found by damped iteration with Derivation 1, stopping when the pressure change is below 0.001 Pa.
6. Define stiffness S_j = (P_man,j - Pc)/Pc and momentum flux ratio
   J = ρ_o,e u_o,e² / (ρ_f u_f²).
   For unchoked diesel injection, ρ_f u_f² = 2 ΔP_f. For unchoked GOX in the low-Mach limit, the numerator approaches 2 ΔP_o.

**Validity:** ideal gas, isentropic acceleration, Cd absorbing discharge losses. J uses the GOX state at the orifice exit.

## Derivation 3: thermochemistry and coupled chamber pressure

**Claim.** The operating pressure satisfies one scalar equation.

1. Adiabatic, steady chamber energy and element balances fix the equilibrium state at given Pc and O/F.
   O/F = ṁ_o/ṁ_f and ṁ = ṁ_o + ṁ_f.
2. Cantera equilibrium is tabulated on O/F = 0.15 to 0.60 in steps of 0.01 and Pc = 2 to 10 bar in steps of 0.5 bar.
   Within a cell, with normalized coordinates a and b,
   q = (1-a)(1-b)q00 + (1-a)b q01 + a(1-b)q10 + a b q11.
   The four weights sum to one and reproduce each corner. No extrapolation is allowed.
3. At a choked throat, Derivation 2 with r = r* gives ṁ = Cd,t A_t Pc / (η_c* c*).
   Rearranging,
   Pc = ṁ(Pc) η_c* c*(O/F(Pc), Pc) / (Cd,t A_t).
4. Define Φ(Pc) as the right-hand side minus Pc. The solver brackets a sign change on [2, 9.9] bar,
   finds the root, and applies three fixed-point polishing evaluations.
5. The throat is choked if P_atm/Pc <= r*(γ).

**Validity:** choked throat, uniform mixture, frozen expansion. T0 reported here is the adiabatic equilibrium temperature; η_c* changes the throat mass flow and Bartz coefficient but does not separately reduce T0. The flat-plate Cd sensitivity from the Phase 1 trade is outside the contoured-throat band 0.95 to 0.99 used here.

## Derivation 4: residence time and ring loss

1. Chamber volume is fixed by hardware: V_c = A_c L_c, L_c = 18 in (457.2 mm).
2. Stored gas mass is M = ρ_c V_c, with ρ_c = Pc/(R_eff T0).
   At steady state the mean residence time is τ_res = M/ṁ = ρ_c V_c/ṁ.
3. By definition L* = V_c/A_t, using geometric throat area.
4. Chamber dynamic pressure is q_c = ṁ²/(2 ρ_c A_c²). The ring loss is ΔP_ring = K q_c,
   with K = 1.4653 from ../turbulence_gen/results.json, evaluated on the 1-1/4 in (31.75 mm) nominal bore used there.

**Validity:** uniform chamber density; the ring coefficient is an empirical loss coefficient.

## Derivation 5: 30 s wall and throat heating

1. Turbulent recovery temperature:
   T_aw = T0 [1 + r_rec (γ-1) M²/2] / [1 + (γ-1) M²/2], r_rec = Pr^(1/3).
   Chamber Mach follows from the subsonic root of
   A_c/(Cd,t A_t) = (1/M) { [2/(γ+1)] [1+(γ-1)M²/2] }^((γ+1)/(2(γ-1))).
2. Bartz convection:
   h_g = 0.026/d_t^0.2 · μ^0.2 cp_gas/Pr^0.6 · (Pc/c*_eff)^0.8 · (d_t/R_c)^0.1 · (A_t/A)^0.9 · σ,
   σ = [0.5 (T_w/T0)(1+(γ-1)M²/2) + 0.5]^(-0.68) [1+(γ-1)M²/2]^(-0.12).
3. Radiation: q_rad = ε σ_SB (T_a⁴ - T_b⁴).
   Factoring the difference of fourth powers gives
   T_a⁴ - T_b⁴ = (T_a² + T_b²)(T_a + T_b)(T_a - T_b),
   so radiation is an equivalent conductance evaluated at the previous time step.
4. Energy balance on a cylindrical finite volume per unit length:
   C_i dT_i/dt = G_(i-1)(T_(i-1)-T_i) + G_i(T_(i+1)-T_i) + boundary terms,
   C_i = ρ cp π (r_(i+1/2)² - r_(i-1/2)²), G_i = 2π r_(i+1/2) k/Δr.
   Fourier's law gives the conductance.
5. Backward Euler replaces dT_i/dt by (T_i^(n+1)-T_i^n)/Δt and evaluates conduction at n+1.
   The resulting tridiagonal system is solved by Thomas elimination.
   There are 25 radial nodes and 600 steps of 0.05 s, identical to ../cooling/cooling.py.
6. Initial wall temperature is 293.15 K. Outer losses use h_ext = 10 W/(m² K) and ε_ext = 0.30.
   The throat insert is modeled as a 1/4 in (6.350 mm) thick 304 wall at M = 1.
7. The reported temperature is the maximum inner-surface temperature over the 30 s transient.

**Validity:** constant material properties, radial conduction only, no axial conduction, no film cooling, no local hot streaks. Bartz is an empirical correlation. The 1143.15 K limit is the continuous oxidation limit; 811.15 K is the 304 creep-onset value recorded in ../cooling/cooling.py.

## Derivation 6: turbine shaft power

1. Isentropic frozen expansion to atmosphere:
   Δh_s = cp_fr T0 [1 - (P_atm/Pc)^((γ-1)/γ)], c0 = sqrt(2 Δh_s).
2. Blade speed U = π D_rotor rpm/60.
3. For an equiangular impulse stage, Euler's turbine equation gives
   w = U (c_u1 - c_u2). With relative-speed retention ψ_r,
   η_diag = 2 (1+ψ_r) (U/c0) [ψ_n cos(α1) - U/c0], limited below by zero.
4. W_shaft = ṁ Δh_s η_diag η_mech, with ψ_n = 0.95, ψ_r = 0.90, α1 = 18°, η_mech = 0.85.

**Validity:** single-stage impulse turbine expanding to 1 atm, frozen properties, no separate turbine-nozzle sizing. The ensemble uses the same interpolated gas state as the chamber; the scalar option live_turbine=True checks it against live Cantera.

## Derivation 7: numerical implementation

The original scalar model took 43.24 s for 100 samples on one worker. Profiling showed that live Cantera calls in the turbine calculation dominated, followed by dense 25 x 25 solves in the wall model.
The batch solver compiles a C translation of the same equations and uses Thomas elimination for the wall.
It retains the same 25-node, 0.05 s wall discretization.
The ensemble of 10,000 samples took 3.03 s with at most 2 workers.
Tests compare a random subset against the direct scalar reference, including a forced choked-GOX case.

## Derivation 8: Latin hypercube sampling, percentiles, and probabilities

1. For each input j, divide [0,1] into N intervals of width 1/N.
   Draw a random permutation π_j and independent V_ij uniform on [0,1):
   U_ij = (π_j(i) + V_ij)/N.
   Each interval is sampled exactly once.
2. Map to physical units: X_ij = lo_j + (hi_j-lo_j) U_ij.
   N = 10,000, seed = 42.
3. Percentiles are linearly interpolated order statistics of the outputs (NumPy default).
4. For an event E, p̂ = K/N, where K counts samples satisfying E.
   The 95% Wilson interval is
   [p̂ + z²/(2N) ± z sqrt(p̂(1-p̂)/N + z²/(4N²))] / (1+z²/N), z = 1.96.
   It follows by inverting the normal approximation to the binomial score test.
   It measures sampling error only, under the assumed input distributions.
5. Failed samples are recorded separately. In this run, 10000 of 10,000 samples succeeded.

## Derivation 9: Spearman and Sobol sensitivity

1. Replace each input and output sample by its rank, averaging ties.
   Spearman ρ_s = Pearson correlation of the two rank vectors.
   ρ_s = +1 or -1 for a strictly monotone increasing or decreasing relation.
2. results.json also stores ρ_s² divided by the sum of ρ_s² over inputs. This normalized share is descriptive and is not a variance decomposition.
3. Sobol analysis uses independent inputs and the variance decomposition
   Var(Y) = Σ_i V_i + Σ_(i<j) V_ij + ... .
   S_i = Var(E[Y|X_i])/Var(Y), and S_Ti = E[Var(Y|X_~i)]/Var(Y).
4. Draw matrices A and B from a scrambled Sobol sequence. A_B^(i) is A with column i replaced by column i of B.
   With base size 512 and 12 inputs, 512 x 14 = 7,168 evaluations are used.
   S_i ≈ mean{ f(B) [f(A_B^(i)) - f(A)] } / Var(Y),
   S_Ti ≈ 0.5 mean{ [f(A_B^(i)) - f(A)]² } / Var(Y).
   The second estimator follows because A and A_B^(i) share all inputs except i; the expected squared difference is twice the variance due to i and its interactions.
5. Finite-sample Sobol estimates can be slightly negative for negligible inputs.

**Validity:** independent inputs and finite output variance. Spearman detects monotone dependence and can miss non-monotone effects.

## 3. Results (all PREDICTED)

| Output | Nominal | P5 | P50 | P95 | P99 |
|---|---:|---:|---:|---:|---:|
| Pc (bar abs) | 5.0049 | 4.8198 | 5.0216 | 5.2264 | 5.308 |
| O/F | 0.28891 | 0.24079 | 0.28801 | 0.34078 | 0.36044 |
| T0 (K) | 1052.2 | 1021.6 | 1051.8 | 1082.8 | 1094.4 |
| mdot total (kg/s) | 0.10036 | 0.094101 | 0.10039 | 0.10718 | 0.10965 |
| diesel mdot (kg/s) | 0.077866 | 0.07093 | 0.077985 | 0.085413 | 0.088182 |
| GOX mdot (kg/s) | 0.022496 | 0.019948 | 0.022445 | 0.024926 | 0.025776 |
| diesel dP/Pc | 0.20949 | 0.16562 | 0.20596 | 0.25333 | 0.27339 |
| GOX dP/Pc | 0.21376 | 0.16027 | 0.20937 | 0.263 | 0.28697 |
| diesel injector dP (bar) | 1.0485 | 0.84655 | 1.0353 | 1.2445 | 1.3255 |
| GOX injector dP (bar) | 1.0699 | 0.821 | 1.0511 | 1.2951 | 1.3898 |
| momentum flux ratio J | 0.95057 | 0.70343 | 0.94429 | 1.2624 | 1.3676 |
| residence time (ms) | 4.0094 | 3.7387 | 4.0229 | 4.3422 | 4.4646 |
| L* (m) | 1.9116 | 1.854 | 1.9088 | 1.9667 | 1.9777 |
| Sch 80S 304 wall peak, 30 s (K) | 983.58 | 962.88 | 983.27 | 1003 | 1009.5 |
| Sch 80S 316 wall peak, 30 s (K) | 984.58 | 963.74 | 984.27 | 1004.3 | 1010.7 |
| throat insert peak, 30 s (K) | 1014.5 | 989.08 | 1014.2 | 1039.1 | 1048.2 |
| GOX exit Mach | 0.53432 | 0.46655 | 0.52916 | 0.58827 | 0.61232 |
| GOX choke margin Pc/P0 - r* | 0.29476 | 0.26264 | 0.29775 | 0.33274 | 0.34388 |
| 15/16 in ring dP/Pc | 0.022119 | 0.01919 | 0.021965 | 0.025192 | 0.026146 |
| turbine shaft power (kW) | 14.684 | 13.899 | 14.688 | 15.515 | 15.822 |
| turbine isentropic power (kW) | 66.912 | 62.899 | 66.977 | 71.123 | 72.561 |

### Exceedance probabilities (PREDICTED)

| Event | Count / 10,000 | Probability | 95% Wilson interval |
|---|---:|---:|---:|
| Pc > 6.0 bar abs | 0 | 0.00% | 0.000% to 0.038% |
| Pc > 8.0 bar(g) abort (9.013 bar abs) | 0 | 0.00% | 0.000% to 0.038% |
| Pc < 4.0 bar abs | 0 | 0.00% | 0.000% to 0.038% |
| diesel dP/Pc < 15% | 79 | 0.79% | 0.634% to 0.983% |
| GOX dP/Pc < 15% | 169 | 1.69% | 1.455% to 1.962% |
| diesel or GOX dP/Pc < 15% | 248 | 2.48% | 2.193% to 2.804% |
| GOX choked (M >= 1) | 0 | 0.00% | 0.000% to 0.038% |
| throat unchoked | 0 | 0.00% | 0.000% to 0.038% |
| Sch 80S 304 wall 30 s > 1143.15 K | 0 | 0.00% | 0.000% to 0.038% |
| Sch 80S 316 wall 30 s > 1143.15 K | 0 | 0.00% | 0.000% to 0.038% |
| throat insert 30 s > 1143.15 K | 0 | 0.00% | 0.000% to 0.038% |
| Sch 80S 304 wall 30 s > 811.15 K | 10000 | 100.00% | 99.962% to 100.000% |
| O/F > 0.35 | 246 | 2.46% | 2.174% to 2.782% |

### Sensitivity (PREDICTED)

| Input | Pc Spearman | Pc S1 | Pc ST | O/F Spearman | O/F S1 | O/F ST | 304 wall Spearman | 304 wall S1 | 304 wall ST |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| diesel hole dia. err (in) | 0.320 | 0.106 | 0.109 | -0.299 | 0.100 | 0.099 | -0.206 | 0.059 | 0.049 |
| GOX hole dia. err (in) | 0.075 | 0.007 | 0.007 | 0.149 | 0.021 | 0.023 | 0.167 | 0.023 | 0.030 |
| throat dia. err (in) | -0.070 | 0.007 | 0.005 | 0.004 | 0.001 | 0.000 | 0.018 | 0.002 | 0.000 |
| throat thermal/soot eff. dia. (mm) | -0.256 | 0.065 | 0.072 | -0.037 | 0.004 | 0.002 | 0.017 | -0.001 | 0.001 |
| diesel Cd | 0.264 | 0.079 | 0.079 | -0.263 | 0.070 | 0.073 | -0.186 | 0.031 | 0.036 |
| GOX Cd | 0.165 | 0.033 | 0.028 | 0.299 | 0.110 | 0.094 | 0.344 | 0.208 | 0.123 |
| throat Cd | -0.172 | 0.012 | 0.031 | -0.004 | -0.002 | 0.001 | -0.050 | -0.011 | 0.006 |
| diesel regulator P (bar abs) | 0.484 | 0.259 | 0.253 | -0.475 | 0.221 | 0.234 | -0.330 | 0.075 | 0.114 |
| GOX regulator P (bar abs) | 0.365 | 0.148 | 0.148 | 0.703 | 0.470 | 0.480 | 0.814 | 0.618 | 0.646 |
| diesel temperature (C) | 0.002 | 0.000 | 0.000 | 0.036 | 0.000 | 0.000 | 0.034 | -0.000 | 0.000 |
| diesel density at 15 C (kg/m3) | 0.038 | 0.001 | 0.002 | -0.064 | 0.001 | 0.002 | -0.052 | 0.000 | 0.001 |
| eta_c* | 0.520 | 0.254 | 0.271 | 0.060 | 0.004 | 0.007 | -0.046 | -0.022 | 0.004 |

## 4. Disagreements and limitations

- The earlier Grok chat used 0.40 kg/s, O/F about 0.28, and T0 about 840 K. This model uses the downsized 0.100 kg/s design; its equilibrium temperature is higher because the equilibrium calculation includes condensed carbon. See ../design_point/DESIGN_POINT.md.
- GOX Cd is 0.773 here and 0.75 in ../feed/feed_budget.py. With Cd = 0.75 and all other inputs nominal, PREDICTED Pc = 4.9877 bar abs and O/F = 0.28164.
- The Phase 1 trade considered a flat choke plate with Cd near 0.61. That case is not included in this ensemble.
- Every sampled case exceeds the 304 creep-onset temperature of 811.15 K at 30 s, although none reaches the 1143.15 K oxidation limit. Passing the oxidation check does not establish a structural margin for repeated burns.
- No MR-02 hot-fire data are available to calibrate these distributions.

## 5. Sign-off

Laser sign-off: ____________________    Date: ____________________

Do not use these results for downstream design until Laser signs off.
