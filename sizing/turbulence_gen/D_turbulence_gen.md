# D_turbulence_gen: MR-02 turbulence generator / mixing baffle sizing

MR-02 is Laser's own diesel/GOX gas generator. Status: **PREDICTED**, not validated by cold flow or hot fire. **Every derivation here needs Laser's sign-off before any hardware or other model uses it.**

Code: `model.py`. Numbers: `results.json`. Tests: `tests/test_turbulence_gen.py`. Plot: `turbulence_gen_trade.png`. CFD baseline reader: `read_tier3.py` (parses existing panel c fields; no OpenFOAM run).

## 0. Baseline inputs and chamber flow state

| Quantity | Value | Source |
|---|---|---|
| mdot | 0.100 kg/s (0.0780 diesel + 0.0220 GOX) | task brief, `cfd/results/mr02_spec.yaml` |
| O/F | 0.282 | same |
| Pc | 5 bar (range 4-6) | same |
| Bore Dc | 1-1/4 in (31.750 mm) | same |
| T0 | 1047.9 K | live Cantera diesel/GOX equilibrium, `sizing/thermo/diesel_gox.py` (DieselTyp card) |
| gamma_fr, R_eff | 1.1796, 445.06 J/(kg K) | same |
| rho_c (static) | 1.0855 kg/m3 | computed below |
| u_c | 116.4 m/s | computed below |
| M_c | 0.158 | computed below |
| q_c = rho u_c^2 / 2 | 7348 Pa = 1.47% of Pc | computed below |
| Re_Dc | 1.18e5 | computed below |

**Derivation 0.1 (bulk velocity).** Continuity for steady flow: mdot = rho_c u_c A_c, A_c = pi Dc^2 / 4 = 7.917e-4 m2. The static state follows the isentropic relation between stagnation and static: rho_c = Pc /(R_eff T0) [1 + (gamma-1) M^2/2]^(1/(gamma-1)), M = u_c / sqrt(gamma R_eff T). *Assumptions:* uniform products across the bore, ideal-gas mixture with frozen composition, adiabatic. *Solved iteratively* in `chamber_flow`. Result u_c = 116.4 m/s, M_c = 0.158. Because M_c^2 = 0.025, static and stagnation density differ by about 1%; the incompressible loss formula below is valid to that order (corrections are O(M^2)).

**Dynamic head check.** q_c = 0.5 x 1.0855 x 116.4^2 = 7348 Pa. The hardware note `hardware/chamber-spec.md` quotes q = 0.5-1.2 bar; that figure belongs to the open-exit phase-1 pipe at 550-700 m/s, not to the 5 bar chamber with a 5/8 in throat. *Flag:* with q_c/Pc = 1.47%, a baffle with K = 1.36 takes 2% of Pc and K = 3.40 takes 5%.

## 1. Loss coefficient of a perforated baffle or ring

**Definition.** K = dP / (rho u_1^2 / 2), with u_1 the mean velocity in the duct upstream and dP the total-pressure loss from far upstream to far downstream, after the jets have re-expanded.

**Derivation 1.1 (first-principles bound, Borda-Carnot).** A sharp-edged hole contracts the stream to a vena contracta of area Cc A_h, velocity u_vc = u_1 /(Cc beta), beta = A_open/A_c. From the vena contracta the jet expands suddenly to A_c. Momentum balance on a control volume from the vena contracta (section c) to the downstream section (2), assuming the wall pressure on the expansion face equals p_c:

(p_c - p_2) A_c = mdot (u_2 - u_vc).

Mechanical energy: the loss is the difference between the Bernoulli drop and the pressure change recovered. Substituting u_vc = u_2 /(Cc beta):

dP_loss = rho (u_vc - u_2)^2 / 2, so **K = (1/(Cc beta) - 1)^2**.

*Assumptions:* incompressible, uniform velocity at each station, wall pressure at the step equal to the vena contracta pressure, no wall friction. *Validity:* sharp edge (no reattachment inside the hole), Re high enough that Cc is Reynolds-independent. For a perforated plate Cc also depends on beta; the relation is used only as a consistency check. Inverting it for the thin-plate K at beta = 0.5 gives Cc = 0.71 (test `test_borda_carnot_consistency`).

**Correlation 1.2 (Idelchik thin sharp-edged grid, diagram 8-1, Re_h >= 1e5, t/d <= 0.015).**

K = [0.707 (1 - beta)^0.375 + (1 - beta)]^2 / beta^2.

Source: Idelchik, *Handbook of Hydraulic Resistance*, 3rd ed., diagram 8-1, as reproduced by HydrauCalc (https://www.hydraucalc.com/HydrauCalc_Help/topics/Sources%20doc/Composants/Grille/Grille%20a%20bords%20effiles/IDELCHIK%20-%20EN.htm) and Electronics Cooling, May 1998.

**Correlation 1.3 (Idelchik thick-edged grid, diagram 8-3, t/d > 0.015).**

K = [0.5 (1 - beta)^0.75 + tau (1 - beta)^1.375 + (1 - beta)^2 + lambda t/d] / beta^2,

tau = (2.4 - t/d) 10^(-phi), phi = [0.25 + 0.535 (t/d)^8] / [0.05 + (t/d)^7].

Source: Idelchik diagram 8-3 (perforated plate) and 4-15 (single thick orifice, same structure), reproduced at https://www.hydraucalc.com/wp-content/uploads/delightful-downloads/2019/03/Thick-Edged-Grid-Circular-cross-section-IDELCHIK-Mar-2019.pdf. lambda is the Darcy friction factor in the hole, from Haaland's explicit Colebrook fit, smooth wall.

*Physical reading, term by term:* 0.5(1-beta)^0.75 is the inlet contraction loss; tau(1-beta)^1.375 is the loss (or recovery) from separation and reattachment inside the hole; (1-beta)^2 is the Borda-Carnot exit expansion from the hole to the duct (Derivation 1.1 with Cc = 1, i.e. a reattached stream leaving the hole full); lambda t/d is hole friction. tau is ~0 for t/d < 0.5, peaks near t/d = 1, and the fit turns slightly negative for t/d > 2.4, so the model is used only for t/d <= 2.

Ward-Smith (*Pressure Losses in Ducted Flows*, 1971) treats the same contraction-plus-expansion mechanism and the thickness effect; it is cited for the mechanism, and the numeric values used are Idelchik's.

*Assumptions and validity:* stabilized approach flow; incompressible; Re_h >= 1e5 for the quadratic form. **Validity flag:** the perforated discs have Re_h = 3.6e4 to 4.6e4, below 1e5. Idelchik's transition correction (diagram 8-5) was not available in numeric form here, so the K values for P1-P3 carry an unquantified Reynolds uncertainty; cold-flow dP measurement per candidate is the remedy (also recommended in `hardware/chamber-spec.md`). The central rings have Re_h = 1.4e5 to 1.7e5, inside the range.

**Compressibility and choking.** Hole Mach number u_c/(beta a) = 0.22-0.32 for the candidates, so the incompressible K is good to a few percent. The plate chokes when mdot = Cd beta A_c Pc Gamma / sqrt(R T0). With Cd = 0.7 this gives beta_choke = 0.38. All candidates have beta >= 0.49, so none chokes; a choked baffle would set Pc itself.

## 2. Loss budget against turbine pressure ratio

**Derivation 2.1.** The turbine inlet total pressure is p_in = Pc - dP_baffle if the baffle sits upstream of the exit restriction, or the feed must raise Pc by dP to hold the same exit pressure. Either way the isentropic specific work is w_s = cp_fr T0 [1 - (p_e/p_in)^((gamma-1)/gamma)]. The fractional loss is 1 - w_s(p_in)/w_s(Pc). *Assumptions:* frozen cp, p_e = 1 atm, same T0. Result for R2: 1.2% of isentropic work. Budget: dP/Pc <= 2-5%, i.e. K = 1.36-3.40 at Pc 5 bar.

**Off-design.** At fixed mdot, u_c ~ 1/rho ~ 1/Pc, so q_c/Pc ~ 1/Pc^2 and dP/Pc rises at lower Pc: R2 gives 3.33% at 4 bar, 2.15% at 5 bar, 1.51% at 6 bar.

## 3. Turbulence production, dissipation, and mixing length

**Derivation 3.1 (energy available for turbulence).** Steady-flow mechanical energy balance between upstream and far downstream, uniform profiles, incompressible: the total-pressure loss per unit mass, dP/rho = K u_1^2 / 2, equals the mechanical energy dissipated per unit mass. All of it passes through turbulence before becoming heat, but only a fraction c_k is present as turbulent kinetic energy at any station, because dissipation acts while the jets mix. So the plate-generated TKE scale is

k_b = c_k K u_c^2 / 2, with c_k in [0.1, 1] carried as a sensitivity (not fitted).

**Derivation 3.2 (eddy diffusivity).** In the k-epsilon model nu_t = C_mu k^2 / eps, eps = C_mu^(3/4) k^(3/2) / l, so nu_t = C_mu^(1/4) sqrt(k) l, C_mu = 0.09. Scalar diffusivity Dt = (nu_t + nu)/Sc_t, Sc_t = 0.7 (same as the Tier 3 CFD). The turbulence length l is taken as 0.5 d_h (sensitivity 0.25-1 d_h is not separately run; Dt scales linearly with l).

**Derivation 3.3 (decay).** After the plate there is no further production, so dk/dt = -eps along a streamline, and dz = u_c dt: dk/dz = -C_mu^(3/4) k^(3/2)/(l u_c). Separating variables with l constant: k(z)^(-1/2) = k_b^(-1/2) + C_mu^(3/4) z /(2 l u_c). *Assumption:* constant l underestimates scale growth, so decay is if anything overestimated (conservative for mixing).

**Derivation 3.4 (bare-pipe diffusivity).** In the log layer the eddy viscosity is nu_t = kappa u_tau y (1 - y/R), kappa = 0.40, y the distance from the wall. Area average over the pipe, neglecting the thin viscous sublayer: with r = R - y,

mean(nu_t) = (2/R^2) int_0^R kappa u_tau (R - r)(r/R) r dr = 2 kappa u_tau R int_0^1 (1 - x) x^2 dx = 2 kappa u_tau R (1/3 - 1/4) = kappa u_tau R / 6 = 0.0667 u_tau R.

Numerical quadrature confirms 0.06667. u_tau = u_c sqrt(lambda/8), lambda from Haaland. Dt_bare = (mean nu_t + nu)/Sc_t = 0.00820 m2/s. *Validity:* fully developed pipe; the log-law form is an approximation across the core. This sets the bare-pipe reference only; plate results depend on it weakly because plate-generated Dt dominates.

**Derivation 3.5 (scalar variance decay).** For a passive scalar with uniform Dt and velocity, dc'/dt = Dt laplacian(c'). Expanding c' in duct eigenmodes with zero wall flux, each mode with eigenvalue (kappa_n/R)^2 decays as exp(-Dt (kappa_n/R)^2 t). Variance decays twice as fast: d ln(var)/dz = -2 Dt (kappa_n/R)^2 / u_c. The distance for variance to fall by a factor e is

L_e = u_c / [2 Dt (kappa_eff/R)^2].

*Assumptions:* Dt uniform across the section, axial diffusion negligible (Pe >> 1), single dominant mode.

**Calibration 3.6 (kappa_eff from panel c Tier 3 CFD).** From the stored panel c fields, flux-weighted marker variance was computed per axial plane. From z = 45 mm to 72.7 mm, ln(var) is linear in z with R^2 = 0.9925 and lambda = -d ln var/dz = 145.7 1/m. Using the CFD plane-mean nut, Dt = (nut + nu)/Sc_t = 0.01113 m2/s and u = 5.44 m/s (momentum-scaled model velocity), kappa_eff^2 = lambda u R^2 / (2 Dt) gives **kappa_eff = 3.00**. The ratio is dimensionless, so the momentum-scaled CFD velocity does not bias it if Dt/u is preserved. *Caveat:* the Tier 3 model is a single-phase passive marker; droplets, soot, and heat release are not modelled. Panel c exit: mixing index 0.9957 at z ~ 70 mm, flux std of marker 0.00175 (about 0.0028 in O/F); at z ~ 40 mm std O/F ~ 0.021; near the face (z ~ 5.6 mm) std O/F ~ 0.36.

**Derivation 3.7 (jet-spreading floor).** Diffusion with a uniform Dt cannot act across the duct until each hole jet has spread over the duct area it feeds. A turbulent round jet spreads linearly, dr/dz ~ 0.094 (Pope, *Turbulent Flows*, round-jet spreading rate). Each hole feeds A_c/N = A_h/beta, radius R_cell = d_h/(2 sqrt(beta)); the jet starts at the vena contracta radius sqrt(Cc) d_h/2, Cc = 0.7. L_jet = (R_cell - r_0)/0.094.

**Reported mixing length:** L_mix = L_jet + L_e(c_k = 0.3), i.e. jets spread first, then large-scale variance decays. PREDICTED.

## 4. Candidate geometries (1-1/4 in (31.750 mm) bore)

All sizes are actual drill diameters. Plate OD for a slip fit: 1-7/32 in (30.956 mm), giving 1/32 in (0.794 mm) cold diametral clearance.

| ID | Geometry | Plate t | beta | K | dP (Pa) | dP/Pc 5 bar | 4 bar | 6 bar | L_mix |
|---|---|---|---|---|---|---|---|---|---|
| R1 | central orifice 7/8 in (22.225 mm) | 3/16 in (4.762 mm) | 0.490 | 2.354 | 17301 | 3.46% | 5.34% | 2.42% | 2.29 D (72.7 mm) |
| **R2** | **central orifice 15/16 in (23.812 mm)** | **3/16 in (4.762 mm)** | **0.5625** | **1.465** | **10768** | **2.15%** | **3.33%** | **1.51%** | **2.08 D (66.1 mm)** |
| R3 | central orifice 1 in (25.400 mm) | 3/16 in (4.762 mm) | 0.640 | 0.891 | 6550 | 1.31% | 2.02% | 0.92% | 1.88 D (59.7 mm) |
| P1 | 19 holes 7/32 in (5.556 mm), hex pitch 1/4 in (6.350 mm) | 1/8 in (3.175 mm) | 0.582 | 1.322 | 9717 | 1.94% | 3.00% | 1.36% | 0.90 D (28.7 mm) |
| P2 | 19 holes 13/64 in (5.159 mm), hex pitch 1/4 in (6.350 mm) | 1/8 in (3.175 mm) | 0.502 | 2.220 | 16315 | 3.26% | 5.04% | 2.28% | 0.89 D (28.3 mm) |
| P3 | 13 holes 1/4 in (6.350 mm), hex pitch 9/32 in (7.144 mm) | 1/8 in (3.175 mm) | 0.520 | 1.958 | 14386 | 2.88% | 4.44% | 2.01% | 0.92 D (29.2 mm) |
| S2 | stage A central 1-1/16 in (26.988 mm); stage B 6 x 3/8 in (9.525 mm) on 13/16 in (20.638 mm) PCD, solid centre, clocked 30 deg | 3/16 in (4.762 mm) each | 0.7225 / 0.540 | 0.519 + 1.717 = 2.236 | 16433 | 3.29% | 5.08% | 2.30% | 1.04 D (33.1 mm) |

Bare pipe for comparison: L_e = 6.27 D (199 mm).

Webs: P1 hole-to-hole 1/32 in (0.794 mm), edge 1/64 in (0.397 mm). P2 hole web 3/64 in (1.191 mm), edge 0.0234 in (0.595 mm). P3 edge 0.0129 in (0.328 mm). Rings: annular lip radial width 5/32 in (3.969 mm) for R2. Hole-to-hole webs >= 1/32 in are drillable; edge ligaments under 1/32 in are thin for drilling and would need laser cutting or a larger edge web. S2 stage losses are added, which assumes the stages are far enough apart (about 2 D) that the first stage's jets have re-expanded before the second.

**Recommendation (PREDICTED): R2**, central orifice 15/16 in (23.812 mm) in 3/16 in (4.762 mm) 316 plate. Reasons: dP/Pc 2.15% at 5 bar and 3.33% at 4 bar, inside the budget; Re_h in the correlation range; no thin webs; SP-8081 (via `hardware/chamber-spec.md` P5) prefers single-orifice rings and calls multihole rings unsatisfactory because they focus hot gas. Trade: its mixing length (2.08 D) is longer than P1 (0.91 D), because one large jet needs more distance to spread than many small jets.

Alternative if small-scale mixing or droplet shear dominates: **P1**, 1.94% loss, shorter mixing length, but thin edge web and the SP-8081 multihole caution.

**Position.** Panel c marker is already mixed by z ~ 70 mm, so a baffle placed after 70 mm buys little gas-phase O/F flattening at a real pressure cost. `sizing/chamber/D_chamber.md` proposes a ring downstream of z = 3 in (76 mm). *Flag:* that position is past the point where the CFD marker is uniform; the baffle's remaining job there is droplet/soot shear and any streaks the passive-marker CFD misses. SP-8081 places rings within 2 in (50.8 mm) of the injector and warns that rings farther downstream overheat. Suggested placement for test: 1.5-2 in (38-51 mm) from the face, leaving >= 2.1 D downstream before the exit. Position is a test variable; not decided here.

**Droplet shear (PREDICTED).** We = rho_g u_rel^2 d/sigma, sigma = 0.0279 N/m. For P1 (beta 0.582) a 100 um drop has We 52.7 in the chamber flow and 155.6 in the hole; 616 um (SP-8089 indicative doublet drop) has 324 and 958. Bag-breakup threshold We ~ 12. Large drops are already unstable in the chamber flow; the holes raise We by 1/beta^2 ~ 3. Impact on ligaments is not modelled.

## 5. Thermal, expansion, and structural checks

**Derivation 5.1 (hole convection).** Gnielinski (1976): Nu_d = (f/8)(Re_d - 1000) Pr / [1 + 12.7 sqrt(f/8)(Pr^(2/3) - 1)], times the short-tube factor [1 + (d/t)^(2/3)]. h = Nu k_gas / d. Face convection uses Churchill-Bernstein as an order-of-magnitude stand-in. Area-weighted h_avg: R2 4220, P1 5390 W/(m2 K).

**Derivation 5.2 (lumped transient).** Energy balance on the plate, adiabatic except gas convection: rho cp V dT/dt = h_avg A (T_g - T). Time constant tau = rho cp /(h_avg A/V): P1 0.47 s, R2 1.54 s. So by 5-10 s the plate is at gas temperature. Biot = h (t/2)/k_metal ~ 0.45-0.56, so the lumped assumption is marginal; the surface leads the core, which does not change the end state.

| Case | Gas T | Plate at 5 s (P1 / R2) | Plate at 30 s | Limit | Margin at 30 s |
|---|---|---|---|---|---|
| Design O/F 0.282 | 1048 K | 1048 / 1019 K | 1048 K | oxidation 1143 K | +95 K |
| Hot streak O/F 1.0 | 1672 K | 1671 / 1618 K | 1672 K | 316 solidus 1648 K; 304 solidus 1673 K | -23 K (316), +2 K (304) |

O/F at which T0 reaches 1143 K: 0.447. O/F at which T0 reaches the 316 solidus: 0.981. **A sustained local O/F near 1.0 brings the plate to or above melting. The plate survives design gas with ~95 K to oxidation, but not a sustained stoichiometric streak.** Panel c wall O/F is 0.256-0.260 at exit, so no such streak is seen there in the CFD; near-face local O/F reached 1.67 in the panel c field at z ~ 5.6 mm, so the plate must not sit in the near-face region.

**Derivation 5.3 (differential expansion).** Free growth delta_D = alpha D (T - 293). With plate at T_p and bore at T_w, differential diametral growth = alpha [D_plate (T_p - 293) - Dc (T_w - 293)]. 316: design plate 1048 K, wall 600 K: 0.238 mm; hot streak plate 1672 K, wall 800 K: 0.465 mm. Cold clearance 1/64 in (0.397 mm) binds under the hot streak; **1/32 in (0.794 mm) keeps 0.33 mm**. If the plate is a full-flange blank clamped between flanges instead of a slip-fit disc, this check is replaced by flange clamping and is Hardware's.

**Derivation 5.4 (bending).** Simply supported circular plate: sigma = 3(3 + nu)/8 dP (R/t)^2; clamped: 0.75 dP (R/t)^2. Perforations: divide by (1 - beta)^2 as a net-section knock-down (conservative, PREDICTED). Result: <= 2.9 MPa for all candidates, far below annealed yield (~205 MPa at RT). Pressure load is not a design driver.

## 6. Disagreements and flags

1. Hardware note dynamic head 0.5-1.2 bar: applies to open-exit phase-1 flow, not this 5 bar chamber (q_c = 0.073 bar).
2. Chamber doc ring position past 76 mm vs CFD already mixed there and SP-8081 2 in limit.
3. GG chat 0.40 kg/s vs 0.100 kg/s baseline used here; chat T0 ~840 K vs 1048 K equilibrium.
4. Perforated-disc Re_h below Idelchik's 1e5 range.
5. c_k and l are sensitivities, not calibrated.
6. Mixing lengths are dominated by the jet-spreading floor for the rings; the diffusion part depends on uncalibrated c_k.

## References

- I. E. Idelchik, Handbook of Hydraulic Resistance, 3rd ed., diagrams 4-15, 8-1, 8-3, 8-5.
- A. J. Ward-Smith, Pressure Losses in Ducted Flows, 1971.
- G. P. Sutton and O. Biblarz, Rocket Propulsion Elements, chamber and nozzle relations.
- D. K. Huzel and D. H. Huang, Modern Engineering for Design of Liquid-Propellant Rocket Engines, GG and chamber.
- NASA SP-8081, Liquid Propellant Gas Generators (turbulence rings), as quoted in hardware/chamber-spec.md.
- V. Gnielinski, Int. Chem. Eng. 16 (1976) 359.
- S. B. Pope, Turbulent Flows, Cambridge, 2000.
- RocketCEA / Cantera diesel cards: /workspace/mr02/work/eval/DIESEL_CARD.md.
