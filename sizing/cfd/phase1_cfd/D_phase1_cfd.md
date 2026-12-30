# D_phase1_cfd: MR-02 configurations A, B, C and the compressible-jet setup

**Status: PREDICTED. PENDING Laser sign-off on every derivation below. Nothing here is a design decision.**
Code: `operating_points.py` -> `operating_points.json`; `config_c.py` -> `config_c.json`; `jet203_check.py`; `smoke/`. Tests: `test_phase1_cfd.py` (4/4), `sweep/tests/test_groups.py`.
Reuses `phase1_trade/model.py` (Fanno open exit, injector coupling, residence, evaporation), `feed/feed_budget.py` (GOX orifice), and the turbine equations of `throat/D_throat.md`.

## 0. Which pipe

| Source | Bore |
|---|---|
| `chamber/D_chamber.md`, `phase1_trade` baseline | 18 in NPS 1-1/4 Sch 80S, ID 1.278 in (32.461 mm) |
| CFD sweep clearance metric (`R_MM = 15.875`) | 1.25 in (31.750 mm) |

Use the Sch 80S 1.278 in bore as the sizing reference, because that is the recommended chamber part. The CFD bore is 2.2 % smaller in diameter, 5.4 % smaller in area. Effect on Phase 1 face static: 1.166 bar (1.25 in, eta 0.90) vs 1.145 bar (Sch 80S, eta 0.90). Both are reported below. Laser should confirm which bore the CFD geometry represents.

## 1. Side-by-side (0.100 kg/s: 0.0780 diesel / 0.0220 GOX, panel c, PREDICTED)

| Quantity | A: Phase 1 open pipe | B: Phase 2 choked stator | C: subsonic stator, matched to rotor |
|---|---|---|---|
| What sets Pc | pipe friction + open exit to 1 atm | sonic stator/throat | stator dP + back pressure, floats |
| Face/chamber pressure | 1.145-1.192 bar (Sch 80S); 1.166-1.222 bar (1.25 in) | 4.91 bar (5/8 in plate, eta 0.90) to 5.0 bar | 1.055-1.080 bar if stator exhausts to 1 atm |
| Exit Mach | 0.647-0.717 (Sch 80S) | 1 at throat | 0.26-0.33 at stator exit |
| GOX 2 x 5/32 in (3.969 mm) | choked, underexpanded | unchoked, M 0.54-0.55 | choked, underexpanded |
| GOX P0 (Cd 0.75) | 4.785 bar | 6.02 bar | 4.785 bar |
| J (hole-exit momentum) | 1.678 | 0.96-0.98 | 1.678 (2.37 with pressure thrust) |
| Diesel dP / manifold | 1.052 bar / 2.197 bar | 1.052 bar / 5.96 bar | 1.052 bar / ~2.11 bar |
| Diesel stiffness dP/Pc | 0.92 | 0.21 | ~0.99 |
| Residence | 0.94-0.96 ms | ~4.0 ms | ~0.9 ms |
| Droplet fully evaporated in residence | ~32 um | ~83-84 um | ~31 um |
| Ignition-confirm 2.0 bar | not reached | reached | not reached |
| Spouting velocity c0 | exit velocity 465-513 m/s (no turbine) | 1148 m/s | 191-239 m/s by construction |
| U/c0 (U = 95.59 m/s) | n/a | 0.083 | 0.40-0.50 |
| Shaft power | n/a | 14.53 kW (P50 uncertainty 14.688 kW, `uncertainty/D_uncertainty.md`) | 1.19-1.86 kW |

Existing 5 bar CFD numbers for wall clearance (7.82 mm), bypass (43.7 %) and shear come from the B condition (GOX unchoked, 180.5 m/s, cold). They do not apply to A or C, where the GOX jet is sonic at the hole and underexpanded.

## 2. A: Phase 1 open-pipe operating point

**Face pressure.** Adiabatic pipe flow with friction (Fanno), exit static = ambient because the exit is not choked. Derivation is in `phase1_trade/D_phase1_trade.md`; reused unchanged. Assumptions: steady, adiabatic, constant friction factor (Haaland), perfect frozen gas, uniform inlet. Valid only while the exit stays subsonic, which it does (M 0.65-0.75).

Sch 80S, eta_c* 0.90 -> 1.00: face static 1.145 -> 1.192 bar; face stagnation 1.390 -> 1.486 bar; M at face 0.575 -> 0.613; M at exit 0.647 -> 0.717.

Axial profile, Sch 80S, eta 0.90 (x from face):

| x (mm) | 0 | 91 | 183 | 274 | 366 | 457 |
|---|---|---|---|---|---|---|
| Mach | 0.575 | 0.587 | 0.600 | 0.614 | 0.630 | 0.647 |
| p static (bar) | 1.145 | 1.121 | 1.097 | 1.070 | 1.043 | 1.013 |

**GOX orifice.** Isentropic nozzle relation. Choked when p_face/P0 <= (2/(g+1))^(g/(g-1)) = 0.528 for g = 1.395. At fixed 0.0220 kg/s the threshold face pressure is 2.532 bar, so A is choked and P0 is independent of face pressure.

| Cd | P0 (bar) | hole-exit static (bar) | p_exit/p_face (face 1.145) | fully expanded M | J |
|---|---|---|---|---|---|
| 0.75 (phase1_trade) | 4.785 | 2.532 | 2.211 | 1.590 | 1.678 |
| 0.7727 (Tier 1 CFD) | 4.644 | 2.457 | 2.146 | 1.570 | 1.629 |
| 0.738 (derated) | 4.862 | 2.573 | 2.247 | 1.601 | 1.706 |

Hole-exit velocity 297.9 m/s, exit density 3.980 kg/m3, exit static temperature 244.8 K (from 293.15 K supply, isentropic). Fully expanded temperature 195-199 K. Cold-jet risk to diesel is a question for the compressible case, not answered here.

Fully expanded jet diameter: effective sonic diameter sqrt(Cd) x 3.969 = 3.437 mm (Cd 0.75), times sqrt(A/A*) at the fully expanded M, gives 3.83 mm. It is smaller than the hole because Cd < 1 sets the sonic area.

Mach disk: Crist, Sherman and Glass, AIAA J. 4(1) 1966, x/D = 0.67 sqrt(P0/p_b), sonic nozzle. Here x/D = 1.33-1.37, x = 5.3-5.4 mm. Review: Franquet et al., Prog. Aerospace Sci. 77 (2015). Validity: moderately underexpanded sonic jet; the correlation is for a round nozzle into quiescent gas, while here the jet is angled into a crossflow of combustion gas. Treat as an order-of-magnitude location.

**Diesel.** Incompressible orifice, dP = 1.052 bar at every exit, jet velocity 15.76 m/s. Manifold = face + 1.052 = 2.197 bar (Sch 80S, eta 0.90).

**Gas at face.** Hot combustion gas 0.262-0.274 kg/m3. Cold GOX at 293 K, which is what the cold-flow CFD carries: 1.503-1.565 kg/m3. Gas Weber number 18025 vs 9682 at 4.91 bar.

## 3. B: Phase 2 choked stator

No MR-02 stator nozzle total throat area is recorded in the sizing or hardware files reviewed. The Tenkara original uses Stator_Area = 98 mm2 "assumed to be the same as the throat area", which is the LOX/IPA Tenkara value, not an MR-02 stator. Hardware open item S-Q4 asks what sets Pc.

What exists: the 5/8 in (15.875 mm) throat/plate, geometric area 197.9 mm2. Required geometric throat area for 5.0 bar at Cd 0.97: 196.6 mm2 (eta 0.90), 218.5 mm2 (eta 1.00). So the 5/8 in plate matches 5 bar only for eta_c* near 0.90. Whether the stator vane throats add up to that area is unknown. **Flag: do not assume the stator throat area equals the 5/8 in plate.**

At 4.91 bar: GOX unchoked, P0 6.019 bar, M 0.548, J 0.978, diesel manifold 5.962 bar.

Stator-inlet flow-quality outputs wanted for B, and what each model can give:

| Output | cold incompressible interFoamGox | compressibleInterFoam, cold | reacting spray (sprayFoam) |
|---|---|---|---|
| velocity profile at exit plane | yes | yes | yes |
| swirl angle | yes | yes | yes |
| GOX/diesel mixing via tracer | yes (passive tracer) | only if tracer added | yes, with species |
| temperature non-uniformity | no (isothermal) | only as energy transport of cold streams, no combustion | yes |
| O/F non-uniformity | proxy from tracer and alpha only | proxy | yes |
| residual droplet size/mass | no (VOF interface, no Lagrangian droplets, no evaporation) | no | yes, with breakup and evaporation models |

Which of these to add is Laser's choice; none is enabled.

## 4. C: subsonic stator + turbine (1D)

### 4.1 Rotor speed
U = pi D N / 60 = pi x 5.75 x 0.0254 x 12500 / 60 = **95.59 m/s**. Verified. This is the pitchline speed of a 5.75 in rotor; tip speed is higher if 5.75 in is the pitch diameter.

### 4.2 Optimum velocity ratio
Single-stage impulse: (U/c0)_opt = psi_n cos(alpha1) / 2 (Dixon and Hall, *Fluid Mechanics and Thermodynamics of Turbomachinery*, impulse stage; derivation in `throat/D_throat.md` section 2). With alpha1 = 18 deg, psi_n = 0.95: 0.452. The 0.4-0.5 band gives ideal spouting velocity C = U/0.5 to U/0.4 = **191-239 m/s**.

### 4.3 Sound speed
CEA/Cantera frozen gas, a0 = sqrt(gamma R T0): 734 m/s at 1.2 bar (T0 971 K), 737 m/s at 2.0 bar (T0 997 K), 742 m/s at 5.0 bar (T0 1048 K). At the matched stator exit the static temperature is ~730 K and the local sound speed ~730 m/s. 191-239 m/s is Mach 0.26-0.33. So the velocity that matches this rotor is well subsonic. Note T0 here is 971-1048 K, not the chat's 840 K (already flagged in `D_throat.md`).

### 4.4 Is a subsonic stator the better match?
On velocity ratio, yes: U/c0 0.40-0.50 vs 0.083, diagram efficiency 0.77 vs 0.26.
On power, no. Shaft power = mdot x c0^2/2 x eta_diag x 0.85. The matched points give **1.19 kW (U/c0 0.5), 1.47 kW (0.452), 1.86 kW (0.4)**, against **14.53 kW** at 4.967 bar choked (reproduces D_throat 14.56 kW). Better efficiency cannot recover the lost enthalpy: c0 drops by ~5x, and enthalpy by ~25x.

### 4.5 Pc for the matched point, and the area problem
Expanding to ambient, c0 = 191-239 m/s needs **Pc = 1.055-1.080 bar**. The stator geometric area (Cd 0.97) is then 1709-2143 mm2, equivalent diameter 1.84-2.06 in. The chamber bore area is only 828 mm2 (1.278 in). **A restriction inside the pipe cannot have that area.** Reaching 200 m/s needs a diffuser downstream of the chamber, or a larger chamber. Also, the open pipe exit itself already runs at 465-513 m/s (Sch 80S), so even removing every restriction leaves the exit faster than the matched velocity.

### 4.6 Pc vs stator area curve (0.100 kg/s, eta 0.90, Cd 0.97, convergent stator)
Stator exit static = back pressure p_b while unchoked; when p_b/Pc <= critical ratio (~0.567), the stator chokes and Pc = mdot c*_eff / (Cd A).

| equivalent stator exit dia | p_b 1.013 bar: Pc | stator | p_b 1.5 bar: Pc | p_b 2.0 bar: Pc |
|---|---|---|---|---|
| 5/8 in (15.88 mm) | 4.967, choked | | 4.967, choked | 4.967, choked |
| 3/4 in (19.05 mm) | 3.432, choked | | 3.432, choked | 3.434, unchoked M 0.98 |
| 7/8 in (22.22 mm) | 2.510, choked | | 2.516, unchoked | 2.717, unchoked |
| 1 in (25.40 mm) | 1.915, choked | | 2.058, unchoked | 2.405, unchoked |
| 1-1/8 in (28.57 mm) | 1.540, unchoked M 0.85 | | 1.836, unchoked | 2.247, unchoked |
| 1-1/4 in (31.75 mm) | 1.345, unchoked M 0.70 | | 1.716, unchoked | 2.161, unchoked |

Full curve in `config_c.json`. With p_b = ambient, the stator stays choked down to Pc ~1.79 bar; below that it unchokes. So a subsonic stator exhausting to atmosphere means Pc < ~1.79 bar.

### 4.7 Consequences
- **GOX regime.** GOX holes choke below 2.532 bar chamber pressure. Every subsonic-stator point exhausting to ambient is below 1.79 bar, so the GOX injector is choked and underexpanded, J = 1.678, as in A. GOX becomes unchoked only if the stator back pressure is raised (e.g. p_b 2.0 bar, Pc 2.5-3.0 bar for 3/4-7/8 in).
- **Ignition.** The 2.0 bar ignition-confirm threshold cannot be reached by a subsonic stator exhausting to ambient (Pc < 1.79 bar).
- **Residence and evaporation.** ~0.9 ms, droplets above ~31 um not fully evaporated, same as A and worse than B (~4 ms, ~83 um).
- **Back-pressure sensitivity.** dPc/dp_b = 0 while the stator is choked. Once unchoked, dPc/dp_b = 0.14 just below unchoke and rises toward ~0.6-0.9 as the stator exit gets larger. Then Pc follows the stator exit pressure, which depends on rotor speed and load if the stage has any reaction. No rotor map exists, so the coupling size is not computed. Risk: Pc, hence GOX regime and diesel stiffness, moves with turbine operating point. Choked B does not have this coupling.
- **CFD group.** C is a Pc (and outlet-pressure) parameter of the compressible A case, not a separate solver setup. It is listed as `phase2_subsonic_stator`, disabled, Pc list empty until a stator area and back pressure are chosen.

## 5. Compressible CFD options for A (and C). PENDING Laser. Nothing picked silently.

| Choice | Options | Recommendation (default in config) | Cost vs current cold case | What the alternatives get wrong |
|---|---|---|---|---|
| Solver | compressibleInterFoam + GOX tracer; compressibleMultiphaseInterFoam; gas-only rhoCentralFoam / rhoPimpleFoam jet first | compressibleInterFoam + tracer, same tracer method as interFoamGox | ~2-4x per step (energy, density equations, smaller acoustic dt); estimate, not measured | multiphase variant adds unused phases; gas-only misses diesel breakup and liquid |
| GOX inlet | hole-exit plane with sonic static p, T; include 5/32 in bore (L/d 4) + plenum | hole-exit plane | bore adds cells and a longer transient | exit-plane inlet assumes uniform sonic exit; misses vena contracta and Cd (use Cd to set effective area) |
| Liquid EOS | rhoConst; perfectFluid | rhoConst | none | perfectFluid adds compressibility irrelevant at these dP |
| Gas thermo | perfectGas O2, const transport; Sutherland | const transport, energy on | small | const mu misses T dependence in the cold jet (exit 245 K, fully expanded ~196 K) |
| Turbulence | laminar; LES WALE; LES Smagorinsky; RANS | laminar, matching current sweep, then compare | LES needs finer mesh and longer averaging | laminar misses turbulent shear growth; RANS smears shock cells |
| Resolution | current grids; local refinement | local refinement around GOX jet | depends on refinement | coarse grid smears shock cells (~5 mm long) and shear layer |
| Domain | full 18 in pipe; short domain with outlet p from 1D Fanno | full pipe | length ratio 457/19.8 ~ 23x cells along axis vs current box | short domain imposes the 1D pressure and misses exit effects and upstream influence |
| Outlet BC | totalPressure; waveTransmissive; inletOutlet | to be checked; smoke showed a totalPressure outlet misbehaving once the jet reached it supersonic | none | reflections contaminate shock cells |
| Time step | acoustic Courant <= 0.3 | maxCo 0.3 | many more steps than incompressible | larger Co risks instability at shocks |

ESI v2412 is installed on the box and ships compressibleInterFoam and compressibleMultiphaseInterFoam. The sweep solver build is v1912; v1912 also has compressibleInterFoam. Computadora WSL version not checked here.

## 6. Smoke run (SMOKE / PREDICTED)

`smoke/make_smoke_case.py`, ESI v2412 compressibleInterFoam, 27,648 cells, square inlet of the same area as one 5/32 in hole, sonic inlet static 2.532 bar, 244.8 K, 297.9 m/s, chamber 1.145 bar, laminar, no diesel, no tracer, 40 mm domain. Ran to 0.20 ms in 58 s serial.
Result: underexpanded jet forms. At 0.10 ms the axis pressure falls from 2.01 bar at 0.4 mm to 0.85 bar at 4.6 mm, Mach peaks at 1.71, then pressure recovers to 1.23 bar near 8.8 mm (first shock cell). Minimum T 186 K. At 0.20 ms the jet is still supersonic at the outlet and the outlet pressure jumps (0.83 to 1.84 bar between neighbouring cells): the totalPressure outlet is not acceptable for supersonic outflow. Coarse, short, gas only. Not a validation.

## 7. The ~203 m/s centerline speed-up (5 bar, Geometry D coarse)

Checked on the saved fields at 1.0, 1.4, 1.8 ms:
- Inlet BC magnitude is 180.5 m/s. Not the cause.
- Cell values, not only interpolated values, reach 203 m/s on the axis; the fastest cell in the domain is 232 m/s at (3.77, 0.25, 16.83) mm, in GOX (Y_gox 0.94).
- Steady in time: same field at all three times.
- Plane integrals normal to the GOX axis (`jet203_check.py`): volume flux through the half-velocity core is 2.13-2.16 cm3/s at s = 2-6 mm, close to the inlet flux (~2.23 cm3/s intended). Core area stays 13.3-13.7 mm2. Flux-mean speed over the core is 156-161 m/s, below the inlet speed. So the jet as a whole is not accelerating; the excess is local.
- The overspeed starts near the hole edge: at s ~ 0.5 mm edge cells reach 187-189 m/s while the centre is ~180; at s ~ 2 mm edge cells reach 197-200 m/s.
- Momentum convection scheme is `Gauss linearUpwind grad(U)`, which is not bounded. Cell size 0.70 mm, about 5-6 cells across the hole.

Conclusion: not the BC, not post-processing, not unsteadiness, not bulk contraction. Most consistent with local numerical overshoot near the staircase hole edge on a coarse mesh with an unbounded convection scheme. Not proven: a bounded-scheme or finer-grid rerun would settle it. It will carry into new cases that reuse this mesh density and scheme, including compressible ones, so peak jet speed should be checked against the inlet in every new case.

## 8. Sweep config
`sweep/sweep_config.json` gains `groups`: `phase2_stator` ENABLED (the existing 18 cold 4/5/6 bar cases), `phase1_open_pipe` disabled with option keys defaulting to the recommendations above, `phase2_subsonic_stator` disabled. `run_sweep.py` ignores `groups`, so the default run is unchanged (18 cases). No sweep was launched.

## 9. Decisions Taken (Laser, t91u / t94u, 2026-12-30) and Overnight Run Deviations

**Approved decisions:**
- **Pipe bore:** NPS 1-1/4 Sch 80S, ID **1.278 in (32.461 mm, R = 16.2305 mm)** used everywhere (clearance metric, renders, compressible and incompressible case metadata).
- **Configurations:** Run all three in order **A -> C -> B**:
  - **A (Phase 1 open pipe):** 4 compressible cases (`compressibleInterFoam` + `Y_gox` `scalarTransport` FO on ESI v2412), Pc_face = 1.1451 bar.
  - **C (Phase 2 subsonic stator):** 1 representative compressible case at matched Pc = 1.065 bar (U/c0 = 0.452), p_out = 1.01325 bar.
  - **B (Phase 2 choked stator):** all 18 `interFoamGox` cold incompressible cases (baseline panel c + Geometry D, coarse/medium/fine, Pc = 4/5/6 bar), regenerated on the 1.278 in bore.
- **No combustion / no reacting sprayFoam.**
- **Accepted compressible defaults:** `compressibleInterFoam` + GOX tracer, hole-exit sonic inlet, liquid `rhoConst`, gas `perfectGas` O2 const transport with energy on, `laminar`, acoustic `maxCo 0.3`.
- **Outlet BC fix (verified on ESI v2412):** `waveTransmissive` (`fieldInf = p_out`, `lInf = 1.0`, `gamma = 1.395`) on `p_rgh` with `inletOutlet` on `U, T, alpha.diesel, Y_gox`. Verified in `/tmp/comp_smoke` (0.20 ms, clean exit) and in `overnight.sh --quick` (3/3 passed).

**Explicit deviations from full-ideal defaults (to fit the ~6-7 h overnight budget on computadora at 14 ranks):**
1. **Shortened 60 mm axial domain for 3 of 4 Group A cases and Group C (instead of 457 mm full pipe for every case):** Meshing the full 18 in pipe at ~0.4 mm jet resolution (~500k cells, acoustic dt ~1.6e-7 s) would take ~18-25 h per case. Three A cases and C use a 60 mm (~15 D_gox) axially graded domain (capturing the 5.4 mm Mach disk, 6.0 mm diesel impingement, 13.1 mm GOX crossing, and primary breakup), with `p_out = 1.130 bar` (1D Fanno static at z = 60 mm) for A and `1.01325 bar` for C. One dedicated **full-pipe** case (`A_open__geometry_D__fullpipe__pc1p145`, 457.2 mm graded axially, ~122k cells, `p_out = 1.01325 bar`) is included so the full-length pipe pressure/Mach/exit-plane check still runs.
2. **Effective sonic GOX inlet diameter (`d_eff = sqrt(0.75) * 5/32 in = 3.437 mm`):** Because the hole-exit sonic BC omits the 5/32 in bore and vena contracta, using the geometric 5/32 in diameter at M = 1 would inject 1/Cd (+33%) too much GOX mass flow. Using `d_eff` preserves the exact 0.0220 kg/s choked mass flow, p_e = 2.532 bar, T_e = 244.8 K, u_e = 297.9 m/s.
3. **Bounded velocity convection (`Gauss limitedLinearV 1`) in compressible cases (A, C):** Replaces unbounded `Gauss linearUpwind grad(U)` to suppress the local numerical overshoot seen in the 203 m/s audit. Group B keeps its existing `interFoamGox` setup unchanged so results remain directly comparable, with `flow_quality.py` flagging peak speed vs inlet on every case.
4. **GOX tracer in compressible cases via built-in v2412 `scalarTransport` FO (runtime-probed):** Avoids duplicating `compressibleInterFoam` C++ sources across OpenFOAM installs. On computadora's Ubuntu `/usr/lib/openfoam/openfoam2412`, functionObjects work natively so `Y_gox` is solved; if the conda `sha1` FO bug is detected (as on the assistant box), the runner automatically falls back to `-noFunctionObjects` and logs the skip.
5. **Physical time = 2.5 ms for A and C:** Open-pipe residence time is ~0.94 ms; 2.5 ms gives >12 gas flow-throughs of the 60 mm domain and ~39 mm of diesel travel (well past the 13.1 mm GOX crossing), with >1 ms quasi-steady averaging window.

### 9.1 Stage 2: full-pipe stator-condition cases (Laser approved, t95u)

Appended at the END of the overnight order, after the 23 stage-1 cases. Same `fullpipe` mesh as `A_open__geometry_D__fullpipe__pc1p145` (457.2 mm, 122,496 cells), `compressibleInterFoam` + `Y_gox`, 2.5 ms, no combustion. All results PREDICTED.

6. **`B_stator__geometry_D__fullpipe__pc5`: unchoked GOX inlet.** At Pc = 5 bar the GOX holes are unchoked (they choke below 2.532 bar). The hole-exit inlet therefore uses the isentropic unchoked state from `injector/orifice.py` `gas_orifice` at the design-point values Cd = 0.75, T0 = 293.15 K: P0 = 6.088 bar, M = 0.539, u = 170.82 m/s, p_exit = 5.000 bar, T_exit = 277.25 K, rho_exit = 6.9405 kg/m3. The patch radius stays `sqrt(0.75) * 5/32 in / 2` (d_eff 3.437 mm), so rho_exit * u * Cd * A_geom = 0.0220 kg/s. Checked against the numbers quoted for the old incompressible 5 bar cases:
   - 180.5 m/s is the ideal isentropic exit speed at Cd = 0.738 and T0 = 306.094 K (orifice.py gives 180.54 m/s; P0 = 6.175 bar). It is not the Cd = 0.75 design-point speed.
   - P0 = 6.070 bar is the Tier 1 CFD orifice result at CFD Cd = 0.7727, T0 = 306.1 K (`D_cfd.md` section 3.2), not the sizing P0.
   - 6.2865 kg/m3 = 5 bar / (R * 306.094 K), the chamber density at supply temperature, not the expanded hole-exit density. With the geometric hole area it implies 0.0281 kg/s, above 0.0220 kg/s, because the old cases set J by density and speed rather than by mass flow.
   - `DESIGN_POINT.md` lists Cd = 0.75, M = 0.539, u = 170.8 m/s, dP = 1.088 bar, which matches the inlet used here. The compressible A/C cases also use Cd = 0.75 and T0 = 293.15 K, so B full pipe is consistent with them. Laser's stated preference Cd = 0.738 would give 173.3 m/s at T0 = 293.15 K.
7. **Choked stator modelled as a pressure outlet.** No MR-02 stator throat area is recorded, so the stator is not meshed. The pipe-exit plane gets the same `waveTransmissive` outlet as A, with `fieldInf = 5.0 bar`. The exit plane is the stator inlet, upstream of the throat, where the flow is subsonic, so a pressure condition is admissible there. It holds the exit pressure near 5 bar in the mean but lets waves leave; it does not impose the stator inlet velocity profile or the contraction into the throat. The stator inlet profile it reports is therefore that of a pipe discharging at 5 bar.
8. **`C_subsonic__geometry_D__fullpipe__pc1p065`:** identical to the existing C case (choked sonic GOX inlet, p_out = 1.01325 bar) on the full pipe.
9. **Physical time 2.5 ms, same as the A full-pipe case.** Cold-flow transit of the 457.2 mm pipe is much longer than 2.5 ms: bulk cold-gas speed is about (0.022/rho_cold + 0.078/846.9) / A_bore, about 4.1 m/s at 5 bar (rho_cold 6.56 kg/m3) and 17.8 m/s at 1.145 bar (1.50 kg/m3), giving about 110 ms and 26 ms. So at 2.5 ms the exit plane has not yet seen the injected propellants, and the exit-plane flow quality describes the initial fill, not developed stator-inlet flow. Developed stator-inlet quality would need a physical time of order the transit time, which is outside the 1-1.5 h budget.
10. **`build_solver.sh` and `overnight.sh`** now source the OpenFOAM bashrc before `set -eo pipefail`. Separately, `build_solver.sh <bashrc path>` recurses on the box conda v2412 bashrc (it reads `$1`) and segfaults; calling it with the environment already loaded works. Stage 2 does not rebuild because the prebuilt binary is present.
11. **`shear.py`** reads mu, rho and sigma from `constant/thermophysicalProperties*` when `constant/transportProperties` is absent, so shear runs on compressible cases. Gas density there is the hole-exit reference value from `case_meta.json`, used only for We_g and the velocity ratio; interface shear uses mu_gas directly.
