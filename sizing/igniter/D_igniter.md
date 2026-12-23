# D_igniter: MR-02 augmented spark-torch igniter (ASI) sizing

Status: **derivation for Laser sign-off.** Every number below is **PREDICTED**; no MR-02 igniter test exists.
Code: `model.py` (physics), `run_igniter.py` (writes `results.json`, `igniter_trade.png`, `igniter_feed_sensitivity.png`), tests in `tests/test_igniter.py`.
Run: `cd /workspace/mr02/work && venv/bin/python -m sizing.igniter.run_igniter` and `venv/bin/pytest sizing/igniter/tests -v`.

MR-02 is Laser's own diesel/GOX gas generator. Baseline used here (task brief, matches `design_point/design_point.json`):
main mdot 0.100 kg/s, O/F 0.282, Pc 5 bar (band 4-6 bar), 1.25 in ID stainless chamber, GOX from a 125 psig welding-bottle regulator.
MR-01 context (`/workspace/staffing/mr02-context.md`): bare spark plug; Laser, X, Oct 24 2025: "This spark plug jazz isn't working."

Environment note: RocketCEA was not installed in `/workspace/mr02/work/venv` at the start. I installed gfortran, python3-dev and RocketCEA 1.2.3 into that venv so the model uses live RocketCEA as required.

---

## 0. Design point (summary)

| item | value | trace |
|---|---|---|
| Igniter fuel | propane vapor, regulated | §1 |
| Igniter Pc (torch alone, main chamber near ambient) | 6.51 bar | §4, `results.json design.pc_bar` |
| Igniter O/F | 1.241 (phi 2.92) | §3 |
| T0 | 1761 K | RocketCEA GC3H8/GOX |
| c* equilibrium | 1524 m/s | RocketCEA |
| mdot | 1.424 g/s (propane 0.635, GOX 0.788) | §2, §4 |
| Thermal power | 10.68 kW = 2.75 % of main GG 388.0 kW | §2 |
| Throat | 5/64 in (1.984 mm) | §4 |
| Propane orifice | 1/32 in (0.794 mm) | §5 |
| GOX orifice | 1/32 in (0.794 mm) | §5 |
| Bore | 3/8 in OD x 0.049 in wall tube, ID 0.277 in (7.04 mm) | §6 |
| Chamber length (face to throat convergence) | 1.25 in (31.75 mm) | §6 |
| L* | 399 mm (15.7 in), residence 0.54 ms | §6 |
| Propane feed | 8.00 bar abs (101.3 psig), regulated | §5 |
| GOX feed | 9.63 bar abs (125 psig set) | §5 |
| Stiffness dP/Pc,ig | propane 0.23, GOX 0.48 | §5 |
| Optional staged fuel | core #77 (0.457 mm), sleeve #72 (0.635 mm) | §3 |

---

## 1. Why a gaseous torch fuel beats sparking liquid diesel directly

**Claim.** A spark can ignite a mixture only if the local gas-phase fuel concentration at the gap is between the flammability limits, and the gap is larger than the quenching distance. Diesel at ambient fails the first condition; propane and methane meet it.

**Step 1. Flash point bound.** The flash point is the lowest temperature at which the equilibrium vapor above the liquid reaches the lower flammability limit (LFL) in air. ASTM D975 No. 2-D requires flash point >= 52 C (126 F) (Chevron spec via KasperCalc; ICSC 1561: "above 52 C explosive vapour/air mixtures may be formed").
Assumption: closed-cup equilibrium vapor. Validity: open chamber with sprays and drafts is not at equilibrium, so this is a bound on the bulk vapor, not a proof that no local ignition is possible.

**Step 2. Vapor fraction at ambient.** For an ideal vapor, the saturated mole fraction is y = p_sat / p. n-Dodecane (CoolProp) gives p_sat = 11.7 Pa at 20 C, so y = 1.15e-4 at 1 atm. Diesel LFL in air is about 0.6 vol % (explosionresearch table). So y / LFL = 0.019: the equilibrium vapor is about 50x too lean. At 40 C the ratio is 0.095.
Diesel itself has lighter fractions: SDS vapor pressures at 40 C are 0.04-0.4 kPa (KasperCalc compilation), i.e. 0.04-0.39 vol %, still below 0.6 %.
Propane at 20 C has p_sat = 8.36 bar abs (CoolProp), so it is a gas at any torch pressure. Methane is a gas above -161.5 C.

**Step 3. Spark energy.** Minimum ignition energy (MIE) in air: propane 0.25 mJ, methane 0.21 mJ; propane in pure oxygen 0.0021 mJ (explosionresearch table). For jet fuel / kerosene, MIE falls from about 100 J at 25 C to about 40 mJ at 52 C (Lee & Shepherd 2000, as cited by Bane et al. 2011), and kerosene vapor at 60 C ignited at 0.65 mJ (Bane et al., J. Loss Prev. Process Ind. 2011). The spark energy is not the limit once the fuel is vapor; the vapor supply is.

**Step 4. Quench and wetting.** Quenching distance in air is about 2.0 mm for propane and methane (Sci. Rep. 2025 compilation). Liquid on the electrodes adds a heat sink and displaces the gas. A torch avoids both by putting the spark in a gas-gas mixing zone inside a small tube.

**Step 5. Oxygen widens the window.** In oxygen the propane flammable range is 2.3-55 vol % fuel and methane 5.2-79 vol % (secondary compilation, EICS "oxygen enrichment" table). Convert vol % x to O/F by mass:
O/F = (1 - x) / x * M_O2 / M_fuel.  (1.1)
Propane: O/F 0.59 to 30.8. Methane: O/F 0.53 to 36.4. The design O/F 1.24 and the stoichiometric core (3.63) both sit inside.

**Torch fuel comparison, live RocketCEA, Pc 6.51 bar (PREDICTED):**

| fuel | CEA card | stoich O/F | T0 stoich (K) | O/F at phi 2.92 | T0 at phi 2.92 (K) | c* at phi 2.92 (m/s) | heat release at phi 2.92 (MJ/kg) | soot onset O/F |
|---|---|---|---|---|---|---|---|---|
| propane | GC3H8 (gas, 298.15 K) | 3.628 | 3344 | 1.241 | 1761 | 1524 | 7.50 | 1.085 |
| methane | GCH4 (gas, 298.15 K) | 3.989 | 3292 | 1.364 | 1600 | 1538 | 7.35 | 1.044 |
| diesel | DieselTyp (liquid, eval/DIESEL_CARD.md) | 3.367 | 3384 | 1.152 | 1852 | 1484 | 7.43 | 1.152 |

Card note: RocketCEA's built-in C3H8 / Propane card is **liquid** propane at 231.08 K. I added a gaseous propane card at 298.15 K, h = -104.68 kJ/mol (CEA thermo.inp gaseous C3H8, TRC 10/85).

Reading: once vaporized, the three fuels give similar torch thermochemistry. The difference is at the spark, Steps 1-4. Diesel at the same equivalence ratio also sits on its soot onset (O/F 1.152).
Choice: **propane**. It comes in hardware-store cylinders and is vapor at ambient. Methane is thermochemically fine but is not a hardware-store bottle in the US (it needs a compressed-gas cylinder and regulator). Its advantage is that regulated methane does not depend on bottle temperature.

---

## 2. Igniter thermal power and mass flow

**Definition.** Thermal power = mdot x q, where q is the LHV-basis heat release per kg of mixture:
q = h_reactants - h_products,eq(298.15 K), water as vapor, condensed graphite allowed.  (2.1)
Reactant enthalpy from RocketCEA `get_Chamber_H`; product equilibrium at 298.15 K from Cantera GRI-Mech 3.0 + graphite, element balance from the fuel formula and O/F.

Why not mdot_fuel x LHV: the main GG runs at O/F 0.282, far below diesel stoichiometry (3.37). Only part of the fuel's heating value is released; the rest leaves as H2, CO, CH4 and soot. Using fuel LHV would overstate the main thermal power.

**Main GG.** q_main = 3.880 MJ/kg at O/F 0.282, 5 bar. P_main = 0.100 x 3.880e6 = **388.0 kW**.
Band 1-5 %: **3.88 to 19.40 kW**.

**Igniter.** At the design point q_ig = 7.504 MJ/kg, mdot 1.424 g/s, so P_ig = **10.68 kW = 2.75 %** of P_main. Inside the band.
The flow is set by the chosen 5/64 in throat (§4), not picked freely; it lands mid-band.
Cross-check: the Tenkara-archive igniter script (`5k_torch/Torch Design/Igniter Sizing.py`, H2/GOX) uses torch mdot = main mdot / 200 = 0.5 % by mass, citing "prior art". MR-02 igniter mass fraction here is 1.424e-3 / 0.100 = 1.42 % by mass. Different basis (mass vs thermal power), both small.

NASA SP-8051 (1971) is "Solid Rocket Motor Igniters". It covers pyrotechnic and pyrogen igniters, not liquid-engine torch sizing, so I do not take a torch power fraction from it. The 1-5 % band is the task requirement.

---

## 3. Igniter O/F

**Bounds.**
1. Soot: RocketCEA equilibrium condensed carbon for propane/GOX appears at O/F <= 1.085 (6.5-7 bar). Keep O/F > 1.09 to avoid soot fouling the plug and throat.
2. Wall: the throat is the hot station (§7). At the design point the throat inner wall stays below the 304 solidus (1673 K) for 4.8 s. Higher O/F raises T0 steeply: O/F 1.4 gives 2140 K, and the throat reaches solidus in 1.7 s.
3. Spark: closer to stoichiometric is easier to spark, but stoichiometric propane/GOX is 3344 K, far above any stainless limit.

**Selection.** Overall O/F **1.24** (PREDICTED): above soot onset with margin, T0 1761 K, throat survives a 3 s pulse (§7).

**Spark core.** Recommended layout: split the propane. A core fraction sized for stoichiometric O/F with all the GOX enters at the spark plug; the rest enters downstream along the wall as a sleeve/film and brings the exit to O/F 1.24. This is the Purdue ignitor pattern (Helderman 2009: core flame at the plug, sleeve fuel added along the insert, final O/F lower than core).
Split: core fuel = mdot_ox / 3.628 = 0.217 g/s, 34.2 % of propane; sleeve 0.418 g/s.
Core orifice exact 0.464 mm, nearest **#77 (0.457 mm)**; sleeve exact 0.644 mm, nearest **#72 (0.635 mm)**. These are number drills; no fractional drill falls between 1/64 in (0.397 mm) and 1/32 in (0.794 mm).
Caveat: Purdue's tested core was oxygen-rich (H2 fuel), and its methane note asks for core O/F >= 20 to protect the insert. A stoichiometric hydrocarbon core is PREDICTED only; the sleeve split must be checked by igniter-only firings.

---

## 4. Igniter chamber pressure and throat

**Step 1. Requirement.** The torch must keep flowing into the main chamber while the main chamber lights. Positive flow needs Pc,ig > p_main. The torch stays choked while
Pc,ig / p_back >= [(gamma + 1)/2]^(gamma/(gamma - 1)).  (4.1)
Derivation: isentropic nozzle flow reaches Mach 1 when p/p0 = [2/(gamma+1)]^(gamma/(gamma-1)); invert. Frozen gamma 1.306 at the design point gives critical ratio 1.836.

**Step 2. Supply limit.** Propane vapor pressure at 20 C is 8.36 bar abs; GOX regulator at 125 psig is 9.63 bar abs. Torch Pc must sit below both. Keeping the torch choked against 5 bar needs Pc,ig >= 1.836 x 5 = 9.18 bar, and against 6 bar 11.0 bar. Neither supply can feed that. **So the torch cannot stay choked once the main chamber is at 5-6 bar with these supplies.** It stays choked only while p_main < Pc,ig / 1.836 = 3.55 bar, i.e. during the early part of light-off.

**Step 3. Back-pressure solve.** With the throat unchoked, exit pressure equals p_back, and throat flow follows the isentropic nozzle relation (Sutton & Biblarz ch. 3). `solve_with_back_pressure` balances injector flows against this throat flow. Result (PREDICTED):

| main chamber p_back (bar) | Pc,ig (bar) | O/F | T0 (K) | mdot (% of torch-alone) | throat choked |
|---|---|---|---|---|---|
| 1.01 | 6.51 | 1.241 | 1762 | 100 | yes |
| 3.0 | 6.51 | 1.241 | 1762 | 100 | yes |
| 4.0 | 6.56 | 1.252 | 1789 | 99 | no |
| 5.0 | 6.90 | 1.347 | 2020 | 93 | no |
| 6.0 | 7.37 | 1.615 | 2566 | 82 | no |

Flow stays positive at 6 bar, but O/F and T0 rise because the propane feed dP shrinks faster than the GOX dP. Consequence: shut the igniter off soon after main ignition is confirmed (§8). Check valves on both igniter lines prevent main gas from backing into them.

**Step 4. Throat size.** For a choked throat, mdot = Cd_t Pc At / (eta_c* c*_eq),  (4.2)
with Cd_t 0.97 and eta_c* 0.90 assumed (same as the main throat baseline in `design_point.json`). eta_c* < 1 means the real c* is lower, so the throat passes more mass at a given Pc, hence division.
Target torch-alone Pc about 6.5 bar at about 1.4 g/s gives At about 3.1 mm2, d about 2.0 mm. **5/64 in (1.984 mm)** is the nearest fractional drill. Coupled solution with the 1/32 in orifices: Pc,ig 6.51 bar, mdot 1.424 g/s.

---

## 5. Feed orifices, feed pressures, stiffness

**Step 1. Compressible orifice flow** (isentropic, Sutton & Biblarz ch. 3):
mdot = Cd A p_up / sqrt(R T) x f(pr), pr = p_dn / p_up,
f = sqrt(gamma) [2/(gamma+1)]^((gamma+1)/(2(gamma-1))) if pr <= pr_crit,
f = sqrt{ 2 gamma/(gamma-1) [pr^(2/gamma) - pr^((gamma+1)/gamma)] } otherwise.  (5.1)
Supply properties from CoolProp at 293.15 K: propane gamma 1.25 (near vapor), GOX gamma 1.41. Cd 0.70 assumed for both small drilled holes; must be measured by cold flow.

**Step 2. Unchoked.** p_up/Pc,ig is 8.00/6.51 = 1.23 for propane and 9.63/6.51 = 1.48 for GOX, both below their critical ratios (1.80 and 1.90). Both igniter orifices are unchoked, so Pc,ig feeds back on both flows and on O/F.

**Step 3. Propane pressure depends on bottle temperature.** Unregulated propane vapor gives O/F 1.74 at 15 C bottle (T0 2762 K) and 0.89 at 25 C (sooting) with the same hardware (`results.json sensitivity`). **A propane regulator is required.** Set it at 8.00 bar abs (101.3 psig), below p_sat at 20 C (8.36 bar), so the set point holds for bottle temperatures >= 20 C. Below 18.3 C, p_sat falls under 8.00 bar (CoolProp) and regulation is lost.

**Step 4. Orifice choice.** With 1/64 in steps, fractional orifices are coarse at this size. 1/32 in (0.794 mm) for both propane and GOX, with propane 8.00 bar and GOX 125 psig, gives O/F 1.241. Number-drill pair #69/#68 gives O/F 1.253 but is not fractional.

**Step 5. Stiffness** S = (p_feed - Pc,ig) / Pc,ig.  (5.2)
Propane (8.00 - 6.51)/6.51 = **0.23**; GOX (9.63 - 6.51)/6.51 = **0.48**. Both above the 0.15-0.20 rule of thumb for injector dP, but because the orifices are unchoked the stiffness does not decouple the torch from Pc,ig.

**Sensitivity (PREDICTED), same hardware:**

| case | Pc,ig bar | O/F | T0 K |
|---|---|---|---|
| propane 8.00, GOX set 9.63 (design) | 6.51 | 1.241 | 1761 |
| propane 8.00, GOX droop 9.17 | 6.13 | 1.100 | 1418 |
| propane 7.80, GOX set | 6.57 | 1.350 | 2027 |
| propane 8.20, GOX set | 6.44 | 1.158 | 1547 |
| Cd fuel 0.60 (was 0.70) | 6.61 | 1.473 | 2297 |
| Cd ox 0.80 (was 0.70) | 7.15 | 1.662 | 2645 |
| eta_c* 1.00, GOX set | 7.02 | 1.394 | 2126 |
| eta_c* 0.80, GOX droop | 5.66 | 1.062 | 1378 |

O/F is sensitive to Cd, regulator setting and GOX droop. Cold-flow both orifices, measure Cd, and trim the propane regulator set point to hit O/F 1.15-1.30 before any firing. Keep the GOX bottle above the droop point (feed model: SR 700 at 125 psig set delivers 9.17 bar abs from a 2000 psig bottle).

---

## 6. Bore, length, L*

Bore: **3/8 in OD x 0.049 in wall** stainless tube, ID **0.277 in (7.04 mm)**. Contraction ratio (Dc/Dt)^2 = 12.6.
Length face to throat convergence: **1.25 in (31.75 mm)**, a recommendation, not a derived optimum.
L* = Vc / At = (pi Dc^2 / 4) L / At = 399 mm (15.7 in).  (6.1)
Residence time tau = rho0 Vc / mdot = 0.54 ms, with rho0 = 0.627 kg/m3 from RocketCEA.
Gas-gas propane/GOX needs no droplet evaporation, so the liquid-engine L* rules do not govern directly. L* here is reported, not optimized. No sourced torch L* requirement was found.

---

## 7. Spark plug and torch wall survival

**Plug.** Miniature **1/4-32** spark plug, mounted radially in a boss on the torch body, electrode gap in the core mixing zone. Thread major diameter 1/4 in (6.35 mm). M10x1 is the metric alternative. Recess depth: not derived; set it so the gap sees mixed core gas and is not washed by a cold jet. Purdue used Champion CH31887-3 / Auburn I-33 plugs for its GOX/GH2 ignitor; those are lab parts, not a requirement here.

**Wall model.** 1D radial transient conduction through the tube wall, 21 nodes, method of lines (BDF), outer surface adiabatic (conservative for a short pulse). Inner surface convection q = h_g (T_aw - T_w), h_g from Bartz (1957) with Dt/Rc = 1 assumed, recovery factor Pr^(1/3). 304 stainless: rho 7900, cp 530, k 19.5, oxidation limit 1143 K, solidus 1673 K (from `cooling/cooling.py`).
Bartz was correlated for rocket nozzles; applied to a 2 mm torch throat it is an extrapolation. PREDICTED.

| station | h_g initial (W/m2K) | T inner at 1 s | 2 s | 3 s | time to 1143 K | time to solidus |
|---|---|---|---|---|---|---|
| throat | 9687 | 1166 K | 1448 K | 1581 K | 0.94 s | 4.8 s |
| bore | 1024 | 531 K | 699 K | 840 K | 6.0 s | > 10 s |

If the torch were held on with the main chamber at 6 bar (T0 2566 K, §4), the throat would reach solidus in about 1.0 s.

Reading: a 3 s pulse keeps the throat below melting (margin about 90 K) but above the continuous oxidation limit after about 1 s. Recommend total torch burn **<= 2 s**, hard stop at 3 s, and inspect the throat after each firing. A copper or nickel throat insert would add margin; that is a Hardware & Test choice.

---

## 8. Controls sequencing (recommended, PREDICTED timing)

Pattern follows the Purdue ignitor sequence (Helderman 2009: O2 and spark on together, fuel 0.05 s later, spark 0.3 s, TC check before mains, N2 purge at igniter shutdown) and the MR-02 Controls rule that every transition is sensor-gated (`controls/sequence.md`).

| step | command | gate / timing |
|---|---|---|
| 1 | pre-purge (argon) | existing PRE_PURGE |
| 2 | spark on | t = 0; spark lead 0.1-0.3 s |
| 3 | igniter GOX valve open | t = 0.1 s |
| 4 | igniter propane valve open | t = 0.15 s (GOX lead 0.05 s) |
| 5 | confirm torch | torch Pc rise or torch TC rise within 0.5 s; else abort, close igniter valves, purge |
| 6 | main GOX open, then main diesel | after torch confirmed; main light typically a few 0.1 s later |
| 7 | confirm main light | existing ignition rule (TC rise) |
| 8 | igniter off + argon purge of igniter lines | 0.2-0.5 s after main light confirmed; total torch burn <= 2 s |

Torch confirmation sensor ranges (PREDICTED): torch Pc about 6.5 bar torch-alone, rising toward 7.4 bar as the main reaches 6 bar; torch TC sees gas up to about 1760 K, so use a shielded or short-exposure TC or a Pc switch.
Valve response times for the igniter valves are unknown; the timings above assume fast solenoid valves, not the 3-8 s motorized ball valves of the main GOX line.

---

## 9. Flags for Laser

1. Propane needs its own regulator (8.00 bar abs) and a bottle at >= 20 C. Unregulated propane swings O/F from 1.74 (15 C) to 0.89 (25 C).
2. The torch cannot stay choked against a 5-6 bar main chamber with propane vapor and 125 psig GOX. Flow stays positive (82 % of torch-alone flow at 6 bar) but O/F rises to 1.62. Shut the torch off promptly after main light.
3. Cd 0.70, Cd_t 0.97, eta_c* 0.90 are assumed. O/F moves a lot with Cd. Cold-flow both orifices first.
4. Staged core/sleeve split uses number drills (#77, #72) and a stoichiometric core that is untested for hydrocarbons.
5. GG chat operating point is 0.40 kg/s, while this sizing uses 0.100 kg/s from the brief and design point. At 0.40 kg/s the main thermal power is 4x higher, so the same torch is about 0.69 % of main power, below the 1 % band. Throat and orifices would need resizing.
6. NASA SP-8051 is a solid-motor igniter monograph; not used for numbers.

## Sources

- ASTM D975 No. 2-D flash point >= 52 C; diesel vapor pressure 0.04-0.4 kPa at 40 C: KasperCalc diesel properties page (secondary). ICSC 1561 Diesel fuel No. 2.
- Flammability limits, MIE, quenching distance: explosionresearch.com gases table; Sci. Rep. 2025 (s41598-025-14686-6) Table 2; EICS oxygen enrichment table (oxygen limits, secondary).
- Bane, Ziegler, Boettcher, Coronel, Shepherd, "Experimental Investigation of Spark Ignition Energy in Kerosene, Hexane, and Hydrogen", J. Loss Prev. Process Ind. (2011), citing Lee & Shepherd (2000).
- Helderman, "Purdue Ignitor Design and Operations Manual", 2009 (Tenkara archive, read-only).
- NASA SP-8051, Solid Rocket Motor Igniters, 1971.
- D. R. Bartz, Jet Propulsion 27(1):49-51 (1957); Sutton & Biblarz, Rocket Propulsion Elements, ch. 3 (nozzle flow) and ch. 8 (heat transfer).
- RocketCEA 1.2.3 / NASA CEA; CoolProp 8.0.0; Cantera 3.2.0.
- eval/DIESEL_CARD.md (DieselTyp card).
