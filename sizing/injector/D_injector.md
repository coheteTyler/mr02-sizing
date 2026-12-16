# D_injector: derivations for the MR-02 injector sizing

Status: **awaiting Laser's sign-off.** Nothing downstream should use these until he signs. All numerical results are **PREDICTED**. Code: `orifice.py`, `options.py`, `coax.py`, `drills.py`, `geometry.py`, `geom_solve.py`. Tables: `options_tables.md`, `geometry_tables.md`. Tests: `test_injector.py`.

Point used throughout: 0.40 kg/s total, O/F 0.282 (diesel 0.3120 kg/s, GOX 0.0880 kg/s), Pc 4, 5, 6 bar, chamber 1.25 in ID. Diesel density 846.9 kg/m3 (mean of four measured US ULSD samples, `eval/DIESEL_PROPERTIES.md`). GOX: gamma 1.395, R 259.84 J/kgK (Tenkara yaml), supply temperature 293.15 K (**ASSUMED**). Cd 0.75 unless stated; Cd is not measured for these holes.

## 1. Liquid orifice law

**Statement.** For an incompressible liquid through an orifice, mdot = Cd A sqrt(2 rho dP), so dP = (mdot / (Cd A))^2 / (2 rho).

**Derivation.**
1. Steady Bernoulli along a streamline from the manifold (velocity ~0, pressure P_up) to the vena contracta (pressure Pc): P_up / rho = Pc / rho + u^2 / 2.
   - Assumes steady, incompressible (liquid Mach number ~0), inviscid along the streamline, no elevation change, uniform upstream state.
2. So u = sqrt(2 dP / rho), with dP = P_up - Pc. This is the velocity at the vena contracta.
3. Mass flow = rho x velocity x area at the vena contracta. The vena contracta area is smaller than the hole area, and friction lowers velocity. Both are lumped into Cd: mdot = Cd A_geom sqrt(2 dP / rho).
   - Validity: Cd depends on inlet edge, L/d, and Reynolds number (SP-8089 Figs. 13 and 15 show Cd against inlet geometry and L/d). Cd 0.75 is the chat's value, not a measurement.
4. Invert: dP = (mdot / (Cd A))^2 / (2 rho).
5. Momentum flux at the vena contracta: rho u^2 = 2 dP exactly, from step 2. So the diesel momentum flux depends only on dP, not on Cd directly. If Cd is lower, dP needed for the same flow is higher, so the jet is faster.

**Check.** Test `test_liquid_orifice_inversion`.

## 2. Gas orifice law, compressible and choked

**Statement.** Ideal isentropic mass flux, with r = P_exit / P0:
G = P0 sqrt( 2 gamma / ((gamma - 1) R T0) (r^(2/gamma) - r^((gamma+1)/gamma)) ), r = max(Pb/P0, r*), r* = (2/(gamma+1))^(gamma/(gamma-1)).
mdot = Cd A G.

**Derivation.**
1. Isentropic flow from stagnation: T0/T = 1 + (gamma-1)/2 M^2, P0/P = (T0/T)^(gamma/(gamma-1)). Assumes adiabatic, reversible, ideal gas, steady.
2. Velocity u = M sqrt(gamma R T). Mass flux rho u = P/(R T) u.
3. Substitute to get G(r) above, with the exit pressure equal to the back pressure Pb while the flow is subsonic.
4. Maximise G over r: dG/dr = 0 gives r* = (2/(gamma+1))^(gamma/(gamma-1)). At r* the exit is sonic, M = 1. For GOX, r* = 0.5291, so the hole chokes when P0/Pc > 1.890.
5. If Pb/P0 < r*, the exit cannot drop below P*, because downstream pressure information cannot travel upstream through a sonic throat. So r = r* and the flux depends only on P0 and T0: G* = P0 sqrt(gamma/(R T0)) (2/(gamma+1))^((gamma+1)/(2(gamma-1))).
   - Consequence: **when choked, GOX flow is set by the GOX supply pressure alone and does not change with Pc.** O/F then moves only if diesel flow or supply pressure changes.
   - Outside the hole the choked jet expands to Pc; exit-plane values below are throat values.
6. Cd again lumps losses and contraction. The same Cd is used for gas as for liquid only as a placeholder.
7. Continuity at the transition: at Pb = P* the subsonic formula equals G*. Tested.
8. Incompressible limit: for small dP/P, expand r^(2/gamma) with r = 1 - dP/P0: G -> sqrt(2 rho0 dP). Tested at dP/P = 1e-4 and 1e-3.

**Momentum flux of the gas jet.** Exit-plane value rho_e u_e^2. For a choked, underexpanded jet the exit pressure exceeds Pc, so the jet's axial thrust per area is rho_e u_e^2 + (Pe - Pc). Both are reported (`J (exit flux)` and `J incl. pressure thrust`). J in the option tables uses exit-plane rho_e u_e^2.

## 3. Momentum-flux ratio and stiffness

- J = (rho u^2)_GOX / (rho u^2)_diesel. It compares dynamic pressures, not total momenta. Two jets with the same J can carry different total momentum if their areas differ.
- Total jet momentum rate: F = mdot u (+ (Pe - Pc) A for an underexpanded jet). Reported in the geometry section.
- Stiffness: dP/Pc. SP-8089 (injector design criteria) gives typical injector pressure-drop needs: about 15-25 % of Pc for like-impinging elements, 10-15 % for unlike-impinging, and as low as 5 % for concentric tubes. These are stability-related guidelines from that document, not MR-02 data.
- Small-perturbation view: for a liquid, mdot ~ sqrt(dP), so a chamber pressure rise dPc reduces dP by dPc and the flow by about (1/2) dPc/dP fractionally. Larger dP/Pc means less flow change per Pc change. For choked gas there is no Pc term at all (section 2, step 5).

## 4. Sheet geometry of a like-doublet (geometric only)

1. Two equal diesel jets at +/-30 deg to the axis meet at the impingement point. Free length L = 5d = 0.3125 in (7.94 mm); impingement depth L cos 30 = 0.271 in (6.87 mm); hole spacing 2 L sin 30 = 0.312 in (7.94 mm).
2. The plane containing both jet axes is the "jet plane". By symmetry the combined sheet spreads in the plane perpendicular to the jet plane and containing the bisector (the axis). Chat turn 36 states the same rule. SP-8089 describes the spray of like doublets as a fan and discusses fan-to-fan orientation (edge-on vs broadside) but I did not find an explicit statement of the perpendicular rule there.
3. **No sheet spread, thickness or breakup-length correlation is used.** The sheet is a plane. Whether the sheet is still intact 4-6 mm below impingement is not established here. The hit test uses an ASSUMED half-width of 0.118 in (3 mm) only to say whether a crossing lies near the centreline.
4. Orientation:
   - As drawn by Hardware (`hardware/calc/layout_A`): diesel holes spaced tangentially, jet plane tangential, so the sheet lies in a **radial** plane. All three radial sheet planes contain the centreline, so the fans cross on the axis. The outer part of each fan runs toward the wall.
   - Chat wording "fan plane oriented circumferential (edge toward the wall)": sheet in a tangential plane, which needs the diesel holes spaced **radially**. Outer hole at r 0.589 in (14.97 mm), wall web 0.004 in (0.11 mm). Those tangential sheet planes are 0.433 in (11.0 mm) from the centreline, so they do not cross at the centreline; they meet each other at r 0.866 in (22 mm), outside the bore. This matches Hardware's note in `injector-spec.md`.

## 5. GOX aim solution

Unknowns per doublet: a = distance of each GOX hole from the sheet plane (one hole on each face), b = offset along the sheet tangent.
1. Target T = impingement point + (0, 0, 5 mm) on the sheet centreline (chat: 4-6 mm downstream; midpoint).
2. A straight GOX jet from hole H reaches T. Its angle to the sheet normal is alpha = acos(|d . n| / |d|), d = T - H.
3. For each a, solve b so alpha equals the chosen value (brentq). Then check: hole-to-wall web, GOX-to-diesel web, GOX-to-GOX web, and whether the jet line meets the bore before the target. Minimum web 0.039 in (1.0 mm), **ASSUMED**.
4. Scan a and alpha. Among feasible placements pick the one with the largest smallest clearance.
5. Assumes the jets stay straight (see section 6) and ignores the hole exit ellipse from tilting; Hardware should check tilted-hole webs on the drawing.

## 6. Does the gas jet reach the sheet?

- Current 6 x 3/16 in GOX: J = 0.147 / 0.121 / 0.102 at Pc 4 / 5 / 6 bar. But each GOX jet carries about 2.34 N of momentum at 5 bar against 2.15 N for one diesel jet, because the GOX holes are large. J is low because the gas momentum is spread over a large area (low dynamic pressure), not because the gas momentum is small.
- Choked 6 x 1/8 in: J = 0.51 (exit flux), 0.53 including pressure thrust at 5 bar.
- Literature: gas-on-liquid impinging injector studies report that spray structure and deviation depend on momentum ratio (Prabhakaran, "Effect of variable gas orifice geometry on gas-on-liquid impinging injectors", IJIRSET 2013; Prabhakaran and Basavanahalli, AIAA 2013-3706, abstract only seen). Avulapati and Rayavarapu, Int. J. Multiphase Flow 57 (2013) 88-101, studied a gas jet directed at the impingement point of two liquid jets and report a critical gas-to-liquid ratio for regime change (abstract only; value not seen). SP-8089 eq. (6) relates optimum impingement angle to flow conditions for liquid jets penetrating a central gas jet, the reverse arrangement.
- **No correlation was found that predicts whether a gas jet at a given J penetrates, deflects off, or is bent by a liquid sheet.** So the straight-jet hit is a geometric possibility only. At J ~0.12 the gas dynamic pressure is about one eighth of the diesel's; the gas is more likely to be turned by the sheet and the chamber flow than to drive through it. PREDICTED, unquantified. A cold-flow test with the actual geometry is the check.

## 7. Coaxial element fit

Element envelope = annulus outer diameter + 2 x 1/32 in outer lip (ASSUMED). On a ring, n elements fit if neighbours keep a 1 mm web and the ring keeps a 1 mm wall web. Counts are in REPORT.md.

## 8. Drop size (Option 2)

SP-8089 eq. (4), like-impinging doublet, 60 deg included angle: D = 1.6e5 Vj^-1 (Pc/Pj)^-0.10 dj^0.57 Kprop, with Vj in ft/s, dj in inches, D in microns (mass median). Pc/Pj is the velocity profile parameter, taken as 1. Kprop from eq. (3): [(mu sigma/rho)_diesel / (mu sigma/rho)_Shellwax 270]^(1/4) = 0.968, using mu from 2.8 mm2/s at 40 C and sigma 27.9 dyn/cm. SP-8089 gives no validity range for eq. (4), and it is for the like doublet alone, without the GOX jets. Indicative only. We_liquid = rho_l u^2 d / sigma is reported as a jet Weber number; no regime thresholds are claimed.

## 9. GOX feed-line loss (supply side)
**Given.** Laser: oxygen "straight from a welding bottle 125". Taken as a regulator setting of **125 psig** = 139.70 psia = **9.632 bar abs** (1 psi = 6894.757 Pa, 1 atm = 14.696 psi). If "125" meant something else, every manifold pressure below shifts by the same amount.

**Model.** Steady flow of O2 at the design rate 0.0880 kg/s through a constant-area tube, isothermal at the supply temperature T (ASSUMED: the tube wall keeps the gas near ambient; the Joule-Thomson drop at the regulator is treated separately in section 11).
1. Mass conservation: G = mdot / A is constant along the tube.
2. Momentum balance on a slice dx, including wall friction and lumped fitting losses as K factors:
   dP = -(f dx/D + dK) rho v^2 / 2 - rho v dv.
3. Acceleration: v = G/rho, so rho v dv = -G^2 d(rho)/rho^2. With isothermal ideal-gas scaling d(rho)/rho = dP/P (real-gas density from CoolProp is used for rho itself; the differential relation is the ideal-gas isothermal approximation, error of order the compressibility deviation, a few % at < 10 bar).
4. Substitute: dP (1 - G^2/(rho P)) = -(f dx/D + dK) G^2/(2 rho).
5. The factor (1 - G^2/(rho P)) goes to zero when v reaches sqrt(P/rho), the isothermal sonic speed. There the pressure gradient becomes infinite: the line cannot pass more flow (line choke). The march stops and reports the line as unable to pass 0.088 kg/s; the maximum passable flow is found by bisection.
6. Friction factor: 64/Re for Re < 2300, otherwise Swamee-Jain explicit Colebrook approximation, roughness 1.5 micron (drawn stainless, ASSUMED).
7. Fittings, ASSUMED typical K values (Crane TP-410 order of magnitude, not measured on Laser's parts): full-bore ball valve 0.05, check valve 2.0, 90 deg elbow 0.9 each (2), entrance 0.5, exit 1.0. Sum K = 5.35. Hardware/Controls own the real line.

**Limits / checks (tests).** Zero length and zero K gives zero loss. Loss grows with length. Outlet pressure never exceeds inlet pressure.

**Validity.** Continuum, steady, single-phase gas, subsonic throughout. Not valid once the line chokes. Regulator droop at high flow is NOT in this model; see section 11.

## 10. Discharge coefficient
NASA SP-8089 Fig. 15 (p. 43): Cd vs L/d for a square-edged short tube flowing full. Read from the figure: about 0.61 at L/d 0, 0.75 at 1, 0.81 at 2, 0.82-0.83 for L/d >= 3 where it levels off. The plate is 3/4 in (19.05 mm) thick, but the metering length of each hole is a Hardware choice and is not known. **ASSUMED L/d >= 3**, so Cd_standard = 0.82.
Laser: "no cd, make it a bit worse than standard". Derate 10 %: **Cd = 0.738**, applied to diesel and GOX holes alike (ASSUMED same derate for both). Since mdot is fixed, a lower Cd raises dP by (0.82/0.738)^2 = 1.234, i.e. +23 %.

## 11. GOX temperature
Pittsburgh Intl (NOAA 1991-2020 normals): July mean daily maximum 82.9 F (28.3 C); July mean monthly maximum 91.3 F (32.9 C). Design hot day **91.3 F = 306.1 K**; sensitivity at 82.9 F and 103 F (record).
Regulator throttling is isenthalpic. With real-gas O2 (CoolProp), a full bottle at 2400 psig and 91.3 F leaves the regulator at 125 psig at about 27 F (270.5 K); at 1500 psig bottle pressure about 50 F; at 500 psig about 80 F. So GOX at the injector can be well below ambient, and regulator/line surfaces below 32 F can collect frost if there is moisture. Whether the gas re-warms in the line depends on line length and dwell; not modelled. Hole sizing below uses 306.1 K (hot, no JT credit), which is conservative for required pressure because mdot ~ 1/sqrt(T0): colder gas needs less pressure for the same mass flow. Jet velocity at choked exit scales as sqrt(T0), so cold GOX carries less momentum.

## 12. Momentum resultant of one element (stage 1)
**Momentum flow carried by a stream** = mdot * u along its direction, plus pressure thrust (Pe - Pc) A_exit for an underexpanded jet.
- Diesel like-doublet: two jets of mdot_f/6 at u_f, each at theta = 30 deg to the bisector. Components normal to the bisector cancel by symmetry (equal jets, ASSUMED). Resultant along the bisector: P_d = 2 (mdot_f/6) u_f cos(theta). Line of action: the bisector through the diesel impingement point.
- GOX jet j: P_g,j = (mdot_o/n) u_e + max(Pe - Pc, 0) Cd A_geom, along the hole-to-target line. Line of action: through its target point on the sheet (ASSUMED: the jet delivers its momentum where it hits the sheet).

**Resultant.** Total momentum M = P_d b_hat + sum_j P_g,j d_j. Total moment about the origin L = r_imp x P_d b_hat + sum_j r_target,j x P_g,j d_j.
A line carrying momentum M with moment L passes through point A iff A x M = L. Proof: the moment of the line about A is (X - A) x M for any point X on the line, and X x M = L by definition of L, so the moment about A vanishes iff L = A x M. The miss distance from A to the line is |A x M - L| / |M|.

**Assumptions and validity.** Inelastic combination: all momentum of diesel and GOX stays in one spray with the summed momentum (no splash-back, no bounce). Straight streams before impact. Momentum evaluated at the hole exit state. Spray direction after impact equals the resultant momentum direction. Not valid if jets shatter and scatter; PREDICTED.

## 13. Two-stage condition
Target architecture (Laser): each element's resultant points at a common point (0, 0, Zf) on the chamber axis; the three element sprays then impinge there.
Condition per element: (A x M - L) = 0 with A = (0,0,Zf). Of its three components only two are independent (it is perpendicular to M), so each element gives two scalar conditions: in the element's radial plane (cant) and out of it (sideways).
Symmetry: the layout is built by 120 deg rotation of one element, so if one resultant passes through A, all three do, and the three are 120 deg symmetric (tested).

**Out-of-plane condition.** In the element's tangential direction, the diesel sheet contributes nothing (it lies in the radial plane). So the GOX jets' tangential momentum components must cancel.
- Two GOX jets per element, one from each face: they can cancel each other if their tangential components are equal and opposite. With staggered targets this needs unequal hole offsets; solvable in principle.
- One GOX jet per element: nothing cancels its tangential component unless that component is zero, i.e. the jet lies in the sheet (radial) plane. Then alpha = 90 deg: the GOX hits the sheet edge-on, not on its face.

## 14. Sheet spread, wall clearance, sheet clipping
No sheet-spread correlation was found in SP-8089 for like-doublet fans. The sheet is modelled as a flat fan in its radial plane with a **stated half-angle** of 15, 30, 45 deg about the bisector (ASSUMED; sensitivity shown).
- Outer edge ray: bisector rotated outward by the half-angle. Wall hit where it reaches r = 0.625 in (15.875 mm).
- Inner edge ray: rotated inward. Sheets clip each other before Zf if an inner edge (or the centreline) reaches the axis at z < Zf. Because all three sheet planes contain the axis, "clip" means sheet liquid reaching the axis upstream of Zf.
Straight-ray edges; real fans are curved and spread with distance. PREDICTED.

## 15. Regulator droop and the downsized flow
**Source.** Victor "Regulator Flow Data (SCFH)", sources/victor_flow.pdf p. 2, SR 700 single stage, extra heavy duty. The D-range curves start at a 125 psig static setting. Digitised from a 400 dpi render by calibrating on the chart gridlines (reading uncertainty about +-2 psi and +-100 SCFH). The flow axis is SCFH of free air at 70 F; oxygen SCFH = 0.95 x air SCFH, so air-equivalent = O2 SCFH / 0.95.
Points (air SCFH, delivery psig), 2000 psig inlet: 0: 125, 1000: 125.8, 2000: 120.6, 3000: 113.7, 4000: 104.5, 5000: 92.3, 6000: 74.8, 7000: 43.9, 7250: 27.7. Readings slightly above 125 at low flow are chart noise; delivery is capped at the 125 psig set point.
200 psig inlet (dashed, low bottle): 0: 129, 1000: ~118 (dash gaps), 2000: ~104, 3000: 70.8; the curve ends near 3000 SCFH. Beyond the last digitised point the model returns "not covered" and does not extrapolate.

**Chain.** Bottle -> regulator (delivery from the curve at the air-equivalent flow) -> line (section 9) -> injector manifold. The injector is supported if the manifold pressure is at least the P0 the GOX holes need for the design flow, plus a stated margin.
**Assumptions.** Steady flow; chart is for air at 70 F applied to O2 through the correction factor; regulator set at 125 psig static. **Validity.** Within the digitised flow range only. Single stage: delivery rises 1.2 psi per 100 psi cylinder pressure decrease (Victor), which the 200 psig-inlet curve reflects.

## 16. Radial-axial topology: resultant and symmetry (Laser t18u)
**Layout.** Three elements 120 deg apart, each in a radial-axial plane. Diesel holes spaced radially, so the like-doublet sheet spreads tangentially and its face normal lies in the radial-axial plane. The doublet bisector is tilted inward by theta_d. One GOX jet per element, inboard, tilted outward by theta_ox, travelling in the same radial-axial plane, so it meets the sheet face.

**Step 1. Momentum vectors in the radial plane (r outward, z downstream).**
Diesel sheet: P_d along the bisector, direction (-sin theta_d, cos theta_d). Line of action through the diesel impingement point. (Equal jets, components across the bisector cancel; section 12.)
GOX jet: P_ox along (sin theta_ox, cos theta_ox). Line of action through the point where the GOX line crosses the sheet plane.
Assumption: inelastic combination; each stream delivers its momentum along its own line. PREDICTED.

**Step 2. Resultant.** M = P_d (-sin theta_d, cos theta_d) + P_ox (sin theta_ox, cos theta_ox).
M_r = -P_d sin theta_d + P_ox sin theta_ox, M_z = P_d cos theta_d + P_ox cos theta_ox.
The resultant points inward iff M_r < 0 iff **P_d sin theta_d - P_ox sin theta_ox > 0** (Laser's constraint). The margin is reported as a fraction of P_d sin theta_d.
Resultant angle from the axis, positive inward: phi = atan2(-M_r, M_z). Valid for M_z > 0, true for theta_d, theta_ox < 90 deg.

**Step 3. Line of action.** Scalar moment about the origin L = sum (r F_z - z F_r). The line is the set of (r, z) with r M_z - z M_r = L. Setting r = 0: z_axis = -L / M_r, defined when M_r != 0 (resultant not purely axial). This is where the element spray meets the axis. The design condition is z_axis = Zf.

**Step 4. Symmetry.** Element k is element 0 rotated by 120 k deg about the axis. Its radial momentum component is M_r times the unit radial vector of that element. Sum over k: M_r (e_0 + e_1 + e_2) = 0 because three unit vectors 120 deg apart sum to zero. Axial components add. So the combined exit flow is axial: **net exit angle 0 deg**, provided the three elements are equal. Validity: equal elements, equal flows; imbalance between elements leaves a net radial component.

**Step 5. Geometry checks.**
- GOX crossing must lie on the sheet downstream of the diesel impingement point (distance along the bisector > 0), otherwise the GOX meets free diesel jets, not a sheet.
- Webs >= 1 mm (ASSUMED) between diesel holes, between GOX hole and inner diesel hole, and from outer diesel hole to wall.
- Tangential sheet spread: edge rays leave the impingement point at +-half-angle from the bisector within the sheet plane (tangential). Distance from axis at depth z: sqrt(r_bis(z)^2 + s_t(z)^2). Half-angles 15, 30, 45 deg ASSUMED; no correlation found.
- GOX miss: an outward-tilted GOX jet that misses the sheet travels to r = bore radius at z = (R_bore - r_ox) / tan theta_ox. An axial jet (theta_ox = 0) never reaches the wall.

## 17. GOX crossing inside the diesel sheet breakup length (Laser t19u)
Status: awaiting Laser's sign-off. All numbers PREDICTED. Code: `breakup.py`, `breakup_sweep.py`, `breakup_limit.py`, `sens.py`. Tests: `test_breakup.py`.

**Constraint.** Along the diesel sheet centreline (the bisector), the distance s from the doublet impingement point to the point where the GOX jet centreline crosses the sheet must satisfy 0 < s < l_s, with l_s the sheet breakup length. Also the GOX jet's finite width must not reach the unmerged diesel jets upstream of the impingement point.

**Step 1. Breakup length correlation.** Sweeney (2016), PhD dissertation, Univ. of Alabama in Huntsville, eqs. (4.2)-(4.4), for like doublets with jet-breakup-length / impingement-distance >= 1.5 (water, atmospheric):
- ruffled sheet: l_s/d_o = 3.47 We_j^0.22 (sin th)^-0.42
- fully developed: l_s/d_o = 51.28 We_j^-0.22 (sin th)^-1.52
- transition: We_j,tp = 455 (sin th)^-2.5
Symbols: l_s sheet breakup length from the impingement point along the sheet centreline (m); d_o jet diameter (m); th impingement half-angle (30 deg here, 60 deg included); We_j = rho_l u_j^2 d_o / sigma, jet Weber number (-).
Check: equating the two correlations gives We_j^0.44 = (51.28/3.47) (sin th)^-1.10, so We_j = 455.4 (sin th)^-2.5, which reproduces eq. (4.4) (tested).

**Step 2. Our values.** d_o = #75 = 0.0210 in (0.533 mm), u_j = 93.08 m/s (vena contracta, diesel dP 36.69 bar), rho_l = 846.9 kg/m3, sigma = 0.0279 N/m.
We_j = 846.9 x 93.08^2 x 5.334e-4 / 0.0279 = 1.40e5. Re_j = u d / nu = 1.55e4 to 2.26e4 (nu 2.2 to 3.2 mm2/s at 40 C).
We_j,tp at th = 30 deg = 2574. So we are in the fully developed branch: l_s/d_o = 51.28 x (1.40e5)^-0.22 x 0.5^-1.52 = 10.84, l_s = 5.78 mm (0.228 in).

**Step 3. Validity.** Sweeney tested water at atmospheric pressure, jet speeds 5 to 20 m/s, included angles 30, 60, 90 deg. Ryan, Anderson, Pal and Santoro (1995) cover We 350 to 6600. Our We_j = 1.4e5 is about 20 times above that range, so **we are outside the correlation's range**. We use the fully developed branch anyway because it is the branch that applies above the transition, and its trend (l_s falling slowly with We) is the one reported for high We. Cost: the extrapolated value is uncertain by an unknown factor; the sheet in a 4 to 5 bar chamber with hot gas around it will also differ from atmospheric cold flow (higher ambient density generally shortens sheets, so l_s = 5.78 mm is more likely an upper estimate; not quantified). The constraint is therefore checked with margin: designs are placed at 0.45 to 0.6 l_s, not near l_s.
Also assumed: the diesel jets are intact at impingement (free length 5 d_o, within SP-8089's 5 to 7 d guideline for impingement distance, section 2.4.1.1.4, p. 29), so a sheet forms.

**Step 4. Where the GOX crosses.** In the element radial-axial plane, sheet plane through the impingement point I with normal n = (cos th_d, sin th_d). GOX line: H + lambda d, H = (r_ox, 0), d = (sin th_ox, cos th_ox).
lambda = (I - H) . n / (d . n) = (r_c - r_ox) cos th_d / sin(th_d + th_ox), using I = (r_c, 0) + L cos 30 b and b . n = 0.
Crossing C = H + lambda d. s = (C - I) . b, b = (-sin th_d, cos th_d).
For fixed angles and Zf, the resultant-on-axis condition fixes the relative placement, and moving the GOX hole inboard (smaller r_ox, with r_c re-solved) moves C along the sheet. So r_ox and th_ox together set s. Solved numerically (`solve_rox_for_sdown`).

**Step 5. Finite GOX width.** The GOX jet is a strip of half-width d_gox/2 (geometric hole radius, no spreading; spreading sensitivity below) in the radial plane. Each unmerged diesel jet is a segment from its hole exit to I, half-width d_diesel/2. Gap = (minimum distance from the GOX centreline to the segment) - d_gox/2 - d_diesel/2. Required gap > 0; designs reported keep >= 0.5 mm (0.020 in, ASSUMED clearance).
Why this limits "very close": the two diesel jets converge to I, so a GOX jet whose centreline crosses just downstream of I passes close beside them. Smaller s needs the GOX line nearer I, which shrinks the gap. Also the web between the GOX hole and the inner diesel hole must stay >= 1 mm.

**Step 6. Spreading sensitivity.** Jet half-width at the nearest approach = d_gox/2 + lambda_near tan(delta), delta = 0, 5, 10 deg (ASSUMED spreading half-angles, no correlation used).

**Result (Pc 4 bar, #37 GOX).** Recommended Zf 0.50 in (12.7 mm), th_d 50 deg, th_ox 5 deg: s = 2.60 mm = 0.45 l_s. Edge gap 0.54 mm at zero spreading, 0.40 mm at 5 deg, 0.25 mm at 10 deg.


## 18. Two-family layout: flat-face doublets, GOX shear, 2-fold symmetry (Laser t31u)
Status: awaiting Laser's sign-off. All numbers PREDICTED. Code: `twofam.py`, `twofam_sweep.py`, `twofam_report.py`, `plot_2fam.py`. Tests: `test_twofam.py`. Table: `TWOFAM.md`.

**Layout.** Two identical elements 180 deg apart, both in one plane containing the chamber axis. Each element: two 1/16 in diesel like-doublets stacked radially (4 diesel holes total), diesel inboard; one GOX jet per element, outboard, angled inward onto the diesel fan face. Coordinates in the element's radial-axial plane: r outward from the axis, z downstream from the injector face. Angles are positive inward (toward the axis, i.e. toward decreasing r with depth).

**18.1 Doublet geometry (Lemma 1: the holes on the face determine the impingement point).**
Holes drilled in the flat face z = 0 at r_in and r_out, jet axes at angles a1 = th_d - 30 deg and a2 = th_d + 30 deg from the face normal (th_d = tilt of the doublet bisector; 60 deg included angle, SP-8089's correlation angle). A straight jet from (r_k, 0) at angle a_k from +z has r(z) = r_k - z tan a_k. Both jets pass through I = (r_I, z_I) iff r_in = r_I + z_I tan a1 and r_out = r_I + z_I tan a2. The longest free jet length (hole to I) is L_k = z_I / cos a_k, so setting max_k L_k = 5 d (SP-8089 impingement distance guideline, 5 to 7 d) gives z_I = 5 d cos(max|a_k|). Hence r_I, th_d fix every hole position.
Assumptions: straight, unbroken jets of equal diameter and speed (valid within the free length given the 5 to 7 d guideline; ASSUMED intact at 5 d), no gravity, no ambient-gas deflection.
Note on earlier layouts: `radial_layout.diesel_geometry` placed the holes at fixed spacing on z = 0 and put I on the bisector independently; for th_d != 0 those straight jets do not actually meet at that I (they do for th_d = 0). I, the crossing and the resultant of those rows were self-consistent, but their hole radii, webs and free lengths were approximate for th_d != 0. The old rows were not redone. This section replaces them.

**18.2 Sheet direction and diesel momentum (Lemma 2).**
Two equal jets, each of mass flow m_j = m_f/4 and speed u, momentum flux m_j u along unit vectors e1, e2 at +-30 deg about the bisector b. Momentum is conserved through the collision (no external force on the control volume besides pressure, taken uniform). The component along b is 2 m_j u cos 30; the component normal to b (in the plane) cancels because the jets are symmetric. So the sheet carries momentum flux P_d = 2 (m_f/4) u cos 30 along b = (-sin th_d, cos th_d). The sheet's face normal in the radial-axial plane is n = (cos th_d, sin th_d); the sheet spreads tangentially (out of this plane). Assumption: no momentum loss (inviscid, no drag); the real P_d is lower.

**18.3 GOX crossing (Lemma 3).**
GOX hole centre H = (r_ox, 0), unit direction d = (-sin th_ox, cos th_ox) (th_ox positive inward). The sheet midplane is the line through I with normal n. The jet centreline meets it at C = H + lam d, lam = ((I - H).n) / (d.n), and d.n = sin(th_d - th_ox). Distance along the sheet from I: s = (C - I).b. The crossing exists downstream (lam > 0) and the GOX hits the face from the outboard side iff d.n < 0, i.e. th_ox > th_d. The GOX stays outboard of the outer diesel jet only if th_ox < th_d + 30 deg (the outer jet direction is th_d + 30). The grazing angle between GOX and the sheet face is th_ox - th_d (GOX is the driving, shearing fluid); the angle from the face normal is 90 deg minus that.
Check: for th_d = 0 the sheet is the plane r = r_I, lam d_z = (r_ox - r_I)/tan th_ox, which equals the `radial_layout.gox_crossing` result with its sign convention (tested).

**18.4 Element resultant and axis crossing (Theorem 1).**
Total momentum flux M = P_d b + P_ox d (components M_r, M_z). Take moments about the origin in the plane: L = r M_z - z M_r summed over the two streams, each evaluated at any point on its line of action: diesel I x (P_d b) (the diesel line also passes through C, so I and C give the same moment), GOX C x (P_ox d). At C the two streams merge; linear momentum is conserved, so the merged flow's line of action has direction M and moment L (taking the interaction as momentum-conserving, with no pressure force or wall force upstream of the axis point). That line meets the axis r = 0 where -z M_r = L, so z_axis = -L / M_r. Inward margin = P_d sin th_d + P_ox sin th_ox (> 0 iff M_r < 0, resultant pointing at the axis). Required: z_axis = Zf, solved for r_I at given r_ox, th_d, th_ox (`twofam_report.solve_ri`).
Limit: after the merge, the drops are not a rigid body; the line of action of momentum is what survives, which is what a common aim point means. Gas-phase pressure forces, drag with the chamber gas and GOX mass transfer to the drops are neglected.

**18.5 Two-fold symmetry (Theorem 2).**
With n identical elements at angles phi_k = 2 pi k / n about the axis, each carrying radial momentum M_r along its own unit radial e_k, the net radial momentum is M_r sum_k e_k, and sum_k e^{i phi_k} = 0 for every n >= 2 (geometric series, e^{i 2 pi} = 1). For n = 2: e_1 = -e_2. So the net lateral momentum is zero and the exit momentum is axial (M_z each). Assumption: the two elements have equal flows and drill sizes (a 5 % mismatch leaves a net radial of 0.05 M_r/2, not modelled).
At the axis point the two streams collide head-on in x. The x momentum is stripped, the y momentum from the fan spread remains, so the merged spray is a flat slab in the y-z plane (not axisymmetric). Slab width at Zf = 2 w with w = path length x tan(half-angle).

**18.6 Fan edge and wall clearance (assumed spread).**
The fan spreads tangentially with an ASSUMED half-angle phi (15, 30, 45 deg; no correlation used). Along the spray path (I to C along b, C to the axis point along the resultant) with arc length l from I, the tangential half-width is w(l) = l tan phi (straight rays from I). A fan edge point is at distance sqrt(r(l)^2 + w(l)^2) from the axis; the maximum over the path is compared with the wall radius R. That is a bound for straight rays; it does not include the sheet narrowing after the GOX shear or the collision.

**18.7 GOX miss path.** If the GOX jet passes through the sheet without being captured, its centreline continues straight: it crosses the axis at z = r_ox / tan th_ox and reaches the far wall at z = (r_ox + R) / tan th_ox. A tilt th_ox > 0 guarantees it crosses the axis (it does not go to the near wall).

**18.8 Webs, exit ellipses, and the stacking limit on the bore.**
A hole drilled at angle a through a flat plate has an exit ellipse with half-extent d / (2 cos a) in the radial direction. Webs: GOX-outer diesel hole, GOX-wall, inner diesel-inner diesel of the opposite element (2 (r_in - hw1)), all >= 1 mm (ASSUMED machining minimum). Jet clearance: GOX strip (half-width d_ox/2) to each unmerged diesel jet (half-width d_d/2) >= 0.5 mm (ASSUMED). The GOX strip at the crossing must stay on its own side of the axis: r_C >= d_ox / (2 cos th_ox) (otherwise the two GOX strips overlap on the axis where the sheets also meet).
Necessary bore condition (Theorem 3): stacking the footprints along r, R >= w/2 + hw1 + S + hw2 + w + 2 hw_ox + w, with w = web (1 mm), hw = half-extent, S = r_out - r_in = z_I (tan a2 - tan a1) (+ GOX clearance, which is extra). For th_d = 5, L/d = 5, 9/64 GOX at 30 deg: R >= 0.0197 + 0.0345 + 0.2987 + 0.0381 + 0.0394 + 0.1624 + 0.0394 = 0.632 in, so the bore ID >= 1.264 in, already above 1.25 in before the clearance and wall constraints. The sweep finds the actual minimum of 1.34 in for 9/64 and 1.35 in for 5/32 at L/d = 5 and 60 deg included.

**18.9 Sheet breakup length for 1/16 in.** Same Sweeney (2016) correlations as section 17 (partly verified; see CORRELATIONS.md 6). u = 15.76 m/s, d_o = 1.5875 mm: We = 846.9 x 15.76^2 x 1.5875e-3 / 0.0279 = 1.20e4, transition We_tp(30 deg) = 2574, so the fully developed branch applies: l_s/d_o = 51.28 We^-0.22 (sin 30)^-1.52 = 18.63, l_s = 29.6 mm. Range check: jet speed 15.8 m/s is inside Sweeney's 5 to 20 m/s; We = 1.2e4 is about 1.8x above Ryan et al.'s 350 to 6600; Sweeney's own We range was not seen. Treat l_s as an extrapolation; the design uses s / l_s <= 0.6.

**18.10 Drop size.** SP-8089 eq. (4) for the doublet alone (indicative; the GOX shear is not in it). Lefebvre (1990) eq. (10) for a gas-sheared sheet: SMD = 3 / [1/t + 0.007 rho_L U_A^2 / (4 sigma (1 + 1/ALR))], t the sheet thickness at the crossing from continuity (t = m_e / (rho_L u cos 30 x width), width = 2 s tan phi, ASSUMED phi = 30 deg), U_A the magnitude of the GOX velocity minus the sheet velocity vector, ALR = m_ox/m_f. The constant 0.007 was fitted to 30 deg impinging air at 33 to 60 m/s; our U_A (about 250 m/s) and ALR (0.28) are far outside, so the result (about 4 um) is an extrapolation of a prompt-atomization limit, not a prediction. See CORRELATIONS.md 12.


## 18.11 Fan half-angle balance and the picked row (Laser, Dec 15 10:27 PM)
Status: awaiting Laser's sign-off. All numbers PREDICTED. Code: `fan_cand2.py` (candidate rows, design Pc 5 bar), `fan_final.py` (tradeoff and final row). Tests: `test_fan_final.py`. Tables: `FINAL.md`.
Pick: bore 1.25 in ID, diesel free length L/d 4, GOX 2 x 5/32 in (3.969 mm), design Pc 5 bar, Pc 4 bar as off-design check. Diesel 4 x 1/16 in like-doublets inboard, GOX outboard, GOX paths not crossing.

**Lemma 4 (the two fans do not overlap before the axis point).**
The two elements are 180 deg apart and mirror images, so their spray centrelines lie in one plane (the x-z plane) on opposite sides of the axis. Each fan is a sheet whose width is tangential (y). At a station of the path the centreline of fan 1 is at x = +r(l), fan 2 at x = -r(l), and each extends to |y| <= w(l) = l tan(phi). A point of fan 1 and a point of fan 2 coincide only if their x coordinates coincide, i.e. r(l) = 0. Along the path r(l) > 0 until the axis point, so the fans are disjoint for every half-angle phi until they meet at the axis point (Zf). Hence "merging between neighbouring fans" before Zf cannot happen in this geometry, and neither fan can shadow the other: they approach from opposite sides and collide head-on at Zf (section 18.5).
Assumptions: flat sheets of negligible thickness in x, straight centrelines, mirror symmetry, no deflection by the chamber gas. If the sheets are thick or bent by the gas the conclusion weakens; not modelled.
What does depend on phi: the slab width after the collision, 2 w(Zf), and the wall clearance.

**Lemma 5 (fan against the wall, and coverage).**
Fan edge distance from the axis at station l is sqrt(r(l)^2 + w(l)^2) (section 18.6). For the candidate rows the maximum is at the axis point, where r = 0, so edge = w(Zf) and wall clearance = R - w(Zf). The slab width at Zf is 2 w(Zf), so coverage = 2 w(Zf) / (2 R) = 1 - clearance / R. Therefore, for a fixed hardware row, coverage and wall clearance are the same tradeoff: larger phi raises coverage and lowers clearance by the same amount. The largest phi with clearance >= 1 mm gives the largest coverage.
Validity: straight-ray spread from the impingement point, phi ASSUMED (no correlation, CORRELATIONS.md 5); the slab after the collision is taken as keeping the width reached at Zf.

**Lemma 6 (fan against the GOX jet).**
At the crossing C the sheet has tangential width 2 s tan(phi) (straight-ray, from I). The GOX jet is a round jet of diameter d_ox, so its tangential width is d_ox.
- If 2 s tan(phi) < d_ox the GOX jet is wider than the sheet: the fraction 1 - 2 s tan(phi)/d_ox of the GOX width passes beside the sheet and continues along the GOX line, crossing the axis at z = r_ox / tan(th_ox) (section 18.7). This is a partial miss.
- If 2 s tan(phi) > d_ox the GOX lands fully on the sheet, but spans only d_ox / (2 s tan(phi)) of the sheet width, so the outer parts of the sheet are not hit directly.
So small phi wastes GOX past the sheet edges; large phi leaves more of the sheet unsheared. Assumption: GOX jet keeps its hole diameter (no spreading), sheet width from the assumed half-angle. Both are geometric, not measured.

**Balance rule used.** Choose the half-angle that maximises coverage at Zf subject to: fan edge >= 1 mm from the wall (ASSUMED margin, as the web), and no GOX passing beside the sheet (2 s tan(phi) >= d_ox). The hardware (th_d, th_ox, Zf, r_ox) is re-optimised for each half-angle over the feasible rows at Pc 5 bar.
Result: 30 deg. See FINAL.md for the table. At 30 deg the sheet is 1.67 GOX diameters wide, coverage 78.0 %, wall clearance 3.49 mm. At 35 deg the same hardware has 0.90 mm clearance (< 1 mm).


## 19. Azimuthally offset GOX ports (Laser pt35u, with the anti-radial correction)
Status: awaiting Laser's sign-off. All numbers PREDICTED. Code: `offset3d.py`, `offset_sweep.py`, `offset_fixed.py`, `offset_hotspot.py`, `plot_offset.py`. Tests: `test_offset.py`. Tables: `OFFSET.md`.

**Geometry.** Frame: x along the diesel doublet's radial line (outward), y tangential, z downstream from the face. The diesel doublet is unchanged from the b40e1d7 row and lies in the plane y = 0. The GOX hole centre is H = (rho cos psi, rho sin psi, 0): radius rho, azimuth psi from the diesel line. The GOX direction has polar tilt th_ox from +z and an azimuth beta of its horizontal projection, measured from -x:
d = (-sin th_ox cos beta, -sin th_ox sin beta, cos th_ox).
beta = 0: GOX aimed parallel to the diesel plane. beta = psi: GOX aimed straight inward in its own meridional plane (the plane through the axis and H).

**19.1 Angular momentum about the chamber axis (Lemma 7).**
The axial angular momentum of a stream is L_z = (r x P)_z = x P_y - y P_x, evaluated at any point of its line of action.
Diesel: the diesel sheet momentum lies in y = 0 and its line of action is in that plane, so L_z,d = 0.
GOX: L_z,ox = P_ox [H_x d_y - H_y d_x] = P_ox rho sin th_ox [cos psi (-sin beta) - sin psi (-cos beta)] = P_ox rho sin th_ox sin(psi - beta).
So L_z,ox = 0 iff beta = psi (or beta = psi + 180, which aims outward). The GOX must be aimed in its own meridional plane.

**19.2 Resultant meets the axis iff L_z = 0 (Theorem 4).**
A line with direction M through a point meets the axis r = 0 iff there is z with (0,0,z) x M = L, where L is the total moment about the origin. The z component of (0,0,z) x M is 0, so L_z = 0 is necessary. It is sufficient when the line is not parallel to the axis: L . M = 0 holds for any line's moment, so with L_z = 0 the two remaining equations are consistent and give one z. Hence total L_z = L_z,d + L_z,ox = 0, i.e. beta = psi, is exactly the condition that the element's resultant line of action meets the chamber axis.
A line that meets the axis lies in the plane spanned by the axis and the line, a meridional plane. Its horizontal direction points from the crossing toward the axis (checked numerically: the cosine between C minus the axis point and the horizontal part of M is -1.0000 at psi 0, 10 and 20). So the resultant is anti-radial in its own meridional plane.
Miss distance of the resultant line from the axis = |L_z| / |M_horizontal|. It is 0 for beta = psi at every psi tested (below 1e-9 in).
If beta = 0 instead (GOX not re-aimed), L_z = P_ox rho sin th_ox sin psi != 0 and the resultant misses the axis: miss distance 0.045 in at psi 5 deg, 0.089 in at 10 deg, 0.173 in at 20 deg.

**19.3 Where the GOX crosses the sheet.**
The diesel sheet midplane passes through I with normal n = (cos th_d, 0, sin th_d). The GOX centreline H + lam d meets it at lam = ((I - H) . n) / (d . n), C = H + lam d. In the sheet, coordinates from I: along the bisector s_b = (C - I) . b, tangential y_C = C_y. Distance from I to C in the sheet: s = sqrt(s_b^2 + y_C^2). Report s / l_s and s_b / l_s. The GOX hits the sheet off its centreline by y_C, so the contact is asymmetric across the fan width.
Check at psi = 0: reproduces the planar b40e1d7 crossing (tested).

**19.4 Two elements.**
Place element 2 as element 1 rotated 180 deg about the axis (2-fold rotational symmetry), with the same offset sense. Rotation about the axis preserves L_z, so element 2 also has L_z = 0 and its resultant meets the axis. The momentum vectors of the two elements are opposite in the horizontal plane, so the net lateral momentum is zero and the net exit is axial. Both resultants lie in meridional planes rotated by the same angle from their diesel lines, which is one common plane.
Reflection symmetry (element 2 mirrored across the diesel plane, offset -psi) is not used: the two horizontal momenta then add instead of cancelling, and the net lateral momentum is nonzero (net lateral / axial = 0.077 at psi 10 deg). This is a symmetry statement, not a swirl driver.

**19.5 Webs and clearances in 3D.**
A hole drilled at tilt a through the flat face exits as an ellipse with semi-axis d/2 across the drill-axis projection and d/(2 cos a) along it. The half-extent along a face direction u is sqrt((a_semi (u.e))^2 + (b_semi)^2 (1 - (u.e)^2)). Web between GOX and outer diesel hole = centre distance - extent of each exit along the line of centres. GOX to wall = R - rho - GOX extent along its own radius. Jet clearance = minimum 3D distance between the GOX jet segment (H to C, radius d_ox/2) and each diesel jet segment (hole to I, radius d_d/2), minus the two radii. At psi = 0 these reproduce the planar values (tested).

**19.6 GOX landing on the sheet (hotspot driver).**
At the crossing the sheet spans y in [-w, w], w = |C - I| tan(phi), phi the ASSUMED fan half-angle. The GOX jet spans y in [y_C - d_ox/2, y_C + d_ox/2] (round jet, diameter kept). Fraction of GOX width on the sheet = overlap / d_ox. The rest passes beside the sheet and continues along d as an oxidiser-rich stream; with beta = psi it travels in the GOX hole's meridional plane and crosses the axis (closest approach r = 0), so it does not go to the wall. Fraction of the sheet width directly hit by GOX = overlap / (2w).
Assumptions: straight jets and sheet edges, no spreading of the GOX jet, fan half-angle assumed, sheet flat. Not a mixing or combustion calculation; it is geometric overlap only.

**19.7 Assumptions and validity.** Straight lines of action, momentum conserved at the crossing, no gas-dynamic deflection, equal elements. Hole exit ellipses assume flat face and straight drilling. Web minimum 1 mm and jet clearance 0.5 mm are ASSUMED. Fan spread is ASSUMED (CORRELATIONS.md 5). Sweeney l_s as in section 18.9 (extrapolated).

## 20. Angled diesel doublets and GOX ports, general 3D element (Laser pt39u)
Status: awaiting Laser's sign-off. All numbers PREDICTED. Code: `gen3d.py`, `gen3d_sweep.py`, `gen3d_refine.py`, `gen3d_pick.py`, `plot_angled.py`. Tests: `test_angled.py`. Tables: `ANGLED.md`.
Goal: move both the diesel holes and the GOX hole out of the radial line to free face space, while each element's resultant stays anti-radial and meets the axis at Zf, the net exit stays axial, and there is no notable swirl. All b40e1d7 picks kept (1.25 in bore, 2 x 5/32 in GOX, 4 x 1/16 in diesel, 30 deg doublet half-angle, design Pc 5 bar, Zf 1.0 in, 30 deg fan, free-jet length to impingement Lmax = 4 d).

**20.1 Geometry.** Frame of element 1: the impingement point I = (r_I, 0, z_I) defines azimuth 0; x radial outward at I, y tangential, z downstream from the face (z = 0).
Diesel bisector, radial tilt th_d (positive inward) and tangential lean lam:
b = (-sin th_d cos lam, sin lam, cos th_d cos lam), |b| = 1.
Doublet plane yaw chi, a rotation of the two jets about b: n0 = unit(x - (x.b) b), t0 = b x n0, n = cos chi n0 + sin chi t0, f = b x n.
n is the normal to the plane of the two jets, f lies in that plane perpendicular to b. The jets are e1 = cos(30) b + sin(30) n (inboard hole) and e2 = cos(30) b - sin(30) n. chi = 0, lam = 0 is the b40e1d7 radial doublet.
Holes: H_k = I - L_k e_k on z = 0, so L_k = z_I / e_kz. z_I is set so the longer jet has free length Lmax d_d: z_I = Lmax d_d min(e_1z, e_2z).
GOX: hole G = (rho cos psi, rho sin psi, 0), aimed at a point C = I + s_b b on the sheet centreline: d = unit(C - G). The GOX therefore hits the sheet on its centreline by construction (no off-centre shear, the hotspot driver found in section 19).
Validity: straight jets, flat face, straight-drilled holes, momentum conserved at each crossing, no gas-dynamic deflection.

**20.2 The doublet momentum is along b for any chi (Lemma 8).**
Each diesel jet carries P_j = (m_f/4) u_d along e_k. Sum: P_j (e1 + e2) = 2 P_j cos(30) b, because the n components cancel. The merged sheet momentum is P_d = 2 (m_f/4) u_d cos 30 = 0.5324 N along b, unchanged from b40e1d7, for every chi and lam. The sheet's line of action runs from I along b (the momentum of the two jets meets at I).
Consequence: chi moves the holes and turns the fan, but does not change the momentum balance. lam changes the direction of the momentum.
Assumption: the sheet momentum equals the vector sum of the jet momenta (no loss at impingement). The n-components go into the fan spread, as in section 4.

**20.3 Axis condition for an element (Theorem 5).**
The diesel line of action passes through C (C is on the line I + t b). The GOX line passes through C by construction. So both lines of action pass through C, and the element resultant M = P_d b + P_ox d acts along the line C + t M. Its moment about the origin is L = C x M.
The line meets the axis r = 0 iff there is t with C_x + t M_x = 0 and C_y + t M_y = 0. This holds iff the horizontal vectors C_h = (C_x, C_y) and M_h = (M_x, M_y) are parallel, i.e. L_z = C_x M_y - C_y M_x = 0, with t = -C_x / M_x > 0 iff M_h is antiparallel to C_h. Antiparallel means the resultant points from C straight toward the axis: anti-radial in the meridional plane through C. The axis point is
z_axis = C_z + (|C_h| / |M_h|) M_z.
The miss distance of the line from the axis is |L_z| / |M_h|, as in section 19.2.
Design equations, unknowns (rho, psi) for given (r_I, th_d, lam, chi, s_b): L_z = 0 and z_axis = Zf, with the inward check C_h . M_h < 0. Solved with scipy fsolve, MINPACK hybrid method (`gen3d.solve_sb`). The GOX hole must lie radially outside both diesel holes and inside the bore (outboard branch; the equations also have an inboard branch, which is rejected).
Check: at lam = chi = 0 and psi = 0 the solution is rho = 0.4880 in, s_b = 0.2260 in, the b40e1d7 row (tested).

**20.4 Moving the GOX off the diesel line needs a diesel lean (Lemma 9).**
If lam = 0 then b_y = 0 and C_y = I_y + s_b b_y = 0. L_z = C_x M_y = C_x P_ox d_y, with C_x > 0, so L_z = 0 forces d_y = 0, i.e. G_y = C_y = 0, so psi = 0 (psi = 180 deg is the inboard side of the axis, excluded).
So with a centred GOX hit and an anti-radial resultant, the GOX hole can leave the diesel line only if the diesel bisector leans tangentially. With lam = 0 the diesel holes can still leave the line through chi (Lemma 8); the GOX stays on it.
With lam != 0 the y-equation fixes psi as a function of (lam, s_b, ...): psi is not a free choice. The free parameters are r_I, th_d, lam, chi, s_b.

**20.5 The lean makes the balance Pc dependent (Lemma 10).**
L_z = P_d (C x b)_z + P_ox (C x d)_z. With C = I + s_b b, C x b = I x b, so (C x b)_z = I_x b_y - I_y b_x = r_I sin lam. At the design point L_z = 0, so P_ox,5 (C x d)_z = -P_d r_I sin lam. The hardware is fixed, so at another Pc only P_ox changes (diesel flow is set by its own dP, section 1; P_d unchanged):
L_z(Pc) = P_d r_I sin lam (1 - P_ox(Pc) / P_ox(5 bar)).
For lam = 0 the resultant meets the axis at every Pc. For lam != 0 the miss distance at Pc 4 is |L_z| / |M_h| with P_ox,4 / P_ox,5 = 2.4095 / 1.9854 = 1.2136. Check: r_I = 0.10 in, lam = 15 deg: L_z = 0.5324 x 0.10 x 0.2588 x (-0.2136) = -0.00294 N in. `off_design` gives -0.002944 N in.
Swirl number of the two-element exit: S = sum L_z / (sum M_z R) = L_z / (M_z R). Reported at Pc 4.

**20.6 Two elements, axial net exit.**
Element 2 = element 1 rotated 180 deg about the axis, as in section 19.4. Rotation preserves L_z (element 2 meets the axis at the same Zf), and the horizontal momenta are opposite, so the net lateral momentum is zero at every Pc. At Pc 4 the two equal L_z add, which is the swirl in 20.5. Mirror placement is not used (it adds lateral momentum).

**20.7 Fan, wall, coverage, fan-fan contact.**
The sheet spreads in its own plane along +-f, with straight edges at the ASSUMED half-angle phi (CORRELATIONS.md 5): half-width w = l tan(phi), l the path length from I along I -> C -> axis point. With chi = 0, f is tangential at I (Lemma 4 of 18.11). With chi != 0, f gains a radial component, so the fan also spreads radially.
Wall clearance = R - max over the path of the horizontal radius of both edges P +- w f. Coverage at Zf = 2 w(Zf) |f_h| / D, the horizontal span of the fan at the axis divided by the bore (same definition as 18.11, it reduces to it at chi = 0).
Fan-fan contact: the fan of element 2 is the 180 deg image of element 1's fan. At any point of the path the two spread segments are images, so their distance is twice the horizontal distance of segment P +- w f from the axis. They touch where that reaches 0. Reported as the touch depth; at b40e1d7 it equals Zf.

**20.8 GOX on the sheet, 3D.**
The GOX jet is a cylinder of radius a = d_ox / 2 along d through C. On the transverse sheet line C + u f, the distance from the GOX axis is |u| sqrt(1 - (f.d)^2), so the GOX covers |u| <= a / sqrt(1 - (f.d)^2) on that line. The sheet covers |u| <= w_C = |C - I| tan(phi). GOX-on-sheet fraction = min(1, w_C sqrt(1 - (f.d)^2) / a). Sheet width hit = min(1, a / (w_C sqrt(1 - (f.d)^2))). Offset of the hit from the centreline = 0 by construction.
Grazing angle between the GOX and the sheet plane = asin|d . n|. b40e1d7: 35.0 deg.
Validity: chord on the transverse line through C only, round unspread GOX jet, flat sheet.

**20.9 Webs and clearances.**
All six holes (both elements) are checked pairwise with the exit-ellipse extents of section 19.5, plus each hole to the wall. GOX jet to diesel jet clearance is the 3D segment distance minus radii (section 19.5), for the element's own diesel jets and for element 2's jets.

**20.10 Assumptions and validity.** As 19.7, plus: compound-angle holes drilled straight; the 1 mm web and 0.5 mm jet clearance floors are ASSUMED (section 18); the screening tolerances in `gen3d_pick.py` (grazing angle within 5 deg of b40e1d7, maximum hole tilt ladder) are design choices, not physics. The Sweeney breakup length l_s = 29.6 mm (section 18.9) is used only for s/l_s. The fan model is geometric and straight-ray; jet-plane yaw changes the fan direction but no correlation here says whether it changes the fan angle.
