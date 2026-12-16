# CORRELATIONS used in the MR-02 injector sizing

One entry per correlation or empirical data set used in this run or earlier ones. Pure physics (Bernoulli, isentropic orifice flow, momentum balances, CoolProp property calls, CEA equilibrium) is derived in `D_injector.md` and is not listed as a correlation. "Verified" means I opened the source document (or its page image) on the box and read the item. All results that use these are PREDICTED.

Our reference case for the groups below: downsized point 0.100 kg/s, O/F 0.282, diesel 0.0780 kg/s, GOX 0.0220 kg/s, Pc 4 bar. Diesel holes 6 x #75 (0.533 mm), u_j 93.1 m/s. Earlier full-scale point: 0.40 kg/s.

---

## 1. Discharge coefficient Cd vs L/d, square-edged short tube
**Equation.** No closed form; read from a curve. Cd = mdot_actual / mdot_ideal, dimensionless. L/d = metering length / bore diameter, dimensionless.
Read values: Cd about 0.61 at L/d 0, about 0.75 at 1, about 0.81 at 2, about 0.82-0.83 at L/d >= 3 where it levels off.
Used: Cd_standard = 0.82 (ASSUMED L/d >= 3). Laser asked for "a bit worse than standard", so Cd = 0.9 x 0.82 = **0.738**, applied to diesel and GOX holes.

**Citation.** NASA SP-8089, *Liquid Rocket Engine Injectors*, NASA Space Vehicle Design Criteria (Chemical Propulsion), March 1976, Fig. 15, p. 43, "Discharge coefficient vs L/d for a square-edged short tube flowing full (ref. 72)". Verified: opened the scanned PDF page image. The curve's own source (SP-8089 ref. 72) was not opened.

**Fit to.** Square-edged short tube flowing full (per caption). Fluid, Re range and pressure not stated on the page I read.

**Our values.** L/d of our holes is a Hardware choice, not fixed; free length to impingement is 5 d, which is not the bore L/d. Re_j of the diesel jets 1.6e4 to 2.3e4. **Unknown whether inside range** because the figure's range is not stated. Cost: Cd is the largest single uncertainty in dP and jet speed; since mdot is fixed, dP scales as 1/Cd^2. The 10 % derate is Laser's instruction, not data. Measured Cd on the actual drilled holes would replace it.

**What it's really saying.** A sharp-edged hole pinches the stream down (vena contracta) right after the inlet. If the hole is very short, the stream leaves before it can reattach to the wall, so less of the bore carries flow and Cd is low (about 0.6). If the hole is a few diameters long, the stream reattaches and fills the bore, and Cd rises to about 0.82. Beyond L/d about 3, extra length only adds friction, which hardly matters.

---

## 2. Injector stiffness guideline (dP/Pc)
**Equation.** Guideline on dP_inj / P_c, both pressures in the same units, ratio dimensionless. Minimum values: 5-20 % generally; concentric tube about 5 %; unlike-impinging 10-15 %; like-impinging about 15-25 %.

**Citation.** NASA SP-8089 (1976), section on feed-system-coupled instability, p. 35 (PDF page 44). Verified: read the OCR text of that page.

**Fit to.** Experience with flown and tested liquid rocket injectors, to prevent chug (feed-system coupled) instability. No fluid or Re range given.

**Our values.** Diesel dP/Pc = 9.2 at Pc 4 bar, 7.3 at Pc 5 bar (downsized, 6 x #75). **Above** the 15-25 % band, i.e. stiffer than needed. Cost: high diesel feed pressure (about 41 bar at Pc 4). GOX holes are unchoked at Pc 4-5, so GOX flow does depend on Pc.

**What it's really saying.** If the injector pressure drop is small compared with chamber pressure, a chamber pressure wobble changes the pressure drop a lot in relative terms, so flow wobbles, which feeds the wobble back (chug). A bigger drop makes flow less sensitive to chamber pressure.

---

## 3. Like-doublet drop size
**Equation.** SP-8089 eq. (4): D_bar = 1.6e5 V_j^-1 (P_c/P_j)^-0.10 d_j^0.57 K_prop.
- D_bar: mass median drop diameter, microns.
- V_j: mean jet velocity, ft/s.
- P_c/P_j: velocity profile parameter, dynamic pressure at jet centre / mean dynamic pressure, dimensionless (taken as 1, flat profile).
- d_j: jet diameter, in.
- K_prop: property correction, eq. (3): K_prop = [(mu sigma / rho)_propellant / (mu sigma / rho)_Shellwax 270]^(1/4). mu dynamic viscosity lbm/(ft s), sigma surface tension dyn/cm, rho density lbm/ft3. Shellwax 270: mu 2.69e-3, sigma 17, rho 47.7.

**Citation.** NASA SP-8089 (1976), eqs. (3) and (4), p. 22; eq. (4) "adptd. from ref. 4", for the like-impinging doublet, 60 deg included angle. Verified: opened the page image. Ref. 4 (Zajac, drop-size correlation report) not opened.

**Fit to.** Like-impinging doublets at 60 deg included angle. Fluid and range not stated on the page.

**Our values.** Downsized: V_j 93.1 m/s = 305 ft/s, d_j 0.0210 in, K_prop 0.968, gives D_bar about 56 microns. Validity range not given by SP-8089; **unknown if inside**. Also the correlation is for the doublet alone, without GOX jets hitting the sheet. Indicative only.

**What it's really saying.** Faster jets and smaller holes make smaller drops; the velocity exponent is -1 and the diameter exponent about 0.57. Viscous, high-surface-tension liquids make bigger drops, captured weakly (fourth root) by K_prop.

---

## 4. Impingement distance guideline
**Equation.** Guideline: free-stream length to impingement L_fs / d_j of 5 to 7 gives minimum change in drop size; large values (about 10) magnify misalignment.

**Citation.** NASA SP-8089 (1976), section 2.4.1.1.4 "Impingement Distance", p. 29. Verified: read OCR text.

**Our values.** L/d = 5 (design choice). Inside the 5-7 guideline. Used to support the assumption that the diesel jets are intact at impingement.

**What it's really saying.** Keep the jets short before they meet so they are still solid streams when they collide, and so small drilling errors don't grow into large misses.

---

## 5. Like-doublet sheet (fan) spread
**Equation.** None used. The sheet is modelled as a flat fan with an **ASSUMED** half-angle of 15, 30 or 45 deg about the bisector, with sensitivity shown.

**Citation.** No correlation found. SP-8089 describes like-doublet sprays as fans and discusses fan orientation, but I found no spread-angle correlation there (searched the OCR text). Not a cited correlation.

**Our values.** At the recommended row, sheet edge distance from axis at Zf: 0.351 / 0.496 / 0.749 in for 15 / 30 / 45 deg; wall at 0.625 in. The chamber-ID verdict depends on this assumption.

**What it's really saying.** After two jets collide, the liquid spreads sideways into a leaf-shaped sheet. How wide it opens depends on speed, angle and fluid, and we don't have a measured value for diesel, so the range is bracketed.

---

## 6. Like-doublet sheet breakup length (new, t19u)
**Equation.** Sweeney (2016), eqs. (4.2)-(4.4), lb/li >= 1.5:
- ruffled sheet: l_s/d_o = 3.47 We_j^0.22 (sin th)^-0.42
- fully developed: l_s/d_o = 51.28 We_j^-0.22 (sin th)^-1.52
- transition: We_j,tp = 455 (sin th)^-2.5
Symbols: l_s sheet breakup length from impingement along the centreline (m); d_o orifice diameter (m); th impingement half-angle (rad or deg, 30 deg here); We_j = rho_l u_j^2 d_o / sigma (-), rho_l liquid density kg/m3, u_j jet velocity m/s, sigma surface tension N/m. lb/li = jet breakup length / impingement distance.

**Citation.** B. A. Sweeney, 2016, *Like-Doublet Injectors: The Effects of Varying the Impingement Distance and an Analysis of the Primary Atomization Zone*, PhD dissertation, University of Alabama in Huntsville, eqs. (4.2), (4.3), (4.4), pp. 164-165. Related journal paper: Sweeney, *Jet Breakup Length to Impingement Distance Ratio for Like Doublet Injectors*, J. Propulsion and Power 32(6), DOI 10.2514/1.B36137. **Partly verified:** the UAH download returned an HTML page, not the PDF. I read the equations in search-engine excerpts of the dissertation text, not the full document. Treat constants as needing a check against the PDF.
Other named sources: Ryan, Anderson, Pal and Santoro, 1995, *Atomization characteristics of impinging liquid jets*, J. Propulsion and Power 11(1) 135-145, DOI 10.2514/3.23851: **abstract only seen**; it gives the measured range We 350-6600, Re 2.8e3-2.6e4, and says linear-stability predictions did not match measured breakup lengths. Dombrowski and Hooper (1964), J. Fluid Mech. 18(3) 392-400: **not opened**.

**Fit to.** Cold flow, water, atmospheric pressure, like doublets, included angles 30, 60, 90 deg, jet speeds 5, 10, 15, 20 m/s, lb/li from 0.5 to 2.

**Our values.** We_j = 1.40e5, Re_j = 1.6e4-2.3e4, th = 30 deg, L/d = 5. **Outside**: We_j is roughly 20x above the Ryan range and far above Sweeney's speeds. Used anyway because it is the only explicit like-doublet sheet-length correlation I could get equations for, and the fully developed branch is the one above transition (We_tp = 2574). Result l_s/d_o = 10.84, l_s = 5.78 mm. Cost: unknown extrapolation error; chamber gas at 4-5 bar and combustion temperatures differ from atmospheric cold flow, and higher ambient density usually shortens sheets, so 5.78 mm is more likely an upper estimate (not quantified). Designs sit at 0.45-0.6 l_s to keep margin.

**t31u recompute (1/16 in diesel doublet).** u_j = 15.76 m/s, d_o = 1.5875 mm: We_j = 1.20e4, We_tp(30 deg) = 2574 so the fully developed branch applies: l_s/d_o = 18.63, l_s = 29.6 mm. Inside Sweeney's jet speeds (5 to 20 m/s); We is about 1.8x above Ryan's 350 to 6600; Sweeney's orifice diameter and We range not seen. The dissertation PDF could not be fetched (a bot-check page came back; not retried). Constants remain only partly verified.

**What it's really saying.** The sheet stays intact for some distance, then waves tear it into ligaments and drops. At low speed the sheet gets longer as speed rises (ruffled sheet). Past a transition speed it gets shorter as speed rises (fully developed), because impact waves break it up sooner. Bigger impingement angles make shorter sheets.

---

## 7. Regulator droop, Victor SR 700
**Equation.** No formula. Delivery pressure read from the manufacturer's flow curve at the air-equivalent flow, linearly interpolated, capped at the 125 psig set point. Flow conversion: SCFH air-equivalent = SCFH O2 / 0.95. Beyond the last digitised point the model returns "not covered".

**Citation.** Victor Equipment Co., *Regulator Performance Data*, "Regulator Flow Data (SCFH)", `sources/victor_flow.pdf`, p. 2, SR 700 single stage, extra heavy duty, D range (125 psig static). Verified: opened the PDF text; the oxygen factor 0.95 and the 1.2 psi rise per 100 psi cylinder-pressure decrease for SR 700 are on p. 1 of that document. Curves digitised from a 400 dpi render, reading uncertainty about +-2 psi and +-100 SCFH.

**Fit to.** Manufacturer flow test: valve on the regulator outlet opened, delivery pressure measured as flow increases. Air, 70 F basis. Inlet 2000 psig (solid curve) and 200 psig (dashed, low bottle).

**Our values.** 0.0220 kg/s GOX = 2109 SCFH O2 = 2220 SCFH air-equivalent. Delivery 118.3 psig (2000 psig inlet), 99.3 psig (200 psig inlet). Inside the digitised range (2000 psig curve to 7250 SCFH; 200 psig curve to about 3000). At O/F 0.45-0.5 the 200 psig curve is exceeded: not covered. Cost of digitising: about +-2 psi.

**What it's really saying.** A regulator holds outlet pressure with a spring and diaphragm. As flow rises, the diaphragm has to open further and the outlet pressure sags below the no-flow setting. A nearly empty bottle changes the balance too, hence the two curves.

---

## 8. Line friction factor, Swamee-Jain
**Equation.** f = 0.25 / [log10(eps/(3.7 D) + 5.74/Re^0.9)]^2 for Re >= 2300; f = 64/Re below.
f Darcy friction factor (-); eps wall roughness (m), 1.5 micron ASSUMED for drawn stainless; D tube inner diameter (m); Re = rho v D / mu (-).

**Citation.** P. K. Swamee and A. K. Jain, 1976, *Explicit Equations for Pipe-Flow Problems*, J. Hydraulics Division ASCE 102(5) 657-664, DOI 10.1061/JYCEAJ.0004542. **Partly verified:** bibliographic record and abstract seen, and a text excerpt of the paper showing the Colebrook form; I did not check the exact coefficients of the friction-factor equation against the paper. It is an explicit approximation to the Colebrook-White equation.

**Fit to.** Approximation to Colebrook-White for commercial pipes; commonly quoted for Re 5000 to 1e8 and eps/D 1e-6 to 0.05 (quoted from memory, **unverified**).

**Our values.** Gas line Re is high (turbulent) at the design flow; roughness 1.5 micron on 0.43 in (1/2 in OD) or 0.87 in (1 in OD) ID gives eps/D about 1e-4. Probably inside the usual range, not confirmed. Cost: friction is a small part of the loss at the downsized flow (1 in line loss about 0.01 bar), so error here barely moves the result.

**What it's really saying.** Pressure loss per length grows with velocity squared, scaled by f. f depends on how turbulent the flow is (Re) and how rough the wall is compared with the diameter.

---

## 9. Fitting loss coefficients K
**Equation.** Loss per fitting dP = K rho v^2 / 2. K dimensionless. Values used (ASSUMED typical): full-bore ball valve 0.05, check valve 2.0, 90 deg elbow 0.9 (x2), square entrance 0.5, exit 1.0. Sum K = 5.35 for the default line.

**Citation.** Described in `feed.py` as "Crane TP-410 order of magnitude". **Unverified:** Crane TP-410 was not opened. These are typical handbook values, not measurements on Laser's parts.

**Our values.** Downsized GOX flow 0.0220 kg/s; line Mach numbers low in the 1 in line. Cost: check valve K varies strongly with spring and flow; the real line is owned by Hardware/Controls. At the downsized flow the fitting loss is small in the 1 in line (manifold within about 0.01 bar of regulator delivery) and larger in the 1/2 in line (about 0.2 bar).

**What it's really saying.** Every valve, bend and sudden opening or exit stirs the flow and costs some of its kinetic energy. K says how many velocity heads each item costs.

---

## 10. Gas properties and Joule-Thomson cooling
Not a correlation: real-gas O2 properties and isenthalpic expansion come from CoolProp (equation of state library). Ambient design temperature 91.3 F from NOAA 1991-2020 normals for Pittsburgh Intl (`sources/noaa_pit.pdf`, opened earlier).

## 11. Diesel properties
Density 846.9 kg/m3, viscosity 2.2-3.2 mm2/s at 40 C, surface tension 27.9 mN/m at 20 C: measured sample data in `eval/DIESEL_PROPERTIES.md`. Surface tension at injection temperature not measured; used as is.

---

## 12. Prompt atomization of a liquid sheet by impinging air (Lefebvre 1990, t31u)
**Equation.** Eq. (10): SMD = 3 / [ 1/t + 0.007 rho_L U_A^2 / ( 4 sigma (1 + 1/ALR) ) ].
Symbols: SMD Sauter mean diameter (m); t initial liquid sheet thickness (m); rho_L liquid density (kg/m3); U_A air velocity relative to the sheet (m/s); sigma surface tension (N/m); ALR air-to-liquid mass ratio (-). Derived (eqs. 5-9 of the paper) from the assumption that prompt atomization is controlled by the ratio of surface energy needed to the kinetic energy of the air.
**Reading note.** The page OCR of eq. (10) is garbled ("SMD = 3 z ... 1 0.007 pL UA t + 4a(1 + 1/ALR)"). The form above is my reconstruction from the OCR plus the energy argument in eqs. (5)-(9). It is dimensionally consistent (1/t and rho U^2/sigma both in 1/m). **Check the page image before relying on it.**

**Citation.** A. H. Lefebvre, "Energy Considerations in Twin-Fluid Atomization", ASME paper 90-GT-3, Gas Turbine and Aeroengine Congress, Brussels, June 1990 (Purdue University, Atomization and Spray Laboratory); full text on the box: `sources/lefebvre_1990_90-GT-3.txt`. **Verified:** opened and read the paper. Experimental sources behind it (Beck et al.; Rizk and Lefebvre 1980) were not opened. Rizk and Lefebvre 1983/84 (plain-jet airblast) could not be opened and are not used.

**Fit to.** The constant 0.007 was chosen to fit Beck et al.'s flat-sheet prefilming atomizer (paper Fig. 1b), air impinging on the sheet at 30 deg, water and heating oil. Ranges in the paper's comparison figures: U_A 32.6 to 59.5 m/s, sheet thickness 102 um (slot height 102 um), air pressure 0.101 to about 0.5 MPa (the paper text lists 0.101, 0.305, 0.50...). The paper warns the constant changes with the air impingement angle ("calls for further investigation").

**Our values.** Recommended row, Pc 4 bar: t = 0.25 mm (continuity at the GOX crossing, assumed 30 deg fan half-angle), U_A = 248 m/s (GOX at Mach 0.83 relative to the sheet speed 13.6 m/s), ALR = 0.282, rho_L 846.9, sigma 0.0279. SMD = 4.2 um (Pc 5 bar: 6.1 um). **Outside the fitted range**: U_A is about 4x higher, the GOX meets the sheet at 25 deg from its face and the GOX strip is about 1/3.8 of the sheet width at the crossing (the paper's air stream spans the sheet), ALR is far lower than airblast practice, and the fluids are different. A few micrometres is the prompt-atomization energy-balance limit, not a drop-size prediction: it assumes all of the GOX kinetic energy reaches the sheet, but the GOX strip is narrower than the sheet. I do not quote a drop-size floor from a source I have not verified. Treat as an unvalidated lower bound.

**What it's really saying.** When fast gas hits a liquid sheet head-on, the sheet does not form waves first; it shatters straight into drops. The more gas kinetic energy per kg of liquid, the smaller the drops, until the sheet thickness itself sets the limit (the 1/t term). So drop size falls with gas speed squared and with more gas per liquid.

---

## 5a. Fan half-angle balance (Dec 15 pick): no new correlation
The fan half-angle sweep (10 to 45 deg) uses the same ASSUMED straight-ray spread as entry 5. No spread correlation was added or verified. The chosen 30 deg is a balance of coverage, wall clearance and GOX-on-sheet geometry (D_injector.md 18.11), not a measured spread.

## 5b. Angled elements (Laser pt39u): no new correlation
The angled-element analysis (D_injector.md section 20, ANGLED.md) is geometry and momentum balance only. It uses the same ASSUMED fan spread (entry 5), the Sweeney breakup length already in use (entry 6, t31u recompute, l_s = 29.6 mm, extrapolated) for s/l_s, and the orifice and GOX supply results unchanged from b40e1d7. No correlation covers a yawed or leaned like-doublet. The yaw is treated as the same impingement in a rotated frame.
