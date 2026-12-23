# DIESEL_CARD: CEA fuel cards for US pump diesel (ASTM D975 No. 2-D S15)

Status: derivation for Laser sign-off. All model numbers PREDICTED. Code: `diesel_card.py`. Properties and source checks: `DIESEL_PROPERTIES.md`.

## 1. Why a card at all

RocketCEA has no diesel card. Its hydrocarbon cards are RP-1 (C1H1.9423), Jet-A (C12H23) and none for n-dodecane; n-dodecane had to be added by hand. The measured US ULSD samples below have H/C atom ratios of 1.78 to 1.89, against 1.92 to 1.94 for the surrogates. Fuel-rich equilibrium is sensitive to that ratio, so the surrogate results move to Appendix A of `RESULTS.md`.

## 2. Derivation

**Step 1. Formula unit.** Diesel is a mixture. Only the atom ratio and the enthalpy per unit mass enter CEA's equilibrium. Write the fuel as one formula unit CH_a with
a = (w_H / M_H) / (w_C / M_C), M_unit = M_C + a M_H.  (1)
Assumption: C + H = 100 wt% of the hydrocarbon part. Sulfur (5 to 15 ppm) and nitrogen are neglected. Validity: only if the sample is petroleum diesel with no oxygenates (FAME biodiesel carries oxygen and would need its own card). The CRC AVFL-19-2 ULSD samples report FAME 0 vol%.

**Step 2. Heating value basis.** Bomb calorimetry reports either the gross (HHV, water liquid) or the net (LHV, water vapor) heat of combustion. Convert with the water formed per kg fuel:
HHV = LHV + (w_H/100) (M_H2O / (2 M_H)) dHvap_H2O / M_H2O.  (2)
dHvap_H2O = 44.004 kJ/mol (NIST WebBook formation enthalpies of H2O(g) and H2O(l)).

**Step 3. Enthalpy of formation.** For CH_a + (1 + a/4) O2 -> CO2 + (a/2) H2O(l), the gross heat released per mole of fuel is HHV * M_unit, so
dHf(fuel, liquid, 298.15 K) = dHf(CO2,g) + (a/2) dHf(H2O,l) + HHV * M_unit.  (3)
With dHf(CO2,g) = -393.51 and dHf(H2O,l) = -285.83 kJ/mol (CODATA Key Values). The sign convention: HHV is positive, dHf of the products is negative, so dHf of the fuel is small and negative. Equation (3) is exact for the stated reaction at 298.15 K; the bomb correction to constant pressure is inside the ASTM reported value.

**Step 4. Card.** `fuel <name> C 1 H <a>` with `h,kj/mol=<dHf> t(k)=298.15`. Density is not on the card; it is a feed-side input (`DIESEL_PROPERTIES.md`).

**Step 5. Check.** Each card's implied heating value is recomputed from CEA's own reactant enthalpy (`get_Chamber_H`) at the stoichiometric mixture and Cantera GRI-Mech 3.0 CO2/H2O at 298.15 K. All cards reproduce their source HHV to better than 0.01 % (`output.txt` section 0b; `test_adapter.py`).

## 3. Cards

| card | CH_a | HHV MJ/kg | LHV MJ/kg | dHf kJ/mol (per CH_a) | dHf kJ/kg | source |
|---|---|---|---|---|---|---|
| DieselS1 | CH1.8279 | 47.20 | 44.32 | -0.86 | -62 | PNNL/CRC ULSD, Bays et al., SAE Int. J. Fuels Lubr. 2022, OSTI 1922451, Table A1 (verified) |
| DieselS2 | CH1.8849 | 46.28 | 43.295 | -19.08 | -1371 | "DTIC AD1106511 (TFLRF) Table 4" as recorded in `diesel_card.py`; **not re-verified**, and CRC AVFL-19-2 Table 2.4 has a Lab-1 ULSD2 carbon of 86.48 wt% |
| DieselS3 | CH1.8342 | 46.03 | 43.12 | -17.65 | -1274 | NREL ULSD-A, McCormick et al., Energy & Fuels 38, 2024 (LHV 43.12, H 13.34 wt%; C = 100 - H) via secondary compilation |
| DieselS4 | CH1.7841 | 45.29 | 42.45 | -23.10 | -1672 | TFLRF No. 415 ULSD, DTIC ADA560574 (gross 19,469 Btu/lb; C 86.96, H 13.02 wt%) via secondary compilation |
| **DieselTyp (baseline)** | CH1.8327 | 46.20 | 43.29 | -15.17 | -1095 | equal-weight mean of S1 to S4 |
| D1Proxy (No. 1-D winter bound) | CH1.9802 | 46.17 | 43.06 | -29.81 | -2128 | CRC Report 647 jet-fuel survey (H 14.25 wt%, net 18,512 Btu/lb); **proxy**, no direct No. 1-D elemental data found |

## 4. Independent sample set (not in the baseline)

CRC Report AVFL-19-2 (2019), four commercial ULSDs, Tables 2.1 and 2.2 (saved as `sources/CRC_AVFL-19-2.pdf`). Each card below is built with the same equations.

| CRC sample | CH_a | LHV MJ/kg | dHf kJ/mol | T0 at O/F 0.282, 5 bar (PREDICTED) | T0 at O/F 1.0 |
|---|---|---|---|---|---|
| ULSD1 | CH1.8937 | 43.13 | -22.27 | 1015 K | 1556 K |
| ULSD2 | CH1.8448 | 42.94 | -20.94 | 1021 K | 1585 K |
| ULSD3 | CH1.9272 | 43.07 | -25.92 | 998 K | 1500 K |
| ULSD4 | CH1.8612 | 42.87 | -23.72 | 1008 K | 1542 K |

The CRC set gives T0 998 to 1021 K at O/F 0.282. The baseline `DieselTyp` gives 1049 K. The difference comes mostly from S1.

## 5. Flags for Laser

1. **S1 drives the spread.** S1 has HHV 47.20 MJ/kg, 0.9 to 1.9 MJ/kg above the other three, and dHf near zero (-0.86 kJ/mol). Its T0 is 1127 K at O/F 0.282 and 1887 K at O/F 1.0. Its reported gross and net differ by 2.88 MJ/kg, while eq. (2) predicts 2.90 MJ/kg, so the two values are internally consistent; the fuel is just unusually energetic. Treat "Diesel hi (S1)" as an outlier bound, not a likely fuel. The 4-sample mean inherits about a quarter of that offset.
2. **S2 source not re-verified** (see table). S2 sits inside the CRC range, so the baseline is not sensitive to it.
3. **S3 assumes C = 100 - H.** Sulfur 5 ppm is negligible.
4. **No. 1-D is a proxy** built from jet-fuel survey data.
5. **Liquid-phase enthalpy.** CEA takes the fuel enthalpy at the card temperature (298.15 K). If the diesel enters hotter or colder, the reactant enthalpy changes by cp_liquid dT, about 1.9 kJ/kg per K (NBS Misc. Publ. 97 correlation, via the KasperCalc compilation). A 20 K offset is 38 kJ/kg, small next to the sample spread (S1 vs S4 differs by 1.6 MJ/kg in HHV). Not modeled.
