# D_throat: First-Principles Derivation of MR-02 Choked Throat & Turbine Interface

**Status:** Awaiting Laser's sign-off. All numerical predictions are **PREDICTED**.
**Code:** `throat/throat.py` | **Tests:** `throat/test_throat.py` (3/3 passing)
**Thermodynamics:** Cantera 3.2.0 `DieselTyp` ($CH_{1.8327}$, $\Delta H_f = -15.17\text{ kJ/mol}$), cross-checked to < 0.2% against RocketCEA in `eval/output.txt`.

---

## 1. Choked Throat Area and Discharge Coefficient

**Statement.** For steady, choked, one-dimensional isentropic expansion of a two-phase frozen mixture from stagnation $(P_c, T_0)$ through a sonic throat of geometric area $A_t$ with discharge coefficient $C_{d,t}$ and combustion efficiency $\eta_{c^*}$:
$$\dot{m} = \frac{C_{d,t}\,P_c\,A_t}{\eta_{c^*}\,c^*_{\text{fr}}}, \qquad A_t = \frac{\dot{m}\,\eta_{c^*}\,c^*_{\text{fr}}}{C_{d,t}\,P_c}, \qquad d_t = \sqrt{\frac{4 A_t}{\pi}}$$

**Proof (Sutton & Biblarz Ch. 3; Huzel & Huang Ch. 4; ISO 9300).**
1. Isentropic sonic state ($M = 1$) at the throat gives:
   $$\frac{T^*}{T_0} = \frac{2}{\gamma_{\text{fr}} + 1}, \qquad \frac{P^*}{P_c} = \left(\frac{2}{\gamma_{\text{fr}} + 1}\right)^{\frac{\gamma_{\text{fr}}}{\gamma_{\text{fr}} - 1}}$$
   - **Assumptions:** Frozen two-phase composition across the short throat; thermal/velocity equilibrium between gas and sub-micron condensed carbon ($M(1/n) = 18.68\text{ kg/kmol}$, $\gamma_{\text{fr}} = 1.180$); choked condition $P_e / P_c \le P^*/P_c = 0.568$ (satisfied for all $P_c \ge 1.79\text{ bar}$ exhausting to $1.013\text{ bar}$).
2. Sonic mass flux $G^* = \rho^* a^* = \frac{P^*}{R_{\text{eff}} T^*} \sqrt{\gamma_{\text{fr}} R_{\text{eff}} T^*} = \frac{P_c \,\Gamma(\gamma_{\text{fr}})}{\sqrt{R_{\text{eff}} T_0}} = \frac{P_c}{c^*_{\text{fr}}}$.
3. Boundary-layer displacement thickness and 2D throat curvature reduce effective flow area by $C_{d,t} \approx 0.95\text{--}0.99$ (Kliegel & Quan 1968; ASME/ISO 9300: $C_{d,t} \approx 0.97$ for a rounded-entry machined stainless throat insert). Incomplete combustion/mixing reduces actual characteristic velocity to $c^*_{\text{eff}} = \eta_{c^*} c^*_{\text{fr}}$.
4. Therefore $\dot{m} = C_{d,t} A_t \frac{P_c}{\eta_{c^*} c^*_{\text{fr}}}$, which inverts directly to $A_t = \frac{\dot{m} \eta_{c^*} c^*_{\text{fr}}}{C_{d,t} P_c}$. $\square$

---

## 2. Turbine Isentropic Enthalpy Drop, Spouting Velocity, and Impulse Velocity Ratio

**Statement (Dixon & Hall, *Fluid Mechanics and Thermodynamics of Turbomachinery*, Ch. 4; Sutton & Biblarz Ch. 10).**
For isentropic expansion from chamber stagnation $(P_c, T_0)$ to exhaust static pressure $P_e$:
$$\Delta h_s = c_{p,\text{fr}} T_0 \left[1 - \left(\frac{P_e}{P_c}\right)^{\frac{\gamma_{\text{fr}}-1}{\gamma_{\text{fr}}}}\right], \qquad c_0 = \sqrt{2\,\Delta h_s}, \qquad \dot{W}_s = \dot{m}\,\Delta h_s$$
For a single-stage equiangular impulse rotor of pitchline diameter $D_m$ spinning at $N$ rpm with nozzle angle $\alpha_1$, nozzle velocity coefficient $\psi_n$, and rotor velocity coefficient $\psi_r$:
$$U = \frac{\pi D_m N}{60}, \qquad \eta_{\text{diag}} = 2(1 + \psi_r)\left(\frac{U}{c_0}\right)\left(\psi_n \cos\alpha_1 - \frac{U}{c_0}\right), \qquad \left(\frac{U}{c_0}\right)_{\text{opt}} = \frac{\psi_n \cos\alpha_1}{2}$$

**Derivation.**
1. Steady-flow energy equation for adiabatic reversible expansion of a calorically perfect frozen gas gives $\Delta h_s = c_{p,\text{fr}}(T_0 - T_{2s}) = c_{p,\text{fr}} T_0 [1 - (P_e/P_c)^{(\gamma_{\text{fr}}-1)/\gamma_{\text{fr}}}]$.
2. Converting all $\Delta h_s$ to kinetic energy defines spouting velocity $c_0 = \sqrt{2\Delta h_s}$; real nozzle exit velocity is $c_1 = \psi_n c_0$ ($\psi_n \approx 0.95$).
3. Euler turbomachinery equation for an equiangular impulse blade ($\beta_1 = \beta_2$, $w_2 = \psi_r w_1$, $\psi_r \approx 0.90$) gives specific work $w_u = U(c_{1u} - c_{2u}) = U(1 + \psi_r)(c_1\cos\alpha_1 - U)$.
4. Dividing by $\Delta h_s = c_0^2 / 2$ yields $\eta_{\text{diag}}$; setting $d\eta_{\text{diag}}/d(U/c_0) = 0$ gives $(U/c_0)_{\text{opt}} = \frac{1}{2}\psi_n\cos\alpha_1 \approx 0.452$ (for $\alpha_1 = 18^\circ, \psi_n = 0.95$).
   - **Validity:** Single-stage impulse rotor with full or partial admission; mechanical/windage/tip-leakage factor $\eta_{\text{mech,leak}} = 0.85$ applied for shaft power estimate (**PREDICTED**).

---

## 3. Computed Results (**PREDICTED**, $\dot{m} = 0.100\text{ kg/s}$, $O/F = 0.282$)

### Table 1. Standard fractional-inch throat sizing across $P_c = 4\text{--}6\text{ bar}$ and $\eta_{c^*} = 0.70\text{--}1.00$ ($C_{d,t} = 0.97$)

| $P_c$ target (bar) | $\eta_{c^*}$ | $A_t$ ($\text{mm}^2$) | Exact $d_t$ (mm) | Standard drill | Drill $d_t$ (mm) | Actual $P_c$ (bar) | $A_c/A_t$ (1.25 in bore) |
|---|---|---|---|---|---|---|---|
| 4.0 | 0.90 | 245.1 | 17.66 | **45/64 in** | 17.859 | 3.912 | 3.16 |
| **5.0** | **0.90** | **196.6** | **15.82** | **5/8 in** | **15.875** | **4.967** | **4.00** |
| 6.0 | 0.90 | 164.3 | 14.46 | **9/16 in** | 14.288 | 6.148 | 4.94 |
| 5.0 | 1.00 | 218.5 | 16.68 | **21/32 in** | 16.669 | 5.005 | 3.63 |
| 5.0 | 0.80 | 174.8 | 14.92 | **19/32 in** | 15.081 | 4.892 | 4.43 |
| 5.0 | 0.70 | 152.9 | 13.95 | **35/64 in** | 13.891 | 5.044 | 5.22 |

**$C_{d,t}$ sensitivity at $P_c = 5\text{ bar}, \eta_{c^*} = 0.90$:**
- $C_{d,t} = 0.95$: $d_t = 15.99\text{ mm} \to$ 5/8 in (15.875 mm), actual $P_c = 5.071\text{ bar}$.
- $C_{d,t} = 0.97$: $d_t = 15.82\text{ mm} \to$ 5/8 in (15.875 mm), actual $P_c = 4.967\text{ bar}$.
- $C_{d,t} = 0.99$: $d_t = 15.66\text{ mm} \to$ 39/64 in (15.478 mm), actual $P_c = 5.118\text{ bar}$ (or 5/8 in gives $4.866\text{ bar}$).
- **Baseline pick:** Swappable **5/8 in (15.875 mm)** 304 SS throat insert (with 9/16 in and 45/64 in spare inserts to tune $P_c$ once actual $\eta_{c^*}$ is measured on hot fire).

### Table 2. Turbine match (5.75 in = 146.05 mm impulse rotor at 12,500 rpm, $P_e = 1.013\text{ bar}$)

| Case | $\dot{m}$ (kg/s) | $P_c$ (bar) | $PR$ | $\Delta h_s$ (kJ/kg) | $c_0$ (m/s) | $U$ (m/s) | $U/c_0$ | $\eta_{\text{diag}}$ | $\dot{W}_s$ (kW) | $\dot{W}_{\text{shaft}}$ @ 12.5k rpm (kW) | $\dot{W}_{\text{shaft}}$ @ $N_{\text{opt}}$ (kW) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **MR-02 baseline** | **0.100** | **5.0** | **4.93** | **660.9** | **1149.7** | **95.59** | **0.0831** | **0.259** | **66.09** | **14.56** | **43.57** |
| MR-02 low $P_c$ | 0.100 | 4.0 | 3.95 | 574.6 | 1072.0 | 95.59 | 0.0892 | 0.276 | 57.46 | 13.48 | 37.88 |
| MR-02 high $P_c$ | 0.100 | 6.0 | 5.92 | 730.2 | 1208.5 | 95.59 | 0.0791 | 0.248 | 73.02 | 15.39 | 48.13 |
| Chat full-scale ref | 0.400 | 5.0 | 4.93 | 660.9 | 1149.7 | 95.59 | 0.0831 | 0.259 | 264.37 | 58.24 | 174.27 |

### Disagreements Flagged vs `mr02-gg-share.md`
1. **Exact 4x power scaling:** Downsizing from 0.40 kg/s to 0.100 kg/s (required by the 125 psig SR 700 GOX regulator) cuts available isentropic power by exactly **4x** (264.4 kW -> 66.1 kW at 5 bar).
2. **Severe rotor speed mismatch ($U/c_0 = 0.083$ vs 0.452 optimal):** A 5.75 in impulse rotor at 12,500 rpm has pitchline speed $U = 95.6\text{ m/s}$, whereas 5 bar -> 1 atm spouting velocity is $c_0 = 1150\text{ m/s}$. Optimal single-stage impulse speed at 5.75 in would be **67,919 rpm**. At 12.5k rpm, diagram efficiency drops to 25.9% (14.6 kW shaft). This is still plenty to spin a benchtop film-cooled turbine test rig, but Laser must know the rotor operates far off peak $U/c_0$.
3. **Thermodynamic $c^*$ disagreement:** The chat assumed $c^* = 1400\text{--}1600\text{ m/s}$ and $T_0 \approx 840\text{ K}$. True equilibrium for `DieselTyp` at $O/F = 0.282$ is $T_0 = 1048\text{ K}$ and $c^*_{\text{fr}} = 1059.6\text{ m/s}$ (with 49.9% condensed carbon mass fraction).
