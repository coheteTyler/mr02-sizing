# D_cooling: First-Principles Derivation of Wall Thermal Load & Film-Cooling Check

**Status:** Awaiting Laser's sign-off. All numerical predictions are **PREDICTED**.
**Code:** `cooling/cooling.py` | **Tests:** `cooling/test_cooling.py` (3/3 passing)
**Inputs:** $P_c = 4.967\text{ bar}$ (5/8 in throat), core $O/F = 0.282$ ($T_0 = 1047.9\text{ K}$) and panel c Tier 3 CFD wall $O/F = 0.260$ ($T_0 = 1034.1\text{ K}$), 304/316 SS heat-sink pipe walls over 5-30 s burns.

---

## 1. Bartz Convective Heat Transfer & Adiabatic Wall Temperature

**Statement (Bartz, *Jet Propulsion* 27(1):49-51, 1957; Sutton & Biblarz Ch. 8).**
$$h_g = \left[\frac{0.026}{D_t^{0.2}}\left(\frac{\mu^{0.2} c_p}{Pr^{0.6}}\right)_0 \left(\frac{P_c}{c^*_{\text{eff}}}\right)^{0.8} \left(\frac{D_t}{R_c}\right)^{0.1}\right] \left(\frac{A_t}{A}\right)^{0.9} \sigma$$
$$\sigma = \left[\frac{1}{2}\frac{T_w}{T_0}\left(1 + \frac{\gamma-1}{2}M^2\right) + \frac{1}{2}\right]^{-0.68}\left[1 + \frac{\gamma-1}{2}M^2\right]^{-0.12}$$
$$T_{aw} = T_0\,\frac{1 + r\frac{\gamma-1}{2}M^2}{1 + \frac{\gamma-1}{2}M^2}, \qquad r = Pr^{1/3}$$

**Derivation.**
1. Start from the turbulent pipe-flow Nusselt correlation $Nu_D = 0.026 Re_D^{0.8} Pr^{0.4}$ (Colburn-Dittus-Boelter with entrance/acceleration constant 0.026).
2. Substitute local mass flux $\rho u = \frac{\dot{m}}{A} = \frac{P_c}{c^*_{\text{eff}}} \frac{A_t}{A}$ and $D = D_t (A/A_t)^{1/2}$ into $h_g = 0.026 (k/D)(\rho u D / \mu)^{0.8} Pr^{0.4}$.
3. Eliminating $k = \mu c_p / Pr$ yields the leading bracket times $(A_t/A)^{0.9}$, with $(D_t/R_c)^{0.1}$ accounting for throat curvature (1.0 in straight pipe; 4/3 at contoured throat).
4. Evaluate density and viscosity at Eckert's reference film temperature with $\mu \propto T^{0.6}$ to obtain $\sigma$.
   - **Validity & cross-check:** Straight-chamber Dittus-Boelter $h_{g,\text{DB}} = 0.023 (k/D) Re_D^{0.8} Pr^{0.4}$ gives 1303-1568 W/(m^2 K), while Bartz gives 2211-2586 W/(m^2 K) (1.5-1.7x higher at cold wall due to $\sigma > 1$, 0.026/0.023, and $Pr^{-0.2}$). Thus Bartz is **conservative** for chamber wall heating (`test_bartz_vs_dittus_boelter_chamber_order_of_magnitude`).

---

## 2. Optically-Thick Soot Radiation Upper Bound

Because equilibrium products at $O/F = 0.282$ contain ~50% condensed carbon by mass, luminous soot radiation is bounded conservatively by an optically thick gray gas ($\epsilon_{\text{eff}} = 0.80$):
$$q_{\text{rad}} = \epsilon_{\text{eff}}\,\sigma_{\text{SB}}\left(T_0^4 - T_w^4\right)$$
At $T_0 = 1048\text{ K}$ and $T_w = 293\text{ K}$, $q_{\text{rad},0} = 54.4\text{ kW/m}^2$ (~3% of initial Bartz convection 1.72 MW/m^2), rising in relative share as $T_w \to T_{aw}$. Both convective-only and convective + soot-radiation cases are solved.

---

## 3. 1D Cylindrical Transient Heat-Sink Conduction

**Statement.** With Biot number $Bi = h_g t_w / k_s \approx 0.40\text{--}0.64$ in the chamber (> 0.1, so lumped capacitance under-predicts inner surface temperature) and $Bi \approx 3.0$ at the throat, we solve the 1D cylindrical radial heat equation:
$$\rho_s c_{p,s} \frac{\partial T}{\partial t} = \frac{k_s}{r}\frac{\partial}{\partial r}\left(r\frac{\partial T}{\partial r}\right), \qquad r \in [r_i, r_o]$$
with inner boundary $-k_s \left.\frac{\partial T}{\partial r}\right|_{r_i} = h_g(T_{w,i})(T_{aw} - T_{w,i}) + q_{\text{rad}}(T_{w,i})$ and outer natural convection + radiation to $293.15\text{ K}$ ($h_{\text{ext}} = 10\text{ W/(m}^2\text{K)}$, $\epsilon_{\text{ext}} = 0.30$). Discretized via finite-volume backward Euler ($N = 25$ nodes, $\Delta t = 0.05\text{ s}$).

**Material properties (304 SS, ASM Handbook / Incropera & DeWitt at 600-800 K):** $\rho_s = 7900\text{ kg/m}^3$, $c_{p,s} = 530\text{ J/(kg K)}$, $k_s = 19.5\text{ W/(m K)}$, continuous oxidation limit $1143\text{ K}$ ($870\,^\circ\text{C}$), ASME Sec II creep onset $811\text{ K}$ ($538\,^\circ\text{C}$; 316 SS: $866\text{ K}$ / $593\,^\circ\text{C}$).

---

## 4. Computed Wall Temperature Rise (**PREDICTED**, 304 SS, Convective + Soot Radiation)

| Station & Pipe | Wall (mm) | Wall $O/F$ | $T_{aw}$ (K) | $h_{g,0}$ ($\text{W/m}^2\text{K}$) | $Bi_0$ | $T_{\text{in}}$ 5 s (K) | 10 s (K) | 15 s (K) | 20 s (K) | **30 s (K)** | $T_{\text{out}}$ 30 s (K) | $< 1143\text{ K}$ oxid.? |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Chamber NPS 1-1/4 Sch 40S | 3.56 | 0.282 (core) | 1047.3 | 2211 | 0.403 | 664 | 819 | 907 | 959 | **1006** | 997 | **YES** |
| Chamber NPS 1-1/4 Sch 40S | 3.56 | **0.260 (panel c)** | 1033.4 | 2252 | 0.411 | 661 | 813 | 899 | 949 | **994** | 986 | **YES** |
| Chamber NPS 1-1/4 Sch 80S | 4.85 | 0.282 (core) | 1047.2 | 2538 | 0.631 | 635 | 769 | 857 | 915 | **980** | 960 | **YES** |
| Chamber NPS 1-1/4 Sch 80S | 4.85 | **0.260 (panel c)** | 1033.3 | 2586 | 0.643 | 633 | 764 | 850 | 907 | **969** | 950 | **YES** |
| Throat 5/8 in (1/4 in wall) | 6.35 | 0.282 (core) | 1030.7 | 9250 | 3.012 | 808 | 899 | 952 | 983 | **1011** | 985 | **YES** |

---

## 5. Film-Cooling Verdict & Structural Margin

1. **Uncooled 304/316 SS survives 5-30 s burns with zero film cooling required:** Even under conservative Bartz convection + optically thick soot radiation, peak 30 s inner wall temperature is **969 K** (696 C, Sch 80S) to **994 K** (721 C, Sch 40S) on panel c — **149-174 K below the 1143 K (870 C) 304/316 oxidation limit**. Because $T_0 = 1048\text{ K} < 1143\text{ K}$, even steady-state adiabatic operation at uniform $O/F = 0.282$ cannot reach the oxidation limit.
2. **Hoop stress at 970 K is negligible:** At $P_c = 5\text{ bar}$ ($0.5\text{ MPa}$), thin-wall hoop stress in NPS 1-1/4 Sch 80S is $\sigma_h = P_c r_i / t = 0.5 \times 16.23 / 4.85 = 1.67\text{ MPa}$ (2.46 MPa in Sch 40S), vs 304 SS 0.2% yield strength ~110 MPa at 700 C (973 K) — structural safety factor > 40 even at 30 s. Short burns $\le 12\text{ s}$ on Sch 80S also stay below the 811 K ASME creep-onset temperature.
3. **Why panel c matters:** Panel c keeps wall $O/F \le 0.260$ everywhere (10.6 K cooler than core), preventing the near-face $O/F = 0.441$ hot streak seen in panel a. Dedicated fuel film cooling is **NOT required** for MR-02 Phase 1; add a wall TC redline at 810 K outer wall (Controls `t_wall_max_k`) to catch any off-nominal $O/F$ excursion immediately.
