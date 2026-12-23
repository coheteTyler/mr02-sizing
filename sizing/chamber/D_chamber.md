# D_chamber: First-Principles Derivation of MR-02 Chamber $L^*$, Length, Residence Time, and Mach Number

**Status:** Awaiting Laser's sign-off. All numerical predictions are **PREDICTED** (unvalidated by MR-02 hot-fire data).
**Code:** `chamber/chamber.py` | **Tests:** `chamber/test_chamber.py` (4/4 passing)
**Baseline point:** $\dot{m} = 0.100\text{ kg/s}$, $O/F = 0.282$, $P_c = 5.0\text{ bar}$ ($4.967\text{ bar}$ actual with 5/8 in = 15.875 mm throat), $\eta_{c^*} = 0.90$, $C_{d,t} = 0.97$, Cantera 3.2.0 `DieselTyp` ($T_0 = 1047.9\text{ K}$, $c^*_{\text{fr}} = 1059.6\text{ m/s}$, $\gamma_{\text{fr}} = 1.180$, $M(1/n) = 18.68\text{ kg/kmol}$).

---

## 1. Characteristic Length $L^*$ and Cylindrical Chamber Length

**Statement.** For a straight cylindrical pipe chamber of cross-sectional area $A_c = \frac{\pi}{4} D_c^2$ and choked throat area $A_t$:
$$V_c = L^* A_t, \qquad L_{\text{cyl}} = \frac{V_c}{A_c} = L^* \frac{A_t}{A_c} = \frac{L^*}{\epsilon_c}$$
where $\epsilon_c = A_c / A_t$ is the contraction ratio.

**Derivation (Sutton & Biblarz, *Rocket Propulsion Elements*, 9th ed., Ch. 8; Huzel & Huang, *Modern Engineering for Design of Liquid-Propellant Rocket Engines*, Ch. 4).**
1. By definition, $L^* \equiv V_c / A_t$, where $V_c$ is the combustion volume upstream of the throat plane.
2. For a constant-diameter pipe with negligible convergent cone volume (or flat orifice/plate exit restriction, as in MR-02's heat-sink pipe spool), $V_c = A_c L_{\text{cyl}}$.
3. Substituting gives $L_{\text{cyl}} = L^* (A_t / A_c) = L^* / \epsilon_c$.
   - **Assumptions:** Uniform bore diameter; negligible volume in the short convergent transition to the throat insert; geometric throat area $A_t$ used per Sutton & Biblarz convention.
   - **Validity:** Exact for a cylindrical spool with an orifice-plate or short-conical exit throat; if a long convergent nozzle is added, subtract its volume $V_{\text{conv}}$ from $V_c$.

---

## 2. Exact First-Principles Residence Time Identity

**Statement.** The mean bulk gas residence time in the chamber is:
$$\tau_{\text{res}} = \frac{\rho_c V_c}{\dot{m}} = \frac{\eta_{c^*} L^*}{C_{d,t}\,\Gamma(\gamma_{\text{fr}})^2\,c^*_{\text{fr}}}$$
where $\Gamma(\gamma) = \sqrt{\gamma}\left(\frac{2}{\gamma+1}\right)^{\frac{\gamma+1}{2(\gamma-1)}}$. Note that $P_c$ and $A_t$ cancel identically.

**Proof.**
1. Ideal-gas equation of state for the two-phase chamber mixture (gas + suspended solid carbon soot of negligible solid volume fraction $\phi_s \approx 10^{-3}$):
   $$\rho_c = \frac{P_c}{R_{\text{eff}} T_0}, \qquad R_{\text{eff}} = \frac{R_u}{M(1/n)}$$
   - **Assumptions:** Ideal gas phase; thermal and velocity equilibrium between gas and sub-micron soot; $M_c \ll 1$ so static density $\approx$ stagnation density.
2. By definition of ideal frozen characteristic velocity $c^*_{\text{fr}} = \frac{\sqrt{R_{\text{eff}} T_0}}{\Gamma(\gamma_{\text{fr}})}$, we have $R_{\text{eff}} T_0 = \Gamma^2 (c^*_{\text{fr}})^2$, hence $\rho_c = \frac{P_c}{\Gamma^2 (c^*_{\text{fr}})^2}$.
3. From choked throat continuity (proved in `D_throat.md` §1): $\dot{m} = \frac{C_{d,t} P_c A_t}{\eta_{c^*} c^*_{\text{fr}}}$.
4. Substitute $V_c = L^* A_t$, $\rho_c$, and $\dot{m}$ into $\tau_{\text{res}} = \rho_c V_c / \dot{m}$:
   $$\tau_{\text{res}} = \frac{P_c}{\Gamma^2 (c^*_{\text{fr}})^2} \cdot L^* A_t \cdot \frac{\eta_{c^*} c^*_{\text{fr}}}{C_{d,t} P_c A_t} = \frac{\eta_{c^*} L^*}{C_{d,t} \Gamma^2 c^*_{\text{fr}}}. \qquad \square$$
   - **Check:** `test_residence_time_analytic_identity` verifies direct $\rho_c V_c / \dot{m}$ matches this analytic formula to < 0.2% across $L^* = 1.0\text{--}4.27\text{ m}$.

---

## 3. Chamber Mach Number and Rayleigh Stagnation Pressure Loss

**Statement.** With effective sonic throat area $A_t^* = C_{d,t} A_t$, the subsonic chamber Mach number $M_c$ satisfies the isentropic area-Mach relation:
$$\frac{A_c}{A_t^*} = \frac{1}{M_c}\left[\frac{2}{\gamma_{\text{fr}}+1}\left(1 + \frac{\gamma_{\text{fr}}-1}{2}M_c^2\right)\right]^{\frac{\gamma_{\text{fr}}+1}{2(\gamma_{\text{fr}}-1)}}$$
and the stagnation pressure drop across constant-area combustion (Rayleigh heat addition from $M \approx 0$ at the injector face to $M_c$ at the chamber exit) is:
$$\frac{P_{0,c}}{P_{0,\text{inj}}} = \frac{\left(1 + \frac{\gamma_{\text{fr}}-1}{2}M_c^2\right)^{\frac{\gamma_{\text{fr}}}{\gamma_{\text{fr}}-1}}}{1 + \gamma_{\text{fr}} M_c^2}$$

**Derivation (Anderson, *Modern Compressible Flow*, Ch. 3 & 5; Sutton & Biblarz Ch. 3).**
1. Steady 1D conservation of mass from chamber to sonic throat ($M = 1$) with isentropic acceleration gives the area-Mach relation above.
2. Momentum balance across constant-area frictionless combustion from $M_1 \approx 0$ ($P_1 = P_{0,\text{inj}}$) to $M_2 = M_c$ gives $P_1 = P_2 (1 + \gamma M_c^2)$.
3. Replacing $P_2 = P_{0,c} \left(1 + \frac{\gamma-1}{2} M_c^2\right)^{-\gamma/(\gamma-1)}$ yields the Rayleigh stagnation pressure ratio above.
   - **Validity:** Steady 1D inviscid flow; constant $\gamma_{\text{fr}}$; valid for $M_c < 0.3$ (typical rocket/GG criterion $A_c/A_t \ge 3$ so Rayleigh loss < 3%).

---

## 4. Diesel Droplet Evaporation ($d^2$-Law) vs Residence Time

**Statement (Godsave 1953; Spalding 1953; Lefebvre & McDonell, *Atomization and Sprays*, 2nd ed., Ch. 8).**
$$t_{\text{evap}} = \frac{d_0^2}{K_{\text{evap}}}, \qquad K_{\text{evap}} = \frac{8 k_g}{\rho_l c_{p,g}} \ln(1 + B_T)\left(1 + 0.3 Re_d^{1/2} Pr^{1/3}\right)$$
$$B_T = \frac{c_{p,g}(T_0 - T_{\text{boil}})}{h_{fg} + c_{p,l}(T_{\text{boil}} - T_{l,0})}$$

**Assumptions & Validity:** Quasi-steady spherical droplet evaporation in hot equilibrium gas ($T_0 = 1048\text{ K}$), Ranz-Marshall convective enhancement at relative velocity $\Delta u \approx 15\text{ m/s}$, No. 2 diesel mid-boiling point $T_{\text{boil}} = 550\text{ K}$, $h_{fg} = 250\text{ kJ/kg}$, $c_{p,l} = 2100\text{ J/(kg K)}$. Multicomponent heavy tail of diesel slows the final 10-20% of vaporization, so $t_{\text{evap}}$ is a lower bound on complete vaporization.

---

## 5. Computed Results (**PREDICTED**, $P_c = 5\text{ bar}$, 5/8 in = 15.875 mm throat)

### Table 1. Chamber geometry & gas dynamics across pipe schedules ($L^* = 1.50\text{ m}$ baseline)

| Pipe / Tube | ID in (mm) | Wall in (mm) | $V_c$ ($\text{cm}^3$) | $L_{\text{cyl}}$ mm (in) | $\tau_{\text{res}}$ (ms) | $M_c$ | $u_c$ (m/s) | $P_{0,c}/P_{0,\text{inj}}$ | $Re_D$ |
|---|---|---|---|---|---|---|---|---|---|
| 1-1/2 OD x 1/8 wall tube (exact 1.25 in) | 1.250 (31.75) | 0.125 (3.18) | 296.9 | 375.0 (14.76) | 3.16 | 0.1456 | 107.9 | 0.9879 | 107,758 |
| ASME NPS 1-1/4 Sch 80S | 1.278 (32.46) | 0.191 (4.85) | 296.9 | 358.7 (14.12) | 3.16 | 0.1391 | 103.1 | 0.9889 | 105,300 |
| ASME NPS 1-1/4 Sch 40S | 1.380 (35.05) | 0.140 (3.56) | 296.9 | 307.7 (12.11) | 3.16 | 0.1190 | 88.2 | 0.9918 | 97,265 |
| ASME NPS 2 Sch 40S (HW Phase-1 open-exit ref) | 2.067 (52.50) | 0.154 (3.91) | 296.9 | 137.1 (5.40) | 3.16 | 0.0527 | 39.1 | 0.9984 | 64,569 |

### Table 2. Diesel droplet evaporation ($P_c = 5\text{ bar}$, $O/F = 0.282$, $B_T = 2.57$, $\Delta u = 15\text{ m/s}$)

| Initial droplet $d_0$ ($\mu\text{m}$) | $K_{\text{evap}}$ ($\text{mm}^2/\text{s}$) | $t_{\text{evap}}$ (ms) | Convective length $u_c t_{\text{evap}}$ (mm) |
|---|---|---|---|
| 50 | 1.449 | 1.73 | 186 |
| 100 | 1.721 | 5.81 | 627 |
| 150 | 1.930 | 11.66 | 1258 |
| 200 | 2.105 | 19.00 | 2049 |

### Recommendation & Disagreements with `mr02-gg-share.md`
- **Recommended chamber length:** **$L^* = 1.5\text{--}2.5\text{ m}$** — concretely an **18 in (457 mm) straight spool of NPS 1-1/4 Sch 80S** ($L^* = 1.91\text{ m}$, $\tau_{\text{res}} = 4.03\text{ ms}$) or **NPS 1-1/4 Sch 40S** ($L^* = 2.23\text{ m}$, $\tau_{\text{res}} = 4.70\text{ ms}$) with a single clamped turbulence/mixing ring downstream of $z = 3\text{ in}$ (76 mm, past panel c's 70 mm Tier 3 CFD mixing zone where exit mixing index reaches 0.9957). This evaporates droplets $\le 85\,\mu\text{m}$ while keeping heat-sink surface area and mass reasonable.
- **Flagged disagreement #1 vs `mr02-gg-share.md`:** The Grok chat left chamber length open while citing $L^* = 4.27\text{ m}$ (168 in, unbaffled LOX/RP-1 optimum), which would require a 42 in (1.07 m) pipe on a 1.25 in bore. With panel c's forced mixing + a turbulence ring, $L^* = 1.5\text{--}2.5\text{ m}$ (12-20 in) is standard for baffled fuel-rich GGs (Huzel & Huang Ch. 4).
- **Flagged disagreement #2 vs `mr02-gg-share.md`:** At the chat's 0.40 kg/s, a 1.25 in bore cannot pass the flow below ~5.9 bar (the pipe itself chokes). At MR-02's downsized 0.100 kg/s, $M_c = 0.119\text{--}0.146$ (Rayleigh loss 0.8-1.2%), so 1.25 in nominal / NPS 1-1/4 pipe works cleanly.
