# D_feed: First-Principles Derivation of MR-02 Feed-System Pressure Ladder & Controls Handoff

**Status:** Awaiting Laser's sign-off. All numerical predictions are **PREDICTED**.
**Code:** `feed/feed_budget.py` | **Tests:** `feed/test_feed.py` (3/3 passing)
**Verified injector (panel c, `b40e1d7`):** $\dot{m} = 0.100\text{ kg/s}$, $O/F = 0.282$ (diesel $0.0780\text{ kg/s}$, GOX $0.0220\text{ kg/s}$), $P_c = 5.0\text{ bar}$ (sweep 4-6 bar).

---

## 1. Injector Orifice Laws & Stiffness (SP-8089)

1. **Diesel (incompressible Bernoulli, `D_injector.md` §1):**
   $$\Delta P_f = \frac{1}{2 \rho_f}\left(\frac{\dot{m}_f}{C_{d,f} A_f}\right)^2, \qquad u_{\text{vc}} = \sqrt{\frac{2 \Delta P_f}{\rho_f}}, \qquad S_f = \frac{\Delta P_f}{P_c}$$
   - Panel c: 4 x 1/16 in (1.588 mm) like-doublets, $L/d = 4$, $\rho_f = 846.9\text{ kg/m}^3$, Lichtarowicz $C_{d,f} = 0.738$ -> $u_{\text{vc}} = 15.76\text{ m/s}$, $\Delta P_f = 1.052\text{ bar}$, $S_f = 21.0\%$ at $P_c = 5\text{ bar}$ (meets NASA SP-8089 15-25% chug-stability guideline).
   - **Validity:** Steady incompressible flow, sharp-edged orifice; $C_{d,f}$ must be confirmed by cold-flow water/diesel calibration.

2. **GOX (compressible isentropic orifice, `D_injector.md` §2):**
   $$\dot{m}_o = C_{d,o} A_o P_{0,o}\sqrt{\frac{2\gamma}{(\gamma-1) R T_0}\left(r^{2/\gamma} - r^{(\gamma+1)/\gamma}\right)}, \qquad r = \max\!\left(\frac{P_c}{P_{0,o}},\,\left(\frac{2}{\gamma+1}\right)^{\frac{\gamma}{\gamma-1}}\right)$$
   - Panel c: 2 x 5/32 in (3.969 mm), $\gamma = 1.395$, $R = 259.84\text{ J/(kg K)}$, $T_0 = 293.15\text{ K}$ (**ASSUMED**), $C_{d,o} = 0.75$ -> unchoked ($M = 0.539$, $u = 170.8\text{ m/s}$; at $C_{d,o} = 0.71$, $u = 180.5\text{ m/s}$), $\Delta P_o = 1.088\text{ bar}$, $S_o = 21.8\%$ at $P_c = 5\text{ bar}$.

---

## 2. Line Friction & Minor-Loss Pressure Ladder (Darcy-Weisbach + Haaland + Crane TP-410)

**Statement.** For steady pipe flow of length $L$, bore $D$, roughness $\epsilon = 1.5\,\mu\text{m}$ (drawn stainless tubing), and summed fitting loss coefficients $\sum K_i$:
$$\Delta P_{\text{line}} = \left(f\frac{L}{D} + \sum K_i\right)\frac{1}{2}\rho u^2, \qquad \frac{1}{\sqrt{f}} = -1.8\log_{10}\!\left[\left(\frac{\epsilon/D}{3.7}\right)^{1.11} + \frac{6.9}{Re_D}\right]$$
$$P_{\text{supply,req}} = P_c + \Delta P_{\text{inj}} + \Delta P_{\text{line}} + \Delta P_{\text{check,crack}}$$
- **Assumptions:** 6 ft run per propellant; fittings per Crane TP-410 ($K_{\text{ball}} = 0.05$, $K_{\text{check}} = 2.0$, $K_{\text{filter}} = 3.0$, $K_{\text{elbow}} = 0.9$, $K_{\text{ent}} = 0.5$, $K_{\text{exit}} = 1.0$, **ASSUMED** until measured); check-valve cracking pressure $0.35\text{ bar}$ (~5 psi); GOX density evaluated conservatively at manifold stagnation pressure.

---

## 3. Argon Purge Backflow-Prevention Criterion

To guarantee positive purge flow into the GOX manifold and chamber during pre-purge, post-purge, and abort without backflow:
$$P_{\text{Ar,min}} = \max\!\left(P_{\text{man,GOX}},\,P_{c,\text{max}} + 1.5\text{ bar}\right) + \Delta P_{\text{check,crack}} + \Delta P_{\text{Ar,line}}$$
At $P_c = 5\text{ bar}$ ($P_{\text{man,GOX}} = 6.09\text{ bar}$), $P_{\text{Ar,min}} = 7.35\text{ bar abs}$ (**92 psig**). Set argon regulator to **110-125 psig (8.6-9.6 bar abs)**.

---

## 4. Computed Pressure Ladder (**PREDICTED**, $\dot{m} = 0.100\text{ kg/s}$, $O/F = 0.282$, 6 ft lines)

| $P_c$ (bar) | GOX line | Diesel man (bar abs) | Diesel supply req bar abs (psig) | GOX man (bar abs) | GOX $\Delta P_{\text{line}}$ (bar) | GOX reg req (bar abs) | SR 700 margin @ 2000 psig bottle (bar) | SR 700 margin @ 200 psig bottle (bar) | Argon min bar abs (psig) |
|---|---|---|---|---|---|---|---|---|---|
| 4.0 | 1/2 in OD x 0.035 | 5.052 | 5.692 (67.9) | 5.313 | 0.329 | 5.992 | +3.18 | +1.87 | 6.35 (77.4) |
| **5.0** | **1/2 in OD x 0.035** | **6.052** | **6.692 (82.4)** | **6.088** | **0.287** | **6.725** | **+2.44** | **+1.13** | **7.35 (91.9)** |
| **5.0** | **1 in OD x 0.065** | **6.052** | **6.692 (82.4)** | **6.088** | **0.014** | **6.452** | **+2.72** | **+1.41** | **7.35 (91.9)** |
| 6.0 | 1/2 in OD x 0.035 | 7.052 | 7.692 (96.9) | 6.925 | 0.252 | 7.527 | +1.64 | +0.33 | 8.35 (106.4) |

*SR 700 regulator delivery at 125 psig set & 2109 SCFH O2 (`injector/DOWNSIZE.md`): 9.17 bar abs at 2000 psig bottle, 7.86 bar abs at 200 psig bottle. Both 1/2 in and 1 in GOX lines maintain positive margin across the full bottle depletion down to 200 psig at $P_c = 5\text{ bar}$!*

---

## 5. Hardware & Controls Handoff Table (`controls/params.toml` Mapping, **PREDICTED**)

| Channel | `params.toml` keys | Nominal operating value | Recommended sensor range | Recommended redline / threshold |
|---|---|---|---|---|
| Chamber pressure ($P_c$) | `pc_max_bar`, `p_safe_bar` | 5.0 bar abs (58 psig); sweep 4-6 bar abs | 0-15 bar(g) [0-200 psig] PT | `pc_max_bar = 8.0 bar(g)`; `p_safe_bar = 0.5 bar(g)` |
| Diesel feed / manifold PT | `p_fuel_min_bar`, `p_fuel_max_bar`, `p_fuel_fb_bar` | 6.05 bar abs man / 6.69 bar abs supply | 0-15 bar(g) [0-200 psig] PT | `p_fuel_fb_bar = 4.0 bar(g)`; band 4.5-10.0 bar(g) |
| GOX feed / manifold PT | `p_ox_min_bar`, `p_ox_max_bar`, `p_ox_fb_bar` | 6.09 bar abs man / 6.73 bar abs reg out | 0-15 bar(g) [0-200 psig] O2-cleaned PT | `p_ox_fb_bar = 4.5 bar(g)`; band 5.0-10.5 bar(g) |
| Argon purge PT | `p_purge_min_bar`, `p_purge_fb_bar` | >= 7.35 bar abs (92 psig) | 0-15 bar(g) [0-200 psig] PT | `p_purge_min_bar = 8.5 bar(g)`; `p_purge_fb_bar = 6.5 bar(g)` |
| Chamber wall TC (outer) | `t_wall_max_k` | 300-650 K (5-30 s burn on Sch 40S/80S 304 SS) | Type K (273-1500 K) clamped/welded to OD | `t_wall_max_k = 810 K` (537 C, ASME 304 SS creep onset) |
| Exhaust / plume gas TC | `t_gas_max_k` | 1048 K predicted equilibrium (`DieselTyp`, O/F 0.282) | Type K Inconel-sheathed MI (to 1523 K) | `t_gas_max_k = 1200 K` (927 C; flags O/F > 0.45 excursion) |
