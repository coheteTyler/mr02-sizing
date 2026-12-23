# D_transients — MR-02 Startup, Shutdown, Water-Hammer, Blowdown & $N_2$ Purge Transients

**Status:** All model predictions below are **PREDICTED** (no MR-02 hot-fire validation yet). Every equation is derived from first principles with explicit assumptions, validity conditions, and literature citations; numerical values are generated directly by `/workspace/mr02/work/sizing/transients/model.py` and saved in `results.json`.

---

## 0. Verified MR-02 Baseline Inputs

Locked directly to `sizing.thermo`, `sizing.throat`, `sizing.chamber`, and `sizing.feed` (Cantera GRI-Mech 3.0 + graphite equilibrium cross-checked to < 0.2% against RocketCEA `DieselTyp`):

| Parameter | Value | Source / Basis |
|---|---|---|
| Propellants | US ULSD diesel (`CH_1.8327`, $\rho_f = 846.9\text{ kg/m}^3$) / GOX ($T_0 = 293.15\text{ K}$) | `sizing.thermo.DIESEL_CARDS["DieselTyp"]` |
| Nominal operating point | $\dot{m} = 0.100\text{ kg/s}$, $O/F = 0.282$ ($0.0780\text{ kg/s}$ diesel, $0.0220\text{ kg/s}$ GOX), $P_c = 5.0\text{ bar abs}$ ($4\text{--}6\text{ bar}$ range) | MR-02 baseline |
| Chamber bore & volume | `1-1/2 in OD x 1/8 in wall` SS tube, exact `1-1/4 in` ($31.75\text{ mm}$) ID; $L^* = 1.50\text{ m}$, $L_{\text{cyl}} = 14.76\text{ in}$ ($375.0\text{ mm}$), $V_c = 296.9\text{ cm}^3$ | `sizing.chamber.size_chamber()` |
| Choked exit throat | `5/8 in` ($15.875\text{ mm}$) drill, $A_t = 197.93\text{ mm}^2$, $C_{d,t} = 0.97$, $\eta_{c^*} = 0.90$, $P_{c,\text{act}} = 4.967\text{ bar}$ | `sizing.throat.size_throat()` |
| Nominal gas state (5 bar, O/F 0.282) | $T_0 = 1047.95\text{ K}$, $R_{\text{eff}} = 445.06\text{ J/(kg K)}$, $\gamma = 1.1796$, $c^*_{\text{eff}} = 953.6\text{ m/s}$, $\rho_{\text{mix}} = 1.072\text{ kg/m}^3$ | Cantera equilibrium (**PREDICTED**) |
| Diesel injector & feed line | $4 \times$ `1/16 in` ($1.588\text{ mm}$), $C_{d,f} = 0.738$, $\Delta P_f = 1.052\text{ bar}$; line `3/8 in OD x 0.035 in wall` (`0.305 in` / $7.75\text{ mm}$ ID), $L = 6\text{ ft}$ ($1.83\text{ m}$), $P_{\text{sup},f} = 6.69\text{ bar abs}$ ($82.4\text{ psig}$) | `sizing.feed.compute_feed_budget()` |
| GOX injector & feed line | $2 \times$ `5/32 in` ($3.969\text{ mm}$), $C_{d,o} = 0.75$, unchoked ($M = 0.539$), $\Delta P_o = 1.088\text{ bar}$; line `1/2 in OD x 0.035 in wall` (`0.430 in` / $10.92\text{ mm}$ ID), $L = 6\text{ ft}$ ($1.83\text{ m}$), $P_{\text{reg,req}} = 6.72\text{ bar abs}$ ($82.8\text{ psig}$) | `sizing.feed.compute_feed_budget()` |
| GOX supply | Standard K-size welding bottle ($V_b = 43.8\text{ L}$, $2000\text{ psig}$ full) + Victor SR 700 regulator set at $125\text{ psig}$ ($9.17\text{ bar abs}$ @ 2000 psig $\to 7.86\text{ bar abs}$ @ 200 psig) | CGA K-bottle / `feed_budget.py` |

---

## 1. Chamber Filling, Pressurization & Depressurization ODE

**Literature:** Sutton & Biblarz, *Rocket Propulsion Elements* (9th ed., Ch. 8); Huzel & Huang, *Modern Engineering for Design of Liquid-Propellant Rocket Engines* (NASA SP-125, Ch. 4); Shapiro, *Dynamics and Thermodynamics of Compressible Fluid Flow* (Vol. 1, Ch. 4).

### 1.1 Proof from Conservation of Mass & Ideal-Gas State
Take the combustion chamber internal volume $V_c$ as a fixed, lumped-parameter control volume.

1. **Mass conservation:**
   $$\frac{d m_c}{dt} = \dot{m}_{\text{gas,in}}(P_c, t) - \dot{m}_t(P_c, T_c)$$
   where $\dot{m}_{\text{gas,in}} = \dot{m}_f + \dot{m}_o$ during active combustion, and $\dot{m}_{\text{gas,in}} = \dot{m}_o$ during pre-ignition cold flow (unburned liquid diesel occupies negligible gas volume and accumulates in a liquid pool state $dm_{\text{pool}}/dt = \dot{m}_f$).

2. **Equation of state:** Treating the two-phase gas-soot suspension as a pseudo-ideal gas with effective gas constant $R_{\text{eff}} = R_u / M(1/n)$ (consistent with RocketCEA / Cantera equilibrium):
   $$m_c = \frac{P_c V_c}{R_{\text{eff}} T_c}$$
   Differentiating at quasi-steady $T_c$ (isothermal-combustion limit):
   $$\frac{dP_c}{dt} = \frac{R_{\text{eff}} T_c}{V_c} \left( \dot{m}_{\text{gas,in}} - \dot{m}_t \right)$$
   During post-flameout blowdown (when combustion ceases and $P_c$ falls rapidly), the gas inside $V_c$ expands isentropically ($T_c / P_c^{(\gamma-1)/\gamma} = \text{const}$):
   $$\frac{dT_c}{dt} = \frac{\gamma - 1}{\gamma} \frac{T_c}{P_c} \frac{dP_c}{dt}$$
   which yields the adiabatic blowdown pressure rate $\frac{dP_c}{dt} = -\frac{\gamma R_{\text{eff}} T_c}{V_c} \dot{m}_t$ (faster by a factor of $\gamma \approx 1.18$).

3. **Throat outflow $\dot{m}_t$:** Let $\Pi = P_{\text{amb}} / P_c$ and $\Pi_{\text{crit}} = \left(\frac{2}{\gamma+1}\right)^{\frac{\gamma}{\gamma-1}}$ ($0.5675$ for $\gamma = 1.180$, i.e. choked for $P_c \ge 1.785\text{ bar abs}$).
   - **Choked ($\Pi \le \Pi_{\text{crit}}$):**
     $$\dot{m}_t = \frac{C_{d,t} P_c A_t}{c^*_{\text{eff}}}, \qquad c^*_{\text{eff}} = \eta_{c^*} \frac{\sqrt{R_{\text{eff}} T_c}}{\Gamma(\gamma)}, \qquad \Gamma(\gamma) = \sqrt{\gamma} \left(\frac{2}{\gamma+1}\right)^{\frac{\gamma+1}{2(\gamma-1)}}$$
   - **Unchoked ($\Pi_{\text{crit}} < \Pi < 1$, Saint-Venant–Wantzel):**
     $$\dot{m}_t = \frac{C_{d,t} A_t P_c}{\eta_{c^*}} \sqrt{\frac{2\gamma}{(\gamma-1) R_{\text{eff}} T_c} \left( \Pi^{2/\gamma} - \Pi^{(\gamma+1)/\gamma} \right)}$$
   Note that at $\Pi = \Pi_{\text{crit}}$, both branches evaluate to the exact same mass flow (continuous across the choking boundary).

4. **Characteristic chamber time constant $\tau_c$:** Substituting choked $\dot{m}_t$ into the isothermal filling ODE gives the linear first-order system
   $$\tau_c \frac{dP_c}{dt} + P_c = \frac{c^*_{\text{eff}}}{C_{d,t} A_t} \dot{m}_{\text{in}}, \qquad \tau_c = \frac{V_c c^*_{\text{eff}}}{C_{d,t} A_t R_{\text{eff}} T_0} = \frac{L^* c^*_{\text{eff}}}{C_{d,t} R_{\text{eff}} T_0} = \frac{L^* \eta_{c^*}}{C_{d,t} \Gamma(\gamma)^2 c^*_{\text{ideal}}}$$
   For adiabatic blowdown, $\tau_{c,\text{ad}} = \tau_c / \gamma$.

### 1.2 Pressure-Coupled Injector Flows During Ramp-Up
- **Diesel (incompressible orifice + quadratic line loss + valve fraction $f_{v,f}(t) \in [0,1]$):**
  $$P_{\text{sup},f} - \Delta P_{\text{check}} - P_c = \left[ K_{\text{line},f} + \frac{1}{2\rho_f (f_{v,f} C_{d,f} A_f)^2} \right] \dot{m}_f^2$$
  At $P_c = 1.013\text{ bar}$ (ignition start), available $\Delta P$ is $5.33\text{ bar}$ vs $1.34\text{ bar}$ nominal ($4.0\times$ larger), causing an incompressible diesel surge of up to $1.99\times$ nominal ($0.155\text{ kg/s}$) if the valve opens before $P_c$ rises.
- **GOX (compressible orifice):**
  $$\dot{m}_o = f_{v,o}(t) C_{d,o} A_o G_{\text{gas}}(P_{\text{man},o}, P_c, T_{0,o})$$
  Because GOX chokes whenever $P_c \le 0.528 P_{\text{man},o} \approx 3.22\text{ bar}$, its startup surge is capped at $1.24\times$ nominal ($0.0273\text{ kg/s}$).

### 1.3 Assumptions & Validity Conditions
- 0D lumped chamber (valid for frequencies $f \ll a_c / (2 L_{\text{cyl}}) \approx 950\text{ Hz}$; acoustic wave transit is $\sim 0.5\text{ ms} \ll \tau_c$).
- Quasi-steady Cantera equilibrium $T_0(O/F), R_{\text{eff}}(O/F), \gamma(O/F), c^*(O/F)$ with $5\text{ ms}$ thermal relaxation $\tau_T$.
- Neglects liquid-phase droplet evaporation delay beyond the explicit ignition delay $t_{\text{ign,delay}} = 15\text{ ms}$ (**ASSUMED** with active spark-torch igniter).

### 1.4 Computed MR-02 Time Constants (PREDICTED)
- **Isothermal chamber time constant:** $\tau_c = \mathbf{3.16\text{ ms}}$ ($t_{90} = 7.28\text{ ms}$, $t_{95} = 9.47\text{ ms}$ for step inflow)
- **Adiabatic blowdown time constant:** $\tau_{c,\text{ad}} = \mathbf{2.68\text{ ms}}$
- **Steady residence time:** $\tau_{\text{res}} = V_c \rho_{\text{mix}} / \dot{m} = \mathbf{3.18\text{ ms}}$
- **Coupled startup $t_{90}$ (with $50\text{ ms}$ valve ramp):** $\mathbf{18.5\text{ ms}}$ from ignition (recommended GOX-lead sequence); valve ramp dominates over $\tau_c$.

---

## 2. Valve Opening Lead/Lag Analysis (GOX-Lead vs Diesel-Lead)

**Literature:** Huzel & Huang (NASA SP-125, Ch. 4 & 10, ignition transients & hard-start bounds); Sutton & Biblarz (Ch. 8).

### 2.1 Constant-Volume Hard-Start Overpressure Bound
If unburned liquid diesel mass $m_{\text{pool}}$ accumulates before ignition and subsequently vaporizes and reacts with chamber oxygen $m_{O_2,\text{avail}}$ faster than the throat can vent ($t_{\text{burn}} \ll \tau_c$), the first law for a rigid adiabatic chamber ($dU = Q_{\text{rel}}$, $U = \frac{P V_c}{\gamma - 1}$) gives:
$$P_{\text{hard-start}} = P_{\text{init}} + \frac{(\gamma - 1) \eta_{\text{mix}} \min\!\left(m_{\text{pool}},\; \frac{m_{O_2,\text{avail}}}{(O/F)_{\text{st}}}\right) \text{LHV}_{\text{diesel}}}{V_c}$$
with $(O/F)_{\text{st}} = 3.42$, $\text{LHV}_{\text{diesel}} = 43.2\text{ MJ/kg}$, and $\eta_{\text{mix}} = 0.50$ (**ASSUMED**).

### 2.2 Thermal Impulse on High-O/F Excursion
For any transient excursion where $T_c(t) > 1500\text{ K}$ for duration $\Delta t_{\text{hot}}$, the 1D semi-infinite wall surface temperature rise on 304/316 SS ($k = 15\text{ W/(m K)}$, $\rho = 8000\text{ kg/m}^3$, $c_p = 500\text{ J/(kg K)}$, $\sqrt{k\rho c_p} = 7746\text{ J/(m}^2\text{ K s}^{1/2})$) under average convective flux $\bar{q}'' = h_g (\bar{T}_c - T_w)$ ($h_g \approx 800\text{ W/(m}^2\text{ K)}$ at $5\text{ bar}$) is:
$$\Delta T_w = \frac{2 \bar{q}'' \sqrt{\Delta t_{\text{hot}}}}{\sqrt{\pi k \rho c_p}}$$

### 2.3 Sequence Comparison (50 ms Valve Ramp, 15 ms Ignition Delay — PREDICTED)

| Sequence | Unburned Diesel Before Ign. [g] | Stoich. GOX Needed for Pool [g] | Peak $T_c$ [K] | Hot Excursion ($>1500\text{ K}$) [ms] | SS Wall $\Delta T_w$ [K] | Peak Diesel Surge [g/s] | Verdict |
|---|---|---|---|---|---|---|---|
| **GOX-lead 75 ms + GOX-first cut (REC)** | **0.39** (in-flight spray) | 1.33 | 1104 | **0.0** | **0.0** | 87.7 | **PASS — cleanest start & cut** |
| Simultaneous open + GOX-first cut | 0.39 | 1.34 | 1048 | 0.0 | 0.0 | 141.9 | Acceptable fallback, higher diesel surge |
| **Diesel-lead 75 ms** + GOX-first cut | **10.34** (liquid pool, **26.5×** higher) | **35.36** (1.6 s of GOX!) | 1048 | 0.0 | 0.0 | 155.4 | **FORBIDDEN — severe hard-start risk (>58 bar bound)** |
| GOX-lead 75 ms + **Diesel-first cut** | 0.39 | 1.33 | **2853** | **101.5** | **+64.5** | 78.7 | **FORBIDDEN — stoichiometric O/F spike on shutdown** |

**Diesel-lead pooling sweep (PREDICTED):**
- $0\text{ ms}$ lead: $0.39\text{ g}$ | $25\text{ ms}$: $2.50\text{ g}$ | $50\text{ ms}$: $6.33\text{ g}$ | $75\text{ ms}$: $10.34\text{ g}$ | $100\text{ ms}$: $14.37\text{ g}$ | $150\text{ ms}$: $22.43\text{ g}$.
- **Engineering takeaway:** Because MR-02 is a **fuel-rich** gas generator ($O/F = 0.282$), startup MUST use **GOX-lead (+50 to +100 ms, nominal +75 ms)** with an active, proven torch igniter (eliminates diesel pooling; cold GOX establishes a $1.10\text{ bar}$ sweep and ignites the first diesel spray cleanly without a thermal spike), while shutdown MUST use **GOX-first cutoff** with diesel closing $+25\text{ ms}$ later alongside $N_2$ purge (eliminates the $2853\text{ K}$ stoichiometric tail!).

---

## 3. Shutdown Transient & Joukowsky Water-Hammer

**Literature:** Joukowsky (1898); Wylie & Streeter, *Fluid Transients in Systems* (Ch. 1–2); Allievi (1902).

### 3.1 Proof of Elastic-Pipe Wave Speed & Pressure Rise
From 1D unsteady continuity and momentum in an elastic tube of inner diameter $D$, wall thickness $e$, Young's modulus $E$, Poisson's ratio $\nu$, carrying liquid of density $\rho$ and bulk modulus $K$:
1. **Wave speed** (anchored pipe constraint factor $\psi = 1 - \nu^2 = 0.916$):
   $$a = \sqrt{\frac{K / \rho}{1 + \frac{K D}{E e}\psi}}$$
2. **Round-trip acoustic reflection time** for feed line length $L$:
   $$t_r = \frac{2 L}{a}$$
3. **Rapid closure ($t_{\text{close}} \le t_r$, Joukowsky 1898):**
   $$\Delta P_J = \rho a \Delta v$$
4. **Finite linear closure ($t_{\text{close}} > t_r$, Michaud / Allievi):**
   $$\Delta P_{\text{lin}} = \Delta P_J \frac{t_r}{t_{\text{close}}} = \frac{2 \rho L \Delta v}{t_{\text{close}}}$$
5. **Non-linear ball-valve effective closure:** A quarter-turn ball valve does most of its velocity cutoff in the final $\sim 40\%$ of stroke ($t_{\text{eff}} \approx 0.40\,t_{\text{close}}$), giving $\Delta P_{\text{ball}} = \min\!\left(\Delta P_J,\; \Delta P_J \frac{t_r}{0.40\,t_{\text{close}}}\right)$.

### 3.2 MR-02 Diesel Line Numbers (PREDICTED)
Baseline tube: **`3/8 in OD x 0.035 in wall`** (`0.305 in` / $7.75\text{ mm}$ ID, 316 SS, $E = 193\text{ GPa}$, $K_{\text{diesel}} = 1.35\text{ GPa}$, $L = 6\text{ ft} = 1.83\text{ m}$):
- Nominal velocity $v_0 = 1.954\text{ m/s}$, wave speed $a = \mathbf{1228.7\text{ m/s}}$, round-trip time $t_r = \mathbf{2.98\text{ ms}}$.
- **Instantaneous Joukowsky peak ($t_{\text{close}} \le 3\text{ ms}$):** $\Delta P_J = \mathbf{20.33\text{ bar}}$ ($P_{\text{peak}} = 27.03\text{ bar abs}$ / $377\text{ psig}$).
- **Comparison with `1/4 in OD x 0.035 in wall`** (`0.180 in` / $4.57\text{ mm}$ ID): $v_0 = 5.61\text{ m/s}$, $\Delta P_J = \mathbf{59.02\text{ bar}}$ ($P_{\text{peak}} = 65.7\text{ bar abs}$) — **2.9× worse**; keep `3/8 in` tubing.

| Valve Type / $t_{\text{close}}$ | Linear $\Delta P$ [bar] | Linear $P_{\text{peak}}$ [bar abs] | Ball Non-Linear $\Delta P$ [bar] | Ball $P_{\text{peak}}$ [bar abs] |
|---|---|---|---|---|
| Instantaneous ($\le 3\text{ ms}$) | 20.33 | 27.03 | 20.33 | 27.03 |
| Fast solenoid ($10\text{ ms}$) | 6.05 | 12.74 | 15.13 | 21.82 |
| Medium solenoid ($20\text{ ms}$) | 3.03 | 9.72 | 7.57 | 14.26 |
| **Pneumatic ball ($50\text{ ms}$, MIN REC)** | **1.21** | **7.90** | **3.03** | **9.72** |
| Pneumatic ball ($100\text{ ms}$) | 0.61 | 7.30 | 1.51 | 8.21 |
| Electric ball ($200\text{ ms}$) | 0.30 | 6.99 | 0.76 | 7.45 |

**Validity:** Neglects dissolved gas / cavitation (which lowers $a$) and valve-seat structural compliance; therefore $\Delta P_J$ is a conservative upper bound.

---

## 4. GOX Welding Bottle Blowdown & Regulator Droop (30 s Hot Fire)

### 4.1 First-Principles Derivation
For a K-size cylinder ($V_b = 43.8\text{ L} = 0.0438\text{ m}^3$) discharging constant $\dot{m}_o = 0.0220\text{ kg/s}$ over $t_{\text{burn}} = 30\text{ s}$ ($\Delta m = 0.660\text{ kg}$):
- Initial mass (with NIST real-gas compressibility $Z_0 = 0.935$ at $2000\text{ psig}, 293\text{ K}$): $m_{b,0} = \frac{P_{b,0} V_b}{Z_0 R_{O_2} T_0}$.
- **Isothermal bound** (slow heat transfer from steel walls): $P_b(t) = P_{b,0} \left(1 - \frac{\dot{m}_o t}{m_{b,0}}\right)$.
- **Adiabatic/isentropic bound** (fast blowdown, no wall heat input, $\gamma_{O_2} = 1.40$):
  $$P_b(t) = P_{b,0} \left(1 - \frac{\dot{m}_o t}{m_{b,0}}\right)^{\gamma}, \qquad T_b(t) = T_0 \left(1 - \frac{\dot{m}_o t}{m_{b,0}}\right)^{\gamma - 1}$$
- **Victor SR 700 regulator droop** (125 psig set, anchored to verified `feed_budget.py` endpoints: $118.3\text{ psig} = 9.17\text{ bar abs}$ at $2000\text{ psig}$ bottle; $99.3\text{ psig} = 7.86\text{ bar abs}$ at $200\text{ psig}$ bottle):
  $$P_{\text{reg}}(P_b) = 99.3 + \frac{118.3 - 99.3}{2000 - 200}(P_b - 200)\;[\text{psig}]$$

### 4.2 30 s Hot-Fire Results (PREDICTED)
- **Full bottle ($2000\text{ psig}$, $m_{b,0} = 8.54\text{ kg}$, $7.7\%$ used):** End pressure $= 1844\text{ psig}$ (isothermal) / $1786\text{ psig}$ (adiabatic, $T_b = 10.8\,^\circ\text{C}$). Regulator outlet droops only $0.16\text{ bar}$ ($9.17 \to 9.01\text{ bar abs}$), retaining **$+2.29\text{ bar}$ margin** over $P_{\text{reg,req}} = 6.72\text{ bar abs}$.
- **Low bottle ($500\text{ psig}$, $m_{b,0} = 2.07\text{ kg}$, $31.9\%$ used):** Adiabatic end $= 287\text{ psig}$ at $T_b = -21.2\,^\circ\text{C}$ (regulator condensation/icing watch). Regulator outlet $= 7.92\text{ bar abs}$ ($+1.20\text{ bar}$ margin).
- **Minimum safe starting bottle pressure** (to finish a 30 s adiabatic burn $\ge 200\text{ psig}$): **$409\text{ psig}$** $\implies$ Controls start-inhibit redline: **$\ge 450\text{ psig}$**.

---

## 5. $N_2$ Purge Sizing

### 5.1 Sweep Volume & Dilution Proof
Modeling the chamber + manifolds as a well-mixed volume $V_{\text{sweep}}$ purged at volumetric flow $Q_{N_2}$, species conservation gives $C(t)/C_0 = e^{-Q_{N_2} t / V_{\text{sweep}}} = e^{-N_{\text{ex}}}$:
- $N_{\text{ex}} = 3 \implies 5.0\%$ residual concentration; $N_{\text{ex}} = 5 \implies 0.67\%$ residual (well below diesel vapor LEL $\approx 0.6\text{--}1.0\%$ in air / oxygen-free inerting).
- **Sweep volume:** $V_c = 296.9\text{ cm}^3$ + diesel manifold $40\text{ cm}^3$ (**ASSUMED**) + GOX manifold $65\text{ cm}^3$ (**ASSUMED**) $= \mathbf{401.9\text{ cm}^3}$.

### 5.2 Purge Pressure & Fractional-Inch Orifice Sizing (PREDICTED)
- **Minimum purge supply pressure** (must overcome $P_{c,\max} = 6.0\text{ bar} + 1.5\text{ bar}$ margin $+ 0.35\text{ bar}$ check-valve crack $+ 0.50\text{ bar}$ line loss): **$8.35\text{ bar abs}$ ($106.4\text{ psig}$)**.
- **Recommended regulated $N_2$ supply:** **$9.0\text{ bar abs}$ ($116\text{ psig}$, set regulator to $120\text{ psig}$)**.
- Choked $N_2$ ($\gamma = 1.40$, $R = 296.8\text{ J/(kg K)}$, $T_0 = 293.15\text{ K}$, $C_d = 0.75$) through two parallel branch orifices (one diesel manifold, one GOX manifold):

| Branch Orifice Drill | Dia [mm] | $\dot{m}$ / Branch [g/s] | Total Dual $\dot{m}$ [g/s] | 3× Sweep [ms] | 5× Sweep [ms] | $N_2$ Mass for 3 s [g] |
|---|---|---|---|---|---|---|
| `1/16 in` | 1.59 | 2.88 | 5.75 | 244.0 | 406.6 | 17.3 |
| `5/64 in` | 1.98 | 4.50 | 8.99 | 156.2 | 260.3 | 27.0 |
| **`3/32 in` (REC)** | **2.38** | **6.47** | **12.95** | **108.4** | **180.7** | **38.8** |
| `7/64 in` | 2.78 | 8.81 | 17.62 | 79.7 | 132.8 | 52.9 |
| `1/8 in` | 3.18 | 11.51 | 23.02 | 61.0 | 101.7 | 69.1 |

**Recommendation:** Dual **`3/32 in` ($2.38\text{ mm}$)** purge orifices at **$120\text{ psig}$**; run **$2.0\text{ s}$ pre-purge** and **$3.0\text{ s}$ post-purge** (the $3.0\text{ s}$ duration gives $>80\times$ gas exchanges and provides adequate momentum time to blow residual liquid diesel film out of the injector manifold and chamber).

---

## 6. Controls & Electronics Handoff Table (PREDICTED)

| Category | Parameter | Value | Physics Justification |
|---|---|---|---|
| **Startup sequence** | Pre-purge ($N_2$) | $2.0\text{ s}$ | Clears residual vapor/air ($>50\times$ sweep) |
| | Spark-torch igniter (ASI) lead | $-200\text{ ms}$ (confirm lit) | Active flame required before main GOX/diesel |
| | **GOX valve lead over diesel** | **$+75\text{ ms}$** (range $50\text{--}100\text{ ms}$) | Establishes $1.10\text{ bar}$ sweep; eliminates $10.3\text{ g}$ diesel pooling |
| | Diesel-lead | **FORBIDDEN** | $75\text{ ms}$ lead pools $10.34\text{ g}$ diesel ($>58\text{ bar}$ hard-start bound) |
| | Valve opening ramp | $\sim 50\text{ ms}$ | Smooth $18.5\text{ ms}$ $t_{90}$ climb, caps diesel surge at $87.7\text{ g/s}$ |
| | Ignition detection window | **$150\text{ ms}$** after diesel cmd | Must see $P_c \ge 2.0\text{ bar abs}$ or abort immediately |
| **Shutdown sequence** | **GOX valve close** | $t_{\text{cut}} + 0\text{ ms}$ (**FIRST**) | Prevents $2853\text{ K}$ stoichiometric O/F spike ($+64.5\text{ K}$ wall spike) |
| | Diesel valve close | $t_{\text{cut}} + 25\text{ ms}$ | Keeps shutdown fuel-rich while minimizing post-flameout dribble |
| | Min diesel valve close time | **$\ge 50\text{ ms}$** | Caps water-hammer at $1.21\text{ bar}$ lin / $3.03\text{ bar}$ ball (vs $20.3\text{ bar}$ $P_J$) |
| | $N_2$ post-purge | Open at $t_{\text{cut}} + 25\text{ ms}$, hold **$3.0\text{ s}$** | Dual `3/32 in` ($2.38\text{ mm}$) @ $120\text{ psig}$ clears gas + liquid film |
| **Redline aborts** | $P_c$ high (soft / hard) | **$> 6.5\text{ bar}$ / $> 7.0\text{ bar abs}$** | Above $4\text{--}6\text{ bar}$ operating envelope |
| | $P_c$ low (post-ignition) | **$< 3.5\text{ bar abs}$** | Flameout or feed loss detection |
| | Ignition timeout | **$> 150\text{ ms}$** without $P_c \ge 2.0\text{ bar}$ | Prevents diesel pooling & delayed hard start |
| | Min injector $\Delta P$ (F or O) | **$< 0.60\text{ bar}$** ($12\%$ of $P_c$) | Chug / backflow protection (nominal $\Delta P \approx 1.05\text{--}1.09\text{ bar}$) |
| | Start inhibits | GOX bottle **$< 450\text{ psig}$**; $N_2$ **$< 110\text{ psig}$** | Guarantees 30 s adiabatic burn margin & check-valve crack at $6\text{ bar}$ |
| **DAQ & Control** | PT sample rate (min / rec) | **$500\text{ Hz}$ / $1000\text{ Hz}$** | Resolves $\tau_c = 3.16\text{ ms}$ and water-hammer $t_r = 2.98\text{ ms}$ |
| | Control / abort loop rate | **$\ge 100\text{ Hz}$** ($\le 20\text{ ms}$ abort latency) | Catches ignition timeout & overpressure within $1\text{--}2$ valve ticks |
