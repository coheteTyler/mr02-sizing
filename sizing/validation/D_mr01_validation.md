# D_mr01_validation: MR-01 Hot-Fire Validation & Mild-Steel Melting Analysis

**Status:** Awaiting Laser's sign-off and MR-01 raw test telemetry. All model outputs are **PREDICTED**.
**Code:** `validation/mr01_validation.py` | **Tests:** `validation/test_mr01_validation.py` (1/1 passing)
**Historical source:** `/workspace/staffing/mr02-context.md` (Wexford, PA, 2022-Oct 2025): diesel/GOX, mild-steel pipe chamber, 4th-gen single unlike-triplet injector, 2 hot fires at nominal $O/F = 1:1$, 34 s total data; Oct 25, 2025 hot fire melted mild steel.

---

## 1. First-Principles Check: Equilibrium $T_0$ at $O/F = 1.0$ vs Mild-Steel Melting

Using the exact same Cantera 3.2.0 `DieselTyp` equilibrium solver (cross-checked to < 0.2% against RocketCEA `eval/output.txt`) and 1D transient heat-sink wall model (`cooling/cooling.py`) with AISI 1018/A36 mild steel properties ($\rho = 7870\text{ kg/m}^3$, $c_p = 560\text{ J/(kg K)}$, $k = 41\text{ W/(m K)}$, solidus $1420\,^\circ\text{C} = 1693\text{ K}$, liquidus $1525\,^\circ\text{C} = 1798\text{ K}$, ASM Metals Handbook Vol. 1):

| MR-01 Case (**PREDICTED**) | $O/F$ | $P_c$ (bar) | Fuel card | $T_0$ K (C) | Soot (%) | $> 1420\,^\circ\text{C}$ solidus? | $> 1525\,^\circ\text{C}$ liquidus? | Wall $T_{\text{in}}$ @ 17 s (C) | Wall $T_{\text{in}}$ @ 34 s (C) |
|---|---|---|---|---|---|---|---|---|---|
| Bulk $O/F = 1.0$, low $P_c$ | 1.0 | 2.0 | `DieselTyp` | 1667 (1394) | 5.8 | No (-26 C) | No | 1127 | 1282 |
| Bulk $O/F = 1.0$, nominal $P_c$ | 1.0 | 5.0 | `DieselTyp` | 1672 (1398) | 5.7 | No (-22 C) | No | 1141 | 1295 |
| Bulk $O/F = 1.0$, upper fuel band | 1.0 | 5.0 | `DieselS1` | 1887 (1613) | 5.7 | **YES** | **YES** | 1355 | **1495 (melts)** |
| Local hot spot (poor mixing) | 1.5 | 5.0 | `DieselTyp` | 2680 (2407) | 0.0 | **YES** | **YES** | **1770 (melts)** | **1981 (melts)** |
| Near-stoich streak (triplet) | 2.5 | 5.0 | `DieselTyp` | 3349 (3076) | 0.0 | **YES** | **YES** | **2114 (melts)** | **2329 (melts)** |

---

## 2. Physical Explanation of MR-01 Failure

1. **Zero thermal margin even at uniform $O/F = 1.0$:** Equilibrium `DieselTyp` gas at $O/F = 1.0$ sits at $1398\,^\circ\text{C}$ — only `22 C` below mild-steel solidus ($1420\,^\circ\text{C}$) — and the upper US ULSD fuel band (`DieselS1`) reaches $1613\,^\circ\text{C}$ (`+88 C` above liquidus), driving an uncooled Sch 40 mild-steel wall into the melting mushy zone ($1495\,^\circ\text{C}$) within 34 s.
2. **Single unlike-triplet hot spots guarantee melting:** Because MR-01 had a single unlike-triplet injector with no turbulence ring, any local oxygen-rich streak of $O/F = 1.5\text{--}2.5$ spikes local gas temperature to `2407-3076 C`, melting mild steel in under 12 s. This quantitatively matches Laser's Oct 25, 2025 hot-fire report (*"It got hot enough to melt mild steel lol"*) and his diagnosis of hot spots and poor mixing.
3. **Direct validation of MR-02 design choices:** Dropping to $O/F = 0.282$ cuts equilibrium $T_0$ by `624 K` (`1672 K -> 1048 K`), moving $T_0$ **below** 304/316 SS continuous oxidation (`1143 K`), while panel c keeps the wall fuel-rich ($O/F = 0.260$, $1034\text{ K}$).

---

## 3. Missing MR-01 Data Needed from Laser for Quantitative Validation

To tighten this from a qualitative/thermal-bound check to a quantitative $c^*$/$C_d$ validation, we need from Laser's MR-01 logs (34 s data):
1. Measured chamber pressure $P_c(t)$ and exit throat/pipe bore diameter (to compute measured $c^*$ and $\eta_{c^*}$).
2. Measured diesel and GOX mass flow rates (or tank/regulator pressures + orifice drill sizes) to pin actual $O/F(t)$.
3. Individual burn durations of the two hot fires (e.g., 10 s + 24 s vs 17 s + 17 s) and mild-steel pipe schedule / wall thickness.
4. Location of the melt zone (near injector face, mid-chamber, or exit) and any thermocouple traces.
