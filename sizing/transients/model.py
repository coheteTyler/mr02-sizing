"""First-principles startup, shutdown, water-hammer, GOX blowdown, and N2 purge model for MR-02.

All derivations, assumptions, and literature citations are in D_transients.md.
All unvalidated simulation outputs are PREDICTED (no MR-02 hot-fire data yet).
"""
from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

from sizing.chamber.chamber import PIPE_SPECS, size_chamber
from sizing.feed.feed_budget import (
    GAMMA_GOX,
    IN_TO_M,
    K_BALL_VALVE,
    K_CHECK_VALVE,
    K_ELBOW_90,
    K_ENTRANCE,
    K_EXIT,
    K_FILTER,
    MU_DIESEL,
    MU_GOX,
    P_ATM_PA,
    PSI_TO_PA,
    R_GOX,
    RHO_DIESEL,
    T_GOX_K,
    TUBES_M,
    compute_feed_budget,
    gas_critical_ratio,
    gas_mass_flux,
    line_pressure_drop_pa,
)
from sizing.thermo import equilibrium_state, gamma_function
from sizing.throat.throat import size_throat

FT_TO_M = 0.3048
BAR_TO_PA = 1.0e5
L_TO_M3 = 1.0e-3

# Fluid & structural material constants (standard literature values)
K_DIESEL_PA = 1.35e9      # ULSD bulk modulus at ~20 C [Pa] (Tat & Van Gerpen 2003; Wylie & Streeter)
E_SS316_PA = 193.0e9      # 316L/304L stainless steel Young's modulus [Pa] (ASM)
NU_SS316 = 0.29           # Poisson's ratio for austenitic SS
LHV_DIESEL_J_KG = 43.2e6  # Lower heating value of ULSD [J/kg] (eval/DIESEL_PROPERTIES.md)
OF_STOICH_DIESEL = 3.42   # Stoichiometric O/F for CH_1.8327 + O2 [kg/kg]

# N2 purge gas properties (NIST ideal gas at 293.15 K)
R_N2 = 296.80             # J/(kg K)
GAMMA_N2 = 1.40
T_N2_K = 293.15

# Standard K-size welding O2 cylinder (CGA / Airgas spec)
V_K_BOTTLE_L = 43.8       # Internal water volume [L] (1.55 ft^3)
Z_O2_2000PSIG = 0.935     # Real-gas compressibility factor for O2 at 139 bar, 293 K (NIST)


@dataclass(frozen=True)
class BaselineParams:
    """MR-02 nominal design point locked to sizing.{thermo,throat,chamber,feed}."""
    pc_nom_pa: float
    p_amb_pa: float
    mdot_nom_kg_s: float
    of_nom: float
    mdot_f_nom_kg_s: float
    mdot_o_nom_kg_s: float
    # Chamber & throat
    bore_d_m: float
    v_c_m3: float
    l_cyl_m: float
    lstar_m: float
    d_t_m: float
    a_t_m2: float
    cd_t: float
    eta_cstar: float
    # Nominal gas state
    t0_nom_k: float
    r_eff_nom: float
    gamma_nom: float
    cstar_eff_nom: float
    rho_mix_nom: float
    # Diesel injector & feed
    n_f: int
    d_f_m: float
    a_f_m2: float
    cd_f: float
    p_sup_f_pa: float
    p_man_f_nom_pa: float
    d_tube_f_id_m: float
    e_tube_f_wall_m: float
    l_line_f_m: float
    k_line_f_eff: float
    # GOX injector & feed
    n_o: int
    d_o_m: float
    a_o_m2: float
    cd_o: float
    p_reg_o_pa: float
    p_man_o_nom_pa: float
    d_tube_o_id_m: float
    l_line_o_m: float
    # Check valve cracking pressure
    check_crack_pa: float


def load_baseline() -> BaselineParams:
    """Build BaselineParams directly from verified MR-02 sizing modules."""
    ch = size_chamber()
    th = ch.throat
    gas = th.gas
    fb = compute_feed_budget(pc_bar=5.0, mdot_total_kg_s=0.100, of_ratio=0.282)

    n_f = 4
    d_f_m = (1.0 / 16.0) * IN_TO_M
    a_f_m2 = n_f * 0.25 * math.pi * d_f_m ** 2
    cd_f = 0.738

    n_o = 2
    d_o_m = (5.0 / 32.0) * IN_TO_M
    a_o_m2 = n_o * 0.25 * math.pi * d_o_m ** 2
    cd_o = 0.75

    _, d_tube_f_id_m = TUBES_M["3/8_OD_x_0.035"]
    e_tube_f_wall_m = 0.035 * IN_TO_M
    l_line_f_m = 6.0 * FT_TO_M

    _, d_tube_o_id_m = TUBES_M["1/2_OD_x_0.035"]
    l_line_o_m = 6.0 * FT_TO_M

    mdot_f_nom = 0.100 / (1.0 + 0.282)
    mdot_o_nom = 0.100 - mdot_f_nom

    # Effective quadratic line resistance K_eff such that dP_line = K_eff * mdot_f^2
    # matches compute_feed_budget at nominal flow (includes line friction + fittings)
    dp_line_f_nom_pa = fb.diesel_line_dp_bar * BAR_TO_PA
    k_line_f_eff = dp_line_f_nom_pa / (mdot_f_nom ** 2)

    return BaselineParams(
        pc_nom_pa=5.0e5,
        p_amb_pa=P_ATM_PA,
        mdot_nom_kg_s=0.100,
        of_nom=0.282,
        mdot_f_nom_kg_s=mdot_f_nom,
        mdot_o_nom_kg_s=mdot_o_nom,
        bore_d_m=ch.pipe.id_m,
        v_c_m3=ch.v_c_m3,
        l_cyl_m=ch.l_cyl_m,
        lstar_m=ch.lstar_m,
        d_t_m=th.d_t_drill_m,
        a_t_m2=th.a_t_drill_m2,
        cd_t=th.cd_t,
        eta_cstar=th.eta_cstar,
        t0_nom_k=gas.t0_k,
        r_eff_nom=gas.r_eff_j_kgk,
        gamma_nom=gas.gamma_fr,
        cstar_eff_nom=th.cstar_eff_m_s,
        rho_mix_nom=gas.rho_mix_kg_m3,
        n_f=n_f,
        d_f_m=d_f_m,
        a_f_m2=a_f_m2,
        cd_f=cd_f,
        p_sup_f_pa=fb.diesel_supply_req_bar_abs * BAR_TO_PA,
        p_man_f_nom_pa=fb.diesel_man_bar * BAR_TO_PA,
        d_tube_f_id_m=d_tube_f_id_m,
        e_tube_f_wall_m=e_tube_f_wall_m,
        l_line_f_m=l_line_f_m,
        k_line_f_eff=k_line_f_eff,
        n_o=n_o,
        d_o_m=d_o_m,
        a_o_m2=a_o_m2,
        cd_o=cd_o,
        p_reg_o_pa=fb.gox_reg_outlet_req_bar_abs * BAR_TO_PA,
        p_man_o_nom_pa=fb.gox_man_bar * BAR_TO_PA,
        d_tube_o_id_m=d_tube_o_id_m,
        l_line_o_m=l_line_o_m,
        check_crack_pa=0.35 * BAR_TO_PA,
    )


class ThermoTable:
    """Cantera equilibrium lookup over O/F in [0.12, 4.50] at Pc = 5 bar."""

    def __init__(self, pc_pa: float = 5.0e5, eta_cstar: float = 0.90) -> None:
        self.eta_cstar = eta_cstar
        self.of_grid = np.array([
            0.16, 0.20, 0.24, 0.282, 0.35, 0.45, 0.60,
            0.80, 1.00, 1.40, 1.80, 2.20, 3.42, 4.50,
        ])
        t0_list, r_list, g_list, cs_list = [], [], [], []
        for of in self.of_grid:
            st = equilibrium_state(pc_pa, float(of), "DieselTyp")
            t0_list.append(st.t0_k)
            r_list.append(st.r_eff_j_kgk)
            g_list.append(st.gamma_fr)
            cs_list.append(eta_cstar * st.cstar_fr_m_s)
        self.t0_k = np.array(t0_list)
        self.r_eff = np.array(r_list)
        self.gamma = np.array(g_list)
        self.cstar_eff = np.array(cs_list)

    def eval(self, of_ratio: float) -> tuple[float, float, float, float]:
        """Return (T0 [K], R_eff [J/(kg K)], gamma [-], cstar_eff [m/s])."""
        x = float(np.clip(of_ratio, self.of_grid[0], self.of_grid[-1]))
        return (
            float(np.interp(x, self.of_grid, self.t0_k)),
            float(np.interp(x, self.of_grid, self.r_eff)),
            float(np.interp(x, self.of_grid, self.gamma)),
            float(np.interp(x, self.of_grid, self.cstar_eff)),
        )


def characteristic_time_constants(p: BaselineParams) -> dict[str, float]:
    """Analytical chamber filling/emptying time constants [s] at nominal Pc = 5 bar.

    Isothermal (quasi-steady T_c = T_0):
        tau_c_iso = V_c * c*_eff / (Cd_t * A_t * R_eff * T_0) = L* * c*_eff / (Cd_t * R_eff * T_0)
    Adiabatic blowdown (P / rho^gamma = const):
        tau_c_ad  = tau_c_iso / gamma
    """
    tau_iso = (p.v_c_m3 * p.cstar_eff_nom) / (p.cd_t * p.a_t_m2 * p.r_eff_nom * p.t0_nom_k)
    tau_ad = tau_iso / p.gamma_nom
    tau_res = (p.v_c_m3 * p.rho_mix_nom) / p.mdot_nom_kg_s
    return {
        "tau_c_isothermal_ms": tau_iso * 1e3,
        "tau_c_adiabatic_ms": tau_ad * 1e3,
        "tau_res_steady_ms": tau_res * 1e3,
        "t_90_first_order_ms": (-math.log(0.1) * tau_iso) * 1e3,
        "t_95_first_order_ms": (-math.log(0.05) * tau_iso) * 1e3,
    }


def valve_fraction(t: float, t_open: float, t_open_ramp: float, t_close: float, t_close_ramp: float) -> float:
    """Piecewise-linear valve area fraction f_v(t) in [0, 1]."""
    if t <= t_open or t >= t_close + t_close_ramp:
        return 0.0
    if t < t_open + t_open_ramp:
        return (t - t_open) / max(t_open_ramp, 1e-6)
    if t <= t_close:
        return 1.0
    return max(0.0, 1.0 - (t - t_close) / max(t_close_ramp, 1e-6))


def diesel_mdot_and_pman(pc_pa: float, f_v: float, p: BaselineParams) -> tuple[float, float]:
    """Pressure-coupled diesel mass flow [kg/s] and manifold pressure [Pa].

    Combines supply pressure, check-valve cracking drop, quadratic line loss,
    and variable-area valve + injector orifice in series:
        P_sup - dP_check - P_c = (K_line + 1 / (2 * rho * (f_v * Cd_f * A_f)^2)) * mdot_f^2
    """
    if f_v <= 1e-6:
        return 0.0, max(pc_pa, p.p_amb_pa)
    dp_avail = p.p_sup_f_pa - p.check_crack_pa - pc_pa
    if dp_avail <= 0.0:
        return 0.0, pc_pa
    k_inj = 1.0 / (2.0 * RHO_DIESEL * (f_v * p.cd_f * p.a_f_m2) ** 2)
    mdot = math.sqrt(dp_avail / (p.k_line_f_eff + k_inj))
    p_man = p.p_sup_f_pa - p.check_crack_pa - p.k_line_f_eff * mdot * mdot
    return mdot, p_man


def gox_mdot_and_pman(pc_pa: float, f_v: float, p: BaselineParams) -> tuple[float, float]:
    """Pressure-coupled GOX mass flow [kg/s] and manifold pressure [Pa].

    Uses nominal regulated manifold supply with subsonic/choked Saint-Venant-Wantzel orifice flow.
    """
    if f_v <= 1e-6:
        return 0.0, max(pc_pa, p.p_amb_pa)
    # Fixed-point 2-step iteration for line loss coupling (small ~0.29 bar)
    p_man = p.p_man_o_nom_pa
    if pc_pa >= p.p_reg_o_pa - p.check_crack_pa:
        return 0.0, pc_pa
    for _ in range(3):
        g_flux = gas_mass_flux(p_man, pc_pa, T_GOX_K, GAMMA_GOX, R_GOX)
        mdot = f_v * p.cd_o * p.a_o_m2 * g_flux
        # Scale line loss quadratically with mdot relative to nominal
        dp_line = (p.p_reg_o_pa - p.check_crack_pa - p.p_man_o_nom_pa) * (mdot / p.mdot_o_nom_kg_s) ** 2
        p_man = max(pc_pa, p.p_reg_o_pa - p.check_crack_pa - dp_line)
    g_flux = gas_mass_flux(p_man, pc_pa, T_GOX_K, GAMMA_GOX, R_GOX)
    mdot = f_v * p.cd_o * p.a_o_m2 * g_flux
    return mdot, p_man


def throat_mdot(
    pc_pa: float,
    t_c_k: float,
    r_eff: float,
    gamma: float,
    cstar_eff: float,
    p: BaselineParams,
) -> float:
    """Choked or unchoked isentropic throat mass flow [kg/s]."""
    if pc_pa <= p.p_amb_pa:
        return 0.0
    pr = p.p_amb_pa / pc_pa
    pr_crit = gas_critical_ratio(gamma)
    if pr <= pr_crit:
        return (p.cd_t * pc_pa * p.a_t_m2) / cstar_eff
    # Subsonic outflow scaled consistently with eta_cstar via effective c* ratio
    gam_fn = gamma_function(gamma)
    cstar_ideal = math.sqrt(r_eff * t_c_k) / gam_fn
    g_sub = pc_pa * math.sqrt(
        2.0 * gamma / ((gamma - 1.0) * r_eff * t_c_k) * (pr ** (2.0 / gamma) - pr ** ((gamma + 1.0) / gamma))
    )
    return p.cd_t * p.a_t_m2 * g_sub * (cstar_ideal / cstar_eff)


@dataclass(frozen=True)
class ValveSchedule:
    name: str
    t_gox_open: float
    t_diesel_open: float
    t_open_ramp: float
    t_gox_close: float
    t_diesel_close: float
    t_close_ramp: float
    t_ign_delay: float = 0.015  # ignition delay after BOTH propellants present [s]
    t_end: float = 0.600


def simulate_transient(
    sched: ValveSchedule,
    p: BaselineParams,
    thermo: ThermoTable,
    dt_out: float = 0.0005,
) -> dict[str, Any]:
    """Integrate chamber pressurization, O/F excursion, diesel pooling, and shutdown ODEs.

    State vector y = [P_c (Pa), m_pool_diesel (kg), T_c (K)].
    - Before ignition (t < t_ign): cold GOX flow at T_c = 293.15 K; unburned diesel pools.
    - During burning (t >= t_ign, both flows > 0): T_c relaxes toward equilibrium T_0(O/F)
      with residence/ignition relaxation time tau_T = 5 ms.
    - After flameout (t > t_ign, either flow ceases): hot chamber gas blows down
      isentropically (dT_c/dt = ((gamma-1)/gamma) * (T_c/P_c) * dP_c/dt), eliminating
      unphysical step drops in T_c and throat mass flow spikes.
    """
    t_both = max(sched.t_gox_open, sched.t_diesel_open)
    t_ign = t_both + sched.t_ign_delay
    tau_t_s = 0.005  # thermal mixing/ignition relaxation time (~1.6 * tau_c)

    def thermo_at(t: float, mdot_f: float, mdot_o: float, t_c: float) -> tuple[float, float, float, float, bool]:
        """Return (T_eq, R_eff, gamma, cstar_eff, burning)."""
        burning = (t >= t_ign) and (mdot_f > 1e-4) and (mdot_o > 1e-4)
        if burning:
            of_inst = mdot_o / mdot_f
            t_eq, r_e, gam, cs_eq = thermo.eval(of_inst)
            # Blend gas constant and gamma smoothly with temperature progress from cold to hot
            beta = float(np.clip((t_c - T_GOX_K) / max(t_eq - T_GOX_K, 1.0), 0.0, 1.0))
            r_c = R_GOX + beta * (r_e - R_GOX)
            g_c = GAMMA_GOX + beta * (gam - GAMMA_GOX)
            eta_eff = 1.0 - beta * (1.0 - p.eta_cstar)
            cs_c = eta_eff * math.sqrt(r_c * max(t_c, T_GOX_K)) / gamma_function(g_c)
            return t_eq, r_c, g_c, cs_c, True
        # Post-flameout hot blowdown retains nominal combustion gas composition
        if t > t_ign and t_c > T_GOX_K + 5.0:
            r_c, g_c = p.r_eff_nom, p.gamma_nom
            cs_c = p.eta_cstar * math.sqrt(r_c * t_c) / gamma_function(g_c)
            return T_GOX_K, r_c, g_c, cs_c, False
        cs_cold = math.sqrt(R_GOX * T_GOX_K) / gamma_function(GAMMA_GOX)
        return T_GOX_K, R_GOX, GAMMA_GOX, cs_cold, False

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        pc = max(float(y[0]), p.p_amb_pa)
        t_c = max(float(y[2]), T_GOX_K)
        f_o = valve_fraction(t, sched.t_gox_open, sched.t_open_ramp, sched.t_gox_close, sched.t_close_ramp)
        f_f = valve_fraction(t, sched.t_diesel_open, sched.t_open_ramp, sched.t_diesel_close, sched.t_close_ramp)
        mdot_f, _ = diesel_mdot_and_pman(pc, f_f, p)
        mdot_o, _ = gox_mdot_and_pman(pc, f_o, p)
        t_eq, r_c, g_c, cs_c, burning = thermo_at(t, mdot_f, mdot_o, t_c)
        mdot_t = throat_mdot(pc, t_c, r_c, g_c, cs_c, p)

        mdot_gas_in = (mdot_f + mdot_o) if burning else mdot_o
        dpc_dt = (r_c * t_c / p.v_c_m3) * (mdot_gas_in - mdot_t)
        dm_pool_dt = mdot_f if (not burning and t < t_ign) else 0.0

        if burning:
            dtc_dt = (t_eq - t_c) / tau_t_s
        elif t > t_ign and t_c > T_GOX_K:
            # Isentropic blowdown cooling when P_c is falling, plus gentle ambient relaxation
            dtc_dt = ((g_c - 1.0) / g_c) * (t_c / pc) * min(dpc_dt, 0.0) - (t_c - T_GOX_K) / 0.150
        else:
            dtc_dt = 0.0
        return np.array([dpc_dt, dm_pool_dt, dtc_dt])

    t_eval = np.arange(0.0, sched.t_end + 1e-9, dt_out)
    sol = solve_ivp(
        rhs,
        (0.0, sched.t_end),
        np.array([p.p_amb_pa, 0.0, T_GOX_K]),
        method="RK45",
        t_eval=t_eval,
        rtol=1e-6,
        atol=1e-8,
        max_step=0.001,
    )
    if not sol.success:
        raise RuntimeError(f"ODE solver failed for {sched.name}: {sol.message}")

    t_arr = sol.t
    pc_arr = np.maximum(sol.y[0], p.p_amb_pa)
    mpool_arr = sol.y[1]
    tc_arr = np.maximum(sol.y[2], T_GOX_K)

    mdot_f_arr = np.zeros_like(t_arr)
    mdot_o_arr = np.zeros_like(t_arr)
    mdot_t_arr = np.zeros_like(t_arr)
    of_arr = np.full_like(t_arr, np.nan)
    pman_f_arr = np.zeros_like(t_arr)
    pman_o_arr = np.zeros_like(t_arr)

    for i, (ti, pci, tci) in enumerate(zip(t_arr, pc_arr, tc_arr)):
        f_o = valve_fraction(ti, sched.t_gox_open, sched.t_open_ramp, sched.t_gox_close, sched.t_close_ramp)
        f_f = valve_fraction(ti, sched.t_diesel_open, sched.t_open_ramp, sched.t_diesel_close, sched.t_close_ramp)
        mf, pmf = diesel_mdot_and_pman(pci, f_f, p)
        mo, pmo = gox_mdot_and_pman(pci, f_o, p)
        _, rc, gc, csc, _ = thermo_at(ti, mf, mo, tci)
        mt = throat_mdot(pci, tci, rc, gc, csc, p)
        mdot_f_arr[i] = mf
        mdot_o_arr[i] = mo
        mdot_t_arr[i] = mt
        pman_f_arr[i] = pmf
        pman_o_arr[i] = pmo
        if mf > 1e-4 and mo > 1e-4:
            of_arr[i] = mo / mf

    # Hard-start overpressure bound if pooled diesel + 50 ms of accumulated GOX burns at constant volume
    m_pool_max_kg = float(mpool_arr[-1])
    m_gox_delay_kg = (p.p_amb_pa * p.v_c_m3) / (R_GOX * T_GOX_K) + p.mdot_o_nom_kg_s * 0.050
    m_fuel_reactable = min(m_pool_max_kg, m_gox_delay_kg / OF_STOICH_DIESEL)
    eta_mix_hard = 0.50  # ASSUMED 50% mixing efficiency for constant-volume hard-start bound
    q_rel_j = m_fuel_reactable * eta_mix_hard * LHV_DIESEL_J_KG
    dp_hard_start_pa = (p.gamma_nom - 1.0) * q_rel_j / p.v_c_m3
    p_hard_start_bar = (p.p_amb_pa + dp_hard_start_pa) / BAR_TO_PA
    stoich_gox_needed_g = m_pool_max_kg * OF_STOICH_DIESEL * 1e3

    # Thermal impulse during any high-O/F (T_c > 1500 K) excursion
    h_g_est = 800.0
    t_wall = 300.0
    hot_mask = tc_arr > 1500.0
    q_hot_j_m2 = float(np.trapezoid(h_g_est * np.maximum(tc_arr - t_wall, 0.0) * hot_mask, t_arr))
    dt_hot_s = float(np.sum(hot_mask) * dt_out)
    if dt_hot_s > 0.0:
        q_avg = q_hot_j_m2 / dt_hot_s
        dt_wall_spike_k = 2.0 * q_avg * math.sqrt(dt_hot_s / (math.pi * 15.0 * 8000.0 * 500.0))
    else:
        dt_wall_spike_k = 0.0

    above_90 = np.where(pc_arr >= 0.90 * p.pc_nom_pa)[0]
    t_90_ms = float((t_arr[above_90[0]] - t_ign) * 1e3) if len(above_90) > 0 else float("nan")

    t_first_close = min(sched.t_gox_close, sched.t_diesel_close)
    post_close = np.where((t_arr >= t_first_close) & (pc_arr <= 1.2 * BAR_TO_PA))[0]
    t_depress_ms = float((t_arr[post_close[0]] - t_first_close) * 1e3) if len(post_close) > 0 else float("nan")

    valid_of = of_arr[np.isfinite(of_arr)]
    peak_of = float(np.max(valid_of)) if len(valid_of) > 0 else float("nan")
    peak_tc = float(np.max(tc_arr))

    return {
        "name": sched.name,
        "schedule": asdict(sched),
        "t_ign_s": t_ign,
        "summary": {
            "peak_pc_bar": float(np.max(pc_arr) / BAR_TO_PA),
            "steady_pc_bar": float(np.interp(0.5 * (t_ign + t_first_close), t_arr, pc_arr) / BAR_TO_PA),
            "t_90_from_ign_ms": t_90_ms,
            "t_depress_to_1p2bar_ms": t_depress_ms,
            "peak_of_excursion": peak_of,
            "peak_tc_k": peak_tc,
            "hot_excursion_duration_ms": dt_hot_s * 1e3,
            "wall_temp_spike_k": dt_wall_spike_k,
            "pooled_diesel_g": m_pool_max_kg * 1e3,
            "stoich_gox_needed_for_pool_g": stoich_gox_needed_g,
            "hard_start_bound_bar": p_hard_start_bar,
            "peak_diesel_surge_kg_s": float(np.max(mdot_f_arr)),
            "peak_gox_surge_kg_s": float(np.max(mdot_o_arr)),
        },
        "series": {
            "t": t_arr,
            "pc_bar": pc_arr / BAR_TO_PA,
            "mdot_f": mdot_f_arr,
            "mdot_o": mdot_o_arr,
            "mdot_t": mdot_t_arr,
            "of_ratio": of_arr,
            "tc_k": tc_arr,
            "pman_f_bar": pman_f_arr / BAR_TO_PA,
            "pman_o_bar": pman_o_arr / BAR_TO_PA,
        },
    }


def water_hammer_analysis(p: BaselineParams) -> dict[str, Any]:
    """Joukowsky & finite-closure water-hammer analysis for the MR-02 diesel feed line.

    Elastic pipe wave speed (Wylie & Streeter, anchored pipe psi = 1 - nu^2):
        a = sqrt((K / rho) / (1 + (K * D / (E * e)) * (1 - nu^2)))
    Round-trip reflection time:
        t_r = 2 * L / a
    Joukowsky instantaneous peak (t_close <= t_r):
        dP_J = rho * a * v_0
    Finite linear closure (t_close > t_r, Allievi/Michaud):
        dP = dP_J * (t_r / t_close) = 2 * rho * L * v_0 / t_close
    Ball-valve non-linear closure (last ~40% of stroke governs velocity cutoff):
        t_eff = 0.40 * t_close  ->  dP_ball = min(dP_J, dP_J * (t_r / t_eff))
    """
    psi = 1.0 - NU_SS316 ** 2
    a_m_s = math.sqrt((K_DIESEL_PA / RHO_DIESEL) / (1.0 + (K_DIESEL_PA * p.d_tube_f_id_m / (E_SS316_PA * p.e_tube_f_wall_m)) * psi))
    t_r_s = 2.0 * p.l_line_f_m / a_m_s

    area_tube = 0.25 * math.pi * p.d_tube_f_id_m ** 2
    v_nom_m_s = p.mdot_f_nom_kg_s / (RHO_DIESEL * area_tube)
    dp_joukowsky_pa = RHO_DIESEL * a_m_s * v_nom_m_s

    # Also check 1/4 in OD x 0.035 in wall tubing (0.180 in / 4.572 mm ID) for comparison
    d_qtr_id = (0.250 - 2.0 * 0.035) * IN_TO_M
    a_qtr = math.sqrt((K_DIESEL_PA / RHO_DIESEL) / (1.0 + (K_DIESEL_PA * d_qtr_id / (E_SS316_PA * p.e_tube_f_wall_m)) * psi))
    v_qtr = p.mdot_f_nom_kg_s / (RHO_DIESEL * 0.25 * math.pi * d_qtr_id ** 2)
    dp_j_qtr_pa = RHO_DIESEL * a_qtr * v_qtr

    t_close_ms_grid = [1.0, 2.0, 3.0, 5.0, 10.0, 15.0, 20.0, 30.0, 50.0, 75.0, 100.0, 150.0, 200.0]
    sweep = []
    for tc_ms in t_close_ms_grid:
        tc_s = tc_ms * 1e-3
        dp_lin_pa = dp_joukowsky_pa if tc_s <= t_r_s else dp_joukowsky_pa * (t_r_s / tc_s)
        t_eff_ball = 0.40 * tc_s
        dp_ball_pa = dp_joukowsky_pa if t_eff_ball <= t_r_s else dp_joukowsky_pa * (t_r_s / t_eff_ball)
        sweep.append({
            "t_close_ms": tc_ms,
            "dp_linear_bar": dp_lin_pa / BAR_TO_PA,
            "p_peak_linear_bar_abs": (p.p_sup_f_pa + dp_lin_pa) / BAR_TO_PA,
            "dp_ball_nonlin_bar": dp_ball_pa / BAR_TO_PA,
            "p_peak_ball_bar_abs": (p.p_sup_f_pa + dp_ball_pa) / BAR_TO_PA,
        })

    return {
        "tube_label": "3/8 in OD x 0.035 in wall (0.305 in / 7.75 mm ID), 6 ft (1.83 m)",
        "wave_speed_m_s": a_m_s,
        "reflection_time_ms": t_r_s * 1e3,
        "v_nom_m_s": v_nom_m_s,
        "dp_joukowsky_bar": dp_joukowsky_pa / BAR_TO_PA,
        "p_peak_joukowsky_bar_abs": (p.p_sup_f_pa + dp_joukowsky_pa) / BAR_TO_PA,
        "comparison_quarter_inch": {
            "tube_label": "1/4 in OD x 0.035 in wall (0.180 in / 4.57 mm ID)",
            "v_nom_m_s": v_qtr,
            "wave_speed_m_s": a_qtr,
            "dp_joukowsky_bar": dp_j_qtr_pa / BAR_TO_PA,
            "p_peak_joukowsky_bar_abs": (p.p_sup_f_pa + dp_j_qtr_pa) / BAR_TO_PA,
        },
        "sweep": sweep,
    }


def gox_bottle_blowdown(
    p: BaselineParams,
    burn_duration_s: float = 30.0,
    p_bottle_init_psig: float = 2000.0,
    v_bottle_l: float = V_K_BOTTLE_L,
) -> dict[str, Any]:
    """Isothermal vs adiabatic K-bottle GOX blowdown and Victor SR 700 regulator droop."""
    v_b = v_bottle_l * L_TO_M3
    p_b0_pa = p_bottle_init_psig * PSI_TO_PA + P_ATM_PA
    t_b0 = T_GOX_K
    # Account for Z ~ 0.935 at 2000 psig for initial O2 mass
    z0 = Z_O2_2000PSIG if p_bottle_init_psig >= 1000.0 else 0.985
    m_b0 = (p_b0_pa * v_b) / (z0 * R_GOX * t_b0)

    t_grid = np.linspace(0.0, burn_duration_s, 61)
    m_grid = m_b0 - p.mdot_o_nom_kg_s * t_grid
    frac = m_grid / m_b0

    p_iso_pa = p_b0_pa * frac
    p_ad_pa = p_b0_pa * (frac ** GAMMA_GOX)
    t_ad_k = t_b0 * (frac ** (GAMMA_GOX - 1.0))

    # Victor SR 700 regulator droop model anchored to verified feed_budget.py endpoints:
    #   2000 psig bottle -> 118.3 psig = 9.170 bar abs
    #    200 psig bottle ->  99.3 psig = 7.860 bar abs
    def reg_outlet_bar(p_bottle_psig: float) -> float:
        slope_psi_per_psi = (118.3 - 99.3) / (2000.0 - 200.0)
        p_out_psig = 99.3 + slope_psi_per_psi * (p_bottle_psig - 200.0)
        return (p_out_psig * PSI_TO_PA + P_ATM_PA) / BAR_TO_PA

    p_iso_psig = (p_iso_pa - P_ATM_PA) / PSI_TO_PA
    p_ad_psig = (p_ad_pa - P_ATM_PA) / PSI_TO_PA
    p_reg_iso_bar = np.array([reg_outlet_bar(x) for x in p_iso_psig])
    p_reg_ad_bar = np.array([reg_outlet_bar(x) for x in p_ad_psig])
    p_reg_req_bar = p.p_reg_o_pa / BAR_TO_PA

    # Minimum safe starting bottle pressure to finish a 30 s adiabatic burn at >= 200 psig
    # (200 psig still gives 7.86 bar abs vs 6.72 bar abs required -> +1.14 bar margin)
    m_burn = p.mdot_o_nom_kg_s * burn_duration_s
    p_end_min_pa = 200.0 * PSI_TO_PA + P_ATM_PA
    # Solve P_start * (1 - m_burn / m_start)^gamma = P_end_min iteratively
    p_start_pa = 400.0 * PSI_TO_PA + P_ATM_PA
    for _ in range(30):
        m_start = (p_start_pa * v_b) / (0.98 * R_GOX * t_b0)
        p_end = p_start_pa * max(1e-6, 1.0 - m_burn / m_start) ** GAMMA_GOX
        p_start_pa *= (p_end_min_pa / p_end) ** 0.5
    p_start_min_psig = (p_start_pa - P_ATM_PA) / PSI_TO_PA

    return {
        "bottle_volume_l": v_bottle_l,
        "burn_duration_s": burn_duration_s,
        "p_init_psig": p_bottle_init_psig,
        "m_o2_init_kg": m_b0,
        "m_o2_consumed_kg": m_burn,
        "mass_fraction_used": m_burn / m_b0,
        "p_end_iso_psig": float(p_iso_psig[-1]),
        "p_end_ad_psig": float(p_ad_psig[-1]),
        "t_end_ad_k": float(t_ad_k[-1]),
        "t_end_ad_c": float(t_ad_k[-1] - 273.15),
        "p_reg_start_bar_abs": float(p_reg_ad_bar[0]),
        "p_reg_end_ad_bar_abs": float(p_reg_ad_bar[-1]),
        "p_reg_req_bar_abs": p_reg_req_bar,
        "margin_end_ad_bar": float(p_reg_ad_bar[-1] - p_reg_req_bar),
        "min_start_bottle_psig_for_30s": float(p_start_min_psig),
        "series": {
            "t_s": t_grid.tolist(),
            "p_iso_psig": p_iso_psig.tolist(),
            "p_ad_psig": p_ad_psig.tolist(),
            "t_ad_k": t_ad_k.tolist(),
            "p_reg_ad_bar": p_reg_ad_bar.tolist(),
        },
    }


def n2_purge_sizing(
    p: BaselineParams,
    p_purge_bar_abs: float = 9.0,
    cd_purge: float = 0.75,
    v_man_f_cm3: float = 40.0,
    v_man_o_cm3: float = 65.0,
) -> dict[str, Any]:
    """Size N2 purge orifices (standard fractional-inch drills) and sweep duration.

    Purge pressure must exceed max(P_man_o, Pc_max + 1.5 bar) + dP_check + dP_line.
    At Pc_max = 6.0 bar: P_min = 7.5 + 0.35 + 0.50 = 8.35 bar abs (106.4 psig);
    nominal recommendation = 9.0 bar abs (115.8 psig, ~120 psig regulated N2).
    """
    p_min_bar_abs = max(p.p_man_o_nom_pa / BAR_TO_PA, 6.0 + 1.5) + p.check_crack_pa / BAR_TO_PA + 0.50
    v_c_cm3 = p.v_c_m3 * 1e6
    v_total_m3 = (v_c_cm3 + v_man_f_cm3 + v_man_o_cm3) * 1e-6

    # Choked N2 mass flux at purge supply (P_purge -> ~P_atm during post-burn sweep)
    p0_pa = (p_purge_bar_abs - p.check_crack_pa / BAR_TO_PA - 0.30) * BAR_TO_PA
    g_choked = gas_mass_flux(p0_pa, p.p_amb_pa, T_N2_K, GAMMA_N2, R_N2)
    rho_n2_atm = p.p_amb_pa / (R_N2 * T_N2_K)

    # Candidate standard fractional-inch drill sizes (single branch; 2 parallel branches feed F + O manifolds)
    drills = [
        ("1/16 in", 1.0 / 16.0),
        ("5/64 in", 5.0 / 64.0),
        ("3/32 in", 3.0 / 32.0),
        ("7/64 in", 7.0 / 64.0),
        ("1/8 in", 1.0 / 8.0),
    ]
    options = []
    for label, d_in in drills:
        d_m = d_in * IN_TO_M
        a_single = 0.25 * math.pi * d_m ** 2
        mdot_single = cd_purge * a_single * g_choked
        mdot_dual = 2.0 * mdot_single  # diesel-side + GOX-side purge branches
        q_atm_m3_s = mdot_dual / rho_n2_atm
        t_1x = v_total_m3 / q_atm_m3_s
        options.append({
            "drill_in": label,
            "d_mm": d_m * 1e3,
            "mdot_single_branch_g_s": mdot_single * 1e3,
            "mdot_dual_total_g_s": mdot_dual * 1e3,
            "t_1x_exchange_ms": t_1x * 1e3,
            "t_3x_exchange_ms": 3.0 * t_1x * 1e3,
            "t_5x_exchange_ms": 5.0 * t_1x * 1e3,
            "m_n2_for_3s_purge_g": mdot_dual * 3.0 * 1e3,
        })

    # Recommend 3/32 in (2.381 mm) per branch (dual branches): fast 5x sweep (~45 ms gas volume)
    # plus 2.5-3.0 s total post-purge to clear liquid diesel film from manifold & chamber walls
    return {
        "p_purge_min_bar_abs": p_min_bar_abs,
        "p_purge_min_psig": (p_min_bar_abs * BAR_TO_PA - P_ATM_PA) / PSI_TO_PA,
        "p_purge_rec_bar_abs": p_purge_bar_abs,
        "p_purge_rec_psig": (p_purge_bar_abs * BAR_TO_PA - P_ATM_PA) / PSI_TO_PA,
        "v_chamber_cm3": v_c_cm3,
        "v_man_diesel_cm3_assumed": v_man_f_cm3,
        "v_man_gox_cm3_assumed": v_man_o_cm3,
        "v_total_sweep_cm3": v_total_m3 * 1e6,
        "recommended_orifice_per_branch": "3/32 in (2.38 mm)",
        "recommended_pre_purge_s": 2.0,
        "recommended_post_purge_s": 3.0,
        "options": options,
    }


def build_controls_handoff(
    tau: dict[str, float],
    wh: dict[str, Any],
    bd: dict[str, Any],
    purge: dict[str, Any],
) -> dict[str, Any]:
    """Concrete Controls & Electronics handoff parameters derived from physics."""
    return {
        "startup_sequence": {
            "pre_purge_n2_s": purge["recommended_pre_purge_s"],
            "torch_igniter_lead_ms": 200,
            "gox_lead_over_diesel_ms": 75,
            "gox_lead_acceptable_range_ms": [50, 100],
            "diesel_lead_forbidden": True,
            "valve_open_ramp_target_ms": 50,
            "ignition_detection_window_ms": 150,
            "ignition_confirm_pc_bar_abs": 2.0,
        },
        "shutdown_sequence": {
            "gox_close_first_ms": 0,
            "diesel_close_lag_ms": 25,
            "n2_purge_open_lag_ms": 25,
            "post_purge_n2_s": purge["recommended_post_purge_s"],
            "min_diesel_valve_close_time_ms": 50,
            "reason_min_close_time": (
                f"At t_close = 50 ms, diesel water-hammer dP is "
                f"{next(r['dp_linear_bar'] for r in wh['sweep'] if r['t_close_ms'] == 50.0):.2f} bar (linear) / "
                f"{next(r['dp_ball_nonlin_bar'] for r in wh['sweep'] if r['t_close_ms'] == 50.0):.2f} bar (ball non-linear), "
                f"vs {wh['dp_joukowsky_bar']:.2f} bar instantaneous Joukowsky peak."
            ),
        },
        "redline_aborts": {
            "pc_high_soft_bar_abs": 6.5,
            "pc_high_hard_bar_abs": 7.0,
            "pc_low_after_ign_bar_abs": 3.5,
            "ignition_timeout_ms": 150,
            "min_injector_dp_bar": 0.60,
            "min_gox_bottle_start_psig": math.ceil(bd["min_start_bottle_psig_for_30s"] / 50.0) * 50,
            "min_n2_purge_supply_psig": math.ceil(purge["p_purge_min_psig"] / 5.0) * 5,
        },
        "daq_and_control_rates": {
            "tau_c_ms": round(tau["tau_c_isothermal_ms"], 2),
            "water_hammer_tr_ms": round(wh["reflection_time_ms"], 2),
            "min_pt_sample_rate_hz": 500,
            "recommended_pt_sample_rate_hz": 1000,
            "control_loop_rate_hz": 100,
            "abort_latency_budget_ms": 20,
        },
    }


def run_all() -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all MR-02 transient analyses and return (json_summary, plot_series)."""
    p = load_baseline()
    thermo = ThermoTable(pc_pa=p.pc_nom_pa, eta_cstar=p.eta_cstar)
    tau = characteristic_time_constants(p)

    # Compare 4 startup/shutdown schedules (all 50 ms valve ramp, 0.30 s burn segment)
    schedules = [
        ValveSchedule(
            name="gox_lead_75ms_gox_first_cut",
            t_gox_open=0.050,
            t_diesel_open=0.125,  # +75 ms GOX lead
            t_open_ramp=0.050,
            t_gox_close=0.400,    # GOX closes first (fuel-rich shutdown)
            t_diesel_close=0.425, # +25 ms diesel lag
            t_close_ramp=0.050,
            t_ign_delay=0.015,
            t_end=0.600,
        ),
        ValveSchedule(
            name="simultaneous_open_gox_first_cut",
            t_gox_open=0.050,
            t_diesel_open=0.050,
            t_open_ramp=0.050,
            t_gox_close=0.400,
            t_diesel_close=0.450,
            t_close_ramp=0.050,
            t_ign_delay=0.015,
            t_end=0.600,
        ),
        ValveSchedule(
            name="diesel_lead_75ms_hard_start_risk",
            t_gox_open=0.125,
            t_diesel_open=0.050,  # 75 ms diesel lead -> pooling!
            t_open_ramp=0.050,
            t_gox_close=0.400,
            t_diesel_close=0.450,
            t_close_ramp=0.050,
            t_ign_delay=0.015,
            t_end=0.600,
        ),
        ValveSchedule(
            name="gox_lead_75ms_diesel_first_cut",
            t_gox_open=0.050,
            t_diesel_open=0.125,
            t_open_ramp=0.050,
            t_gox_close=0.450,    # Diesel closes first -> hot O/F spike on shutdown!
            t_diesel_close=0.400,
            t_close_ramp=0.050,
            t_ign_delay=0.015,
            t_end=0.600,
        ),
    ]

    sim_results = {}
    plot_series = {}
    for sc in schedules:
        out = simulate_transient(sc, p, thermo)
        sim_results[sc.name] = {
            "schedule": out["schedule"],
            "t_ign_s": out["t_ign_s"],
            "summary": out["summary"],
        }
        plot_series[sc.name] = out["series"]

    # Also sweep diesel-lead delay from 0 to 150 ms to map pooling mass & hard-start bound
    lead_sweep = []
    for lead_ms in [0, 25, 50, 75, 100, 150]:
        sc = ValveSchedule(
            name=f"diesel_lead_{lead_ms}ms",
            t_gox_open=0.050 + lead_ms * 1e-3,
            t_diesel_open=0.050,
            t_open_ramp=0.050,
            t_gox_close=0.350,
            t_diesel_close=0.400,
            t_close_ramp=0.050,
            t_ign_delay=0.015,
            t_end=0.450,
        )
        out = simulate_transient(sc, p, thermo, dt_out=0.001)
        lead_sweep.append({
            "diesel_lead_ms": lead_ms,
            "pooled_diesel_g": out["summary"]["pooled_diesel_g"],
            "hard_start_bound_bar": out["summary"]["hard_start_bound_bar"],
        })

    wh = water_hammer_analysis(p)
    bd_2000 = gox_bottle_blowdown(p, burn_duration_s=30.0, p_bottle_init_psig=2000.0)
    bd_500 = gox_bottle_blowdown(p, burn_duration_s=30.0, p_bottle_init_psig=500.0)
    purge = n2_purge_sizing(p)
    handoff = build_controls_handoff(tau, wh, bd_2000, purge)

    summary = {
        "status": "PREDICTED (no MR-02 hot-fire validation yet)",
        "baseline": asdict(p),
        "chamber_time_constants": tau,
        "simulations": sim_results,
        "diesel_lead_pooling_sweep": lead_sweep,
        "water_hammer": wh,
        "gox_blowdown_2000psig": {k: v for k, v in bd_2000.items() if k != "series"},
        "gox_blowdown_500psig": {k: v for k, v in bd_500.items() if k != "series"},
        "n2_purge": purge,
        "controls_handoff": handoff,
    }
    return summary, plot_series


def generate_plot(summary: dict[str, Any], plot_series: dict[str, Any], out_path: Path) -> None:
    """Create 4-panel transient profile figure (Pc, mdot, O/F, water-hammer dP)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.5), dpi=160)
    rec = plot_series["gox_lead_75ms_gox_first_cut"]
    dlead = plot_series["diesel_lead_75ms_hard_start_risk"]
    dcut = plot_series["gox_lead_75ms_diesel_first_cut"]

    # Panel 1: Chamber Pressure Pc(t)
    ax = axes[0, 0]
    ax.plot(rec["t"] * 1e3, rec["pc_bar"], lw=2.0, color="#1f77b4", label="Recommended: GOX-lead 75 ms, GOX-first cut")
    ax.plot(dlead["t"] * 1e3, dlead["pc_bar"], lw=1.6, ls="--", color="#d62728", label="Diesel-lead 75 ms (pooling risk)")
    ax.axhline(5.0, color="gray", ls=":", lw=1.0, label="Nominal Pc = 5.0 bar")
    ax.axhline(6.5, color="#ff7f0e", ls="-.", lw=1.0, label="Soft redline = 6.5 bar")
    ax.set_title("Chamber Pressure $P_c(t)$ (PREDICTED)")
    ax.set_xlabel("Time [ms]")
    ax.set_ylabel("$P_c$ [bar abs]")
    ax.set_xlim(0, 600)
    ax.set_ylim(0.5, 7.2)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")

    # Panel 2: Propellant Mass Flows (Recommended Sequence)
    ax = axes[0, 1]
    ax.plot(rec["t"] * 1e3, rec["mdot_f"] * 1e3, lw=2.0, color="#8c564b", label=r"Diesel $\dot{m}_f$ [g/s]")
    ax.plot(rec["t"] * 1e3, rec["mdot_o"] * 1e3, lw=2.0, color="#2ca02c", label=r"GOX $\dot{m}_o$ [g/s]")
    ax.plot(rec["t"] * 1e3, rec["mdot_t"] * 1e3, lw=1.4, ls="--", color="#1f77b4", label=r"Throat $\dot{m}_t$ [g/s]")
    ax.axhline(78.0, color="#8c564b", ls=":", lw=0.9, alpha=0.7)
    ax.axhline(22.0, color="#2ca02c", ls=":", lw=0.9, alpha=0.7)
    ax.set_title("Propellant & Throat Mass Flows — Recommended Sequence")
    ax.set_xlabel("Time [ms]")
    ax.set_ylabel("Mass flow [g/s]")
    ax.set_xlim(0, 600)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")

    # Panel 3: O/F(t) Excursion (GOX-first cut vs Diesel-first cut)
    ax = axes[1, 0]
    ax.plot(rec["t"] * 1e3, rec["of_ratio"], lw=2.0, color="#1f77b4", label="GOX-first shutdown (safe fuel-rich tail)")
    ax.plot(dcut["t"] * 1e3, dcut["of_ratio"], lw=1.8, ls="--", color="#d62728", label="Diesel-first shutdown (hot O/F spike)")
    ax.axhline(0.282, color="gray", ls=":", lw=1.0, label="Nominal O/F = 0.282")
    ax.axhline(OF_STOICH_DIESEL, color="#d62728", ls="-.", lw=1.0, alpha=0.8, label="Stoichiometric O/F = 3.42")
    ax.set_title("Mixture Ratio $O/F(t)$ Excursion")
    ax.set_xlabel("Time [ms]")
    ax.set_ylabel("O/F [kg/kg]")
    ax.set_xlim(100, 520)
    ax.set_ylim(0.0, 4.5)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper center")

    # Panel 4: Water-Hammer dP vs Valve Closing Time
    ax = axes[1, 1]
    sw = summary["water_hammer"]["sweep"]
    tc_vals = [r["t_close_ms"] for r in sw]
    dp_lin = [r["dp_linear_bar"] for r in sw]
    dp_ball = [r["dp_ball_nonlin_bar"] for r in sw]
    ax.semilogx(tc_vals, dp_lin, "o-", lw=2.0, color="#1f77b4", label="Linear closure ($3/8$ in SS tube)")
    ax.semilogx(tc_vals, dp_ball, "s--", lw=1.8, color="#ff7f0e", label="Ball-valve effective ($t_{eff}=0.4 t_{close}$)")
    ax.axvline(summary["water_hammer"]["reflection_time_ms"], color="gray", ls=":", lw=1.2,
               label=f"Wave round-trip $t_r = {summary['water_hammer']['reflection_time_ms']:.2f}$ ms")
    ax.axvline(50.0, color="#2ca02c", ls="-.", lw=1.2, label="Min rec. $t_{close} = 50$ ms")
    ax.set_title(r"Diesel Water-Hammer $\Delta P$ vs Valve Closing Time")
    ax.set_xlabel("Valve closing time $t_{close}$ [ms]")
    ax.set_ylabel(r"Water-hammer $\Delta P$ [bar]")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")

    fig.suptitle("MR-02 Gas Generator Startup, Shutdown & Water-Hammer Transients (PREDICTED)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_path)
    plt.close(fig)


if __name__ == "__main__":
    out_dir = Path(__file__).resolve().parent
    summary, series = run_all()
    (out_dir / "results.json").write_text(json.dumps(summary, indent=2) + "\n")
    generate_plot(summary, series, out_dir / "transients_profiles.png")
    print("Wrote results.json and transients_profiles.png")
    print("tau_c:", summary["chamber_time_constants"])
    for k, v in summary["simulations"].items():
        print(f"SIM {k}:", v["summary"])
    print("WATER HAMMER:", {k: v for k, v in summary["water_hammer"].items() if k != "sweep"})
    print("BLOWDOWN 2000:", summary["gox_blowdown_2000psig"])
    print("BLOWDOWN 500:", summary["gox_blowdown_500psig"])
    print("PURGE:", {k: v for k, v in summary["n2_purge"].items() if k != "options"})
    print("PURGE OPTIONS:", summary["n2_purge"]["options"])
