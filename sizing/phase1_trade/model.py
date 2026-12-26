"""MR-02 Phase 1 exit trade: open unchoked exit vs bolt-on flat choke plates.

Couples exit gas dynamics (isentropic orifice / open pipe, adiabatic Fanno pipe),
injector hydraulics (diesel like-doublets, GOX orifices), chamber residence and
diesel droplet evaporation, spark-torch igniter, 15/16 in turbulence ring, and
chamber fill / hard-start bounds.

Derivations: D_phase1_trade.md. All outputs PREDICTED (no MR-02 hot-fire data).
Hole, plate and pipe sizes are standard fractional inches with mm in parentheses.
"""
from __future__ import annotations

import functools
import json
import math
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
WORK = HERE.parents[1]
if str(WORK) not in sys.path:
    sys.path.insert(0, str(WORK))

from sizing.chamber.chamber import diesel_droplet_evap_time_s  # noqa: E402
from sizing.feed.feed_budget import (  # noqa: E402
    GAMMA_GOX,
    R_GOX,
    RHO_DIESEL,
    T_GOX_K,
    solve_diesel_orifice,
    solve_gox_orifice,
)
from sizing.igniter import model as ign  # noqa: E402
from sizing.thermo import equilibrium_state, gamma_function  # noqa: E402
from sizing.turbulence_gen import model as tg  # noqa: E402

IN = 0.0254
P_AMB = 101325.0

# Baseline operating point (DESIGN_POINT.md, b40e1d7 downsize)
MDOT = 0.100            # kg/s
MDOT_F = 0.0780         # kg/s diesel
MDOT_O = 0.0220         # kg/s GOX
OF = MDOT_O / MDOT_F    # 0.28205

# Chamber: 18 in NPS 1-1/4 Sch 80S (chamber recommendation, D_chamber.md section 5)
BORE_SCH80S_IN = 1.278
L_CHAMBER_M = 18.0 * IN
ROUGHNESS_M = 4.6e-5    # m, ASSUMED commercial-steel roughness as in hardware/calc/p1b/open_exit_b.py

# Injector panel c (D_feed.md)
N_DIESEL = 4
D_DIESEL_M = (1.0 / 16.0) * IN
CD_DIESEL = 0.738
N_GOX = 2
D_GOX_M = (5.0 / 32.0) * IN
CD_GOX = 0.75
SIGMA_DIESEL = 0.0279   # N/m, turbulence_gen/model.py

# Exit discharge coefficients (task MSE-14): sharp flat plate vs contoured insert
CD_FLAT_PLATE = 0.85
CD_CONTOURED = 0.97
CD_SHARP_THIN = 0.61    # sharp thin-edged orifice, high Re (vena contracta Cc ~ 0.61); sensitivity only
CD_OPEN_PIPE = 1.00     # square-cut pipe end, exit plane = full bore (no contraction downstream)

# Igniter design (igniter/results.json design)
IGN_PC_PA = 6.508974543936372e5
IGN_MDOT = 1.4237451429594274e-3
IGN_GAMMA = 1.305563710702805
IGN_T0_K = 1761.2618196662127
IGN_THROAT_M = (5.0 / 64.0) * IN
IGN_CD_THROAT = 0.97
IGN_P_PROPANE_PA = 8.0e5   # igniter propane feed, igniter/results.json design

# Hard-start bound constants (transients/model.py)
LHV_DIESEL = 43.2e6
OF_STOICH = 3.42
ETA_MIX_HARD = 0.50
POOL_GOX_LEAD_KG = 0.39e-3     # transients/D_transients.md, GOX-lead 75 ms
POOL_DIESEL_LEAD_KG = 10.34e-3  # transients/D_transients.md, diesel-lead 75 ms
IGN_TIMEOUT_PC_PA = 2.0e5       # transients controls handoff: ignition confirm Pc >= 2.0 bar

# Drop-size brackets (injector/FINAL.md panel c, Pc 5 bar)
D_SP8089_DOUBLET_UM = 616.0
D_LEFEBVRE_SMD_UM = 5.9

EXITS = [
    # label, diameter in, kind
    ("5/8 in (15.875 mm) plate", 5.0 / 8.0, "plate"),
    ("3/4 in (19.050 mm) plate", 3.0 / 4.0, "plate"),
    ("7/8 in (22.225 mm) plate", 7.0 / 8.0, "plate"),
    ("1 in (25.400 mm) plate", 1.0, "plate"),
    ("1-1/4 in (31.750 mm) open", 1.25, "open"),
    ("1.278 in (32.461 mm) Sch 80S open", BORE_SCH80S_IN, "open"),
]


def area(d_m: float) -> float:
    return 0.25 * math.pi * d_m * d_m


def critical_ratio(gamma: float) -> float:
    """Static/stagnation pressure ratio at M = 1: (2/(gamma+1))^(gamma/(gamma-1))."""
    return (2.0 / (gamma + 1.0)) ** (gamma / (gamma - 1.0))


@dataclass(frozen=True)
class Gas:
    pc_pa: float
    t0_k: float
    gamma: float
    r_eff: float
    cstar_fr: float
    eta: float
    mu: float

    @property
    def cstar_eff(self) -> float:
        return self.eta * self.cstar_fr

    @property
    def rt0_eff(self) -> float:
        """Effective R*T0 giving c*_eff with gamma unchanged: sqrt(R T0)_eff = eta sqrt(R T0)."""
        return (self.eta ** 2) * self.r_eff * self.t0_k


@dataclass(frozen=True)
class EqProps:
    t0_k: float
    gamma_fr: float
    r_eff_j_kgk: float
    cstar_fr_m_s: float
    mu_gas_pa_s: float
    k_gas_w_mk: float
    pr_gas: float
    cp_gas_j_kgk: float
    rho_mix_kg_m3: float


_TABLE_PC = None
_TABLE = None


def _build_table() -> None:
    """Tabulate Cantera equilibrium vs Pc (0.95 to 8 bar) once; interpolate afterwards.

    Equilibrium properties vary smoothly with Pc (T0 965 to 1060 K over 1 to 6 bar), so a
    cubic interpolation on a 0.1 bar grid is far below the model uncertainty.
    """
    global _TABLE_PC, _TABLE
    import numpy as np
    pcs = np.arange(0.95e5, 8.0e5 + 1.0, 0.10e5)
    rows = [equilibrium_state(float(p), OF) for p in pcs]
    _TABLE_PC = pcs
    _TABLE = {k: np.array([getattr(r, k) for r in rows]) for k in EqProps.__dataclass_fields__}


@functools.lru_cache(maxsize=None)
def _eq(pc_pa: float) -> EqProps:
    """Equilibrium properties at pc_pa. Exact Cantera outside the table range."""
    global _TABLE
    if pc_pa < 0.95e5 or pc_pa > 8.0e5:
        g = equilibrium_state(pc_pa, OF)
        return EqProps(**{k: getattr(g, k) for k in EqProps.__dataclass_fields__})
    if _TABLE is None:
        _build_table()
    from scipy.interpolate import CubicSpline
    vals = {k: float(CubicSpline(_TABLE_PC, v)(pc_pa)) for k, v in _TABLE.items()}
    return EqProps(**vals)


def gas_at(pc_pa: float, eta: float) -> Gas:
    g = _eq(round(pc_pa, 1))
    return Gas(pc_pa, g.t0_k, g.gamma_fr, g.r_eff_j_kgk, g.cstar_fr_m_s, eta, g.mu_gas_pa_s)


def isentropic_flux(p0: float, pe: float, gas: Gas) -> float:
    """Ideal isentropic mass flux [kg/m2/s] from stagnation p0 to exit static pe (subsonic branch)."""
    if pe >= p0:
        return 0.0
    g = gas.gamma
    r = max(pe / p0, critical_ratio(g))
    return p0 * math.sqrt(2.0 * g / ((g - 1.0) * gas.rt0_eff) * (r ** (2.0 / g) - r ** ((g + 1.0) / g)))


def mach_from_pressure_ratio(p_static: float, p0: float, gamma: float) -> float:
    x = (p0 / p_static) ** ((gamma - 1.0) / gamma) - 1.0
    return math.sqrt(max(2.0 / (gamma - 1.0) * x, 0.0))


def static_over_stag(m: float, gamma: float) -> float:
    return (1.0 + 0.5 * (gamma - 1.0) * m * m) ** (-gamma / (gamma - 1.0))


def subsonic_mach_area_ratio(ar: float, gamma: float) -> float:
    if ar <= 1.0:
        return 1.0
    gp1, gm1 = gamma + 1.0, gamma - 1.0
    ex = gp1 / (2.0 * gm1)
    f = lambda m: (1.0 / m) * ((2.0 / gp1) * (1.0 + 0.5 * gm1 * m * m)) ** ex - ar
    return brentq(f, 1e-7, 1.0 - 1e-12, xtol=1e-12)


# ---------------------------------------------------------------------------
# Exit solve
# ---------------------------------------------------------------------------
@dataclass
class ExitState:
    label: str
    d_exit_in: float
    kind: str
    eta_cstar: float
    cd_exit: float
    mdot_kg_s: float
    choked: bool
    pc0_pa: float          # chamber stagnation pressure upstream of exit (injector end, frictionless)
    pc_static_pa: float    # chamber static pressure at injector end (frictionless)
    p_exit_static_pa: float
    m_exit: float
    m_chamber: float
    u_chamber_m_s: float
    rho_chamber_kg_m3: float
    t0_k: float
    gamma: float
    cstar_eff_m_s: float
    g_exit_kg_m2s: float
    g_sonic_amb_kg_m2s: float


def _solve_exit_frictionless(d_exit_in: float, kind: str, eta: float, cd: float, mdot: float,
                             bore_in: float) -> ExitState:
    a_e = area(d_exit_in * IN)
    a_c = area(bore_in * IN)
    g_req = mdot / (cd * a_e)
    pc = 3.0e5
    for _ in range(60):
        gas = gas_at(pc, eta)
        # unchoked trial: exit static = ambient
        f = lambda p0: cd * a_e * isentropic_flux(p0, P_AMB, gas) - mdot
        if f(P_AMB * 1.0000001) >= 0.0:
            p0 = P_AMB
        else:
            hi = max(2.0 * P_AMB, 2.0 * mdot * gas.cstar_eff / (cd * a_e))
            while f(hi) < 0.0:
                hi *= 1.5
            p0 = brentq(f, P_AMB * 1.0000001, hi, xtol=1e-4)
        rc = critical_ratio(gas.gamma)
        if P_AMB / p0 <= rc:
            choked = True
            p0 = mdot * gas.cstar_eff / (cd * a_e)
        else:
            choked = False
        if abs(p0 - pc) / pc < 1e-9:
            pc = p0
            break
        pc = 0.5 * (pc + p0)
    gas = gas_at(pc, eta)
    if choked:
        m_exit = 1.0
        p_exit = pc * critical_ratio(gas.gamma)
        a_star_eff = cd * a_e
    else:
        m_exit = mach_from_pressure_ratio(P_AMB, pc, gas.gamma)
        p_exit = P_AMB
        # effective exit area for the chamber area-Mach relation: Cd*A_e * (A/A*)(M_exit)
        gp1, gm1 = gas.gamma + 1.0, gas.gamma - 1.0
        a_over_astar = (1.0 / m_exit) * ((2.0 / gp1) * (1.0 + 0.5 * gm1 * m_exit ** 2)) ** (gp1 / (2.0 * gm1))
        a_star_eff = cd * a_e / a_over_astar
    if kind == "open":
        m_c = m_exit
    else:
        m_c = subsonic_mach_area_ratio(a_c / a_star_eff, gas.gamma)
    p_static = pc * static_over_stag(m_c, gas.gamma)
    t_static = gas.t0_k / (1.0 + 0.5 * (gas.gamma - 1.0) * m_c * m_c)
    rho_static = p_static / (gas.r_eff * t_static)
    u_c = m_c * math.sqrt(gas.gamma * gas.r_eff * t_static)
    t_star = gas.t0_k * 2.0 / (gas.gamma + 1.0)
    g_sonic_amb = P_AMB / (gas.r_eff * t_star) * math.sqrt(gas.gamma * gas.r_eff * t_star) / gas.eta
    return ExitState(
        label="", d_exit_in=d_exit_in, kind=kind, eta_cstar=eta, cd_exit=cd, mdot_kg_s=mdot,
        choked=choked, pc0_pa=pc, pc_static_pa=p_static, p_exit_static_pa=p_exit, m_exit=m_exit,
        m_chamber=m_c, u_chamber_m_s=u_c, rho_chamber_kg_m3=rho_static, t0_k=gas.t0_k,
        gamma=gas.gamma, cstar_eff_m_s=gas.cstar_eff, g_exit_kg_m2s=mdot / a_e,
        g_sonic_amb_kg_m2s=g_sonic_amb,
    )


def solve_exit(label: str, d_exit_in: float, kind: str, eta: float = 0.90, cd: float | None = None,
               mdot: float = MDOT, bore_in: float = BORE_SCH80S_IN) -> ExitState:
    if cd is None:
        cd = CD_OPEN_PIPE if kind == "open" else CD_FLAT_PLATE
    if kind == "open":
        d_exit_in = bore_in if d_exit_in is None else d_exit_in
    st = _solve_exit_frictionless(d_exit_in, kind, eta, cd, mdot, bore_in)
    st.label = label
    return st


# ---------------------------------------------------------------------------
# Fanno (adiabatic, constant area, friction) open pipe
# ---------------------------------------------------------------------------
def fanno_param(m: float, gamma: float) -> float:
    return (1.0 - m * m) / (gamma * m * m) + (gamma + 1.0) / (2.0 * gamma) * math.log(
        (gamma + 1.0) * m * m / (2.0 + (gamma - 1.0) * m * m))


def fanno_static(m: float, g_flux: float, gas: Gas) -> float:
    g = gas.gamma
    p0 = g_flux * math.sqrt(gas.rt0_eff) / (math.sqrt(g) * m) * (1.0 + 0.5 * (g - 1.0) * m * m) ** (
        (g + 1.0) / (2.0 * (g - 1.0)))
    return p0 * static_over_stag(m, g)


def fanno_stag(m: float, g_flux: float, gas: Gas) -> float:
    return fanno_static(m, g_flux, gas) / static_over_stag(m, gas.gamma)


def haaland(re: float, rel_rough: float) -> float:
    return (-1.8 * math.log10((rel_rough / 3.7) ** 1.11 + 6.9 / re)) ** -2


def solve_fanno_open(bore_in: float = BORE_SCH80S_IN, length_m: float = L_CHAMBER_M, eta: float = 0.90,
                     mdot: float = MDOT, roughness_m: float = ROUGHNESS_M) -> dict:
    d = bore_in * IN
    a = area(d)
    g_flux = mdot / a
    pc_ref = 1.2e5
    for _ in range(40):
        gas = gas_at(pc_ref, eta)
        re = g_flux * d / gas.mu
        f = haaland(re, roughness_m / d)
        fld = f * length_m / d
        gam = gas.gamma
        m1_max = brentq(lambda m: fanno_param(m, gam) - fld, 1e-4, 1.0 - 1e-12)

        def m2_of(m1: float) -> float:
            tgt = fanno_param(m1, gam) - fld
            if tgt <= 1e-12:
                return 1.0
            return brentq(lambda m: fanno_param(m, gam) - tgt, m1, 1.0 - 1e-13)

        choked = fanno_static(1.0, g_flux, gas) >= P_AMB
        if choked:
            m1, m2 = m1_max, 1.0
        else:
            # near onset the unchoked bracket can vanish by round-off; then the exit is sonic
            try:
                m1 = brentq(lambda m: fanno_static(m2_of(m), g_flux, gas) - P_AMB, 1e-4, m1_max * (1 - 1e-9))
                m2 = m2_of(m1)
            except ValueError:
                choked = True
                m1, m2 = m1_max, 1.0
        p1 = fanno_static(m1, g_flux, gas)
        if abs(p1 - pc_ref) / pc_ref < 1e-9:
            break
        pc_ref = p1
    p01 = fanno_stag(m1, g_flux, gas)
    p2 = fanno_static(m2, g_flux, gas)
    t1 = gas.t0_k / (1.0 + 0.5 * (gam - 1.0) * m1 * m1)
    t2 = gas.t0_k / (1.0 + 0.5 * (gam - 1.0) * m2 * m2)
    rho1 = p1 / (gas.r_eff * t1)
    rho2 = p2 / (gas.r_eff * t2)
    tau = a * length_m * 0.5 * (rho1 + rho2) / mdot
    return dict(
        bore_in=bore_in, length_m=length_m, eta_cstar=eta, mdot_kg_s=mdot, re=re, f_darcy=f,
        f_l_over_d=fld, choked=bool(choked), m_inlet=m1, m_exit=m2,
        p_face_static_pa=p1, p_face_stag_pa=p01, p_exit_static_pa=p2,
        rho_face_kg_m3=rho1, rho_exit_kg_m3=rho2, tau_res_s=tau, t0_k=gas.t0_k, gamma=gam,
    )


# ---------------------------------------------------------------------------
# Injector coupling
# ---------------------------------------------------------------------------
def injector_coupling(p_back_pa: float, mdot_f: float = MDOT_F, mdot_o: float = MDOT_O) -> dict:
    d = solve_diesel_orifice(mdot_f=mdot_f, n_holes=N_DIESEL, d_hole_m=D_DIESEL_M, cd_f=CD_DIESEL,
                             pc_pa=p_back_pa, rho_f=RHO_DIESEL)
    o = solve_gox_orifice(mdot_o=mdot_o, n_holes=N_GOX, d_hole_m=D_GOX_M, cd_o=CD_GOX, pc_pa=p_back_pa)
    u_f = d["u_vc_m_s"]
    rho_g = o["rho_exit_kg_m3"]
    u_g = o["u_exit_m_s"]
    j = (rho_g * u_g ** 2) / (RHO_DIESEL * u_f ** 2)
    # underexpanded choked jet: add pressure thrust (Pe - Pc) per unit exit area
    pe = o["p0_pa"] * critical_ratio(GAMMA_GOX) if o["choked"] else p_back_pa
    j_pt = (rho_g * u_g ** 2 + max(pe - p_back_pa, 0.0)) / (RHO_DIESEL * u_f ** 2)
    vr = u_g / u_f
    we_g = rho_g * (u_g - u_f) ** 2 * D_DIESEL_M / SIGMA_DIESEL
    return dict(
        p_back_pa=p_back_pa,
        diesel_dp_pa=d["dp_pa"], diesel_manifold_pa=d["p_man_pa"], diesel_stiffness=d["dp_pa"] / p_back_pa,
        diesel_u_vc_m_s=u_f,
        gox_p0_pa=o["p0_pa"], gox_dp_pa=o["dp_pa"], gox_stiffness=o["dp_pa"] / p_back_pa,
        gox_choked=bool(o["choked"]), gox_mach=o["mach"], gox_u_exit_m_s=u_g, gox_rho_exit=rho_g,
        J=j, J_pressure_thrust=j_pt, VR=vr, We_g=we_g,
    )


def gox_choke_threshold_pa() -> float:
    """Chamber back pressure at which the 2 x 5/32 in GOX orifices reach M = 1 at fixed 0.0220 kg/s."""
    rc = critical_ratio(GAMMA_GOX)
    f = lambda pb: (lambda o: pb / o["p0_pa"] - rc)(solve_gox_orifice(pc_pa=pb))
    return brentq(f, 0.5e5, 8.0e5, xtol=1.0)


# ---------------------------------------------------------------------------
# Residence, L*, evaporation
# ---------------------------------------------------------------------------
def residence(st: ExitState, bore_in: float = BORE_SCH80S_IN, length_m: float = L_CHAMBER_M) -> dict:
    a_c = area(bore_in * IN)
    v_c = a_c * length_m
    gas = gas_at(st.pc0_pa, st.eta_cstar)
    # exit-plane density
    if st.kind == "open":
        t_e = gas.t0_k / (1.0 + 0.5 * (gas.gamma - 1.0) * st.m_exit ** 2)
        rho_e = st.p_exit_static_pa / (gas.r_eff * t_e)
        rho_mean = 0.5 * (st.rho_chamber_kg_m3 + rho_e)
    else:
        rho_mean = st.rho_chamber_kg_m3
    tau = rho_mean * v_c / st.mdot_kg_s
    a_e = area(st.d_exit_in * IN)
    return dict(v_c_m3=v_c, lstar_m=v_c / a_e, tau_res_s=tau, rho_mean_kg_m3=rho_mean,
                m_chamber=st.m_chamber, u_chamber_m_s=st.u_chamber_m_s)


def evaporation(pc_pa: float, tau_res_s: float) -> dict:
    g = _eq(round(pc_pa, 1))
    out = {}
    for d_um in (50.0, 100.0, D_SP8089_DOUBLET_UM, D_LEFEBVRE_SMD_UM):
        t, k, b = diesel_droplet_evap_time_s(d_um * 1e-6, g)
        out[f"{d_um:g}um"] = dict(t_evap_s=t, k_evap_m2_s=k, tau_over_tevap=tau_res_s / t)
    t100, k100, _ = diesel_droplet_evap_time_s(100e-6, g)
    d_max = math.sqrt(k100 * tau_res_s)  # K depends weakly on d through Re_d; evaluated at 100 um
    out["d_fully_evaporated_um"] = d_max * 1e6
    out["B_T"] = b
    return out


# ---------------------------------------------------------------------------
# Igniter coupling
# ---------------------------------------------------------------------------
def igniter_coupling(p_back_pa: float, diesel_jet_momentum_n: float) -> dict:
    try:
        r = ign.solve_with_back_pressure(
            "propane", area((1.0 / 32.0) * IN), area((1.0 / 32.0) * IN), area(IGN_THROAT_M),
            IGN_P_PROPANE_PA, 125.0 * 6894.757293168 + P_AMB, p_back_pa)
    except ValueError:
        r = None
    if r is None or r.get("reverse_or_zero"):
        # main-chamber back pressure at or above the torch propane feed: no forward torch flow
        return dict(pc_ign_pa=None, of_ign=None, mdot_ign_kg_s=0.0, throat_choked=False,
                    pc_ign_over_pc=None, exit_mach=None, exit_u_m_s=None, plume_thrust_n=0.0,
                    plume_over_diesel_jets=0.0, reverse_or_zero=True)
    pc = r["pc_pa"]
    gam = r.get("gamma_fr", IGN_GAMMA)
    st = ign.torch_state("propane", pc, r["of_ratio"])
    gam = st.gamma_fr
    a_t = IGN_CD_THROAT * area(IGN_THROAT_M)
    mdot = r["mdot_total"]
    if r["throat_choked"]:
        m_e = 1.0
        pe = pc * critical_ratio(gam)
    else:
        pe = p_back_pa
        m_e = mach_from_pressure_ratio(pe, pc, gam)
    te = st.t0_k / (1.0 + 0.5 * (gam - 1.0) * m_e * m_e)
    ue = m_e * math.sqrt(gam * st.r_eff * te)
    thrust = mdot * ue + (pe - p_back_pa) * a_t
    return dict(
        pc_ign_pa=pc, of_ign=r["of_ratio"], mdot_ign_kg_s=mdot, throat_choked=bool(r["throat_choked"]),
        pc_ign_over_pc=pc / p_back_pa, exit_mach=m_e, exit_u_m_s=ue, plume_thrust_n=thrust,
        plume_over_diesel_jets=thrust / diesel_jet_momentum_n,
    )


# ---------------------------------------------------------------------------
# Turbulence ring R2: central 15/16 in (23.812 mm) in 3/16 in (4.762 mm) plate
# ---------------------------------------------------------------------------
R2_HOLE_IN = 15.0 / 16.0
R2_T_IN = 3.0 / 16.0


def ring_coupling(p_static_pa: float, rho_static: float, u_c: float, a_sound: float,
                  bore_in: float = BORE_SCH80S_IN) -> dict:
    # turbulence_gen beta is the AREA ratio (d_h/D)^2 (R2 in 1.25 in bore: beta 0.5625, K 1.465)
    beta = (R2_HOLE_IN / bore_in) ** 2
    k = tg.k_plate(beta, R2_T_IN / R2_HOLE_IN)
    q = 0.5 * rho_static * u_c * u_c
    dp = k * q
    u_hole = u_c / beta
    m_hole = u_hole / a_sound
    return dict(beta_area_ratio=beta, K=k, q_pa=q, dp_pa=dp,
                dp_over_pc=dp / p_static_pa, m_hole=m_hole,
                incompressible_valid=bool(m_hole < 0.3))


# ---------------------------------------------------------------------------
# Transients
# ---------------------------------------------------------------------------
def chamber_fill_time(st: ExitState, bore_in: float = BORE_SCH80S_IN, length_m: float = L_CHAMBER_M) -> dict:
    """Isothermal chamber fill time constant tau_c = (V/(R T0)) / (d mdot_out / d p0)."""
    v_c = area(bore_in * IN) * length_m
    gas = gas_at(st.pc0_pa, st.eta_cstar)
    a_e = area(st.d_exit_in * IN)

    def mdot_out(p0: float) -> float:
        gg = gas_at(p0, st.eta_cstar)
        if P_AMB / p0 <= critical_ratio(gg.gamma):
            return st.cd_exit * a_e * p0 / gg.cstar_eff
        return st.cd_exit * a_e * isentropic_flux(p0, P_AMB, gg)

    h = 1e-4 * st.pc0_pa
    dmdot_dp = (mdot_out(st.pc0_pa + h) - mdot_out(st.pc0_pa - h)) / (2.0 * h)
    tau = (v_c / gas.rt0_eff) / dmdot_dp
    return dict(tau_c_s=tau, dmdot_dp_kg_s_pa=dmdot_dp, t_90_s=-math.log(0.1) * tau)


def hard_start_bound(gamma: float, bore_in: float = BORE_SCH80S_IN, length_m: float = L_CHAMBER_M) -> dict:
    """Constant-volume burn bound: dP = (gamma-1) eta_mix m_react LHV / V_c (transients D_transients eq)."""
    v_c = area(bore_in * IN) * length_m
    # GOX available during a 50 ms ignition delay at 0.0220 kg/s (transients convention)
    m_o2_delay = 0.0220 * 0.050
    out = {}
    for name, pool in (("gox_lead_75ms", POOL_GOX_LEAD_KG), ("diesel_lead_75ms", POOL_DIESEL_LEAD_KG)):
        m_react = min(pool, m_o2_delay / OF_STOICH)
        dp = (gamma - 1.0) * ETA_MIX_HARD * m_react * LHV_DIESEL / v_c
        out[name] = dict(pool_kg=pool, m_react_kg=m_react, dp_pa=dp)
    return out


# ---------------------------------------------------------------------------
# Throttled open exit
# ---------------------------------------------------------------------------
def throttled_open_mdot(target_pa: float, which: str = "static", model: str = "fanno",
                        bore_in: float = BORE_SCH80S_IN, eta: float = 0.90) -> float:
    def val(md: float) -> float:
        if model == "fanno":
            r = solve_fanno_open(bore_in=bore_in, eta=eta, mdot=md)
            return r["p_face_static_pa"] if which == "static" else r["p_face_stag_pa"]
        st = solve_exit("open", bore_in, "open", eta=eta, mdot=md, bore_in=bore_in)
        return st.pc_static_pa if which == "static" else st.pc0_pa
    return brentq(lambda md: val(md) - target_pa, 1e-4, 0.5, xtol=1e-8)

# ---------------------------------------------------------------------------
# Ring as a compressible restriction (needed when hole Mach > 0.3)
# ---------------------------------------------------------------------------
RING_CD_BRACKET = (0.61, 0.80)  # hardware/chamber-spec.md Q3: sharp thin edge .. thick/rounded edge (ASSUMED bracket)


def ring_compressible(p_down_static_pa: float, mdot: float, cd_ring: float, eta: float,
                      bore_in: float = BORE_SCH80S_IN) -> dict:
    """Upstream stagnation pressure for the R2 ring passing mdot into downstream static p_down.

    Treats the ring hole as an orifice of discharge coefficient cd_ring (includes contraction).
    Unchoked: mdot = Cd A_h G_isen(P_up, p_down).  Choked: P_up = mdot c*_eff / (Cd A_h).
    """
    a_h = area(R2_HOLE_IN * IN)
    pup = max(p_down_static_pa * 1.2, 1.2e5)
    for _ in range(60):
        gas = gas_at(pup, eta)
        f = lambda p0: cd_ring * a_h * isentropic_flux(p0, p_down_static_pa, gas) - mdot
        hi = max(2.0 * p_down_static_pa, 2.0 * mdot * gas.cstar_eff / (cd_ring * a_h))
        while f(hi) < 0.0:
            hi *= 1.5
        p_new = brentq(f, p_down_static_pa * 1.0000001, hi, xtol=1e-3)
        choked = p_down_static_pa / p_new <= critical_ratio(gas.gamma)
        if choked:
            p_new = mdot * gas.cstar_eff / (cd_ring * a_h)
        if abs(p_new - pup) / pup < 1e-9:
            pup = p_new
            break
        pup = 0.5 * (pup + p_new)
    gas = gas_at(pup, eta)
    choked = p_down_static_pa / pup <= critical_ratio(gas.gamma)
    return dict(cd_ring=cd_ring, p_up_pa=pup, p_down_pa=p_down_static_pa, choked=bool(choked),
                dp_pa=pup - p_down_static_pa, dp_over_pup=(pup - p_down_static_pa) / pup,
                pressure_ratio=pup / p_down_static_pa)

# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------
def _py(x):
    if isinstance(x, dict):
        return {k: _py(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_py(v) for v in x]
    if hasattr(x, "item"):
        return x.item()
    return x


def evaluate_case(label: str, d_in: float, kind: str, eta: float, cd: float) -> dict:
    bore = d_in if kind == "open" else BORE_SCH80S_IN
    st = solve_exit(label, d_in, kind, eta, cd, bore_in=bore)
    res = residence(st, bore_in=bore)
    fanno = None
    if kind == "open":
        fanno = solve_fanno_open(bore_in=bore, eta=eta)
        p_face = fanno["p_face_static_pa"]
        rho_face = fanno["rho_face_kg_m3"]
        tau = fanno["tau_res_s"]
        u_face = MDOT / (rho_face * area(bore * IN))
    else:
        p_face = st.pc_static_pa
        rho_face = st.rho_chamber_kg_m3
        tau = res["tau_res_s"]
        u_face = st.u_chamber_m_s
    gas = gas_at(st.pc0_pa, eta)
    a_sound = math.sqrt(gas.gamma * gas.r_eff * gas.t0_k)

    # turbulence ring R2 upstream of the injector-face station
    ring_inc = ring_coupling(p_face, rho_face, u_face, a_sound, bore)
    ring_comp = {f"cd_{cd_r:.2f}": ring_compressible(p_face, MDOT, cd_r, eta, bore) for cd_r in RING_CD_BRACKET}
    # injector back pressure with the ring installed: incompressible sum if hole Mach < 0.3, else compressible
    if ring_inc["incompressible_valid"]:
        p_inj = p_face + ring_inc["dp_pa"]
        ring_sets_pc = False
    else:
        p_inj = ring_comp["cd_0.80"]["p_up_pa"]
        ring_sets_pc = any(v["choked"] for v in ring_comp.values())

    inj_bare = injector_coupling(p_face)
    inj_ring = injector_coupling(p_inj)
    diesel_mom = MDOT_F * inj_ring["diesel_u_vc_m_s"]
    ign_bare = igniter_coupling(p_face, MDOT_F * inj_bare["diesel_u_vc_m_s"])
    ign_ring = igniter_coupling(p_inj, diesel_mom)
    # residence with the R2 ring installed at z = 3 in (76.2 mm), ASSUMED position (D_chamber.md section 5)
    z_ring = 3.0 * IN
    a_b = area(bore * IN)
    if kind == "open":
        rho_down = 0.5 * (fanno["rho_face_kg_m3"] + fanno["rho_exit_kg_m3"])
    else:
        rho_down = rho_face
    rho_up = p_inj / (gas.r_eff * gas.t0_k)
    tau_ring = a_b * (rho_up * z_ring + rho_down * (L_CHAMBER_M - z_ring)) / MDOT
    evap = evaporation(p_inj, tau)
    fill = chamber_fill_time(st, bore_in=bore)
    hs = hard_start_bound(gas.gamma, bore_in=bore)
    # GOX inventory in the chamber before ignition (cold GOX, 293.15 K) + 50 ms of GOX flow
    v_c = area(bore * IN) * L_CHAMBER_M
    for key, p_init in (("bare", p_face),):
        m_o2 = p_init * v_c / (R_GOX * T_GOX_K) + MDOT_O * 0.050
        for nm, pool in (("gox_lead_75ms", POOL_GOX_LEAD_KG), ("diesel_lead_75ms", POOL_DIESEL_LEAD_KG)):
            m_react = min(pool, m_o2 / OF_STOICH)
            dp = (gas.gamma - 1.0) * ETA_MIX_HARD * m_react * LHV_DIESEL / v_c
            hs[nm] = dict(pool_kg=pool, m_o2_avail_kg=m_o2, m_react_kg=m_react, dp_pa=dp,
                          p_peak_bound_pa=p_init + dp)
    return _py(dict(
        label=label, d_exit_in=d_in, d_exit_mm=d_in * 25.4, kind=kind, bore_in=bore,
        eta_cstar=eta, cd_exit=cd,
        exit=asdict(st), fanno=fanno,
        p_face_static_pa=p_face, residence=dict(res, tau_res_s=tau),
        ring_incompressible=ring_inc, ring_compressible=ring_comp,
        p_injector_with_ring_pa=p_inj, ring_sets_pc=ring_sets_pc,
        injector_bare=inj_bare, injector_with_ring=inj_ring,
        igniter_bare=ign_bare, igniter_with_ring=ign_ring,
        evaporation=evap, tau_res_with_ring_s=tau_ring, ring_position_m=z_ring, fill=fill, hard_start=hs,
        ignition_confirm_reachable_bare=bool(p_face >= IGN_TIMEOUT_PC_PA),
        ignition_confirm_reachable_with_ring=bool(p_inj >= IGN_TIMEOUT_PC_PA),
    ))


def run() -> dict:
    cases = []
    for label, d_in, kind in EXITS:
        combos = [(0.90, CD_OPEN_PIPE), (1.00, CD_OPEN_PIPE)] if kind == "open" else [
            (0.90, CD_FLAT_PLATE), (0.90, CD_CONTOURED), (1.00, CD_FLAT_PLATE), (1.00, CD_CONTOURED),
            (0.90, CD_SHARP_THIN)]
        for eta, cd in combos:
            cases.append(evaluate_case(label, d_in, kind, eta, cd))
    throttled = []
    for bore in (BORE_SCH80S_IN, 1.25):
        for tgt in (1.05e5, 1.10e5):
            for eta in (0.90, 1.00):
                md = throttled_open_mdot(tgt, "static", "fanno", bore_in=bore, eta=eta)
                f = solve_fanno_open(bore_in=bore, eta=eta, mdot=md)
                ic = injector_coupling(f["p_face_static_pa"], mdot_f=md * MDOT_F / MDOT, mdot_o=md * MDOT_O / MDOT)
                throttled.append(_py(dict(
                    bore_in=bore, target_face_static_pa=tgt, eta_cstar=eta, mdot_kg_s=md,
                    mdot_diesel_kg_s=md * MDOT_F / MDOT, mdot_gox_kg_s=md * MDOT_O / MDOT,
                    fanno=f, injector=ic, tau_res_s=f["tau_res_s"])))
    # open-exit choking onset: mass flow at which exit becomes sonic (Fanno, Sch 80S, eta 0.9)
    def sonic_margin(md):
        # exit static pressure at M_exit = 1 minus ambient; >= 0 means sonic exit
        f = solve_fanno_open(bore_in=BORE_SCH80S_IN, eta=0.90, mdot=md)
        if f["choked"]:
            return f["p_exit_static_pa"] - P_AMB
        gas = gas_at(f["p_face_static_pa"], 0.90)
        g_flux = md / area(BORE_SCH80S_IN * IN)
        return fanno_static(1.0 - 1e-9, g_flux, gas) - P_AMB
    md_choke = brentq(sonic_margin, 0.10, 0.40, xtol=1e-6)
    return dict(
        status="PREDICTED - no MR-02 hot-fire validation; derivations await Laser sign-off",
        baseline=dict(mdot_kg_s=MDOT, mdot_diesel_kg_s=MDOT_F, mdot_gox_kg_s=MDOT_O, of_ratio=OF,
                      chamber="18 in (457.2 mm) NPS 1-1/4 Sch 80S, ID 1.278 in (32.461 mm)",
                      p_amb_pa=P_AMB, injector="panel c: 4 x 1/16 in (1.588 mm) diesel, 2 x 5/32 in (3.969 mm) GOX",
                      ring="R2 central 15/16 in (23.812 mm) in 3/16 in (4.762 mm) plate"),
        gox_choke_threshold_pa=gox_choke_threshold_pa(),
        open_exit_choke_onset_mdot_kg_s=md_choke,
        cases=cases,
        throttled_open_exit=throttled,
    )


def make_plot(out: dict, path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cases = out["cases"]

    def pick(eta, cd_plate):
        rows = []
        for c in cases:
            if c["eta_cstar"] != eta:
                continue
            if c["kind"] == "plate" and c["cd_exit"] != cd_plate:
                continue
            rows.append(c)
        return sorted(rows, key=lambda c: c["d_exit_in"])

    fig, axs = plt.subplots(2, 2, figsize=(13, 9))
    # Panel 1: chamber pressure vs exit diameter
    ax = axs[0, 0]
    for eta, cd, style, lab in ((0.9, 0.85, "o-", r"flat plate $C_d$=0.85, $\eta_{c^*}$=0.90"),
                                (0.9, 0.97, "s-", r"contoured $C_d$=0.97, $\eta_{c^*}$=0.90"),
                                (1.0, 0.85, "o--", r"flat plate $C_d$=0.85, $\eta_{c^*}$=1.00"),
                                (1.0, 0.97, "s--", r"contoured $C_d$=0.97, $\eta_{c^*}$=1.00"),
                                (0.9, 0.61, "^:", r"sharp thin $C_d$=0.61, $\eta_{c^*}$=0.90")):
        rows = pick(eta, cd)
        ax.plot([c["d_exit_in"] for c in rows], [c["p_face_static_pa"] / 1e5 for c in rows], style, label=lab, ms=5)
    rows = pick(0.9, 0.85)
    ax.plot([c["d_exit_in"] for c in rows], [c["p_injector_with_ring_pa"] / 1e5 for c in rows], "kx",
            ms=9, label=r"injector face with R2 ring (Cd 0.85/open, $\eta$=0.90)")
    ax.axhline(out["gox_choke_threshold_pa"] / 1e5, color="r", lw=1, ls="-.",
               label=f"GOX 2 x 5/32 in chokes below {out['gox_choke_threshold_pa']/1e5:.2f} bar")
    ax.axhline(2.0, color="gray", lw=1, ls=":", label="ignition-confirm threshold 2.0 bar")
    ax.set_xlabel("exit diameter (in)")
    ax.set_ylabel("chamber pressure at injector face (bar abs)")
    ax.set_title("Chamber pressure vs exit (PREDICTED)")
    ax.set_xticks([0.625, 0.75, 0.875, 1.0, 1.25, 1.278])
    ax.set_xticklabels(["5/8", "3/4", "7/8", "1", "1-1/4\nopen", "1.278\nopen"])
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7)

    # Panel 2: residence and evaporation
    ax = axs[0, 1]
    rows = pick(0.9, 0.85)
    x = [c["d_exit_in"] for c in rows]
    ax.plot(x, [c["residence"]["tau_res_s"] * 1e3 for c in rows], "o-", label="residence, bare (no ring)")
    ax.plot(x, [c["tau_res_with_ring_s"] * 1e3 for c in rows], "s-", label="residence with R2 ring at 3 in")
    ax.plot(x, [c["evaporation"]["50um"]["t_evap_s"] * 1e3 for c in rows], "^--", label="evaporation 50 um droplet")
    ax.plot(x, [c["evaporation"]["100um"]["t_evap_s"] * 1e3 for c in rows], "v--", label="evaporation 100 um droplet")
    ax.axhline(1.0, color="k", lw=0.8, ls=":", label="1 ms")
    ax.set_yscale("log")
    ax.set_xlabel("exit diameter (in)")
    ax.set_ylabel("time (ms)")
    ax.set_title(r"Residence vs droplet evaporation, $\eta_{c^*}$=0.90 (PREDICTED)")
    ax.set_xticks([0.625, 0.75, 0.875, 1.0, 1.25, 1.278])
    ax.set_xticklabels(["5/8", "3/4", "7/8", "1", "1-1/4\nopen", "1.278\nopen"])
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=7)

    # Panel 3: injector stiffness and GOX Mach
    ax = axs[1, 0]
    ax.plot(x, [c["injector_bare"]["diesel_stiffness"] * 100 for c in rows], "o-", label="diesel dP/Pc, bare")
    ax.plot(x, [c["injector_bare"]["gox_stiffness"] * 100 for c in rows], "s-", label="GOX dP/Pc, bare")
    ax.plot(x, [c["injector_with_ring"]["diesel_stiffness"] * 100 for c in rows], "o--", label="diesel dP/Pc, with ring")
    ax.plot(x, [c["injector_with_ring"]["gox_stiffness"] * 100 for c in rows], "s--", label="GOX dP/Pc, with ring")
    ax.axhspan(15, 25, color="green", alpha=0.12, label="SP-8089 like-impinging 15-25%")
    ax.set_xlabel("exit diameter (in)")
    ax.set_ylabel("injector stiffness dP/Pc (%)")
    ax.set_title("Injector stiffness (PREDICTED)")
    ax.set_xticks([0.625, 0.75, 0.875, 1.0, 1.25, 1.278])
    ax.set_xticklabels(["5/8", "3/4", "7/8", "1", "1-1/4\nopen", "1.278\nopen"])
    ax.grid(alpha=0.3)
    ax2 = ax.twinx()
    ax2.plot(x, [c["injector_bare"]["gox_mach"] for c in rows], "d:", color="purple", label="GOX exit Mach, bare")
    ax2.set_ylabel("GOX orifice exit Mach", color="purple")
    ax2.set_ylim(0, 1.1)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7, loc="upper left")

    # Panel 4: ring and igniter coupling
    ax = axs[1, 1]
    ax.plot(x, [c["ring_incompressible"]["dp_over_pc"] * 100 for c in rows], "o-",
            label="R2 ring dP/Pc, incompressible K (invalid if hole M>0.3)")
    ax.plot(x, [(c["ring_compressible"]["cd_0.80"]["p_up_pa"] - c["p_face_static_pa"]) / c["ring_compressible"]["cd_0.80"]["p_up_pa"] * 100
                for c in rows], "s-", label="R2 ring dP/P_up, compressible Cd 0.80")
    ax.plot(x, [(c["ring_compressible"]["cd_0.61"]["p_up_pa"] - c["p_face_static_pa"]) / c["ring_compressible"]["cd_0.61"]["p_up_pa"] * 100
                for c in rows], "^-", label="R2 ring dP/P_up, compressible Cd 0.61")
    ax.set_xlabel("exit diameter (in)")
    ax.set_ylabel("ring pressure drop fraction (%)")
    ax.set_title("Turbulence ring and igniter coupling (PREDICTED)")
    ax.set_xticks([0.625, 0.75, 0.875, 1.0, 1.25, 1.278])
    ax.set_xticklabels(["5/8", "3/4", "7/8", "1", "1-1/4\nopen", "1.278\nopen"])
    ax.grid(alpha=0.3)
    ax2 = ax.twinx()
    ax2.plot(x, [c["igniter_bare"]["pc_ign_over_pc"] or float("nan") for c in rows], "d--", color="brown",
             label="igniter Pc_ign/Pc, bare")
    ax2.plot(x, [c["fill"]["tau_c_s"] * 1e3 for c in rows], "x:", color="teal", label="chamber fill tau_c (ms)")
    ax2.set_ylabel("Pc_ign/Pc  |  tau_c (ms)", color="brown")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7, loc="upper left")

    fig.suptitle("MR-02 Phase 1 exit trade: open exit vs bolt-on choke plates, 0.100 kg/s, 18 in Sch 80S (PREDICTED)")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    out = run()
    (HERE / "results.json").write_text(json.dumps(out, indent=2))
    print("wrote", HERE / "results.json")
    make_plot(out, HERE / "phase1_trade.png")
    print("wrote", HERE / "phase1_trade.png")
