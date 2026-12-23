"""MR-02 feed-system pressure ladder, line losses, injector dP/stiffness, and Controls/Hardware handoff.

First-principles derivations in D_feed.md. All outputs PREDICTED.
Uses verified panel c injector geometry (b40e1d7) at mdot = 0.100 kg/s, O/F = 0.282, Pc = 5 bar:
  - Diesel: 4 x 1/16 in (1.588 mm), L/d = 4, Cd = 0.738 (Lichtarowicz) -> v = 15.76 m/s, dP = 1.052 bar
  - GOX:    2 x 5/32 in (3.969 mm), Cd = 0.75 (SP-8089 assumed) -> unchoked, ~180 m/s at Pc = 5 bar
  - Supply: 125 psig welding GOX bottle with SR 700 regulator (droop per injector/DOWNSIZE.md)
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from scipy.optimize import brentq

IN_TO_M = 0.0254
FT_TO_M = 0.3048
PSI_TO_PA = 6894.757
P_ATM_PA = 101325.0

# Propellant properties (eval/DIESEL_PROPERTIES.md & Tenkara yaml)
RHO_DIESEL = 846.9          # kg/m3, mean of 4 US ULSD samples at 15 C
MU_DIESEL = 2.3e-3          # Pa s (~2.7 mm2/s kinematic viscosity at ~20-40 C, DIESEL_PROPERTIES.md)
GAMMA_GOX = 1.395
R_GOX = 259.84              # J/(kg K)
T_GOX_K = 293.15            # K, ASSUMED ambient supply
MU_GOX = 2.04e-5            # Pa s at 293 K (NIST)

# Standard drawn stainless tubing IDs [m] (same definitions as sizing/injector/feed.py)
TUBES_M: dict[str, tuple[str, float]] = {
    "3/8_OD_x_0.035": ("3/8 in OD x 0.035 in wall (0.305 in / 7.75 mm ID)", (0.375 - 2 * 0.035) * IN_TO_M),
    "1/2_OD_x_0.035": ("1/2 in OD x 0.035 in wall (0.430 in / 10.92 mm ID)", (0.500 - 2 * 0.035) * IN_TO_M),
    "1_OD_x_0.065": ("1 in OD x 0.065 in wall (0.870 in / 22.10 mm ID)", (1.000 - 2 * 0.065) * IN_TO_M),
}

# Fitting loss coefficients K (Crane TP-410 typical values, ASSUMED until measured)
K_BALL_VALVE = 0.05
K_CHECK_VALVE = 2.0
K_FILTER = 3.0
K_ELBOW_90 = 0.9
K_ENTRANCE = 0.5
K_EXIT = 1.0


def haaland_friction_factor(re: float, eps_over_d: float) -> float:
    """Darcy friction factor f: 64/Re (laminar) or Haaland (1983) explicit approximation to Colebrook."""
    if re <= 0.0:
        raise ValueError("Re must be > 0")
    if re < 2300.0:
        return 64.0 / re
    inv_sqrt_f = -1.8 * math.log10((eps_over_d / 3.7) ** 1.11 + 6.9 / re)
    return 1.0 / (inv_sqrt_f ** 2)


def line_pressure_drop_pa(
    mdot_kg_s: float,
    rho_kg_m3: float,
    mu_pa_s: float,
    d_inner_m: float,
    length_m: float,
    k_fittings: float,
    roughness_m: float = 1.5e-6,
) -> tuple[float, float, float, float]:
    """Darcy-Weisbach + minor-loss pressure drop [Pa]. Returns (dP_pa, u_m_s, Re, f)."""
    area = 0.25 * math.pi * d_inner_m ** 2
    u = mdot_kg_s / (rho_kg_m3 * area)
    re = rho_kg_m3 * u * d_inner_m / mu_pa_s
    f = haaland_friction_factor(re, roughness_m / d_inner_m)
    dp = (f * (length_m / d_inner_m) + k_fittings) * 0.5 * rho_kg_m3 * u * u
    return dp, u, re, f


def gas_critical_ratio(gamma: float = GAMMA_GOX) -> float:
    return (2.0 / (gamma + 1.0)) ** (gamma / (gamma - 1.0))


def gas_mass_flux(p0_pa: float, pb_pa: float, t0_k: float = T_GOX_K, gamma: float = GAMMA_GOX, r_gas: float = R_GOX) -> float:
    if pb_pa >= p0_pa:
        return 0.0
    r = max(pb_pa / p0_pa, gas_critical_ratio(gamma))
    return p0_pa * math.sqrt(2.0 * gamma / ((gamma - 1.0) * r_gas * t0_k) * (r ** (2.0 / gamma) - r ** ((gamma + 1.0) / gamma)))


def solve_gox_orifice(
    mdot_o: float = 0.0220,
    n_holes: int = 2,
    d_hole_m: float = (5.0 / 32.0) * IN_TO_M,
    cd_o: float = 0.75,
    pc_pa: float = 5.0e5,
    t0_k: float = T_GOX_K,
) -> dict[str, float | bool]:
    """Upstream stagnation pressure P0 and exit state for compressible GOX injector orifices."""
    a_geom = n_holes * 0.25 * math.pi * d_hole_m ** 2
    cda = cd_o * a_geom
    f = lambda p0: cda * gas_mass_flux(p0, pc_pa, t0_k) - mdot_o
    hi = pc_pa * 2.0
    while f(hi) < 0.0:
        hi *= 2.0
    p0 = brentq(f, pc_pa * 1.000001, hi, xtol=1e-3)
    rc = gas_critical_ratio(GAMMA_GOX)
    choked = (pc_pa / p0) < rc
    r = max(pc_pa / p0, rc)
    pe = r * p0
    te = t0_k * r ** ((GAMMA_GOX - 1.0) / GAMMA_GOX)
    me = math.sqrt(max(2.0 / (GAMMA_GOX - 1.0) * (r ** (-(GAMMA_GOX - 1.0) / GAMMA_GOX) - 1.0), 0.0))
    ue = me * math.sqrt(GAMMA_GOX * R_GOX * te)
    rho_e = pe / (R_GOX * te)
    return {
        "p0_pa": p0,
        "dp_pa": p0 - pc_pa,
        "stiffness": (p0 - pc_pa) / pc_pa,
        "choked": choked,
        "mach": me,
        "u_exit_m_s": ue,
        "rho_exit_kg_m3": rho_e,
        "rho0_kg_m3": p0 / (R_GOX * t0_k),
    }


def solve_diesel_orifice(
    mdot_f: float = 0.0780,
    n_holes: int = 4,
    d_hole_m: float = (1.0 / 16.0) * IN_TO_M,
    cd_f: float = 0.738,  # Lichtarowicz L/d=4 sharp-edged orifice (reproduces panel c v=15.76 m/s, dP=1.052 bar)
    pc_pa: float = 5.0e5,
    rho_f: float = RHO_DIESEL,
) -> dict[str, float]:
    """Incompressible Bernoulli orifice dP, vena-contracta velocity, and stiffness."""
    a_geom = n_holes * 0.25 * math.pi * d_hole_m ** 2
    dp = (mdot_f / (cd_f * a_geom)) ** 2 / (2.0 * rho_f)
    u_vc = math.sqrt(2.0 * dp / rho_f)
    return {
        "p_man_pa": pc_pa + dp,
        "dp_pa": dp,
        "stiffness": dp / pc_pa,
        "u_vc_m_s": u_vc,
    }


@dataclass(frozen=True)
class FeedBudget:
    pc_bar: float
    # Diesel ladder [bar abs]
    diesel_inj_dp_bar: float
    diesel_stiffness: float
    diesel_u_vc_m_s: float
    diesel_man_bar: float
    diesel_line_dp_bar: float
    diesel_check_crack_bar: float
    diesel_supply_req_bar_abs: float
    diesel_supply_req_psig: float
    # GOX ladder [bar abs]
    gox_inj_dp_bar: float
    gox_stiffness: float
    gox_mach: float
    gox_u_exit_m_s: float
    gox_choked: bool
    gox_man_bar: float
    gox_line_dp_bar: float
    gox_check_crack_bar: float
    gox_reg_outlet_req_bar_abs: float
    gox_reg_avail_2000psig_bar_abs: float
    gox_reg_avail_200psig_bar_abs: float
    gox_margin_2000psig_bar: float
    gox_margin_200psig_bar: float
    # Argon purge [bar abs]
    argon_min_supply_bar_abs: float
    argon_min_supply_psig: float


def compute_feed_budget(
    pc_bar: float = 5.0,
    mdot_total_kg_s: float = 0.100,
    of_ratio: float = 0.282,
    gox_tube_key: str = "1/2_OD_x_0.035",
    gox_length_ft: float = 6.0,
    diesel_tube_key: str = "3/8_OD_x_0.035",
    diesel_length_ft: float = 6.0,
    check_crack_bar: float = 0.35,  # ~5 psi cracking pressure (Swagelok / generic spring check)
) -> FeedBudget:
    """Compute full diesel, GOX, and argon purge pressure ladders at Pc."""
    pc_pa = pc_bar * 1e5
    mdot_f = mdot_total_kg_s / (1.0 + of_ratio)
    mdot_o = mdot_total_kg_s - mdot_f

    # Diesel side
    d_inj = solve_diesel_orifice(mdot_f=mdot_f, pc_pa=pc_pa)
    _, d_id_f = TUBES_M[diesel_tube_key]
    k_f = 1 * K_BALL_VALVE + 1 * K_CHECK_VALVE + 1 * K_FILTER + 3 * K_ELBOW_90 + K_ENTRANCE + K_EXIT
    dp_line_f, _, _, _ = line_pressure_drop_pa(mdot_f, RHO_DIESEL, MU_DIESEL, d_id_f, diesel_length_ft * FT_TO_M, k_f)
    p_man_f_bar = d_inj["p_man_pa"] / 1e5
    p_sup_f_bar = p_man_f_bar + dp_line_f / 1e5 + check_crack_bar
    p_sup_f_psig = (p_sup_f_bar * 1e5 - P_ATM_PA) / PSI_TO_PA

    # GOX side
    o_inj = solve_gox_orifice(mdot_o=mdot_o, pc_pa=pc_pa)
    _, d_id_o = TUBES_M[gox_tube_key]
    k_o = 1 * K_BALL_VALVE + 1 * K_CHECK_VALVE + 2 * K_ELBOW_90 + K_ENTRANCE + K_EXIT
    # Evaluate GOX density at manifold stagnation state (slightly conservative since upstream is denser)
    dp_line_o, _, _, _ = line_pressure_drop_pa(mdot_o, float(o_inj["rho0_kg_m3"]), MU_GOX, d_id_o, gox_length_ft * FT_TO_M, k_o)
    p_man_o_bar = float(o_inj["p0_pa"]) / 1e5
    p_reg_req_bar = p_man_o_bar + dp_line_o / 1e5 + check_crack_bar

    # SR 700 regulator at 125 psig set delivering 2109 SCFH O2 (injector/DOWNSIZE.md):
    #   2000 psig bottle -> 118.3 psig = 9.17 bar abs
    #    200 psig bottle ->  99.3 psig = 7.86 bar abs
    p_reg_2000 = 118.3 * PSI_TO_PA / 1e5 + P_ATM_PA / 1e5
    p_reg_200 = 99.3 * PSI_TO_PA / 1e5 + P_ATM_PA / 1e5

    # Argon purge must exceed max(GOX manifold, max Pc + margin) + check valve cracking + line drop (~0.5 bar)
    p_argon_min_bar = max(p_man_o_bar, pc_bar + 1.5) + check_crack_bar + 0.50
    p_argon_min_psig = (p_argon_min_bar * 1e5 - P_ATM_PA) / PSI_TO_PA

    return FeedBudget(
        pc_bar=pc_bar,
        diesel_inj_dp_bar=d_inj["dp_pa"] / 1e5,
        diesel_stiffness=d_inj["stiffness"],
        diesel_u_vc_m_s=d_inj["u_vc_m_s"],
        diesel_man_bar=p_man_f_bar,
        diesel_line_dp_bar=dp_line_f / 1e5,
        diesel_check_crack_bar=check_crack_bar,
        diesel_supply_req_bar_abs=p_sup_f_bar,
        diesel_supply_req_psig=p_sup_f_psig,
        gox_inj_dp_bar=float(o_inj["dp_pa"]) / 1e5,
        gox_stiffness=float(o_inj["stiffness"]),
        gox_mach=float(o_inj["mach"]),
        gox_u_exit_m_s=float(o_inj["u_exit_m_s"]),
        gox_choked=bool(o_inj["choked"]),
        gox_man_bar=p_man_o_bar,
        gox_line_dp_bar=dp_line_o / 1e5,
        gox_check_crack_bar=check_crack_bar,
        gox_reg_outlet_req_bar_abs=p_reg_req_bar,
        gox_reg_avail_2000psig_bar_abs=p_reg_2000,
        gox_reg_avail_200psig_bar_abs=p_reg_200,
        gox_margin_2000psig_bar=p_reg_2000 - p_reg_req_bar,
        gox_margin_200psig_bar=p_reg_200 - p_reg_req_bar,
        argon_min_supply_bar_abs=p_argon_min_bar,
        argon_min_supply_psig=p_argon_min_psig,
    )


def controls_handoff_table(budget_5bar: FeedBudget) -> list[dict[str, str | float]]:
    """Recommended sensor ranges and params.toml starting thresholds for Controls & Hardware."""
    return [
        {
            "channel": "Chamber pressure (Pc)",
            "params_toml_keys": "pc_max_bar, p_safe_bar",
            "nominal_value": "5.0 bar abs (58 psig); sweep 4-6 bar abs",
            "recommended_range": "0-15 bar(g) [0-200 psig] PT (2.5x safety on 6 bar)",
            "redline_or_threshold": "pc_max_bar = 8.0 bar(g); p_safe_bar = 0.5 bar(g)",
        },
        {
            "channel": "Diesel feed / manifold PT",
            "params_toml_keys": "p_fuel_min_bar, p_fuel_max_bar, p_fuel_fb_bar",
            "nominal_value": f"{budget_5bar.diesel_man_bar:.2f} bar abs man / {budget_5bar.diesel_supply_req_bar_abs:.2f} bar abs supply",
            "recommended_range": "0-15 bar(g) [0-200 psig] PT",
            "redline_or_threshold": f"p_fuel_fb_bar = 4.0 bar(g); band 4.5-10.0 bar(g)",
        },
        {
            "channel": "GOX feed / manifold PT",
            "params_toml_keys": "p_ox_min_bar, p_ox_max_bar, p_ox_fb_bar",
            "nominal_value": f"{budget_5bar.gox_man_bar:.2f} bar abs man / {budget_5bar.gox_reg_outlet_req_bar_abs:.2f} bar abs reg out",
            "recommended_range": "0-15 bar(g) [0-200 psig] O2-cleaned PT",
            "redline_or_threshold": f"p_ox_fb_bar = 4.5 bar(g); band 5.0-10.5 bar(g)",
        },
        {
            "channel": "Argon purge PT",
            "params_toml_keys": "p_purge_min_bar, p_purge_fb_bar",
            "nominal_value": f">= {budget_5bar.argon_min_supply_bar_abs:.2f} bar abs ({budget_5bar.argon_min_supply_psig:.0f} psig)",
            "recommended_range": "0-15 bar(g) [0-200 psig] PT",
            "redline_or_threshold": "p_purge_min_bar = 8.5 bar(g); p_purge_fb_bar = 6.5 bar(g)",
        },
        {
            "channel": "Chamber wall TC (outer)",
            "params_toml_keys": "t_wall_max_k",
            "nominal_value": "300-650 K (5-30 s burn on Sch 40S/80S 304 SS)",
            "recommended_range": "Type K (273-1500 K) clamped/welded to OD",
            "redline_or_threshold": "t_wall_max_k = 810 K (537 C, ASME 304 SS creep onset)",
        },
        {
            "channel": "Exhaust / plume gas TC",
            "params_toml_keys": "t_gas_max_k",
            "nominal_value": "1048 K predicted equilibrium (DieselTyp, O/F 0.282)",
            "recommended_range": "Type K exposed/mineral-insulated Inconel-sheathed (to 1523 K)",
            "redline_or_threshold": "t_gas_max_k = 1200 K (927 C; flags O/F > 0.45 excursion)",
        },
    ]
