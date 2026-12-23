"""MR-02 choked throat / exit restriction and turbine interface sizing.

First-principles derivations in D_throat.md. All outputs PREDICTED.
Dimensions reported as standard fractional-inch drill/machined sizes (mm in parentheses).
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from fractions import Fraction

from sizing.thermo import GasState, equilibrium_state, gamma_function

IN_TO_M = 0.0254
P_ATM_PA = 101325.0


def nearest_fractional_inch(d_m: float, denom: int = 64) -> tuple[str, float]:
    """Return nearest standard fractional-inch size (1/denom steps) and its exact diameter [m]."""
    d_in = d_m / IN_TO_M
    n = max(1, round(d_in * denom))
    frac = Fraction(n, denom)
    if frac.numerator >= frac.denominator:
        whole, rem = divmod(frac.numerator, frac.denominator)
        label = f"{whole} in" if rem == 0 else f"{whole}-{rem}/{frac.denominator} in"
    else:
        label = f"{frac.numerator}/{frac.denominator} in"
    return label, float(frac) * IN_TO_M


@dataclass(frozen=True)
class ThroatPoint:
    pc_pa: float
    mdot_kg_s: float
    of_ratio: float
    eta_cstar: float
    cd_t: float
    gas: GasState
    cstar_eff_m_s: float
    a_t_m2: float
    d_t_exact_m: float
    drill_label: str
    d_t_drill_m: float
    a_t_drill_m2: float
    pc_actual_drill_pa: float
    contraction_ratio: float
    bore_d_m: float


@dataclass(frozen=True)
class TurbineMatch:
    mdot_kg_s: float
    pc_pa: float
    pe_pa: float
    pressure_ratio: float
    delta_h_s_j_kg: float
    c0_m_s: float
    c1_m_s: float
    rotor_d_m: float
    rpm: float
    u_blade_m_s: float
    u_over_c0: float
    u_over_c0_opt: float
    eta_diag_impulse: float
    power_isentropic_w: float
    power_shaft_matched_rpm_w: float
    power_shaft_opt_rpm_w: float
    opt_rpm_at_rotor_d: float


def size_throat(
    mdot_kg_s: float = 0.100,
    pc_pa: float = 5.0e5,
    of_ratio: float = 0.282,
    eta_cstar: float = 0.90,
    cd_t: float = 0.97,
    bore_d_m: float = 1.25 * IN_TO_M,
    card_name: str = "DieselTyp",
) -> ThroatPoint:
    """Size choked throat area A_t = mdot * (eta_c* * c*_fr) / (Cd_t * Pc) and nearest 1/64 in drill."""
    if not (0.0 < eta_cstar <= 1.0):
        raise ValueError(f"eta_cstar must be in (0, 1], got {eta_cstar}")
    if not (0.0 < cd_t <= 1.0):
        raise ValueError(f"cd_t must be in (0, 1], got {cd_t}")

    gas = equilibrium_state(pc_pa, of_ratio, card_name)
    cstar_eff = eta_cstar * gas.cstar_fr_m_s
    a_t = (mdot_kg_s * cstar_eff) / (cd_t * pc_pa)
    d_t = math.sqrt(4.0 * a_t / math.pi)

    drill_label, d_drill = nearest_fractional_inch(d_t, denom=64)
    a_drill = 0.25 * math.pi * d_drill ** 2
    # Actual Pc achieved with the drilled throat at fixed mdot and c*_eff
    pc_actual = (mdot_kg_s * cstar_eff) / (cd_t * a_drill)

    a_c = 0.25 * math.pi * bore_d_m ** 2
    contraction_ratio = a_c / a_drill

    return ThroatPoint(
        pc_pa=pc_pa,
        mdot_kg_s=mdot_kg_s,
        of_ratio=of_ratio,
        eta_cstar=eta_cstar,
        cd_t=cd_t,
        gas=gas,
        cstar_eff_m_s=cstar_eff,
        a_t_m2=a_t,
        d_t_exact_m=d_t,
        drill_label=drill_label,
        d_t_drill_m=d_drill,
        a_t_drill_m2=a_drill,
        pc_actual_drill_pa=pc_actual,
        contraction_ratio=contraction_ratio,
        bore_d_m=bore_d_m,
    )


def pc_for_fixed_throat(
    d_t_m: float,
    mdot_kg_s: float,
    of_ratio: float = 0.282,
    eta_cstar: float = 0.90,
    cd_t: float = 0.97,
    card_name: str = "DieselTyp",
) -> float:
    """Iterate Pc = mdot * eta_c* * c*_fr(Pc) / (Cd_t * A_t) to self-consistency [Pa]."""
    a_t = 0.25 * math.pi * d_t_m ** 2
    pc = 5.0e5
    for _ in range(8):
        gas = equilibrium_state(pc, of_ratio, card_name)
        pc_new = (mdot_kg_s * eta_cstar * gas.cstar_fr_m_s) / (cd_t * a_t)
        if abs(pc_new - pc) / pc < 1e-4:
            return pc_new
        pc = pc_new
    return pc


def evaluate_turbine_match(
    mdot_kg_s: float = 0.100,
    pc_pa: float = 5.0e5,
    pe_pa: float = P_ATM_PA,
    of_ratio: float = 0.282,
    rotor_d_in: float = 5.75,
    rpm: float = 12500.0,
    nozzle_angle_deg: float = 18.0,
    psi_nozzle: float = 0.95,
    psi_rotor: float = 0.90,
    eta_mech_leak: float = 0.85,
    card_name: str = "DieselTyp",
) -> TurbineMatch:
    """Evaluate single-stage impulse turbine match (Dixon & Hall / Sutton & Biblarz).

    Uses frozen two-phase gas properties (cp_fr, gamma_fr) from Cantera equilibrium.
    """
    if pc_pa <= pe_pa:
        raise ValueError("pc_pa must exceed exhaust pressure pe_pa")
    gas = equilibrium_state(pc_pa, of_ratio, card_name)
    pr = pc_pa / pe_pa
    g = gas.gamma_fr
    delta_h_s = gas.cp_fr_j_kgk * gas.t0_k * (1.0 - (1.0 / pr) ** ((g - 1.0) / g))
    c0 = math.sqrt(2.0 * delta_h_s)
    c1 = psi_nozzle * c0

    rotor_d_m = rotor_d_in * IN_TO_M
    u_blade = math.pi * rotor_d_m * rpm / 60.0
    u_c0 = u_blade / c0

    cos_a1 = math.cos(math.radians(nozzle_angle_deg))
    u_c0_opt = 0.5 * psi_nozzle * cos_a1
    # Single-stage equiangular impulse blade diagram efficiency:
    # eta_diag = 2 * (1 + psi_r) * (U/c0) * (psi_n * cos(a1) - U/c0)
    eta_diag = max(0.0, 2.0 * (1.0 + psi_rotor) * u_c0 * (psi_nozzle * cos_a1 - u_c0))
    eta_diag_opt = 0.5 * (1.0 + psi_rotor) * (psi_nozzle * cos_a1) ** 2

    p_isen = mdot_kg_s * delta_h_s
    p_shaft_actual = p_isen * eta_diag * eta_mech_leak
    p_shaft_opt = p_isen * eta_diag_opt * eta_mech_leak
    opt_rpm = (u_c0_opt * c0) * 60.0 / (math.pi * rotor_d_m)

    return TurbineMatch(
        mdot_kg_s=mdot_kg_s,
        pc_pa=pc_pa,
        pe_pa=pe_pa,
        pressure_ratio=pr,
        delta_h_s_j_kg=delta_h_s,
        c0_m_s=c0,
        c1_m_s=c1,
        rotor_d_m=rotor_d_m,
        rpm=rpm,
        u_blade_m_s=u_blade,
        u_over_c0=u_c0,
        u_over_c0_opt=u_c0_opt,
        eta_diag_impulse=eta_diag,
        power_isentropic_w=p_isen,
        power_shaft_matched_rpm_w=p_shaft_actual,
        power_shaft_opt_rpm_w=p_shaft_opt,
        opt_rpm_at_rotor_d=opt_rpm,
    )
