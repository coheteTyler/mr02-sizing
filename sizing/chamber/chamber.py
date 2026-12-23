"""MR-02 chamber L*, length, residence time, Mach number, and droplet evaporation sizing.

First-principles derivations in D_chamber.md. All outputs PREDICTED.
Pipe schedule dimensions per ASME B36.19M (stainless steel pipe).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from scipy.optimize import brentq

from sizing.thermo import GasState, equilibrium_state, gamma_function
from sizing.throat.throat import IN_TO_M, ThroatPoint, size_throat


@dataclass(frozen=True)
class PipeSpec:
    name: str
    id_in: float
    od_in: float
    wall_in: float
    source: str

    @property
    def id_m(self) -> float:
        return self.id_in * IN_TO_M

    @property
    def od_m(self) -> float:
        return self.od_in * IN_TO_M

    @property
    def wall_m(self) -> float:
        return self.wall_in * IN_TO_M

    @property
    def area_m2(self) -> float:
        return 0.25 * math.pi * self.id_m ** 2


PIPE_SPECS: dict[str, PipeSpec] = {
    "1.25_nominal_tube": PipeSpec(
        name="1-1/2 in OD x 1/8 in wall tube (exact 1.250 in ID)",
        id_in=1.250,
        od_in=1.500,
        wall_in=0.125,
        source="Exact 1.25 in ID baseline (injector/FINAL.md)",
    ),
    "NPS_1.25_Sch40S": PipeSpec(
        name="NPS 1-1/4 Sch 40S (304/316 SS)",
        id_in=1.380,
        od_in=1.660,
        wall_in=0.140,
        source="ASME B36.19M",
    ),
    "NPS_1.25_Sch80S": PipeSpec(
        name="NPS 1-1/4 Sch 80S (304/316 SS)",
        id_in=1.278,
        od_in=1.660,
        wall_in=0.191,
        source="ASME B36.19M",
    ),
    "NPS_2_Sch40S": PipeSpec(
        name="NPS 2 Sch 40S (304 SS, Hardware Phase-1 open-exit spool)",
        id_in=2.067,
        od_in=2.375,
        wall_in=0.154,
        source="ASME B36.19M / hardware/chamber-spec.md",
    ),
}


def subsonic_mach_from_area_ratio(area_ratio: float, gamma: float) -> float:
    """Solve isentropic area-Mach relation A/A* = f(M) for the subsonic root M in (0, 1)."""
    if area_ratio < 1.0:
        raise ValueError(f"area_ratio must be >= 1.0, got {area_ratio}")
    if area_ratio == 1.0:
        return 1.0
    gp1 = gamma + 1.0
    gm1 = gamma - 1.0
    exp = gp1 / (2.0 * gm1)

    def f(m: float) -> float:
        return (1.0 / m) * ((2.0 / gp1) * (1.0 + 0.5 * gm1 * m * m)) ** exp - area_ratio

    return brentq(f, 1e-6, 1.0 - 1e-9, xtol=1e-10)


def rayleigh_stagnation_pressure_ratio(m_c: float, gamma: float) -> float:
    """Total pressure ratio P0_2 / P0_1 for constant-area heat addition from M~0 to M_c (Sutton & Biblarz)."""
    gm1 = gamma - 1.0
    return ((1.0 + 0.5 * gm1 * m_c * m_c) ** (gamma / gm1)) / (1.0 + gamma * m_c * m_c)


@dataclass(frozen=True)
class ChamberPoint:
    pipe: PipeSpec
    throat: ThroatPoint
    lstar_m: float
    v_c_m3: float
    l_cyl_m: float
    l_cyl_in: float
    tau_res_s: float
    tau_res_analytic_s: float
    mach_c: float
    u_c_m_s: float
    rayleigh_p0_ratio: float
    re_chamber: float


def size_chamber(
    lstar_m: float = 1.50,
    pipe_key: str = "1.25_nominal_tube",
    mdot_kg_s: float = 0.100,
    pc_pa: float = 5.0e5,
    of_ratio: float = 0.282,
    eta_cstar: float = 0.90,
    cd_t: float = 0.97,
    card_name: str = "DieselTyp",
) -> ChamberPoint:
    """Compute chamber volume V_c = L* A_t, cylindrical length, residence time, and Mach number."""
    pipe = PIPE_SPECS[pipe_key]
    throat = size_throat(
        mdot_kg_s=mdot_kg_s,
        pc_pa=pc_pa,
        of_ratio=of_ratio,
        eta_cstar=eta_cstar,
        cd_t=cd_t,
        bore_d_m=pipe.id_m,
        card_name=card_name,
    )
    a_t_eff = throat.cd_t * throat.a_t_drill_m2
    # V_c = L* * A_t (geometric throat area per Sutton & Biblarz standard definition)
    v_c = lstar_m * throat.a_t_drill_m2
    l_cyl = v_c / pipe.area_m2

    gas = throat.gas
    # Direct residence time from continuity: tau = rho_c * V_c / mdot
    # Evaluate gas at actual Pc achieved with the drilled throat
    gas_act = equilibrium_state(throat.pc_actual_drill_pa, of_ratio, card_name)
    tau_res = gas_act.rho_mix_kg_m3 * v_c / mdot_kg_s
    # Analytic identity: tau_res = (eta_c* * L*) / (Cd_t * Gamma(gamma)^2 * c*_fr)
    gam_fn = gamma_function(gas_act.gamma_fr)
    tau_analytic = (eta_cstar * lstar_m) / (cd_t * (gam_fn ** 2) * gas_act.cstar_fr_m_s)

    area_ratio_eff = pipe.area_m2 / a_t_eff
    mach_c = subsonic_mach_from_area_ratio(area_ratio_eff, gas_act.gamma_fr)
    a_sound = math.sqrt(gas_act.gamma_fr * gas_act.r_eff_j_kgk * gas_act.t0_k / (1.0 + 0.5 * (gas_act.gamma_fr - 1.0) * mach_c ** 2))
    u_c = mach_c * a_sound
    p0_ratio = rayleigh_stagnation_pressure_ratio(mach_c, gas_act.gamma_fr)
    re_c = gas_act.rho_mix_kg_m3 * u_c * pipe.id_m / gas_act.mu_gas_pa_s

    return ChamberPoint(
        pipe=pipe,
        throat=throat,
        lstar_m=lstar_m,
        v_c_m3=v_c,
        l_cyl_m=l_cyl,
        l_cyl_in=l_cyl / IN_TO_M,
        tau_res_s=tau_res,
        tau_res_analytic_s=tau_analytic,
        mach_c=mach_c,
        u_c_m_s=u_c,
        rayleigh_p0_ratio=p0_ratio,
        re_chamber=re_c,
    )


def diesel_droplet_evap_time_s(
    d0_m: float,
    gas: GasState,
    rho_l_kg_m3: float = 846.9,
    t_boil_k: float = 550.0,
    h_fg_j_kg: float = 2.5e5,
    cp_l_j_kgk: float = 2100.0,
    t_l_init_k: float = 298.15,
    rel_vel_m_s: float = 15.0,
) -> tuple[float, float, float]:
    """Godsave-Spalding d^2-law diesel droplet evaporation time [s] with Ranz-Marshall correction.

    Returns (t_evap_s, K_evap_m2_s, B_T).
    Ref: Lefebvre & McDonell, Atomization and Sprays (2nd ed.); Spalding (1953).
    Properties for No. 2 diesel boiling point (~550 K mid-distillation) and latent heat (~250 kJ/kg).
    """
    if d0_m <= 0.0:
        raise ValueError("d0_m must be > 0")
    q_sensible = cp_l_j_kgk * max(t_boil_k - t_l_init_k, 0.0)
    b_t = gas.cp_gas_j_kgk * max(gas.t0_k - t_boil_k, 1.0) / (h_fg_j_kg + q_sensible)
    # Ranz-Marshall convective Sherwood/Nusselt multiplier (using characteristic d0/2)
    re_d = gas.rho_mix_kg_m3 * rel_vel_m_s * (0.5 * d0_m) / gas.mu_gas_pa_s
    conv_factor = 1.0 + 0.3 * math.sqrt(max(re_d, 0.0)) * (gas.pr_gas ** (1.0 / 3.0))
    k_evap = (8.0 * gas.k_gas_w_mk / (rho_l_kg_m3 * gas.cp_gas_j_kgk)) * math.log(1.0 + b_t) * conv_factor
    t_evap = (d0_m ** 2) / k_evap
    return t_evap, k_evap, b_t
