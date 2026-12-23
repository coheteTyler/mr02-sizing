"""MR-02 wall thermal analysis: Bartz convection, soot radiation, and 1D transient heat-sink wall.

First-principles derivations in D_cooling.md. All outputs PREDICTED.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from sizing.chamber.chamber import PIPE_SPECS, PipeSpec, size_chamber
from sizing.thermo import GasState, equilibrium_state

SIGMA_SB = 5.670374419e-8  # W/(m^2 K^4), Stefan-Boltzmann constant


@dataclass(frozen=True)
class WallMaterial:
    name: str
    rho_kg_m3: float
    cp_j_kgk: float
    k_w_mk: float
    t_oxidation_k: float
    t_yield_drop_k: float
    t_melt_solidus_k: float
    t_melt_liquidus_k: float
    source: str


MATERIALS: dict[str, WallMaterial] = {
    "SS304": WallMaterial(
        name="AISI 304 / 304L Stainless Steel",
        rho_kg_m3=7900.0,
        cp_j_kgk=530.0,
        k_w_mk=19.5,
        t_oxidation_k=1143.15,   # ~870 C continuous oxidation limit (ASM / Outokumpu)
        t_yield_drop_k=811.15,   # ~538 C (1000 F) ASME B31.3/Sec II creep onset
        t_melt_solidus_k=1673.15,
        t_melt_liquidus_k=1727.15,
        source="ASM Handbook Vol. 1 / Incropera & DeWitt (evaluated ~600-800 K)",
    ),
    "SS316": WallMaterial(
        name="AISI 316 / 316L Stainless Steel",
        rho_kg_m3=7950.0,
        cp_j_kgk=520.0,
        k_w_mk=18.5,
        t_oxidation_k=1143.15,   # ~870 C continuous oxidation limit
        t_yield_drop_k=866.15,   # ~593 C (1100 F) ASME Sec II creep onset
        t_melt_solidus_k=1648.15,
        t_melt_liquidus_k=1673.15,
        source="ASM Handbook Vol. 1 / Incropera & DeWitt (evaluated ~600-800 K)",
    ),
    "MildSteel1018": WallMaterial(
        name="AISI 1018 / A36 Mild Carbon Steel (MR-01 reference)",
        rho_kg_m3=7870.0,
        cp_j_kgk=560.0,
        k_w_mk=41.0,
        t_oxidation_k=811.15,    # ~538 C scaling limit
        t_yield_drop_k=700.15,   # ~427 C
        t_melt_solidus_k=1693.15,  # ~1420 C (ASM Metals Handbook)
        t_melt_liquidus_k=1798.15, # ~1525 C
        source="ASM Metals Handbook Vol. 1 (carbon steel 0.15-0.25% C)",
    ),
}


def recovery_temperature_k(gas: GasState, mach: float) -> float:
    """Adiabatic wall (recovery) temperature T_aw for turbulent boundary layer (r = Pr^(1/3))."""
    r_rec = gas.pr_gas ** (1.0 / 3.0)
    gm1 = gas.gamma_fr - 1.0
    return gas.t0_k * (1.0 + 0.5 * r_rec * gm1 * mach * mach) / (1.0 + 0.5 * gm1 * mach * mach)


def bartz_sigma(t_w_k: float, t0_k: float, gamma: float, mach: float) -> float:
    """Bartz (1957) film-temperature property correction factor sigma."""
    m_term = 1.0 + 0.5 * (gamma - 1.0) * mach * mach
    return (0.5 * (t_w_k / t0_k) * m_term + 0.5) ** (-0.68) * (m_term ** (-0.12))


def bartz_hg(
    gas: GasState,
    pc_pa: float,
    cstar_eff_m_s: float,
    d_t_m: float,
    area_ratio_at_over_a: float,
    mach: float,
    t_w_k: float,
    dt_over_rc: float = 1.0,
) -> float:
    """Bartz (1957) convective gas-side heat transfer coefficient h_g [W/(m^2 K)].

    Ref: D. R. Bartz, Jet Propulsion 27(1):49-51 (1957); Sutton & Biblarz Ch. 8.
    Uses gas-phase transport properties (mu, cp_gas, Pr) at chamber stagnation state.
    """
    sig = bartz_sigma(t_w_k, gas.t0_k, gas.gamma_fr, mach)
    base = (
        (0.026 / (d_t_m ** 0.2))
        * ((gas.mu_gas_pa_s ** 0.2) * gas.cp_gas_j_kgk / (gas.pr_gas ** 0.6))
        * ((pc_pa / cstar_eff_m_s) ** 0.8)
        * (dt_over_rc ** 0.1)
    )
    return base * (area_ratio_at_over_a ** 0.9) * sig


def dittus_boelter_hg(gas: GasState, u_c_m_s: float, d_c_m: float) -> float:
    """Straight-pipe turbulent Dittus-Boelter h_g [W/(m^2 K)] for cross-checking chamber Bartz."""
    re_d = gas.rho_mix_kg_m3 * u_c_m_s * d_c_m / gas.mu_gas_pa_s
    nu_d = 0.023 * (re_d ** 0.8) * (gas.pr_gas ** 0.4)
    return nu_d * gas.k_gas_w_mk / d_c_m


@dataclass(frozen=True)
class TransientWallResult:
    station: str
    material: str
    wall_thickness_m: float
    t_aw_k: float
    hg_initial_w_m2k: float
    biot_initial: float
    include_soot_rad: bool
    times_s: tuple[float, ...]
    t_inner_k: tuple[float, ...]
    t_outer_k: tuple[float, ...]
    t_mean_k: tuple[float, ...]
    q_initial_w_m2: float
    survives_30s_oxidation: bool
    survives_30s_creep_onset: bool


def simulate_transient_wall(
    gas: GasState,
    pc_pa: float,
    cstar_eff_m_s: float,
    d_t_m: float,
    r_inner_m: float,
    wall_thickness_m: float,
    area_ratio_at_over_a: float,
    mach: float,
    material_key: str = "SS304",
    station: str = "chamber",
    dt_over_rc: float = 1.0,
    include_soot_rad: bool = True,
    soot_emissivity: float = 0.80,
    t_init_k: float = 293.15,
    h_ext_w_m2k: float = 10.0,
    eps_ext: float = 0.30,
    sample_times_s: tuple[float, ...] = (5.0, 10.0, 15.0, 20.0, 30.0),
    n_nodes: int = 25,
    dt_s: float = 0.05,
) -> TransientWallResult:
    """1D cylindrical implicit backward-Euler heat-sink conduction solver through pipe wall."""
    mat = MATERIALS[material_key]
    t_aw = recovery_temperature_k(gas, mach)
    r = np.linspace(r_inner_m, r_inner_m + wall_thickness_m, n_nodes)
    dr = r[1] - r[0]
    alpha = mat.k_w_mk / (mat.rho_kg_m3 * mat.cp_j_kgk)

    T = np.full(n_nodes, t_init_k, dtype=float)
    hg0 = bartz_hg(gas, pc_pa, cstar_eff_m_s, d_t_m, area_ratio_at_over_a, mach, t_init_k, dt_over_rc)
    q_rad0 = soot_emissivity * SIGMA_SB * (gas.t0_k ** 4 - t_init_k ** 4) if include_soot_rad else 0.0
    q0 = hg0 * (t_aw - t_init_k) + q_rad0
    biot0 = hg0 * wall_thickness_m / mat.k_w_mk

    t_max = max(sample_times_s)
    n_steps = int(round(t_max / dt_s))
    targets = {int(round(ts / dt_s)): ts for ts in sample_times_s}
    rec_in: dict[float, float] = {}
    rec_out: dict[float, float] = {}
    rec_mean: dict[float, float] = {}

    # Radial cell volumes (per unit length) for exact finite-volume cylindrical balance
    r_faces = np.empty(n_nodes + 1)
    r_faces[0] = r[0]
    r_faces[-1] = r[-1]
    r_faces[1:-1] = 0.5 * (r[:-1] + r[1:])
    vol = math.pi * (r_faces[1:] ** 2 - r_faces[:-1] ** 2)
    cap = mat.rho_kg_m3 * mat.cp_j_kgk * vol

    for step in range(1, n_steps + 1):
        # Evaluate nonlinear boundary coefficients at current step T (semi-implicit linearization)
        hg = bartz_hg(gas, pc_pa, cstar_eff_m_s, d_t_m, area_ratio_at_over_a, mach, float(T[0]), dt_over_rc)
        if include_soot_rad:
            h_rad_in = soot_emissivity * SIGMA_SB * (gas.t0_k ** 2 + T[0] ** 2) * (gas.t0_k + T[0])
        else:
            h_rad_in = 0.0
        h_rad_out = eps_ext * SIGMA_SB * (T[-1] ** 2 + t_init_k ** 2) * (T[-1] + t_init_k)

        # Assemble tridiagonal matrix A * T_new = rhs
        A = np.zeros((n_nodes, n_nodes), dtype=float)
        rhs = (cap / dt_s) * T

        # Conductance between node i and i+1 across face r_faces[i+1]: 2*pi*r_f*k / dr
        G = 2.0 * math.pi * r_faces[1:-1] * mat.k_w_mk / dr

        for i in range(n_nodes):
            diag = cap[i] / dt_s
            if i > 0:
                diag += G[i - 1]
                A[i, i - 1] = -G[i - 1]
            if i < n_nodes - 1:
                diag += G[i]
                A[i, i + 1] = -G[i]
            A[i, i] = diag

        # Inner boundary at r[0]
        a_in = 2.0 * math.pi * r[0]
        A[0, 0] += a_in * (hg + h_rad_in)
        rhs[0] += a_in * (hg * t_aw + h_rad_in * gas.t0_k)

        # Outer boundary at r[-1]
        a_out = 2.0 * math.pi * r[-1]
        A[-1, -1] += a_out * (h_ext_w_m2k + h_rad_out)
        rhs[-1] += a_out * (h_ext_w_m2k + h_rad_out) * t_init_k

        T = np.linalg.solve(A, rhs)

        if step in targets:
            ts = targets[step]
            rec_in[ts] = float(T[0])
            rec_out[ts] = float(T[-1])
            rec_mean[ts] = float(np.sum(T * vol) / np.sum(vol))

    t_in_tuple = tuple(rec_in[ts] for ts in sample_times_s)
    t_out_tuple = tuple(rec_out[ts] for ts in sample_times_s)
    t_mean_tuple = tuple(rec_mean[ts] for ts in sample_times_s)

    return TransientWallResult(
        station=station,
        material=mat.name,
        wall_thickness_m=wall_thickness_m,
        t_aw_k=t_aw,
        hg_initial_w_m2k=hg0,
        biot_initial=biot0,
        include_soot_rad=include_soot_rad,
        times_s=sample_times_s,
        t_inner_k=t_in_tuple,
        t_outer_k=t_out_tuple,
        t_mean_k=t_mean_tuple,
        q_initial_w_m2=q0,
        survives_30s_oxidation=t_in_tuple[-1] < mat.t_oxidation_k,
        survives_30s_creep_onset=t_in_tuple[-1] < mat.t_yield_drop_k,
    )
