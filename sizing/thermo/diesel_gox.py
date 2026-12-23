"""Diesel/GOX equilibrium and transport properties using Cantera (GRI-Mech 3.0 + graphite).

Cross-checked against RocketCEA US pump-diesel cards in /workspace/mr02/work/eval/output.txt
and /workspace/mr02/work/eval/DIESEL_CARD.md (reproduces T0, M(1/n), gamma_fr, c*_fr, and
condensed-carbon mass fraction to < 0.2%).

All model predictions are PREDICTED (no MR-02 hot-fire validation yet).
"""
from __future__ import annotations

import functools
import math
from dataclasses import dataclass

import cantera as ct
from scipy.optimize import brentq

R_UNIV = 8314.462618  # J/(kmol K), CODATA 2018
M_C = 12.011          # g/mol
M_H = 1.00794         # g/mol
M_O2 = 31.9988        # g/mol
T_REF = 298.15        # K, standard enthalpy reference temperature
CP_O2_295K = 918.0    # J/(kg K), ideal O2 near 293-298 K (NIST)


@dataclass(frozen=True)
class DieselCard:
    """Fuel formula unit CH_a and standard liquid enthalpy of formation at 298.15 K.

    Sources: /workspace/mr02/work/eval/DIESEL_CARD.md and DIESEL_PROPERTIES.md.
    """
    name: str
    h_per_c: float          # a in CH_a
    dhf_kj_mol: float       # liquid dHf at 298.15 K, kJ/mol of CH_a
    rho_kg_m3: float        # liquid density at ~15 C, kg/m3
    hhv_mj_kg: float        # gross heating value, MJ/kg
    source: str

    @property
    def m_unit_g_mol(self) -> float:
        return M_C + self.h_per_c * M_H

    @property
    def h_fuel_298_j_kg(self) -> float:
        return (self.dhf_kj_mol * 1000.0) / (self.m_unit_g_mol / 1000.0)


# Exact cards from /workspace/mr02/work/eval/DIESEL_CARD.md & output.txt
DIESEL_CARDS: dict[str, DieselCard] = {
    "DieselTyp": DieselCard(
        name="DieselTyp",
        h_per_c=1.8327,
        dhf_kj_mol=-15.17,
        rho_kg_m3=846.9,
        hhv_mj_kg=46.20,
        source="Mean of 4 measured US ULSD samples (D2-S1..S4), eval/DIESEL_CARD.md",
    ),
    "DieselS4": DieselCard(
        name="DieselS4",
        h_per_c=1.7841,
        dhf_kj_mol=-23.10,
        rho_kg_m3=858.0,
        hhv_mj_kg=45.29,
        source="TFLRF No.415 ULSD (low-T bound), eval/DIESEL_CARD.md",
    ),
    "DieselS1": DieselCard(
        name="DieselS1",
        h_per_c=1.8279,
        dhf_kj_mol=-0.86,
        rho_kg_m3=832.8,
        hhv_mj_kg=47.20,
        source="PNNL/CRC ULSD (high-T bound), eval/DIESEL_CARD.md",
    ),
    "D1Proxy": DieselCard(
        name="D1Proxy",
        h_per_c=1.9802,
        dhf_kj_mol=-29.81,
        rho_kg_m3=810.0,
        hhv_mj_kg=46.17,
        source="CRC-647 jet-fuel proxy for winter No. 1-D, eval/DIESEL_CARD.md",
    ),
}


@dataclass(frozen=True)
class GasState:
    """Equilibrium chamber state (gas + condensed graphite) with frozen expansion properties."""
    card: str
    pc_pa: float
    of_ratio: float
    t0_k: float             # adiabatic equilibrium chamber temperature, K
    mw_gas_kg_kmol: float   # mean molecular weight of gas phase only, kg/kmol
    m_1n_kg_kmol: float     # total mixture mass per mole of gas, M(1/n) = mw_gas / (1 - y_soot)
    r_eff_j_kgk: float      # effective mixture gas constant, R_univ / M(1/n), J/(kg K)
    y_soot: float           # condensed carbon C(gr) mass fraction
    cp_fr_j_kgk: float      # two-phase frozen constant-pressure specific heat, J/(kg K)
    gamma_fr: float         # two-phase frozen specific heat ratio, cp_fr / (cp_fr - r_eff)
    cstar_fr_m_s: float     # ideal frozen characteristic velocity, sqrt(R_eff * T0) / Gamma, m/s
    rho_mix_kg_m3: float    # chamber mixture density, Pc / (R_eff * T0) [neglecting solid vol], kg/m3
    mu_gas_pa_s: float      # gas-phase dynamic viscosity, Pa s
    k_gas_w_mk: float       # gas-phase thermal conductivity, W/(m K)
    pr_gas: float           # gas-phase Prandtl number, cp_gas * mu / k_gas
    cp_gas_j_kgk: float     # gas-phase cp, J/(kg K)
    top_species: dict[str, float]


def gamma_function(gamma: float) -> float:
    """Vandenkerckhove function Gamma(gamma) = sqrt(gamma) * (2/(gamma+1))^((gamma+1)/(2*(gamma-1)))."""
    if gamma <= 1.0:
        raise ValueError(f"gamma must be > 1.0, got {gamma}")
    return math.sqrt(gamma) * (2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))


def reactant_enthalpy_j_per_kg(
    of_ratio: float,
    card_name: str = "DieselTyp",
    t_ox_k: float = 293.15,
    t_fuel_k: float = 298.15,
    cp_fuel_j_kgk: float = 1900.0,
) -> float:
    """Total specific enthalpy of fuel + GOX reactants entering the chamber [J/kg]."""
    if of_ratio <= 0.0:
        raise ValueError(f"of_ratio must be > 0, got {of_ratio}")
    card = DIESEL_CARDS[card_name]
    h_fuel = card.h_fuel_298_j_kg + cp_fuel_j_kgk * (t_fuel_k - T_REF)
    h_ox = CP_O2_295K * (t_ox_k - T_REF)
    return (h_fuel + of_ratio * h_ox) / (1.0 + of_ratio)


def _tp_equilibrium(
    t_k: float,
    p_pa: float,
    x_init: dict[str, float],
    soot: bool = True,
) -> tuple[float, ct.Solution, ct.Solution | None, float]:
    gas = ct.Solution("gri30.yaml")
    gas.X = x_init
    gas.TP = t_k, p_pa
    if not soot:
        gas.equilibrate("TP")
        return gas.enthalpy_mass, gas, None, 0.0
    gr = ct.Solution("graphite.yaml")
    gr.TP = t_k, p_pa
    mix = ct.Mixture([(gas, 1.0), (gr, 0.0)])
    mix.T = t_k
    mix.P = p_pa
    mix.equilibrate("TP", solver="gibbs", max_steps=5000)
    m_gas = mix.phase_moles(0) * gas.mean_molecular_weight
    m_gr = mix.phase_moles(1) * gr.mean_molecular_weight
    m_tot = m_gas + m_gr
    h_mix = (m_gas * gas.enthalpy_mass + m_gr * gr.enthalpy_mass) / m_tot
    return h_mix, gas, gr, m_gr / m_tot


@functools.lru_cache(maxsize=256)
def equilibrium_state(
    pc_pa: float,
    of_ratio: float,
    card_name: str = "DieselTyp",
    t_ox_k: float = 293.15,
    t_fuel_k: float = 298.15,
    soot: bool = True,
) -> GasState:
    """Compute adiabatic HP equilibrium of diesel/GOX at (Pc, O/F) with condensed graphite.

    Method (same element-conservation root-find as eval/ct_check.py):
    Element totals (C, H, O per kg mixture) and reactant enthalpy h0 uniquely fix HP
    equilibrium. We initialize C2H2/H2/O2 with exact atom counts and solve h_eq(T, Pc) = h0.
    """
    if pc_pa <= 0.0:
        raise ValueError(f"pc_pa must be > 0, got {pc_pa}")
    if of_ratio <= 0.0:
        raise ValueError(f"of_ratio must be > 0, got {of_ratio}")

    card = DIESEL_CARDS[card_name]
    h0 = reactant_enthalpy_j_per_kg(of_ratio, card_name, t_ox_k=t_ox_k, t_fuel_k=t_fuel_k)

    # Atom balances per kg mixture
    m_fuel = 1.0 / (1.0 + of_ratio)
    mol_fuel = m_fuel / (card.m_unit_g_mol / 1000.0)
    atoms_c = 1.0 * mol_fuel
    atoms_h = card.h_per_c * mol_fuel
    n_o2 = (of_ratio * m_fuel) / (M_O2 / 1000.0)

    # Pack C, H into C2H2 + H2 (since a = H/C > 1 for all diesel cards, n_h2 > 0)
    n_c2h2 = atoms_c / 2.0
    n_h2 = (atoms_h - 2.0 * n_c2h2) / 2.0
    if n_h2 < 0.0:
        raise ValueError(f"Fuel H/C={card.h_per_c} < 1.0 not supported by C2H2/H2 initialization")
    x_init = {"C2H2": n_c2h2, "H2": n_h2, "O2": n_o2}

    def residual(t_k: float) -> float:
        return _tp_equilibrium(t_k, pc_pa, x_init, soot=soot)[0] - h0

    t0_k = brentq(residual, 500.0, 3800.0, xtol=0.05)
    _, gas, gr, y_soot = _tp_equilibrium(t0_k, pc_pa, x_init, soot=soot)

    mw_gas = float(gas.mean_molecular_weight)
    m_1n = mw_gas / (1.0 - y_soot)
    r_eff = R_UNIV / m_1n

    cp_gas = float(gas.cp_mass)
    cp_gr = float(gr.cp_mass) if gr is not None else 0.0
    cp_fr = (1.0 - y_soot) * cp_gas + y_soot * cp_gr
    gamma_fr = cp_fr / (cp_fr - r_eff)
    cstar_fr = math.sqrt(r_eff * t0_k) / gamma_function(gamma_fr)
    rho_mix = pc_pa / (r_eff * t0_k)  # solid graphite volume fraction ~ 1e-3, neglected

    mu_gas = float(gas.viscosity)
    k_gas = float(gas.thermal_conductivity)
    pr_gas = cp_gas * mu_gas / k_gas

    # Top species mass fractions (gas scaled by 1-y_soot, plus C(gr))
    y_map = {sp: float(y) * (1.0 - y_soot) for sp, y in zip(gas.species_names, gas.Y) if y > 1e-3}
    if y_soot > 1e-3:
        y_map["C(gr)"] = y_soot
    top_species = dict(sorted(y_map.items(), key=lambda kv: kv[1], reverse=True)[:7])

    return GasState(
        card=card_name,
        pc_pa=pc_pa,
        of_ratio=of_ratio,
        t0_k=t0_k,
        mw_gas_kg_kmol=mw_gas,
        m_1n_kg_kmol=m_1n,
        r_eff_j_kgk=r_eff,
        y_soot=y_soot,
        cp_fr_j_kgk=cp_fr,
        gamma_fr=gamma_fr,
        cstar_fr_m_s=cstar_fr,
        rho_mix_kg_m3=rho_mix,
        mu_gas_pa_s=mu_gas,
        k_gas_w_mk=k_gas,
        pr_gas=pr_gas,
        cp_gas_j_kgk=cp_gas,
        top_species=top_species,
    )
