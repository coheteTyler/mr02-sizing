"""MR-02 augmented spark-torch igniter (ASI) sizing model, diesel/GOX main gas generator.

Derivation: D_igniter.md (awaiting Laser sign-off). All outputs PREDICTED: no MR-02 igniter test exists.
Thermochemistry: live RocketCEA (NASA CEA) for torch and main-GG equilibrium states.
Run: cd /workspace/mr02/work && venv/bin/python -m sizing.igniter.model
"""
from __future__ import annotations

import json
import math
import sys
from dataclasses import asdict, dataclass
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
EVAL = HERE.parent.parent / "eval"
if str(EVAL) not in sys.path:
    sys.path.insert(0, str(EVAL))

import cantera as ct  # noqa: E402
import CoolProp.CoolProp as CP  # noqa: E402
import diesel_card as DC  # noqa: E402  registers DieselTyp (eval/DIESEL_CARD.md)
from rocketcea.cea_obj import CEA_Obj, add_new_fuel  # noqa: E402

# ---------------------------------------------------------------- constants
PSI = 6894.757293168          # Pa per psi
BAR = 1.0e5                   # Pa
ATM = 101325.0                # Pa
IN = 0.0254                   # m per inch
R_UNIV = 8314.462618          # J/(kmol K)
BTU_LB_R = 4186.8             # J/(kg K) per BTU/(lbm R)
MILLIPOISE = 1.0e-4           # Pa s
CAL_CM_S_K = 418.4            # W/(m K) per cal/(cm s K); CEA prints millical -> 0.4184
T_SUPPLY_K = 293.15           # K, assumed ambient supply temperature

# Gaseous propane reactant card at 298.15 K. RocketCEA's built-in C3H8/Propane card is LIQUID
# propane at its normal boiling point (231.08 K), which understates the reactant enthalpy of
# vapor propane. Enthalpy = CEA thermo.inp gaseous C3H8 value, Hf = -104680 J/mol (TRC 10/85).
add_new_fuel("GC3H8", "fuel C3H8 C 3 H 8\nh,kj/mol=-104.68 t(k)=298.15\n")

# ---------------------------------------------------------------- main GG baseline (task brief; design_point.json)
MAIN_MDOT = 0.100             # kg/s
MAIN_OF = 0.282
MAIN_PC_BAR = 5.0
MAIN_PC_MAX_BAR = 6.0
MAIN_FUEL = "DieselTyp"

# GOX supply: 125 psig welding-bottle regulator set point (brief). SR 700 droop value from feed/feed_budget.py.
P_GOX_SET_PA = 125.0 * PSI + ATM
P_GOX_DROOP_PA = 118.3 * PSI + ATM

# ---------------------------------------------------------------- drill table (same published values as injector/drills.py)
NUMBER = {80: .0135, 79: .0145, 78: .0160, 77: .0180, 76: .0200, 75: .0210, 74: .0225, 73: .0240, 72: .0250,
          71: .0260, 70: .0280, 69: .0292, 68: .0310, 67: .0320, 66: .0330, 65: .0350, 64: .0360, 63: .0370,
          62: .0380, 61: .0390, 60: .0400, 59: .0410, 58: .0420, 57: .0430, 56: .0465, 55: .0520, 54: .0550,
          53: .0595, 52: .0635, 51: .0670, 50: .0700, 49: .0730, 48: .0760, 47: .0785, 46: .0810, 45: .0820,
          44: .0860, 43: .0890, 42: .0935, 41: .0960, 40: .0980, 39: .0995, 38: .1015, 37: .1040, 36: .1065,
          35: .1100, 34: .1110, 33: .1130, 32: .1160, 31: .1200, 30: .1285, 29: .1360, 28: .1405, 27: .1440,
          26: .1470, 25: .1495, 24: .1520, 23: .1540, 22: .1570, 21: .1590, 20: .1610, 19: .1660, 18: .1695,
          17: .1730, 16: .1770, 15: .1800, 14: .1820, 13: .1850, 12: .1890, 11: .1910, 10: .1935, 9: .1960,
          8: .1990, 7: .2010, 6: .2040, 5: .2055, 4: .2090, 3: .2130, 2: .2210, 1: .2280}
LETTER = dict(zip("ABCDEFGHIJKLMNOPQRSTUVWXYZ",
                  [.234, .238, .242, .246, .250, .257, .261, .266, .272, .277, .281, .290, .295,
                   .302, .316, .323, .332, .339, .348, .358, .368, .377, .386, .397, .404, .413]))


def frac_label(n64: int) -> str:
    f = Fraction(n64, 64)
    if f.numerator >= f.denominator:
        whole, rem = divmod(f.numerator, f.denominator)
        return f"{whole} in" if rem == 0 else f"{whole}-{rem}/{f.denominator} in"
    return f"{f.numerator}/{f.denominator} in"


def drill_catalog() -> list[tuple[str, float]]:
    """All standard drills (fractional 1/64 steps, number, letter): (label, diameter in inches)."""
    out = [(frac_label(n), n / 64) for n in range(1, 65)]
    out += [(f"#{k}", v) for k, v in NUMBER.items()]
    out += [(k, v) for k, v in LETTER.items()]
    return out


def drill_str(label: str, d_in: float) -> str:
    return f"{label} ({d_in * 25.4:.3f} mm)"


def nearest_drill(d_m: float, fractional_only: bool = False) -> tuple[str, float]:
    cat = [(frac_label(n), n / 64) for n in range(1, 65)] if fractional_only else drill_catalog()
    d_in = d_m / IN
    return min(cat, key=lambda t: abs(t[1] - d_in))


def drill_by_label(label: str) -> float:
    for lab, d in drill_catalog():
        if lab == label:
            return d * IN
    raise KeyError(label)


def area(d_m: float) -> float:
    return math.pi * d_m * d_m / 4.0


# ---------------------------------------------------------------- thermochemistry (RocketCEA)
FUELS = {
    "propane": "GC3H8",
    "methane": "GCH4",
    "diesel": "DieselTyp",
}
_cea_cache: dict[str, CEA_Obj] = {}


def cea(fuel: str) -> CEA_Obj:
    name = FUELS.get(fuel, fuel)
    if name not in _cea_cache:
        _cea_cache[name] = CEA_Obj(oxName="GOX", fuelName=name)
    return _cea_cache[name]


@dataclass(frozen=True)
class TorchState:
    fuel: str
    pc_pa: float
    of_ratio: float
    t0_k: float
    cstar_eq_m_s: float
    mw_gas: float
    m_1n: float
    gamma_fr: float
    rho0: float
    soot_mass_frac: float
    cp_fr: float
    mu_pa_s: float
    k_w_mk: float
    pr: float

    @property
    def r_eff(self) -> float:
        return R_UNIV / self.m_1n


def torch_state(fuel: str, pc_pa: float, of_ratio: float) -> TorchState:
    """Equilibrium chamber state from live RocketCEA. Frozen gamma from frozen cp and R = R_univ/M(1/n)."""
    c = cea(fuel)
    pc = pc_pa / PSI
    t0 = c.get_Tcomb(pc, of_ratio) / 1.8
    cstar = c.get_Cstar(pc, of_ratio) * 0.3048
    mw, _ = c.get_Chamber_MolWt_gamma(pc, of_ratio, 1.0)
    rho = c.get_Chamber_Density(pc, of_ratio, 1.0) * 16.018463
    m_1n = rho * R_UNIV * t0 / pc_pa           # total mass per mole of gas (handles condensed carbon)
    cp_fr = c.get_Chamber_Cp(pc, of_ratio, 1.0, 1) * BTU_LB_R
    r_eff = R_UNIV / m_1n
    gamma_fr = cp_fr / (cp_fr - r_eff)
    sp = c.get_SpeciesMassFractions(pc, of_ratio, 1.0)[1]
    soot = float(sp["C(gr)"][0]) if "C(gr)" in sp else 0.0
    cp_t, visc, cond, pr = c.get_Chamber_Transport(pc, of_ratio, 1.0, 1)
    return TorchState(fuel, pc_pa, of_ratio, t0, cstar, mw, m_1n, gamma_fr, rho, soot,
                      cp_fr, visc * MILLIPOISE, cond * 1e-3 * CAL_CM_S_K, pr)


def stoich_of(fuel: str) -> float:
    return float(cea(fuel).getMRforER(ERphi=1.0))


# ---------------------------------------------------------------- heat release (LHV basis)
_FUEL_ATOMS = {  # C, H per mole, molar mass g/mol, reactant temperature basis
    "propane": (3, 8, 44.09562),
    "methane": (1, 4, 16.0428),
    "diesel": (1, DC.CARDS["DieselTyp"].a, DC.CARDS["DieselTyp"].m_unit * 1000.0),
}


def heat_release_j_kg(fuel: str, of_ratio: float, pc_pa: float) -> float:
    """Chemical heat released per kg of propellant mixture, LHV basis (products as ideal gas at 298.15 K,
    water as vapor; condensed graphite allowed). q = h_reactants - h_products,eq(298.15 K).

    Reactant enthalpy from RocketCEA (get_Chamber_H). Product equilibrium at 298.15 K from Cantera
    GRI-Mech 3.0 + graphite. Element balance from the fuel formula and O/F.
    """
    h_react = cea(fuel).get_Chamber_H(pc_pa / PSI, of_ratio, 1.0) * 2326.0
    n_c, n_h, m_f = _FUEL_ATOMS[fuel]
    m_fuel = 1.0 / (1.0 + of_ratio)
    nC = m_fuel / (m_f / 1000.0) * n_c
    nH = m_fuel / (m_f / 1000.0) * n_h
    nO = of_ratio * m_fuel / (31.9988 / 1000.0) * 2.0
    x = {"CO2": min(nC, nO / 2.0)}
    x["C2H2"] = max(nC - x["CO2"], 0.0) / 2.0
    x["H2"] = max(nH - 2.0 * x["C2H2"], 0.0) / 2.0
    rem_o = nO - 2.0 * x["CO2"]
    if rem_o > 0:
        x["O2"] = rem_o / 2.0
    gas = ct.Solution("gri30.yaml")
    gas.TP = 298.15, pc_pa
    gas.X = x
    gr = ct.Solution("graphite.yaml")
    gr.TP = 298.15, pc_pa
    mix = ct.Mixture([(gas, 1.0), (gr, 0.0)])
    mix.T, mix.P = 298.15, pc_pa
    mix.equilibrate("TP", solver="auto", max_steps=5000)
    m_g = mix.phase_moles(0) * gas.mean_molecular_weight
    m_s = mix.phase_moles(1) * gr.mean_molecular_weight
    h_prod = (m_g * gas.enthalpy_mass + m_s * gr.enthalpy_mass) / (m_g + m_s)
    return h_react - h_prod


def fuel_lhv_j_kg(fuel: str) -> float:
    """LHV of the fuel alone: heat release at stoichiometric O/F times (1 + O/F_st)."""
    of_st = stoich_of(fuel)
    return heat_release_j_kg(fuel, of_st, 5 * BAR) * (1.0 + of_st)


# ---------------------------------------------------------------- gas dynamics
def critical_ratio(gamma: float) -> float:
    """Upstream/downstream pressure ratio at which an isentropic nozzle or orifice chokes."""
    return ((gamma + 1.0) / 2.0) ** (gamma / (gamma - 1.0))


def gamma_function(gamma: float) -> float:
    return math.sqrt(gamma) * (2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))


def gas_orifice_mdot(cd: float, a_m2: float, p_up: float, p_dn: float, t_k: float,
                     gamma: float, r_spec: float) -> float:
    """Isentropic compressible orifice flow, choked or unchoked (Sutton & Biblarz ch. 3)."""
    if p_dn >= p_up:
        return 0.0
    pr = p_dn / p_up
    pr_crit = 1.0 / critical_ratio(gamma)
    if pr <= pr_crit:
        f = math.sqrt(gamma) * (2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))
    else:
        f = math.sqrt(2.0 * gamma / (gamma - 1.0) * (pr ** (2.0 / gamma) - pr ** ((gamma + 1.0) / gamma)))
    return cd * a_m2 * p_up / math.sqrt(r_spec * t_k) * f


def orifice_area_for_mdot(mdot: float, cd: float, p_up: float, p_dn: float, t_k: float,
                          gamma: float, r_spec: float) -> float:
    return a_m2_from(gas_orifice_mdot(cd, 1.0, p_up, p_dn, t_k, gamma, r_spec), mdot)


def a_m2_from(mdot_per_area: float, mdot: float) -> float:
    if mdot_per_area <= 0:
        raise ValueError("no flow: upstream pressure must exceed downstream pressure")
    return mdot / mdot_per_area


SUPPLY_GAS = {
    "propane": ("Propane",),
    "methane": ("Methane",),
    "GOX": ("Oxygen",),
}


def supply_props(name: str, p_pa: float, t_k: float = T_SUPPLY_K) -> tuple[float, float]:
    fluid = SUPPLY_GAS[name][0]
    p_eval = p_pa
    if fluid == "Propane":  # avoid the two-phase boundary at saturation
        p_eval = min(p_pa, 0.95 * propane_vapor_pressure_pa(t_k))
    cp = CP.PropsSI("Cpmass", "T", t_k, "P", p_eval, fluid)
    cv = CP.PropsSI("Cvmass", "T", t_k, "P", p_eval, fluid)
    m = CP.PropsSI("M", "", 0, "", 0, fluid)
    return cp / cv, R_UNIV / (m * 1000.0)


def propane_vapor_pressure_pa(t_k: float) -> float:
    return float(CP.PropsSI("P", "T", t_k, "Q", 0, "Propane"))


# ---------------------------------------------------------------- thermal: torch tube wall
SS304 = dict(rho=7900.0, cp=530.0, k=19.5, t_oxid=1143.15, t_melt=1673.15)  # cooling/cooling.py MATERIALS


def bartz_sigma(t_w: float, t0: float, gamma: float, mach: float) -> float:
    m_term = 1.0 + 0.5 * (gamma - 1.0) * mach * mach
    return (0.5 * (t_w / t0) * m_term + 0.5) ** (-0.68) * (m_term ** (-0.12))


def bartz_hg(st: TorchState, pc_pa: float, cstar_eff: float, d_t: float, d_local: float,
             mach: float, t_w: float) -> float:
    """Bartz (1957) gas-side coefficient; Dt/Rc = 1 assumed (unknown contour)."""
    sig = bartz_sigma(t_w, st.t0_k, st.gamma_fr, mach)
    base = ((0.026 / d_t ** 0.2)
            * (st.mu_pa_s ** 0.2 * st.cp_fr / st.pr ** 0.6)
            * (pc_pa / cstar_eff) ** 0.8)
    return base * ((d_t / d_local) ** 2) ** 0.9 * sig


def subsonic_mach_from_area_ratio(eps_c: float, gamma: float) -> float:
    """Subsonic root of the isentropic area-Mach relation, A/At = eps_c."""
    if eps_c <= 1.0:
        return 1.0
    def f(m):
        return (1.0 / m) * ((2.0 + (gamma - 1.0) * m * m) / (gamma + 1.0)) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0))) - eps_c
    return brentq(f, 1e-4, 1.0)


def wall_transient(st: TorchState, pc_pa: float, d_t: float, d_bore: float, t_wall: float,
                   t_end: float, station: str = "throat", n_nodes: int = 21,
                   t_init: float = 293.15, eta_cstar: float = 0.90) -> dict:
    """1D radial transient conduction in the torch tube wall (method of lines), adiabatic outside.

    Inner surface: Bartz convection from the recovery temperature. Outer surface: adiabatic
    (conservative for a 1-3 s pulse). Returns inner and outer wall temperature histories.
    """
    gam = st.gamma_fr
    if station == "throat":
        mach, d_local = 1.0, d_t
    else:
        mach, d_local = subsonic_mach_from_area_ratio((d_bore / d_t) ** 2, gam), d_bore
    r_rec = st.pr ** (1.0 / 3.0)
    t_aw = st.t0_k * (1.0 + 0.5 * r_rec * (gam - 1.0) * mach * mach) / (1.0 + 0.5 * (gam - 1.0) * mach * mach)
    r_in = d_local / 2.0
    r_out = r_in + t_wall
    r = np.linspace(r_in, r_out, n_nodes)
    dr = r[1] - r[0]
    alpha = SS304["k"] / (SS304["rho"] * SS304["cp"])
    cstar_eff = eta_cstar * st.cstar_eq_m_s

    def rhs(t, tw):
        hg = bartz_hg(st, pc_pa, cstar_eff, d_t, d_local, mach, tw[0])
        d = np.empty_like(tw)
        # node 0: half control volume at inner surface, convection in
        v0 = ((r[0] + dr / 2) ** 2 - r[0] ** 2) / 2
        d[0] = (hg * r[0] * (t_aw - tw[0]) + SS304["k"] * (r[0] + dr / 2) * (tw[1] - tw[0]) / dr) / (
            SS304["rho"] * SS304["cp"] * v0)
        for i in range(1, n_nodes - 1):
            rp, rm = r[i] + dr / 2, r[i] - dr / 2
            d[i] = (rp * (tw[i + 1] - tw[i]) / dr - rm * (tw[i] - tw[i - 1]) / dr) * alpha / (r[i] * dr)
        vn = (r[-1] ** 2 - (r[-1] - dr / 2) ** 2) / 2
        d[-1] = SS304["k"] * (r[-1] - dr / 2) * (tw[-2] - tw[-1]) / dr / (SS304["rho"] * SS304["cp"] * vn)
        return d

    ts = np.linspace(0.0, t_end, int(round(t_end / 0.05)) + 1)
    sol = solve_ivp(rhs, (0.0, t_end), np.full(n_nodes, t_init), t_eval=ts, method="BDF", rtol=1e-6, atol=1e-6)
    hg0 = bartz_hg(st, pc_pa, cstar_eff, d_t, d_local, mach, t_init)
    return dict(station=station, mach=mach, t_aw_k=t_aw, hg_initial=hg0,
                biot_initial=hg0 * t_wall / SS304["k"], times_s=sol.t.tolist(),
                t_inner_k=sol.y[0].tolist(), t_outer_k=sol.y[-1].tolist())


def time_to_temperature(hist: dict, t_limit: float, key: str = "t_inner_k") -> float | None:
    t = np.array(hist["times_s"])
    y = np.array(hist[key])
    idx = np.where(y >= t_limit)[0]
    if len(idx) == 0:
        return None
    i = idx[0]
    if i == 0:
        return 0.0
    return float(np.interp(t_limit, [y[i - 1], y[i]], [t[i - 1], t[i]]))


# ---------------------------------------------------------------- coupled operating point
@dataclass(frozen=True)
class OperatingPoint:
    pc_pa: float
    of_ratio: float
    mdot_fuel: float
    mdot_ox: float
    mdot_total: float
    cstar_eq_m_s: float
    t0_k: float
    fuel_choked: bool
    ox_choked: bool
    stiffness_fuel: float
    stiffness_ox: float


def solve_operating_point(fuel: str, a_fuel_m2: float, a_ox_m2: float, a_throat_m2: float,
                         p_fuel_pa: float, p_ox_pa: float, cd_fuel: float = 0.70, cd_ox: float = 0.70,
                         cd_throat: float = 0.97, eta_cstar: float = 0.90,
                         t_fuel_k: float = T_SUPPLY_K, t_ox_k: float = T_SUPPLY_K) -> OperatingPoint:
    """Steady igniter state: injector flows (compressible, choked or not) balanced against choked-throat outflow.

    Unknowns Pc and O/F. Outer loop on Pc (brentq on mass balance), inner loop on O/F (fixed point).
    """
    gf, rf = supply_props(fuel, p_fuel_pa, t_fuel_k)
    go, ro = supply_props("GOX", p_ox_pa, t_ox_k)

    def flows(pc):
        mf = gas_orifice_mdot(cd_fuel, a_fuel_m2, p_fuel_pa, pc, t_fuel_k, gf, rf)
        mo = gas_orifice_mdot(cd_ox, a_ox_m2, p_ox_pa, pc, t_ox_k, go, ro)
        return mf, mo

    def state_at(pc):
        mf, mo = flows(pc)
        of = mo / mf
        for _ in range(60):
            st = torch_state(fuel, pc, of)
            mt = cd_throat * pc * a_throat_m2 / (eta_cstar * st.cstar_eq_m_s)
            # outflow depends weakly on O/F; O/F itself fixed by feed pressures, so one pass is exact
            break
        return mf, mo, of, mt, st

    def resid(pc):
        mf, mo, of, mt, st = state_at(pc)
        return mf + mo - mt

    lo = 1.05 * ATM
    hi = min(p_fuel_pa, p_ox_pa) * 0.9999
    pc = brentq(resid, lo, hi, xtol=1.0)
    mf, mo, of, mt, st = state_at(pc)
    return OperatingPoint(pc, of, mf, mo, mf + mo, st.cstar_eq_m_s, st.t0_k,
                          p_fuel_pa / pc >= critical_ratio(gf), p_ox_pa / pc >= critical_ratio(go),
                          (p_fuel_pa - pc) / pc, (p_ox_pa - pc) / pc)


# ---------------------------------------------------------------- spark ignitability of the fuel
# Literature inputs (see D_igniter.md for sources and labels)
DIESEL_FLASH_MIN_K = 52.0 + 273.15      # ASTM D975 No. 2-D minimum flash point, 52 C (Chevron via KasperCalc)
DIESEL_LFL_VOL_PCT = 0.6               # diesel fuel LFL in air, vol % (explosionresearch table)
DIESEL_UFL_VOL_PCT = 7.5               # diesel fuel UFL in air, vol %
# Flammability in oxygen, vol % fuel (EICS oxygen-enrichment table; secondary source)
FLAMM_O2 = {"propane": (2.3, 55.0), "methane": (5.2, 79.0)}
FLAMM_AIR = {"propane": (2.1, 9.5), "methane": (5.0, 15.0)}
MIE_AIR_MJ = {"propane": 0.25, "methane": 0.21}     # explosionresearch table
MIE_O2_MJ = {"propane": 0.0021}                     # propane in pure oxygen, same table
JET_A_MIE_MJ = {25.0: 100e3, 52.0: 40.0, 60.0: 0.65}  # Jet A / kerosene MIE vs fuel temperature (Bane 2011 citing Lee & Shepherd 2000)
FUEL_MW = {"propane": 44.09562, "methane": 16.0428}
M_O2 = 31.9988


def nc12_vapor_pressure_pa(t_k: float) -> float:
    """n-dodecane saturation pressure, CoolProp. Surrogate for the least volatile part of diesel; diesel
    contains lighter fractions, so real diesel vapor pressure is higher (0.04-0.4 kPa at 40 C, SDS values)."""
    return float(CP.PropsSI("P", "T", t_k, "Q", 0, "n-Dodecane"))


def saturated_mole_fraction(p_sat: float, p_total: float) -> float:
    return p_sat / p_total


def of_from_fuel_vol_pct(vol_pct: float, fuel: str) -> float:
    x = vol_pct / 100.0
    return (1.0 - x) / x * M_O2 / FUEL_MW[fuel]


def diesel_vapor_margin(t_k: float, p_total: float = ATM) -> dict:
    """Ratio of equilibrium n-dodecane vapor mole fraction to the diesel LFL mole fraction."""
    y = saturated_mole_fraction(nc12_vapor_pressure_pa(t_k), p_total)
    return dict(t_k=t_k, p_sat_pa=nc12_vapor_pressure_pa(t_k), y_sat=y,
                y_over_lfl=y / (DIESEL_LFL_VOL_PCT / 100.0))


def solve_with_back_pressure(fuel: str, a_fuel_m2: float, a_ox_m2: float, a_throat_m2: float,
                            p_fuel_pa: float, p_ox_pa: float, p_back_pa: float,
                            cd_fuel: float = 0.70, cd_ox: float = 0.70, cd_throat: float = 0.97,
                            eta_cstar: float = 0.90) -> dict:
    """Igniter state when the torch exhausts into a main chamber at p_back_pa.

    Throat flow uses the isentropic nozzle relation with the frozen gamma (choked if
    Pc/p_back >= critical ratio, otherwise subsonic with exit pressure = p_back).
    eta_cstar < 1 lowers the effective c*, which raises throat mass flow at a given Pc; applied as cd_throat / eta_cstar, matching solve_operating_point.
    """
    gf, rf = supply_props(fuel, p_fuel_pa)
    go, ro = supply_props("GOX", p_ox_pa)

    def balance(pc):
        mf = gas_orifice_mdot(cd_fuel, a_fuel_m2, p_fuel_pa, pc, T_SUPPLY_K, gf, rf)
        mo = gas_orifice_mdot(cd_ox, a_ox_m2, p_ox_pa, pc, T_SUPPLY_K, go, ro)
        st = torch_state(fuel, pc, mo / mf)
        mt = gas_orifice_mdot(cd_throat / eta_cstar, a_throat_m2, pc, p_back_pa, st.t0_k, st.gamma_fr, st.r_eff)
        return mf, mo, mt, st

    lo = p_back_pa * 1.0001
    hi = min(p_fuel_pa, p_ox_pa) * 0.9999
    if balance(lo)[0] + balance(lo)[1] - balance(lo)[2] < 0:
        return dict(reverse_or_zero=True, pc_pa=p_back_pa)
    pc = brentq(lambda p: sum(balance(p)[:2]) - balance(p)[2], lo, hi, xtol=1.0)
    mf, mo, mt, st = balance(pc)
    return dict(reverse_or_zero=False, pc_pa=pc, of_ratio=mo / mf, mdot_total=mf + mo,
                mdot_fuel=mf, mdot_ox=mo, t0_k=st.t0_k, p_back_pa=p_back_pa,
                throat_choked=pc / p_back_pa >= critical_ratio(st.gamma_fr),
                pressure_ratio=pc / p_back_pa)
