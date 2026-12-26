"""MR-02 coupled steady-state operating point with Monte-Carlo uncertainty propagation.

MR-02 is Laser's own diesel/GOX gas generator. Derivations: D_uncertainty.md.
Every result is PREDICTED until checked by cold flow or hot fire.

Physics chain (fixed hardware, fixed regulated supply pressures):
  regulator outlets -> line + check-valve losses -> injector manifolds
  -> diesel 4 x 1/16 in (1.588 mm) incompressible orifices and GOX 2 x 5/32 in (3.969 mm)
     compressible orifices (unchoked or choked) -> chamber -> choked 5/8 in (15.875 mm) throat.
The unknowns (mdot_diesel, mdot_gox, Pc) are solved together; O/F follows from the two flows.

Run:  /workspace/mr02/work/venv/bin/python -m sizing.uncertainty.model
"""
from __future__ import annotations

import json
import math
import sys
import time
from dataclasses import dataclass, asdict, replace
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import qmc, spearmanr

HERE = Path(__file__).resolve().parent
WORK = HERE.parents[1]
if str(WORK) not in sys.path:
    sys.path.insert(0, str(WORK))

from sizing.thermo import equilibrium_state  # noqa: E402
from sizing.feed import feed_budget as fb  # noqa: E402
from sizing.chamber.chamber import PIPE_SPECS, subsonic_mach_from_area_ratio  # noqa: E402
from sizing.cooling.cooling import simulate_transient_wall  # noqa: E402
from sizing.throat.throat import evaluate_turbine_match  # noqa: E402

IN = 0.0254
P_ATM = 101325.0
CHAMBER_LENGTH = 18.0 * IN        # 18 in (457.2 mm), design_point/DESIGN_POINT.md

# ---------------------------------------------------------------- baseline hardware / feeds
N_DIESEL = 4
D_DIESEL_IN = 1.0 / 16.0          # 1/16 in (1.588 mm)
N_GOX = 2
D_GOX_IN = 5.0 / 32.0             # 5/32 in (3.969 mm)
D_THROAT_IN = 5.0 / 8.0           # 5/8 in (15.875 mm)
CD_DIESEL = 0.738                 # Lichtarowicz L/d = 4 sharp orifice, derated (feed_budget.py)
CD_GOX = 0.773                    # task brief value (feed_budget.py uses 0.75; flagged)
CD_THROAT = 0.97
ETA_CSTAR = 0.90
P_DIESEL_REG = 6.692e5            # Pa abs, feed_budget 5 bar design supply (incl. line + check)
P_GOX_REG = 6.725e5               # Pa abs, feed_budget 5 bar design regulator outlet
CHECK_CRACK_PA = 0.35e5           # feed_budget.py check_crack_bar
T_DIESEL_NOM_C = 15.0             # density basis 846.9 kg/m3 at 15 C (eval/DIESEL_PROPERTIES.md)
RHO_DIESEL_15C = 846.9
DRHO_DT = -0.697                  # kg/(m3 K), NREL ULSD-A ASTM D7042 fit slope (KasperCalc summary)
MU_DIESEL_NOM = fb.MU_DIESEL      # 2.3e-3 Pa s, feed_budget.py
# NREL ULSD-A dynamic viscosity anchors (KasperCalc table), mPa s
_MU_T = np.array([10.0, 20.0, 30.0, 40.0])
_MU_V = np.array([6.0326, 4.4306, 3.4037, 2.6904])
K_RING = 1.4653030793133206       # 15/16 in (23.812 mm) central-orifice ring, turbulence_gen/results.json R2
DC_RING = 1.25 * IN               # bore used by turbulence_gen
GAMMA_O = fb.GAMMA_GOX
R_O = fb.R_GOX
T_O = fb.T_GOX_K


def diesel_density(t_c: float, rho_15c: float = RHO_DIESEL_15C) -> float:
    return rho_15c + DRHO_DT * (t_c - 15.0)


def diesel_viscosity(t_c: float) -> float:
    """Scale the feed-budget nominal viscosity by the NREL ULSD-A viscosity ratio to 15 C."""
    lt = np.log(np.interp(t_c, _MU_T, _MU_V))
    l15 = np.log(np.interp(15.0, _MU_T, _MU_V))
    return MU_DIESEL_NOM * math.exp(lt - l15)


def area(n: int, d_m: float) -> float:
    return n * 0.25 * math.pi * d_m * d_m


# ---------------------------------------------------------------- thermo table
class ThermoTable:
    """Bilinear interpolation of Cantera diesel/GOX equilibrium over (O/F, Pc).

    Grid: O/F 0.15..0.60 step 0.01, Pc 2.0..10.0 bar step 0.5 bar. Live Cantera is ~0.38 s per
    state, so 10,000 samples x several solver iterations need a table. Interpolation error is
    checked against live Cantera at off-grid points in test_uncertainty.py.
    """

    KEYS = ("t0_k", "cstar_fr_m_s", "gamma_fr", "cp_fr_j_kgk", "r_eff_j_kgk",
            "rho_mix_kg_m3", "mu_gas_pa_s", "k_gas_w_mk", "pr_gas", "cp_gas_j_kgk")

    def __init__(self, of_grid=None, pc_grid=None, cache: Path | None = None):
        self.of = np.arange(0.15, 0.6001, 0.01) if of_grid is None else np.asarray(of_grid)
        self.pc = np.arange(2.0e5, 10.0e5 + 1, 0.5e5) if pc_grid is None else np.asarray(pc_grid)
        default_cache = cache is None
        cache = HERE / "thermo_table.npz" if cache is None else cache
        portable = HERE / "thermo_table.json"
        if cache.exists():
            with np.load(cache) as z:
                if np.array_equal(z["of"], self.of) and np.array_equal(z["pc"], self.pc):
                    self.tab = {k: z[k] for k in self.KEYS}
                    return
        if default_cache and portable.exists():
            z = json.loads(portable.read_text())
            if np.array_equal(z["of"], self.of) and np.array_equal(z["pc"], self.pc):
                self.tab = {k: np.asarray(z[k], dtype=float) for k in self.KEYS}
                return
        self.tab = {k: np.zeros((len(self.of), len(self.pc))) for k in self.KEYS}
        for i, of in enumerate(self.of):
            for j, pc in enumerate(self.pc):
                g = equilibrium_state(float(pc), float(of))
                for k in self.KEYS:
                    self.tab[k][i, j] = getattr(g, k)
        np.savez(cache, of=self.of, pc=self.pc, **self.tab)

    def _w(self, of: float, pc: float):
        if not (self.of[0] <= of <= self.of[-1]):
            raise ValueError(f"O/F {of:.4f} outside thermo table [{self.of[0]}, {self.of[-1]}]")
        if not (self.pc[0] <= pc <= self.pc[-1]):
            raise ValueError(f"Pc {pc:.0f} Pa outside thermo table")
        i = min(np.searchsorted(self.of, of, side="right") - 1, len(self.of) - 2)
        j = min(np.searchsorted(self.pc, pc, side="right") - 1, len(self.pc) - 2)
        i, j = max(i, 0), max(j, 0)
        a = (of - self.of[i]) / (self.of[i + 1] - self.of[i])
        b = (pc - self.pc[j]) / (self.pc[j + 1] - self.pc[j])
        return i, j, a, b

    def get(self, key: str, of: float, pc: float) -> float:
        i, j, a, b = self._w(of, pc)
        t = self.tab[key]
        return float((1 - a) * ((1 - b) * t[i, j] + b * t[i, j + 1])
                     + a * ((1 - b) * t[i + 1, j] + b * t[i + 1, j + 1]))

    def state(self, of: float, pc: float):
        """GasState-like object (SimpleNamespace) built from interpolated values, for cooling."""
        from types import SimpleNamespace
        vals = {k: self.get(k, of, pc) for k in self.KEYS}
        # density scales linearly with Pc at fixed composition; interpolate rho/Pc to keep ideal-gas scaling
        rho_over_p = self.get("rho_mix_kg_m3", of, pc) / pc
        vals["rho_mix_kg_m3"] = rho_over_p * pc
        return SimpleNamespace(pc_pa=pc, of_ratio=of, **vals)


# ---------------------------------------------------------------- inputs
@dataclass(frozen=True)
class Inputs:
    d_diesel_err_in: float = 0.0      # diesel hole diameter error, in
    d_gox_err_in: float = 0.0
    d_throat_err_in: float = 0.0     # throat drill diameter error, in
    throat_eff_err_mm: float = 0.0   # thermal growth / soot fouling effective diameter change, mm
    cd_diesel: float = CD_DIESEL
    cd_gox: float = CD_GOX
    cd_throat: float = CD_THROAT
    p_diesel_reg_pa: float = P_DIESEL_REG
    p_gox_reg_pa: float = P_GOX_REG
    t_diesel_c: float = T_DIESEL_NOM_C
    eta_cstar: float = ETA_CSTAR
    rho_diesel_15c: float = RHO_DIESEL_15C

    @property
    def d_diesel_m(self) -> float:
        return (D_DIESEL_IN + self.d_diesel_err_in) * IN

    @property
    def d_gox_m(self) -> float:
        return (D_GOX_IN + self.d_gox_err_in) * IN

    @property
    def d_throat_m(self) -> float:
        return (D_THROAT_IN + self.d_throat_err_in) * IN + self.throat_eff_err_mm * 1e-3


# ---------------------------------------------------------------- feed side
def _diesel_line_dp(mdot: float, rho: float, mu: float) -> float:
    _, d_id = fb.TUBES_M["3/8_OD_x_0.035"]
    k = fb.K_BALL_VALVE + fb.K_CHECK_VALVE + fb.K_FILTER + 3 * fb.K_ELBOW_90 + fb.K_ENTRANCE + fb.K_EXIT
    return fb.line_pressure_drop_pa(mdot, rho, mu, d_id, 6.0 * fb.FT_TO_M, k)[0]


def _gox_line_dp(mdot: float, p_man_guess: float) -> float:
    _, d_id = fb.TUBES_M["1/2_OD_x_0.035"]
    k = fb.K_BALL_VALVE + fb.K_CHECK_VALVE + 2 * fb.K_ELBOW_90 + fb.K_ENTRANCE + fb.K_EXIT
    rho0 = p_man_guess / (R_O * T_O)
    return fb.line_pressure_drop_pa(mdot, rho0, fb.MU_GOX, d_id, 6.0 * fb.FT_TO_M, k)[0]


def diesel_flow(pc: float, x: Inputs) -> dict:
    """Diesel mass flow at chamber pressure Pc from a fixed regulator pressure.

    P_man = P_reg - dP_line(mdot) - dP_check;  mdot = Cd A sqrt(2 rho (P_man - Pc)).
    """
    rho = diesel_density(x.t_diesel_c, x.rho_diesel_15c)
    mu = diesel_viscosity(x.t_diesel_c)
    cda = x.cd_diesel * area(N_DIESEL, x.d_diesel_m)
    avail = x.p_diesel_reg_pa - CHECK_CRACK_PA - pc
    if avail <= 0.0:
        return dict(mdot=0.0, p_man=pc, dp_inj=0.0, u_vc=0.0, rho=rho)

    def resid(mdot):
        if mdot <= 0.0:
            return cda * math.sqrt(2.0 * rho * avail)
        p_man = x.p_diesel_reg_pa - CHECK_CRACK_PA - _diesel_line_dp(mdot, rho, mu)
        return cda * math.sqrt(2.0 * rho * max(p_man - pc, 0.0)) - mdot

    hi = cda * math.sqrt(2.0 * rho * avail)
    mdot = brentq(resid, 0.0, hi, xtol=1e-12) if hi > 0 else 0.0
    p_man = x.p_diesel_reg_pa - CHECK_CRACK_PA - _diesel_line_dp(mdot, rho, mu)
    dp = p_man - pc
    return dict(mdot=mdot, p_man=p_man, dp_inj=dp, u_vc=math.sqrt(2.0 * max(dp, 0.0) / rho), rho=rho)


def gox_flow(pc: float, x: Inputs) -> dict:
    """GOX mass flow at Pc from a fixed regulator pressure, compressible orifice (both branches)."""
    cda = x.cd_gox * area(N_GOX, x.d_gox_m)
    if x.p_gox_reg_pa - CHECK_CRACK_PA <= pc:
        return dict(mdot=0.0, p_man=pc, dp_inj=0.0, mach=0.0, u_exit=0.0, rho_exit=pc / (R_O * T_O), choked=False)
    p_man = x.p_gox_reg_pa - CHECK_CRACK_PA
    for _ in range(50):
        mdot = cda * fb.gas_mass_flux(p_man, pc, T_O)
        p_new = x.p_gox_reg_pa - CHECK_CRACK_PA - _gox_line_dp(mdot, p_man)
        if abs(p_new - p_man) < 1e-3:
            p_man = p_new
            break
        p_man = 0.5 * (p_man + p_new)
    mdot = cda * fb.gas_mass_flux(p_man, pc, T_O)
    rc = fb.gas_critical_ratio(GAMMA_O)
    pr = pc / p_man
    choked = pr < rc
    r = max(pr, rc)
    pe = r * p_man                      # exit static pressure: Pc if unchoked, critical if choked
    te = T_O * r ** ((GAMMA_O - 1.0) / GAMMA_O)
    me = math.sqrt(max(2.0 / (GAMMA_O - 1.0) * (r ** (-(GAMMA_O - 1.0) / GAMMA_O) - 1.0), 0.0))
    ue = me * math.sqrt(GAMMA_O * R_O * te)
    return dict(mdot=mdot, p_man=p_man, dp_inj=p_man - pc, mach=me, u_exit=ue,
                rho_exit=pe / (R_O * te), choked=choked, pressure_ratio=pr, critical_ratio=rc)


# ---------------------------------------------------------------- coupled solve
def solve_operating_point(x: Inputs, thermo: ThermoTable, pc_init: float = 5.0e5) -> dict:
    """Solve Pc = (mdot_f(Pc) + mdot_o(Pc)) * eta_c* * c*(O/F(Pc), Pc) / (Cd_t A_t) for Pc."""
    a_t = 0.25 * math.pi * x.d_throat_m ** 2

    def flows(pc):
        f = diesel_flow(pc, x)
        o = gox_flow(pc, x)
        return f, o

    def pc_from_throat(pc):
        f, o = flows(pc)
        mt = f["mdot"] + o["mdot"]
        if mt <= 0.0:
            return 0.0, f, o
        of = o["mdot"] / f["mdot"] if f["mdot"] > 0 else float("inf")
        cstar = thermo.get("cstar_fr_m_s", of, pc)
        return mt * x.eta_cstar * cstar / (x.cd_throat * a_t), f, o

    def resid(pc):
        return pc_from_throat(pc)[0] - pc

    lo, hi = 2.0e5, 9.9e5
    if resid(lo) <= 0.0:
        raise RuntimeError("operating Pc below 2 bar: outside model range")
    if resid(hi) >= 0.0:
        raise RuntimeError("operating Pc above 9.9 bar: outside model range")
    pc = brentq(resid, lo, hi, xtol=1e-2)
    _, f, o = pc_from_throat(pc)
    # polish: fixed-point on the table (c* depends weakly on Pc)
    for _ in range(3):
        pc_new, f, o = pc_from_throat(pc)
        pc = pc_new
    return dict(pc=pc, diesel=f, gox=o)


def table_turbine(mt: float, pc: float, g) -> tuple[float, float]:
    """Same impulse-turbine equations as throat.evaluate_turbine_match, using the thermo table."""
    import inspect
    d = {k: v.default for k, v in inspect.signature(evaluate_turbine_match).parameters.items()}
    gam = g.gamma_fr
    dh = g.cp_fr_j_kgk * g.t0_k * (1.0 - (1.0 / (pc / d["pe_pa"])) ** ((gam - 1.0) / gam))
    c0 = math.sqrt(2.0 * dh)
    u = math.pi * d["rotor_d_in"] * IN * d["rpm"] / 60.0
    eta = max(0.0, 2.0 * (1.0 + d["psi_rotor"]) * (u / c0)
              * (d["psi_nozzle"] * math.cos(math.radians(d["nozzle_angle_deg"])) - u / c0))
    p_isen = mt * dh
    return p_isen * eta * d["eta_mech_leak"] / 1e3, p_isen / 1e3


def evaluate(x: Inputs, thermo: ThermoTable, walls: bool = True, live_turbine: bool = False) -> dict:
    s = solve_operating_point(x, thermo)
    pc, f, o = s["pc"], s["diesel"], s["gox"]
    mf, mo = f["mdot"], o["mdot"]
    mt = mf + mo
    of = mo / mf
    g = thermo.state(of, pc)
    cstar_eff = x.eta_cstar * g.cstar_fr_m_s
    out = dict(
        pc_bar=pc / 1e5,
        of=of,
        mdot_diesel=mf,
        mdot_gox=mo,
        mdot_total=mt,
        t0_k=g.t0_k,
        diesel_dp_bar=f["dp_inj"] / 1e5,
        diesel_stiffness=f["dp_inj"] / pc,
        diesel_manifold_bar=f["p_man"] / 1e5,
        gox_dp_bar=o["dp_inj"] / 1e5,
        gox_manifold_bar=o["p_man"] / 1e5,
        gox_mach_exit=o["mach"],
        gox_choke_margin=o["pressure_ratio"] - o["critical_ratio"],
        gox_choked=bool(o["choked"]),
        J=(o["rho_exit"] * o["u_exit"] ** 2) / (f["rho"] * f["u_vc"] ** 2),
    )
    # turbulence ring: dP = K * q_c, q_c = mdot^2 / (2 rho_c A_c^2)
    a_c = 0.25 * math.pi * DC_RING ** 2
    q_c = mt ** 2 / (2.0 * g.rho_mix_kg_m3 * a_c ** 2)
    out["ring_dp_bar"] = K_RING * q_c / 1e5
    out["ring_dp_over_pc"] = K_RING * q_c / pc
    # turbine
    if live_turbine:
        tb = evaluate_turbine_match(mt, pc, of_ratio=of)
        out["turbine_shaft_kw"] = tb.power_shaft_matched_rpm_w / 1e3
        out["turbine_isentropic_kw"] = tb.power_isentropic_w / 1e3
    else:
        out["turbine_shaft_kw"], out["turbine_isentropic_kw"] = table_turbine(mt, pc, g)
    out["gox_stiffness"] = o["dp_inj"] / pc
    pipe = PIPE_SPECS["NPS_1.25_Sch80S"]
    volume = pipe.area_m2 * CHAMBER_LENGTH
    out["tau_res_ms"] = g.rho_mix_kg_m3 * volume / mt * 1e3
    out["lstar_m"] = volume / (0.25 * math.pi * x.d_throat_m ** 2)
    out["throat_choked"] = bool(P_ATM / pc <= fb.gas_critical_ratio(g.gamma_fr))
    if walls:
        p = PIPE_SPECS["NPS_1.25_Sch80S"]
        a_t = 0.25 * math.pi * x.d_throat_m ** 2
        ar = a_t / p.area_m2
        mach_c = subsonic_mach_from_area_ratio(p.area_m2 / (x.cd_throat * a_t), g.gamma_fr)
        d_t = x.d_throat_m
        for mat in ("SS304", "SS316"):
            r = simulate_transient_wall(g, pc, cstar_eff, d_t, 0.5 * p.id_m, p.wall_m, ar, mach_c,
                                        mat, "chamber", include_soot_rad=True)
            out[f"t_wall_30s_{mat}_k"] = r.t_inner_k[-1]
        r = simulate_transient_wall(g, pc, cstar_eff, d_t, 0.5 * d_t, 0.25 * IN, 1.0, 1.0,
                                    "SS304", "throat", dt_over_rc=4.0 / 3.0, include_soot_rad=True)
        out["t_throat_30s_k"] = r.t_inner_k[-1]
    return out


# ---------------------------------------------------------------- uncertainty inputs
@dataclass(frozen=True)
class Uncertain:
    name: str
    label: str
    lo: float
    hi: float
    nominal: float
    source: str

    def map(self, u: np.ndarray) -> np.ndarray:
        return self.lo + (self.hi - self.lo) * u


DRILL_LO_IN, DRILL_HI_IN = -0.002, 0.003   # union of +/-0.002 in and ANSI oversize +0.003/-0.001 in
UNCERTAIN: tuple[Uncertain, ...] = (
    Uncertain("d_diesel_err_in", "diesel hole dia. err (in)", DRILL_LO_IN, DRILL_HI_IN, 0.0,
              "1/16 in (1.588 mm) twist drill: +/-0.002 in and ANSI B94.11M oversize bias +0.003/-0.001 in (task brief; ANSI table not independently read, hardware/open-items.md L-list)"),
    Uncertain("d_gox_err_in", "GOX hole dia. err (in)", DRILL_LO_IN, DRILL_HI_IN, 0.0,
              "5/32 in (3.969 mm) twist drill, same tolerance band as diesel (task brief)"),
    Uncertain("d_throat_err_in", "throat dia. err (in)", DRILL_LO_IN, DRILL_HI_IN, 0.0,
              "5/8 in (15.875 mm) drill/bore, same tolerance band (task brief)"),
    Uncertain("throat_eff_err_mm", "throat thermal/soot eff. dia. (mm)", -0.25, 0.25, 0.0,
              "+/-0.25 mm effective diameter, thermal expansion / soot fouling (task brief, ASSUMED band)"),
    Uncertain("cd_diesel", "diesel Cd", CD_DIESEL - 0.05, CD_DIESEL + 0.05, CD_DIESEL,
              "0.738 +/- 0.05 (SP-8089 derated 10%, task brief)"),
    Uncertain("cd_gox", "GOX Cd", CD_GOX - 0.05, CD_GOX + 0.05, CD_GOX,
              "0.773 +/- 0.05 (task brief; feed_budget.py uses 0.75)"),
    Uncertain("cd_throat", "throat Cd", CD_THROAT - 0.02, CD_THROAT + 0.02, CD_THROAT,
              "0.97 +/- 0.02 (task brief; design_point cd_t sweep 0.95-0.99)"),
    Uncertain("p_diesel_reg_pa", "diesel regulator P (bar abs)", P_DIESEL_REG - 0.25e5, P_DIESEL_REG + 0.25e5, P_DIESEL_REG,
              "6.692 bar abs +/- 0.25 bar setpoint + droop (task brief; feed_budget.py)"),
    Uncertain("p_gox_reg_pa", "GOX regulator P (bar abs)", P_GOX_REG - 0.30e5, P_GOX_REG + 0.30e5, P_GOX_REG,
              "6.725 bar abs +/- 0.30 bar setpoint + droop (task brief; SR 700 droop injector/DOWNSIZE.md)"),
    Uncertain("t_diesel_c", "diesel temperature (C)", 15.0, 35.0, T_DIESEL_NOM_C,
              "Pittsburgh summer ambient 15-35 C (task brief); density basis 15 C"),
    Uncertain("rho_diesel_15c", "diesel density at 15 C (kg/m3)", 830.6, 858.0, RHO_DIESEL_15C,
              "Range of eight measured US No. 2-D diesel samples, eval/DIESEL_PROPERTIES.md; affects feed density only"),
    Uncertain("eta_cstar", "eta_c*", 0.85, 0.96, ETA_CSTAR,
              "0.85-0.96, nominal 0.90 (task brief; design_point eta_cstar 0.90)"),
)

OUTPUTS = (
    ("pc_bar", "Pc (bar abs)"),
    ("of", "O/F"),
    ("t0_k", "T0 (K)"),
    ("mdot_total", "mdot total (kg/s)"),
    ("mdot_diesel", "diesel mdot (kg/s)"),
    ("mdot_gox", "GOX mdot (kg/s)"),
    ("diesel_stiffness", "diesel dP/Pc"),
    ("gox_stiffness", "GOX dP/Pc"),
    ("diesel_dp_bar", "diesel injector dP (bar)"),
    ("gox_dp_bar", "GOX injector dP (bar)"),
    ("J", "momentum flux ratio J"),
    ("tau_res_ms", "residence time (ms)"),
    ("lstar_m", "L* (m)"),
    ("t_wall_30s_SS304_k", "Sch 80S 304 wall peak, 30 s (K)"),
    ("t_wall_30s_SS316_k", "Sch 80S 316 wall peak, 30 s (K)"),
    ("t_throat_30s_k", "throat insert peak, 30 s (K)"),
    ("gox_mach_exit", "GOX exit Mach"),
    ("gox_choke_margin", "GOX choke margin Pc/P0 - r*"),
    ("ring_dp_over_pc", "15/16 in ring dP/Pc"),
    ("turbine_shaft_kw", "turbine shaft power (kW)"),
    ("turbine_isentropic_kw", "turbine isentropic power (kW)"),
)

LIMITS = (
    ("pc_above_6bar", "Pc > 6.0 bar abs", lambda r: r["pc_bar"] > 6.0),
    ("pc_above_8barg_abort", "Pc > 8.0 bar(g) abort (9.013 bar abs)", lambda r: r["pc_bar"] * 1e5 > 8.0e5 + P_ATM),
    ("pc_below_4bar", "Pc < 4.0 bar abs", lambda r: r["pc_bar"] < 4.0),
    ("diesel_stiffness_below_15pct", "diesel dP/Pc < 15%", lambda r: r["diesel_stiffness"] < 0.15),
    ("gox_stiffness_below_15pct", "GOX dP/Pc < 15%", lambda r: r["gox_stiffness"] < 0.15),
    ("either_stiffness_below_15pct", "diesel or GOX dP/Pc < 15%",
     lambda r: (r["diesel_stiffness"] < 0.15) | (r["gox_stiffness"] < 0.15)),
    ("gox_choked", "GOX choked (M >= 1)", lambda r: r["gox_choked"]),
    ("throat_unchoked", "throat unchoked", lambda r: np.logical_not(r["throat_choked"])),
    ("wall_304_above_oxidation", "Sch 80S 304 wall 30 s > 1143.15 K", lambda r: r["t_wall_30s_SS304_k"] > 1143.15),
    ("wall_316_above_oxidation", "Sch 80S 316 wall 30 s > 1143.15 K", lambda r: r["t_wall_30s_SS316_k"] > 1143.15),
    ("throat_above_oxidation", "throat insert 30 s > 1143.15 K", lambda r: r["t_throat_30s_k"] > 1143.15),
    ("wall_304_above_creep_onset", "Sch 80S 304 wall 30 s > 811.15 K", lambda r: r["t_wall_30s_SS304_k"] > 811.15),
    ("of_above_0p35", "O/F > 0.35", lambda r: r["of"] > 0.35),
)

ERRORS = {
    1: "operating Pc below 2 bar: outside model range",
    2: "operating Pc above 9.9 bar: outside model range",
    3: "O/F outside thermo table",
    4: "Pc outside thermo table",
}


def lhs_inputs(n: int = 10_000, seed: int = 42) -> tuple[np.ndarray, list[Inputs]]:
    u = qmc.LatinHypercube(d=len(UNCERTAIN), seed=seed).random(n)
    return u, inputs_from_unit(u)


def inputs_from_unit(u: np.ndarray) -> list[Inputs]:
    cols = [p.map(u[:, k]) for k, p in enumerate(UNCERTAIN)]
    return [Inputs(**{p.name: float(cols[k][i]) for k, p in enumerate(UNCERTAIN)}) for i in range(len(u))]


def row(batch: dict, i: int) -> dict:
    from sizing.uncertainty.fast import OUTPUT_KEYS
    out = {k: float(batch[k][i]) for k in OUTPUT_KEYS}
    for k in ("gox_choked", "throat_choked"):
        out[k] = bool(out[k])
    return out


def wilson(k: int, n: int, z: float = 1.959963984540054) -> list[float]:
    """95% Wilson score interval for a binomial proportion."""
    p = k / n
    den = 1.0 + z * z / n
    mid = (p + z * z / (2.0 * n)) / den
    half = z * math.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / den
    return [max(0.0, mid - half), min(1.0, mid + half)]


def sobol_indices(thermo: ThermoTable, base_n: int = 512, seed: int = 43, workers: int = 2) -> dict:
    """Saltelli first-order and Jansen total-order Sobol indices."""
    from sizing.uncertainty.fast import evaluate_batch
    d = len(UNCERTAIN)
    m = int(round(math.log2(base_n)))
    if 2 ** m != base_n:
        raise ValueError("base_n must be a power of two")
    u = qmc.Sobol(d=2 * d, scramble=True, seed=seed).random_base2(m)
    a, b = u[:, :d], u[:, d:]
    blocks = [a, b]
    for i in range(d):
        ab = a.copy()
        ab[:, i] = b[:, i]
        blocks.append(ab)
    res = evaluate_batch(inputs_from_unit(np.vstack(blocks)), thermo, workers=workers)
    if np.any(res["error_code"]):
        raise RuntimeError("Sobol ensemble contains failed samples")
    out = {}
    for key in ("pc_bar", "of", "t_wall_30s_SS304_k", "t_wall_30s_SS316_k", "t_throat_30s_k", "t0_k"):
        v = res[key].reshape(d + 2, base_n)
        fa, fbb = v[0], v[1]
        var = float(np.var(np.concatenate([fa, fbb])))
        first, total = {}, {}
        for i, p in enumerate(UNCERTAIN):
            fab = v[i + 2]
            first[p.name] = float(np.mean(fbb * (fab - fa)) / var) if var > 0 else 0.0
            total[p.name] = float(0.5 * np.mean((fab - fa) ** 2) / var) if var > 0 else 0.0
        out[key] = dict(first_order=first, total_order=total,
                        ranking=sorted(total, key=total.get, reverse=True))
    return dict(base_n=base_n, evaluations=base_n * (d + 2), seed=seed, outputs=out)


def run_ensemble(n: int = 10_000, seed: int = 42, workers: int = 2, sobol_base_n: int = 512) -> dict:
    from sizing.uncertainty.fast import evaluate_batch
    thermo = ThermoTable()
    u, xs = lhs_inputs(n, seed)
    t = time.perf_counter()
    batch = evaluate_batch(xs, thermo, workers=workers)
    elapsed = time.perf_counter() - t
    ok = batch["error_code"] == 0
    if ok.sum() < 2:
        raise RuntimeError("fewer than two successful samples")
    r = {k: v[ok] for k, v in batch.items()}
    failures = [dict(index=int(i), error=ERRORS.get(int(batch["error_code"][i]), "unknown"))
                for i in np.flatnonzero(~ok)]

    ends = [Inputs(), Inputs(cd_gox=0.75)]
    for p in UNCERTAIN:
        for end in (p.lo, p.hi):
            ends.append(replace(Inputs(), **{p.name: end}))
    extra = evaluate_batch(ends, thermo, workers=workers)
    if np.any(extra["error_code"]):
        raise RuntimeError("nominal or one-at-a-time case failed")
    nominal, nominal_cd075 = row(extra, 0), row(extra, 1)

    stats = {}
    for key, label in OUTPUTS:
        v = r[key]
        p = np.percentile(v, [1, 5, 50, 95, 99])
        stats[key] = dict(label=label, status="PREDICTED", nominal=float(nominal[key]),
                          mean=float(v.mean()), std=float(v.std(ddof=1)),
                          p01=float(p[0]), p05=float(p[1]), p50=float(p[2]), p95=float(p[3]), p99=float(p[4]),
                          min=float(v.min()), max=float(v.max()))
    probs = {}
    nok = int(ok.sum())
    for key, label, fn in LIMITS:
        k = int(np.count_nonzero(fn(r)))
        probs[key] = dict(label=label, status="PREDICTED", count=k, n=nok,
                          probability=k / nok, wilson95=wilson(k, nok))

    xin = {p.name: p.map(u[ok, k]) for k, p in enumerate(UNCERTAIN)}
    sens = {}
    for key, _ in OUTPUTS:
        v = r[key]
        if np.all(v == v[0]):
            rho = {name: 0.0 for name in xin}
        else:
            rho = {name: float(spearmanr(xin[name], v).statistic) for name in xin}
        tot = sum(q * q for q in rho.values())
        sens[key] = dict(spearman=rho,
                         share={k: (q * q / tot if tot > 0 else 0.0) for k, q in rho.items()},
                         ranking=sorted(rho, key=lambda k: abs(rho[k]), reverse=True))

    oat = {key: {} for key, _ in OUTPUTS}
    for j, p in enumerate(UNCERTAIN):
        for key, _ in OUTPUTS:
            oat[key][p.name] = [float(extra[key][2 + 2 * j]), float(extra[key][3 + 2 * j])]

    live = evaluate_turbine_match(nominal["mdot_total"], nominal["pc_bar"] * 1e5, of_ratio=nominal["of"])
    sobol = sobol_indices(thermo, sobol_base_n, seed + 1, workers) if sobol_base_n else None
    return dict(
        status="PREDICTED - Monte-Carlo propagation through the coupled model; not validated by cold flow or hot fire",
        n_requested=n, n_ok=nok, n_failed=len(failures), failures=failures[:10],
        seed=seed, workers=workers, ensemble_seconds=elapsed,
        sampling="Latin hypercube, uniform marginals on each tolerance band",
        hardware=dict(diesel="4 x 1/16 in (1.588 mm)", gox="2 x 5/32 in (3.969 mm)",
                      throat="5/8 in (15.875 mm)", chamber="18 in (457.2 mm) NPS 1-1/4 Sch 80S",
                      ring="15/16 in (23.812 mm)", turbine="5-3/4 in (146.05 mm) impulse rotor, 12500 rpm"),
        inputs=[asdict(p) for p in UNCERTAIN],
        nominal=nominal, nominal_cd_gox_0p75=nominal_cd075,
        nominal_live_cantera_turbine_shaft_kw=float(live.power_shaft_matched_rpm_w / 1e3),
        statistics=stats, limit_probabilities=probs, sensitivity=sens, sobol=sobol, one_at_a_time=oat,
        _samples=dict(inputs={k: v.tolist() for k, v in xin.items()},
                      outputs={key: r[key].tolist() for key, _ in OUTPUTS}),
    )


def make_plot(res: dict, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    labels = {p.name: p.label for p in UNCERTAIN}
    out = res["_samples"]["outputs"]
    fig, axes = plt.subplots(3, 3, figsize=(17, 14), layout="constrained")
    lim_lines = {
        "pc_bar": [4.0, 6.0], "of": [0.35], "t_wall_30s_SS304_k": [1143.15],
        "t_throat_30s_k": [1143.15], "tau_res_ms": [], "turbine_shaft_kw": [],
    }
    for ax, key in zip(axes.flat[:6], lim_lines):
        v = np.asarray(out[key])
        st = res["statistics"][key]
        ax.hist(v, bins=50, color="#4c72b0", alpha=0.85)
        for q, ls in (("p05", ":"), ("p50", "--"), ("p95", ":")):
            ax.axvline(st[q], color="k", ls=ls, lw=1)
        for lv in lim_lines[key]:
            if v.min() <= lv <= v.max():
                ax.axvline(lv, color="crimson", lw=1.4)
        ax.set_title(f"{dict(OUTPUTS)[key]} (PREDICTED)", fontsize=10)
        ax.set_xlabel(f"P5 {st['p05']:.4g}   P50 {st['p50']:.4g}   P95 {st['p95']:.4g}")
        ax.set_ylabel("samples")
        ax.grid(alpha=0.25)

    ax = axes[2, 0]
    keys = ["pc_bar", "of", "t_wall_30s_SS304_k"]
    mat = np.array([[res["sensitivity"][key]["spearman"][p.name] for key in keys] for p in UNCERTAIN])
    im = ax.imshow(mat, cmap="coolwarm", vmin=-1, vmax=1, aspect="auto")
    ax.set_xticks(range(3), ["Pc", "O/F", "304 wall T"])
    ax.set_yticks(range(len(UNCERTAIN)), [p.label for p in UNCERTAIN], fontsize=8)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            ax.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", fontsize=8)
    ax.set_title("Spearman rank correlation (PREDICTED)", fontsize=10)

    ax = axes[2, 1]
    oat = res["one_at_a_time"]["pc_bar"]
    nom = res["nominal"]["pc_bar"]
    order = sorted(oat, key=lambda k: abs(oat[k][1] - oat[k][0]))
    for i, k in enumerate(order):
        lo, hi = oat[k]
        ax.barh(i, lo - nom, left=nom, color="#4c72b0", height=0.7, label="input low" if i == 0 else None)
        ax.barh(i, hi - nom, left=nom, color="#dd8452", height=0.7, label="input high" if i == 0 else None)
    ax.axvline(nom, color="k", lw=1)
    ax.set_yticks(range(len(order)), [labels[k] for k in order], fontsize=8)
    ax.set_xlabel("Pc (bar abs)")
    ax.set_title("Pc tornado, one input at a time (PREDICTED)", fontsize=10)
    ax.legend(fontsize=8)
    ax.grid(axis="x", alpha=0.3)

    ax = axes[2, 2]
    of = np.asarray(out["of"])
    pc = np.asarray(out["pc_bar"])
    xlo = min(float(of.min()), 0.282)
    xhi = max(float(of.max()), 0.35)
    pad = 0.05 * (xhi - xlo)
    xlo -= pad
    xhi += pad
    ax.add_patch(Rectangle((xlo, 4.0), 0.35 - xlo, 2.0, facecolor="#55a868", alpha=0.15,
                           edgecolor="#2e7d32", lw=1.5, label="Design region: 4-6 bar, O/F <= 0.35"))
    ax.scatter(of, pc, s=3, alpha=0.25, color="#4c72b0", rasterized=True)
    ax.scatter([0.282], [5.0], marker="*", s=150, color="crimson", edgecolor="k", zorder=5, label="Design point")
    ax.set_xlim(xlo, xhi)
    ax.set_ylim(min(3.9, float(pc.min()) - 0.1), max(6.1, float(pc.max()) + 0.1))
    ax.set_xlabel("O/F")
    ax.set_ylabel("Pc (bar abs)")
    ax.set_title("Joint Pc and O/F (PREDICTED)", fontsize=10)
    ax.legend(fontsize=8, loc="best")
    ax.grid(alpha=0.25)

    fig.suptitle("MR-02 coupled design-point uncertainty, N = %d LHS, seed %d (PREDICTED)" % (res["n_ok"], res["seed"]))
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main(n: int = 10_000, seed: int = 42, workers: int = 2) -> dict:
    res = run_ensemble(n, seed, workers)
    make_plot(res, HERE / "uncertainty_summary.png")
    samples = res.pop("_samples")
    np.savez_compressed(HERE / "ensemble_samples.npz", **samples["inputs"],
                        **{"out_" + k: np.array(v) for k, v in samples["outputs"].items()})
    (HERE / "results.json").write_text(json.dumps(res, indent=2, allow_nan=False) + chr(10))
    return res


if __name__ == "__main__":
    r = main()
    print("n_ok", r["n_ok"], "failed", r["n_failed"], "seconds", round(r["ensemble_seconds"], 3))
    for k, s in r["statistics"].items():
        print(f"{s['label']:36s} nom {s['nominal']:.5g}  P5 {s['p05']:.5g}  P50 {s['p50']:.5g}  P95 {s['p95']:.5g}  P99 {s['p99']:.5g}")
    for k, p in r["limit_probabilities"].items():
        print(f"{p['label']:40s} {p['count']:6d}  {100 * p['probability']:.2f}%")
    for key in ("pc_bar", "of", "t_wall_30s_SS304_k"):
        sh = r["sensitivity"][key]["spearman"]
        print(key, [(t, round(sh[t], 3)) for t in r["sensitivity"][key]["ranking"][:4]])
