"""MR-02 turbulence generator (mixing baffle / turbulence ring) sizing model.

MR-02 is Laser's own diesel/GOX gas generator. Derivations: D_turbulence_gen.md.
Every result is PREDICTED until checked by cold flow or hot fire.

Run:  /workspace/mr02/work/venv/bin/python model.py   -> results.json, turbulence_gen_trade.png
"""
from __future__ import annotations

import json
import math
import sys
from dataclasses import dataclass, asdict, field
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
WORK = HERE.parents[1]
if str(WORK) not in sys.path:
    sys.path.insert(0, str(WORK))

from sizing.thermo import equilibrium_state  # noqa: E402  (live Cantera diesel/GOX equilibrium)

IN = 0.0254
P_ATM = 101325.0

# -----------------------------------------------------------------------------
# Baseline (verified MR-02 inputs from the task brief; thermo from sizing/thermo)
# -----------------------------------------------------------------------------
MDOT = 0.100          # kg/s
OF_DESIGN = 0.282     # 0.0220 / 0.0780
PC_DESIGN = 5.0e5     # Pa
DC = 1.25 * IN        # m, 1.25 in ID chamber bore
RHO_DIESEL = 846.9    # kg/m3, DieselTyp card (sizing/thermo)
SIGMA_DIESEL = 0.0279  # N/m, cfd/results/mr02_spec.yaml
MU_DIESEL = 0.00237   # Pa s, cfd/results/mr02_spec.yaml

# Panel c Tier 3 CFD (read from existing fields, see tier3_baseline.py)
TIER3_NPZ = HERE / "tier3_panel_c_fields.npz"
TIER3_TURB_NPZ = HERE / "tier3_panel_c_turb.npz"
TIER3_EXTRACTED_JSON = HERE / "tier3_panel_c_extracted.json"
SC_T_CFD = 0.7
NU_CFD = 3.30867534e-06


# -----------------------------------------------------------------------------
# Drill / stock sizes
# -----------------------------------------------------------------------------
def frac_label(x_in: float) -> str:
    """Label an inch size as a reduced fraction in 1/64 in steps."""
    n64 = round(x_in * 64)
    if abs(n64 / 64 - x_in) > 1e-9:
        return f"{x_in:.4f} in"
    f = Fraction(n64, 64)
    whole, rem = divmod(f.numerator, f.denominator)
    if rem == 0:
        return f"{whole} in"
    return f"{whole}-{rem}/{f.denominator} in" if whole else f"{rem}/{f.denominator} in"


def size_str(x_in: float) -> str:
    return f"{frac_label(x_in)} ({x_in * 25.4:.3f} mm)"


FRACTIONAL_DRILLS_IN = [n / 64 for n in range(1, 81)]   # 1/64 .. 1-1/4 in


# -----------------------------------------------------------------------------
# 1. Loss coefficients (Idelchik)
# -----------------------------------------------------------------------------
def k_thin_sharp_grid(beta: float) -> float:
    """Idelchik diagram 8-1, sharp-edged perforated plate, Re_hole >= 1e5, t/d <= 0.015.

    K = [0.707 (1 - beta)^0.375 + (1 - beta)]^2 / beta^2, referred to upstream velocity.
    """
    _check_beta(beta)
    return (0.707 * (1.0 - beta) ** 0.375 + (1.0 - beta)) ** 2 / beta ** 2


def tau_thickness(t_over_d: float) -> float:
    """Idelchik thickness coefficient tau (diagrams 4-15 / 8-3)."""
    if t_over_d < 0.0:
        raise ValueError("t_over_d must be >= 0")
    x = t_over_d
    phi = (0.25 + 0.535 * x ** 8) / (0.05 + x ** 7)
    return (2.4 - x) * 10.0 ** (-phi)


def darcy_friction(re: float, rel_rough: float = 0.0) -> float:
    """Darcy friction factor: laminar 64/Re, turbulent Haaland (1983) explicit Colebrook fit."""
    if re <= 0.0:
        raise ValueError("re must be > 0")
    if re < 2300.0:
        return 64.0 / re
    return (-1.8 * math.log10((rel_rough / 3.7) ** 1.11 + 6.9 / re)) ** -2


def k_thick_grid(beta: float, t_over_d: float, lam: float = 0.02) -> float:
    """Idelchik diagram 8-3, thick-edged perforated plate (grid), Re_hole >= 1e5, t/d > 0.015.

    K = [0.5 (1-beta)^0.75 + tau (1-beta)^1.375 + (1-beta)^2 + lam t/d] / beta^2
    """
    _check_beta(beta)
    x = t_over_d
    num = (0.5 * (1.0 - beta) ** 0.75 + tau_thickness(x) * (1.0 - beta) ** 1.375
           + (1.0 - beta) ** 2 + lam * x)
    return num / beta ** 2


def k_plate(beta: float, t_over_d: float, lam: float = 0.02) -> float:
    """Perforated-plate loss coefficient with the Idelchik thin/thick switch at t/d = 0.015."""
    if t_over_d <= 0.015:
        return k_thin_sharp_grid(beta)
    return k_thick_grid(beta, t_over_d, lam)


def k_borda_carnot_single_orifice(beta: float, cc: float) -> float:
    """First-principles sudden-expansion bound for one sharp orifice: K = (1/(Cc beta) - 1)^2."""
    _check_beta(beta)
    return (1.0 / (cc * beta) - 1.0) ** 2


def _check_beta(beta: float) -> None:
    if not (0.0 < beta < 1.0):
        raise ValueError(f"beta must be in (0, 1), got {beta}")


# -----------------------------------------------------------------------------
# 2. Chamber flow state and pressure drop
# -----------------------------------------------------------------------------
@dataclass(frozen=True)
class ChamberFlow:
    pc_pa: float
    of_ratio: float
    mdot: float
    t0_k: float
    rho: float
    u_c: float
    mach_c: float
    gamma: float
    a_sound: float
    q_c: float
    mu: float
    k_gas: float
    pr: float
    cp_fr: float
    re_c: float


def chamber_flow(pc_pa: float = PC_DESIGN, of_ratio: float = OF_DESIGN, mdot: float = MDOT,
                 dc: float = DC) -> ChamberFlow:
    """Bulk chamber flow of equilibrium products. Static T ~ T0 (M_c small, checked)."""
    g = equilibrium_state(pc_pa, of_ratio)
    a_c = 0.25 * math.pi * dc ** 2
    # iterate static density: rho = p/(R T), T = T0/(1 + (g-1)/2 M^2), M = u/sqrt(g R T)
    rho = g.rho_mix_kg_m3
    for _ in range(20):
        u = mdot / (rho * a_c)
        t_static = pc_pa / (rho * g.r_eff_j_kgk)
        a = math.sqrt(g.gamma_fr * g.r_eff_j_kgk * t_static)
        m = u / a
        rho_new = pc_pa / (g.r_eff_j_kgk * g.t0_k) * (1.0 + 0.5 * (g.gamma_fr - 1.0) * m * m) ** (
            1.0 / (g.gamma_fr - 1.0))
        if abs(rho_new - rho) < 1e-10:
            rho = rho_new
            break
        rho = rho_new
    return ChamberFlow(pc_pa, of_ratio, mdot, g.t0_k, rho, u, m, g.gamma_fr, a, 0.5 * rho * u * u,
                       g.mu_gas_pa_s, g.k_gas_w_mk, g.pr_gas, g.cp_fr_j_kgk,
                       rho * u * dc / g.mu_gas_pa_s)


def hole_reynolds(flow: ChamberFlow, beta: float, d_h: float) -> float:
    u_h = flow.u_c / beta
    return flow.rho * u_h * d_h / flow.mu


def pressure_drop(flow: ChamberFlow, k: float) -> dict:
    """Incompressible baffle loss dP = K q_c, with hole Mach number for the compressibility check."""
    dp = k * flow.q_c
    return dict(dp_pa=dp, dp_over_pc=dp / flow.pc_pa)


def hole_mach(flow: ChamberFlow, beta: float, cc: float = 1.0) -> float:
    """Approximate Mach in the hole (or vena contracta if cc < 1), incompressible velocity estimate."""
    u_h = flow.u_c / (beta * cc)
    return u_h / flow.a_sound


def choked_beta_limit(flow: ChamberFlow, cd: float) -> float:
    """Smallest beta for which the plate passes mdot unchoked at upstream Pc, discharging to vacuum limit.

    mdot_max = Cd beta A_c Pc Gamma / sqrt(R T0); solve mdot_max = mdot.
    """
    g = flow.gamma
    gam_fn = math.sqrt(g) * (2.0 / (g + 1.0)) ** ((g + 1.0) / (2.0 * (g - 1.0)))
    a_c = 0.25 * math.pi * DC ** 2
    r_eff = flow.pc_pa / (flow.rho * flow.t0_k)  # approximate (static ~ stagnation)
    return flow.mdot * math.sqrt(r_eff * flow.t0_k) / (cd * a_c * flow.pc_pa * gam_fn)


# -----------------------------------------------------------------------------
# 3. Turbulence production and mixing length
# -----------------------------------------------------------------------------
C_MU = 0.09


def tke_from_loss(flow: ChamberFlow, k: float, c_k: float) -> float:
    """Plate-generated TKE scale k_b = c_k * K * U_c^2 / 2 (c_k = fraction of dissipated energy in TKE)."""
    return c_k * k * flow.u_c ** 2 / 2.0


def mixing_length_m(u_c: float, dt_eff: float, kappa: float, radius: float = DC / 2.0,
                    variance_ratio: float = math.e) -> float:
    """Distance for the scalar variance of eigenmode kappa to fall by variance_ratio.

    d(var)/dz = -2 Dt (kappa/R)^2 / U * var  ->  L = U ln(ratio) / (2 Dt (kappa/R)^2)
    """
    return u_c * math.log(variance_ratio) / (2.0 * dt_eff * (kappa / radius) ** 2)


def tier3_stations() -> dict:
    """Flux-weighted marker statistics per axial plane of the panel c Tier 3 CFD (existing fields).

    When the two .npz field files are present they are reduced directly. A clean checkout of the
    repo does not carry them (3.9 MB), so it falls back to tier3_panel_c_extracted.json, the same
    per-station statistics written from those .npz files (see tests for the equality check).
    """
    if not (TIER3_NPZ.exists() and TIER3_TURB_NPZ.exists()):
        with open(TIER3_EXTRACTED_JSON) as fh:
            return json.load(fh)["stations"]
    d = np.load(TIER3_NPZ)
    t = np.load(TIER3_TURB_NPZ)
    c, v, yf, U, nut = d["cen"], d["vol"], d["yf"], d["U"], t["nut"]
    z = np.round(c[:, 2] * 1000, 3)
    r = np.hypot(c[:, 0], c[:, 1])
    out = {k: [] for k in ("z_mm", "var", "mean_yf", "nut", "uz_area", "radial_frac")}
    rb = np.linspace(0.0, DC / 2.0, 9)
    for zz in np.unique(z):
        m = z == zz
        w = v[m] * np.maximum(U[m, 2], 0.0)
        yb = np.sum(w * yf[m]) / np.sum(w)
        var = np.sum(w * (yf[m] - yb) ** 2) / np.sum(w)
        vr = 0.0
        for j in range(len(rb) - 1):
            mm = m & (r >= rb[j]) & (r < rb[j + 1] + 1e-12)
            if mm.sum() == 0:
                continue
            ww = v[mm] * np.maximum(U[mm, 2], 0.0)
            if ww.sum() <= 0.0:
                continue
            vr += ww.sum() * (np.sum(ww * yf[mm]) / ww.sum() - yb) ** 2
        vr /= w.sum()
        out["z_mm"].append(float(zz))
        out["var"].append(float(var))
        out["mean_yf"].append(float(yb))
        out["nut"].append(float(np.average(nut[m], weights=v[m])))
        out["uz_area"].append(float(np.sum(v[m] * U[m, 2]) / np.sum(v[m])))
        out["radial_frac"].append(float(vr / var))
    return out


def calibrate_mode(stations: dict, z_lo_mm: float = 45.0) -> dict:
    """Effective eigenmode kappa_eff from the far-field CFD variance decay and CFD diffusivity.

    lambda = -d ln(var)/dz ;  kappa_eff^2 = lambda * U * R^2 / (2 Dt),  Dt = (nut + nu)/Sc_t
    """
    z = np.array(stations["z_mm"])
    var = np.array(stations["var"])
    nut = np.array(stations["nut"])
    uz = np.array(stations["uz_area"])
    sel = z >= z_lo_mm
    slope = np.polyfit(z[sel] / 1000.0, np.log(var[sel]), 1)[0]
    lam = -slope
    dt = (nut[sel].mean() + NU_CFD) / SC_T_CFD
    u = uz[sel].mean()
    kappa2 = lam * u * (DC / 2.0) ** 2 / (2.0 * dt)
    r2 = np.corrcoef(z[sel], np.log(var[sel]))[0, 1] ** 2
    return dict(lambda_per_m=float(lam), dt_cfd=float(dt), u_cfd=float(u), kappa_eff=float(math.sqrt(kappa2)),
                fit_r2=float(r2), z_lo_mm=z_lo_mm)


def bare_pipe_diffusivity(flow: ChamberFlow) -> float:
    """Fully developed pipe scalar diffusivity Dt = (nu_t + nu)/Sc_t.

    Area mean of the log-layer eddy viscosity nu_t = kappa u_tau y (1 - y/R):
    mean = kappa u_tau R / 6 = 0.06667 u_tau R (D_turbulence_gen.md Derivation 3.4).
    """
    lam = darcy_friction(flow.re_c)
    u_tau = flow.u_c * math.sqrt(lam / 8.0)
    nu_t = (0.40 / 6.0) * u_tau * DC / 2.0
    nu = flow.mu / flow.rho
    return (nu_t + nu) / SC_T_CFD


def plate_added_diffusivity(flow: ChamberFlow, k: float, d_h: float, c_k: float, l_over_d: float) -> float:
    """Diffusivity added by plate-generated turbulence: nu_t = C_mu k_b^2 / eps, eps = C_mu^0.75 k_b^1.5 / l."""
    kb = tke_from_loss(flow, k, c_k)
    ell = l_over_d * d_h
    return C_MU ** 0.25 * math.sqrt(kb) * ell / SC_T_CFD


# -----------------------------------------------------------------------------
# 4. Candidate geometries
# -----------------------------------------------------------------------------
@dataclass
class Hole:
    x_in: float
    y_in: float
    d_in: float


def central_orifice(d_in: float) -> list[Hole]:
    return [Hole(0.0, 0.0, d_in)]


def ring_of_holes(n: int, pcd_in: float, d_in: float, phase_deg: float = 0.0) -> list[Hole]:
    return [Hole(0.5 * pcd_in * math.cos(math.radians(phase_deg + 360.0 * i / n)),
                 0.5 * pcd_in * math.sin(math.radians(phase_deg + 360.0 * i / n)), d_in) for i in range(n)]


def hex_pattern(d_in: float, pitch_in: float, r_max_center_in: float) -> list[Hole]:
    """Hex (60 deg) hole pattern centred on the axis, hole centres within r_max_center_in."""
    holes = []
    n = int(math.ceil(r_max_center_in / pitch_in)) + 1
    for i in range(-n, n + 1):
        for j in range(-n, n + 1):
            x = pitch_in * (i + 0.5 * j)
            y = pitch_in * (math.sqrt(3.0) / 2.0 * j)
            if math.hypot(x, y) <= r_max_center_in + 1e-12:
                holes.append(Hole(x, y, d_in))
    return holes


def circle_overlap_area(r1: float, r2: float, d: float) -> float:
    """Intersection area of two circles of radii r1, r2 with centre distance d."""
    if d >= r1 + r2:
        return 0.0
    if d <= abs(r1 - r2):
        return math.pi * min(r1, r2) ** 2
    a1 = r1 * r1 * math.acos((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1))
    a2 = r2 * r2 * math.acos((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2))
    a3 = 0.5 * math.sqrt((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2))
    return a1 + a2 - a3


def open_area_ratio(holes: list[Hole], bore_in: float = 1.25) -> float:
    """Hole area lying inside the bore divided by bore area (exact circle-circle clipping).

    Assumes holes do not overlap each other (checked by min_web_in >= 0).
    """
    a_open = 0.0
    for h in holes:
        a_open += circle_overlap_area(bore_in / 2.0, h.d_in / 2.0, math.hypot(h.x_in, h.y_in))
    return a_open / (0.25 * math.pi * bore_in ** 2)


def min_web_in(holes: list[Hole], bore_in: float = 1.25) -> float:
    """Smallest ligament: between holes, or between a hole and the bore edge (negative = hole crosses edge)."""
    w = math.inf
    for i, a in enumerate(holes):
        w = min(w, bore_in / 2.0 - math.hypot(a.x_in, a.y_in) - a.d_in / 2.0)
        for b in holes[i + 1:]:
            w = min(w, math.hypot(a.x_in - b.x_in, a.y_in - b.y_in) - 0.5 * (a.d_in + b.d_in))
    return w


def hydraulic_hole_d_in(holes: list[Hole]) -> float:
    """Area-weighted mean hole diameter (hydraulic diameter for circular holes)."""
    a = sum(h.d_in ** 2 for h in holes)
    return sum(h.d_in ** 3 for h in holes) / a


# -----------------------------------------------------------------------------
# 5. Thermal and structural checks
# -----------------------------------------------------------------------------
@dataclass(frozen=True)
class Metal:
    name: str
    rho: float
    cp: float
    k: float
    cte: float          # 1/K, mean 20-500 C
    e_pa: float
    nu: float
    t_oxidation_k: float
    t_solidus_k: float
    source: str


METALS = {
    # rho, cp, k, limits as in sizing/cooling/cooling.py (ASM Handbook Vol. 1 / Incropera)
    "SS304": Metal("AISI 304", 7900.0, 530.0, 19.5, 17.8e-6, 193e9, 0.29, 1143.15, 1673.15,
                   "sizing/cooling MATERIALS; CTE 17.8e-6 (20-538 C, ASM)", ),
    "SS316": Metal("AISI 316", 7950.0, 520.0, 18.5, 17.5e-6, 193e9, 0.30, 1143.15, 1648.15,
                   "sizing/cooling MATERIALS; CTE 17.5e-6 (20-538 C, ASM)"),
}


def hole_nusselt(re_d: float, pr: float, l_over_d: float) -> float:
    """Gnielinski (1976) Nusselt for turbulent internal flow with the short-tube entrance factor.

    Nu = (f/8)(Re-1000)Pr / (1 + 12.7 sqrt(f/8)(Pr^(2/3)-1)) * (1 + (d/L)^(2/3))
    Validity: 2300 < Re < 5e6, 0.5 < Pr < 2000.
    """
    f = darcy_friction(re_d)
    nu = (f / 8.0) * (re_d - 1000.0) * pr / (1.0 + 12.7 * math.sqrt(f / 8.0) * (pr ** (2.0 / 3.0) - 1.0))
    return nu * (1.0 + l_over_d ** (-2.0 / 3.0))


def face_nusselt_plate(re_dc: float, pr: float) -> float:
    """Upstream face of a bluff disc in a duct: impinging/cross-flow cylinder correlation scaled.

    Uses Churchill-Bernstein cylinder correlation as a stand-in for the upstream face (order of magnitude).
    """
    return 0.3 + (0.62 * re_dc ** 0.5 * pr ** (1 / 3)) / (1 + (0.4 / pr) ** (2 / 3)) ** 0.25 * (
        1 + (re_dc / 282000.0) ** (5 / 8)) ** (4 / 5)


def lumped_temperature(t_gas: float, h: float, a_over_v: float, metal: Metal, t_init: float,
                       times: tuple[float, ...], emissivity: float = 0.0) -> list[float]:
    """Lumped plate temperature: rho cp V dT/dt = h A (Tg - T) + eps sigma A (Tg^4 - T^4).

    Solved by RK4. Adiabatic otherwise (no conduction to the wall: PREDICTED upper bound).
    """
    sigma = 5.670374419e-8
    cap = metal.rho * metal.cp / a_over_v

    def rhs(T):
        return (h * (t_gas - T) + emissivity * sigma * (t_gas ** 4 - T ** 4)) / cap

    out = []
    T = t_init
    t = 0.0
    dt = 0.01
    targets = sorted(times)
    for tgt in targets:
        while t < tgt - 1e-12:
            step = min(dt, tgt - t)
            k1 = rhs(T)
            k2 = rhs(T + 0.5 * step * k1)
            k3 = rhs(T + 0.5 * step * k2)
            k4 = rhs(T + step * k3)
            T += step * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
            t += step
        out.append(T)
    return out


def plate_area_volume(holes: list[Hole], t_in: float, od_in: float, bore_in: float = 1.25) -> tuple[float, float]:
    """Wetted area and volume of the plate portion inside the bore (m^2, m^3).

    Plate OD > bore: the rim outside the bore is clamped between flanges.
    """
    a_bore = 0.25 * math.pi * (bore_in * IN) ** 2
    beta = open_area_ratio(holes, bore_in)
    a_open = beta * a_bore
    t = t_in * IN
    perim = sum(math.pi * h.d_in * IN for h in holes)
    # clip perimeter approximately by open-area fraction for edge-crossing holes
    a_holes_nominal = sum(0.25 * math.pi * (h.d_in * IN) ** 2 for h in holes)
    perim *= min(1.0, a_open / a_holes_nominal) if a_holes_nominal > 0 else 1.0
    a_wet = 2.0 * (a_bore - a_open) + perim * t
    vol = (a_bore - a_open) * t
    return a_wet, vol


def plate_bending_stress(dp_pa: float, bore_m: float, t_m: float, beta: float, nu: float = 0.3,
                         edge: str = "supported") -> float:
    """Max bending stress in a circular plate under uniform pressure, solid-plate formula with
    ligament knock-down 1/(1-beta)^2 (net-section, PREDICTED conservative)."""
    r = bore_m / 2.0
    if edge == "supported":
        coef = 3.0 * (3.0 + nu) / 8.0
    elif edge == "clamped":
        coef = 0.75
    else:
        raise ValueError(edge)
    return coef * dp_pa * (r / t_m) ** 2 / (1.0 - beta) ** 2


# -----------------------------------------------------------------------------
# 6. Mixing length with decaying plate turbulence
# -----------------------------------------------------------------------------
def mixing_length_decaying(flow: ChamberFlow, dt_base: float, k_b0: float, ell: float, kappa: float,
                          radius: float = DC / 2.0, variance_ratio: float = math.e,
                          z_max: float = 5.0) -> float:
    """Distance for variance to fall by variance_ratio with Dt(z) = Dt_base + C_mu^0.25 sqrt(k_b(z)) l / Sc_t.

    Plate TKE decays by dk/dz = -eps/U, eps = C_mu^0.75 k^1.5 / l, l constant (derived in D section 3).
    k_b0 = 0 gives the bare-pipe length.
    """
    target = math.log(variance_ratio)
    kr2 = (kappa / radius) ** 2

    def dt_at(z: float) -> float:
        if k_b0 <= 0.0:
            return dt_base
        kb = (k_b0 ** -0.5 + C_MU ** 0.75 * z / (2.0 * ell * flow.u_c)) ** -2
        return dt_base + C_MU ** 0.25 * math.sqrt(kb) * ell / SC_T_CFD

    def integral(L: float) -> float:
        n = 400
        zs = [L * (i + 0.5) / n for i in range(n)]
        return sum(2.0 * dt_at(z) * kr2 / flow.u_c for z in zs) * L / n

    if integral(z_max) < target:
        return math.inf
    return brentq(lambda L: integral(L) - target, 1e-9, z_max, xtol=1e-9)


def jet_spreading_length(d_h: float, beta: float, cc: float) -> float:
    """Distance for a confined jet from a hole to spread to its share of the duct, from
    linear jet growth d(r)/dz ~ S with S = 0.094 (Pope, turbulent round jet spreading rate dr_1/2/dz).

    Each hole feeds area A_c/N ~ (pi/4) d_h^2 / beta of the duct, radius R_cell = d_h / (2 sqrt(beta)).
    Jet edge starts at vena contracta radius sqrt(Cc) d_h/2.
    """
    r_cell = d_h / (2.0 * math.sqrt(beta))
    r0 = math.sqrt(cc) * d_h / 2.0
    return max(r_cell - r0, 0.0) / 0.094


# -----------------------------------------------------------------------------
# 7. Candidates
# -----------------------------------------------------------------------------
def rotate(holes: list[Hole], deg: float) -> list[Hole]:
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return [Hole(h.x_in * c - h.y_in * s, h.x_in * s + h.y_in * c, h.d_in) for h in holes]


def edge_web_in(holes: list[Hole], bore_in: float = 1.25) -> float:
    return min(bore_in / 2.0 - math.hypot(h.x_in, h.y_in) - h.d_in / 2.0 for h in holes)


def hole_web_in(holes: list[Hole]) -> float:
    if len(holes) < 2:
        return math.inf
    return min(math.hypot(a.x_in - b.x_in, a.y_in - b.y_in) - 0.5 * (a.d_in + b.d_in)
               for i, a in enumerate(holes) for b in holes[i + 1:])


CANDIDATES = {
    "R1": dict(kind="central orifice ring", holes=central_orifice(7 / 8), t_in=3 / 16,
               desc="central orifice 7/8 in (22.225 mm)"),
    "R2": dict(kind="central orifice ring", holes=central_orifice(15 / 16), t_in=3 / 16,
               desc="central orifice 15/16 in (23.812 mm)"),
    "R3": dict(kind="central orifice ring", holes=central_orifice(1.0), t_in=3 / 16,
               desc="central orifice 1 in (25.400 mm)"),
    "P1": dict(kind="perforated disc, hex pattern", holes=hex_pattern(7 / 32, 1 / 4, 0.5), t_in=1 / 8,
               desc="19 x 7/32 in (5.556 mm) holes, hex pitch 1/4 in (6.350 mm)"),
    "P2": dict(kind="perforated disc, hex pattern", holes=hex_pattern(13 / 64, 1 / 4, 0.5), t_in=1 / 8,
               desc="19 x 13/64 in (5.159 mm) holes, hex pitch 1/4 in (6.350 mm)"),
    "P3": dict(kind="perforated disc, hex pattern", holes=hex_pattern(1 / 4, 9 / 32, 33 / 64), t_in=1 / 8,
               desc="13 x 1/4 in (6.350 mm) holes, hex pitch 9/32 in (7.144 mm)"),
    "S2": dict(kind="two-stage staggered, central rings", holes=central_orifice(1.0), t_in=3 / 16,
               stages=[central_orifice(1 + 1 / 16), ring_of_holes(6, 13 / 16, 3 / 8)],
               desc="stage A central 1-1/16 in (26.988 mm); stage B 6 x 3/8 in (9.525 mm) on 13/16 in (20.638 mm) PCD with solid centre, clocked 30 deg"),
}

PLATE_OD_IN = 1 + 7 / 32   # slip-fit disc OD inside 1.25 in bore


def evaluate_candidate(key: str, flow: ChamberFlow, kappa: float, dt_base: float,
                       ck_levels=(0.1, 0.3, 1.0), ell_factor: float = 0.5) -> dict:
    c = CANDIDATES[key]
    t_in = c["t_in"]
    if "stages" in c:
        stages = c["stages"]
    else:
        stages = [c["holes"]]
    stage_rows = []
    k_total = 0.0
    for hs in stages:
        b = open_area_ratio(hs)
        dh_in = hydraulic_hole_d_in(hs)
        td = t_in / dh_in
        re_h = hole_reynolds(flow, b, dh_in * IN)
        lam = darcy_friction(re_h)
        k = k_plate(b, td, lam)
        k_total += k
        stage_rows.append(dict(n_holes=len(hs), beta=b, hole_d_in=dh_in, hole_d=size_str(dh_in),
                               t_over_d=td, re_hole=re_h, lambda_darcy=lam, K=k,
                               hole_mach=hole_mach(flow, b),
                               hole_web_in=hole_web_in(hs), edge_web_in=edge_web_in(hs),
                               holes=[asdict(h) for h in hs]))
    dp = k_total * flow.q_c
    # mixing: turbulence scale from the smallest hole scale of the last stage
    dh_mix = stage_rows[-1]["hole_d_in"] * IN
    ell = ell_factor * dh_mix
    mix = {}
    for ck in ck_levels:
        kb0 = tke_from_loss(flow, k_total, ck)
        L = mixing_length_decaying(flow, dt_base, kb0, ell, kappa)
        mix[f"ck_{ck}"] = dict(k_b0=kb0, L_mix_m=L, L_mix_over_D=L / DC)
    L_bare = mixing_length_decaying(flow, dt_base, 0.0, ell, kappa)
    b_eff = stage_rows[0]["beta"]
    if len(stage_rows) > 1:
        # two stages: the second stage re-segments the flow; use its own hole scale
        L_jet = jet_spreading_length(dh_mix, stage_rows[-1]["beta"], cc=0.7)
    else:
        L_jet = jet_spreading_length(dh_mix, b_eff, cc=0.7)
    # Reported mixing length: the larger of the turbulent-diffusion length (c_k = 0.3 case)
    # and the jet-spreading length, because diffusion with a uniform Dt cannot start before
    # the jets have spread across their share of the duct.
    L_rep = mix["ck_0.3"]["L_mix_m"] + L_jet
    all_holes = [h for hs in stages for h in hs]
    a_wet, vol = plate_area_volume(stages[0], t_in, PLATE_OD_IN)
    return dict(id=key, kind=c["kind"], desc=c["desc"], t_in=t_in, thickness=size_str(t_in),
                stages=stage_rows, K_total=k_total, dp_pa=dp, dp_over_pc=dp / flow.pc_pa,
                mixing=mix, L_bare_m=L_bare, L_bare_over_D=L_bare / DC,
                L_jet_spread_m=L_jet, L_jet_spread_over_D=L_jet / DC,
                L_mix_reported_m=L_rep, L_mix_reported_over_D=L_rep / DC,
                plate_wet_area_m2=a_wet, plate_volume_m3=vol, area_over_volume=a_wet / vol)


# -----------------------------------------------------------------------------
# 8. Thermal / structural / expansion
# -----------------------------------------------------------------------------
def of_where_t0(t_target: float, pc_pa: float = PC_DESIGN, lo: float = 0.30, hi: float = 1.05) -> float:
    return brentq(lambda of: equilibrium_state(pc_pa, of).t0_k - t_target, lo, hi, xtol=1e-5)


def thermal_check(cand: dict, flow: ChamberFlow, metal_key: str = "SS316",
                  t_init: float = 293.15, times=(5.0, 10.0, 30.0)) -> dict:
    metal = METALS[metal_key]
    st = cand["stages"][0]
    b = st["beta"]
    dh = st["hole_d_in"] * IN
    re_h = st["re_hole"]
    nu_h = hole_nusselt(re_h, flow.pr, cand["t_in"] / st["hole_d_in"])
    h_hole = nu_h * flow.k_gas / dh
    nu_f = face_nusselt_plate(flow.re_c, flow.pr)
    h_face = nu_f * flow.k_gas / DC
    # area-weighted h: hole barrels vs faces
    holes = [Hole(**h) for h in st["holes"]]
    a_bore = 0.25 * math.pi * DC ** 2
    a_open = b * a_bore
    perim_area = cand["plate_wet_area_m2"] - 2.0 * (a_bore - a_open)
    a_faces = 2.0 * (a_bore - a_open)
    h_avg = (h_hole * perim_area + h_face * a_faces) / cand["plate_wet_area_m2"]
    av = cand["area_over_volume"]
    t_hot = equilibrium_state(flow.pc_pa, 1.0).t0_k
    cases = {}
    for label, tg in (("design", flow.t0_k), ("hot_streak_OF1", t_hot)):
        temps = lumped_temperature(tg, h_avg, av, metal, t_init, times)
        cases[label] = dict(t_gas_k=tg, t_plate_k=dict(zip([f"{t:g}s" for t in times], temps)))
    biot = h_avg * (cand["t_in"] * IN / 2.0) / metal.k
    tau_th = metal.rho * metal.cp / (h_avg * av)
    t30 = cases["design"]["t_plate_k"]["30s"]
    t30_hot = cases["hot_streak_OF1"]["t_plate_k"]["30s"]
    return dict(metal=metal.name, h_hole_w_m2k=h_hole, nu_hole=nu_h, h_face_w_m2k=h_face,
                h_avg_w_m2k=h_avg, biot=biot, tau_thermal_s=tau_th, cases=cases,
                margin_oxidation_design_k=metal.t_oxidation_k - t30,
                margin_solidus_hot_k=metal.t_solidus_k - t30_hot,
                q_flux_initial_design_w_m2=h_avg * (flow.t0_k - t_init),
                q_flux_initial_hot_w_m2=h_avg * (t_hot - t_init))


def expansion_check(metal_key: str, t_plate: float, t_wall: float, clearance_in: float) -> dict:
    metal = METALS[metal_key]
    d_plate = PLATE_OD_IN * IN
    growth = metal.cte * d_plate * (t_plate - 293.15) - metal.cte * DC * (t_wall - 293.15)
    return dict(cold_diametral_clearance_mm=clearance_in * IN * 1e3,
                differential_growth_mm=growth * 1e3,
                hot_diametral_clearance_mm=clearance_in * IN * 1e3 - growth * 1e3,
                binds=growth > clearance_in * IN)


def structural_check(cand: dict, metal_key: str = "SS316") -> dict:
    metal = METALS[metal_key]
    b = cand["stages"][0]["beta"]
    t = cand["t_in"] * IN
    s_sup = plate_bending_stress(cand["dp_pa"], DC, t, b, metal.nu, "supported")
    s_cla = plate_bending_stress(cand["dp_pa"], DC, t, b, metal.nu, "clamped")
    return dict(sigma_supported_mpa=s_sup / 1e6, sigma_clamped_mpa=s_cla / 1e6,
                note="solid-plate bending with 1/(1-beta)^2 ligament knock-down; yield 304/316 annealed ~205-290 MPa at RT, lower hot")


def turbine_penalty(dp_over_pc: float, pc_pa: float = PC_DESIGN) -> dict:
    """Isentropic specific work from turbine inlet total pressure p = Pc (1 - dP/Pc) to 1 atm."""
    g = equilibrium_state(pc_pa, OF_DESIGN)
    out = {}
    for label, p in (("no_baffle", pc_pa), ("with_baffle", pc_pa * (1.0 - dp_over_pc))):
        pr = p / P_ATM
        out[label] = g.cp_fr_j_kgk * g.t0_k * (1.0 - pr ** (-(g.gamma_fr - 1.0) / g.gamma_fr))
    out["loss_fraction"] = 1.0 - out["with_baffle"] / out["no_baffle"]
    return out


def droplet_weber(flow: ChamberFlow, beta: float, d_drop_m: float) -> dict:
    uh = flow.u_c / beta
    return dict(d_drop_um=d_drop_m * 1e6,
                we_chamber=flow.rho * flow.u_c ** 2 * d_drop_m / SIGMA_DIESEL,
                we_hole=flow.rho * uh ** 2 * d_drop_m / SIGMA_DIESEL)


# -----------------------------------------------------------------------------
# 9. Driver
# -----------------------------------------------------------------------------
def trade_curve(flow: ChamberFlow, kappa: float, dt_base: float, betas, t_over_d: float) -> dict:
    rows = []
    for b in betas:
        k = k_thick_grid(b, t_over_d)
        dp = k * flow.q_c / flow.pc_pa
        row = dict(beta=b, K=k, dp_over_pc=dp)
        for ck in (0.1, 0.3, 1.0):
            kb0 = tke_from_loss(flow, k, ck)
            # hole size for the turbulence scale: hex pitch-limited; use d_h = 7/32 in reference
            L = mixing_length_decaying(flow, dt_base, kb0, 0.5 * 7 / 32 * IN, kappa)
            row[f"L_mix_over_D_ck{ck}"] = L / DC
        rows.append(row)
    return dict(t_over_d=t_over_d, rows=rows)


def make_plot(flow: ChamberFlow, kappa: float, dt_base: float, results: dict, path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    betas = [0.30 + 0.01 * i for i in range(66)]
    fig, ax1 = plt.subplots(figsize=(9.0, 5.6))
    ax2 = ax1.twinx()
    styles = {0.25: "-", 0.6: "--", 1.0: ":"}
    for td, ls in styles.items():
        ks = [k_thick_grid(b, td) for b in betas]
        ax1.plot(betas, [k * flow.q_c / flow.pc_pa * 100 for k in ks], ls, color="tab:red",
                 label=f"dP/Pc, thick grid t/d={td}")
    ax1.plot(betas, [k_thin_sharp_grid(b) * flow.q_c / flow.pc_pa * 100 for b in betas], "-.",
             color="darkred", label="dP/Pc, thin sharp grid (t/d<=0.015)")
    ax1.axhspan(2.0, 5.0, color="tab:red", alpha=0.08)
    ax1.text(0.31, 5.2, "loss budget 2-5% of Pc", color="tab:red", fontsize=8)
    colors = {0.1: "tab:blue", 0.3: "tab:green", 1.0: "tab:purple"}
    for ck, col in colors.items():
        Lm = []
        for b in betas:
            k = k_thick_grid(b, 0.6)
            kb0 = tke_from_loss(flow, k, ck)
            Lm.append(mixing_length_decaying(flow, dt_base, kb0, 0.5 * 7 / 32 * IN, kappa) / DC)
        ax2.plot(betas, Lm, color=col, label=f"L_mix/Dc, c_k={ck} (t/d=0.6)")
    Lb = mixing_length_decaying(flow, dt_base, 0.0, 1.0, kappa) / DC
    ax2.axhline(Lb, color="gray", lw=0.8, ls="--")
    ax2.text(0.80, Lb + 0.15, f"bare pipe {Lb:.1f} D", color="gray", fontsize=8)
    for key, c in results["candidates"].items():
        b = c["stages"][0]["beta"]
        ax1.plot([b], [c["dp_over_pc"] * 100], "o", color="black", ms=5)
        lab = key + (" (2 stages)" if len(c["stages"]) > 1 else "")
        ax1.annotate(lab, (b, c["dp_over_pc"] * 100), textcoords="offset points", xytext=(4, 4), fontsize=8)
    ax1.set_xlabel("open-area ratio beta = A_open / A_chamber")
    ax1.set_ylabel("baffle loss dP / Pc  [%]", color="tab:red")
    ax2.set_ylabel("mixing length L_mix / Dc  (variance / e)", color="tab:blue")
    ax1.set_ylim(0, 15)
    ax2.set_ylim(0, max(12, Lb * 1.3))
    ax1.set_xlim(0.3, 0.95)
    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, fontsize=7, loc="upper right")
    ax1.set_title("MR-02 turbulence generator trade, 1.25 in bore, 0.100 kg/s, Pc 5 bar (PREDICTED)")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def run() -> dict:
    flow = chamber_flow()
    stations = tier3_stations()
    cal = calibrate_mode(stations)
    kappa = cal["kappa_eff"]
    dt_base = bare_pipe_diffusivity(flow)
    cands = {k: evaluate_candidate(k, flow, kappa, dt_base) for k in CANDIDATES}
    for k, c in cands.items():
        c["thermal_SS316"] = thermal_check(c, flow, "SS316")
        c["thermal_SS304"] = thermal_check(c, flow, "SS304")
        c["structural"] = structural_check(c)
        c["turbine"] = turbine_penalty(c["dp_over_pc"])
        c["off_design"] = {}
        for pc in (4.0e5, 6.0e5):
            fl = chamber_flow(pc_pa=pc)
            c["off_design"][f"Pc_{pc/1e5:g}bar"] = dict(
                dp_over_pc=c["K_total"] * fl.q_c / pc, q_over_pc=fl.q_c / pc)
    # tier3 summary
    z = stations["z_mm"]
    def at(zmm):
        i = min(range(len(z)), key=lambda j: abs(z[j] - zmm))
        yb = stations["mean_yf"][i]
        return dict(z_mm=z[i], std_yf=math.sqrt(stations["var"][i]),
                    std_of_approx=math.sqrt(stations["var"][i]) / yb ** 2,
                    mixing_index=1.0 - math.sqrt(stations["var"][i]) / math.sqrt(yb * (1 - yb)))
    tier3 = dict(calibration=cal, stations=[at(x) for x in (5, 20, 40, 50, 70)],
                 note="single-phase passive-marker CFD; droplets, soot and combustion not modelled")
    thermal_limits = dict(
        of_at_oxidation_1143K=of_where_t0(1143.15),
        of_at_ss316_solidus=of_where_t0(METALS["SS316"].t_solidus_k),
        t0_design_k=flow.t0_k,
        t0_of1_k=equilibrium_state(PC_DESIGN, 1.0).t0_k,
    )
    expansion = {}
    for met in ("SS304", "SS316"):
        for clr in (1 / 64, 1 / 32):
            for tp, tw, lab in ((flow.t0_k, 600.0, "design_plate_wall600"),
                                (flow.t0_k, 800.0, "design_plate_wall800"),
                                (thermal_limits["t0_of1_k"], 800.0, "hotstreak_plate_wall800")):
                expansion[f"{met}_clr{frac_label(clr)}_{lab}"] = expansion_check(met, tp, tw, clr)
    drops = {f"{d:g}um": droplet_weber(flow, cands["P1"]["stages"][0]["beta"], d * 1e-6)
             for d in (50, 100, 200, 616)}
    res = dict(
        status="PREDICTED - not validated by cold flow or hot fire; derivations await Laser sign-off",
        baseline=dict(mdot_kg_s=MDOT, of=OF_DESIGN, pc_pa=PC_DESIGN, bore=size_str(1.25),
                      **{k: v for k, v in asdict(flow).items() if k not in ("pc_pa", "of_ratio", "mdot")},
                      q_over_pc=flow.q_c / flow.pc_pa,
                      K_for_2pct=0.02 * flow.pc_pa / flow.q_c, K_for_5pct=0.05 * flow.pc_pa / flow.q_c,
                      choked_beta_cd07=choked_beta_limit(flow, 0.7)),
        plate_od=size_str(PLATE_OD_IN),
        tier3=tier3,
        bare_pipe_dt_m2_s=dt_base,
        candidates=cands,
        thermal_limits=thermal_limits,
        expansion=expansion,
        droplet_weber_P1=drops,
        trade=trade_curve(flow, kappa, dt_base, [0.30 + 0.025 * i for i in range(27)], 0.6),
    )
    with open(HERE / "results.json", "w") as fh:
        json.dump(res, fh, indent=2, default=float)
    make_plot(flow, kappa, dt_base, res, HERE / "turbulence_gen_trade.png")
    return res


if __name__ == "__main__":
    r = run()
    b = r["baseline"]
    print(f"u_c {b['u_c']:.1f} m/s  q {b['q_c']:.0f} Pa  q/Pc {b['q_over_pc']*100:.2f}%  K(2%) {b['K_for_2pct']:.2f} K(5%) {b['K_for_5pct']:.2f}")
    print("kappa_eff %.3f" % r["tier3"]["calibration"]["kappa_eff"], "bare L/D %.2f" % (r["candidates"]["P1"]["L_bare_over_D"]))
    for k, c in r["candidates"].items():
        s = c["stages"][0]
        mix = " ".join(f"{kk}:{vv['L_mix_over_D']:.2f}D" for kk, vv in c["mixing"].items())
        th = c["thermal_SS316"]
        print(k, c["desc"], "beta %.3f" % s["beta"], "K %.3f" % c["K_total"], "dP %.0f Pa %.2f%%" % (c["dp_pa"], 100 * c["dp_over_pc"]),
              "Re_h %.3g" % s["re_hole"], "Mh %.2f" % s["hole_mach"], "web h/e %.4f/%.4f" % (s["hole_web_in"], s["edge_web_in"]),
              mix, "jet %.2fD rep %.2fD" % (c["L_jet_spread_over_D"], c["L_mix_reported_over_D"]),
              "T30 %.0f hot30 %.0f" % (th["cases"]["design"]["t_plate_k"]["30s"], th["cases"]["hot_streak_OF1"]["t_plate_k"]["30s"]),
              "tau %.2fs" % th["tau_thermal_s"], "sig %.2f MPa" % c["structural"]["sigma_supported_mpa"],
              "turb loss %.2f%%" % (100 * c["turbine"]["loss_fraction"]),
              {kk: round(100 * vv["dp_over_pc"], 2) for kk, vv in c["off_design"].items()})
        if len(c["stages"]) > 1:
            print("   stage B", {kk: c["stages"][1][kk] for kk in ("beta", "K", "n_holes", "hole_web_in", "edge_web_in")})
    print(json.dumps(r["thermal_limits"], indent=1))
    for k, v in r["expansion"].items():
        print(k, {kk: round(vv, 3) if isinstance(vv, float) else vv for kk, vv in v.items()})
    print(json.dumps(r["droplet_weber_P1"], indent=0))
    print(json.dumps(r["tier3"]["stations"]))
