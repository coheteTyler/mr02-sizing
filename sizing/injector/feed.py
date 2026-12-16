"""GOX feed: supply, line losses, GOX temperature, regulator/bottle checks. SI units. PREDICTED.
Derivations in D_injector.md sections 9-11."""
from __future__ import annotations
import math
import numpy as np
from dataclasses import dataclass, field
from CoolProp.CoolProp import PropsSI

PSI = 6894.757
P_ATM = 101325.0
P_REG_GAUGE = 125.0 * PSI                 # Laser: regulator "125", treated as psig
P_REG_ABS = P_REG_GAUGE + P_ATM
MDOT_O = 0.08798751950078004
GAMMA = 1.395
R_O2 = 259.84

# Pittsburgh Intl AP, NOAA 1991-2020 normals (sources/noaa_pit.pdf)
T_JUL_MEAN_MAX_F = 82.9
T_JUL_MEAN_MONTHLY_MAX_F = 91.3           # mean of annual/monthly maximum, July (Wikipedia weatherbox citing NOAA)


def f_to_k(f):
    return (f - 32.0) * 5.0 / 9.0 + 273.15


# ---------------------------------------------------------------- tubing
# ASSUMED wall 0.035 in for 1/4, 3/8, 1/2 OD; Hardware's 1 in OD x 0.065 wall line.
TUBES = {
    "1/4 OD x 0.035": (0.250 - 2 * 0.035) * 0.0254,
    "3/8 OD x 0.035": (0.375 - 2 * 0.035) * 0.0254,
    "1/2 OD x 0.035": (0.500 - 2 * 0.035) * 0.0254,
    "1 OD x 0.065": (1.000 - 2 * 0.065) * 0.0254,
}

# K factors, ASSUMED typical values (Crane TP-410 order of magnitude); not measured for Laser's parts.
K_BALL_VALVE = 0.05        # full-bore ball valve, open
K_CHECK_VALVE = 2.0        # lift/spring check, fully open; real value depends on spring and flow
K_ELBOW = 0.9              # 90 deg elbow
K_ENTRANCE = 0.5           # square inlet from regulator/manifold
K_EXIT = 1.0               # discharge into injector manifold


@dataclass
class Line:
    tube: str
    length_ft: float
    n_ball: int = 1
    n_check: int = 1
    n_elbow: int = 2
    roughness_m: float = 1.5e-6     # drawn stainless tubing, ASSUMED

    @property
    def D(self):
        return TUBES[self.tube]

    @property
    def K_fittings(self):
        return (self.n_ball * K_BALL_VALVE + self.n_check * K_CHECK_VALVE + self.n_elbow * K_ELBOW
                + K_ENTRANCE + K_EXIT)

    @property
    def L(self):
        return self.length_ft * 0.3048


def friction_factor(Re, rel_rough):
    """Swamee-Jain explicit approximation to Colebrook; laminar 64/Re below Re 2300."""
    if Re < 2300:
        return 64.0 / max(Re, 1e-9)
    return 0.25 / math.log10(rel_rough / 3.7 + 5.74 / Re ** 0.9) ** 2


def line_profile(P_in, line: Line, T, mdot=MDOT_O, n_steps=400):
    """March isothermal compressible flow from regulator outlet P_in to the injector manifold.
    Returns dict with P_out, Mach_out, choked flag, velocity_out.
    Momentum balance on a segment: dP = -(f dx/D + dK) * rho v^2 / 2 - rho v dv (acceleration term).
    Density from CoolProp real-gas O2 at local P and T. Isothermal: T constant along the line (ASSUMED)."""
    if line.L == 0 and line.K_fittings == 0:
        rho = PropsSI("D", "P", P_in, "T", T, "Oxygen")
        return dict(P_out=P_in, M_out=0.0, v_out=0.0, choked=False, rho_out=rho)
    A = math.pi / 4 * line.D ** 2
    G = mdot / A                                   # mass flux
    dx = line.L / n_steps
    dK = line.K_fittings / n_steps
    P = P_in
    choked = False
    rho = PropsSI("D", "P", P, "T", T, "Oxygen")
    if G / rho >= PropsSI("A", "P", P, "T", T, "Oxygen"):
        return dict(P_out=None, M_out=None, v_out=G / rho, choked=True, rho_out=rho)
    v = 0.0
    for i in range(n_steps):
        rho = PropsSI("D", "P", P, "T", T, "Oxygen")
        mu = PropsSI("V", "P", P, "T", T, "Oxygen")
        v = G / rho
        a = PropsSI("A", "P", P, "T", T, "Oxygen")
        if v >= a:
            choked = True
            break
        # sub-step adaptively: never let one sub-step drop P by more than 0.2 %, and stop at the isothermal sonic limit
        n_sub = 1
        while True:
            Re = rho * v * line.D / mu
            f = friction_factor(Re, line.roughness_m / line.D)
            loss_full = (f * dx / line.D + dK) * G * G / (2 * rho)
            if loss_full / n_sub < 0.002 * P or n_sub > 4096:
                break
            n_sub *= 2
        for _ in range(n_sub):
            rho = PropsSI("D", "P", P, "T", T, "Oxygen")
            mu = PropsSI("V", "P", P, "T", T, "Oxygen")
            v = G / rho
            Re = rho * v * line.D / mu
            f = friction_factor(Re, line.roughness_m / line.D)
            denom = 1.0 - G * G / (rho * P)
            if denom <= 0.0:
                choked = True
                break
            loss = (f * dx / n_sub / line.D + dK / n_sub) * G * G / (2 * rho)
            P_new = P - loss / denom
            if not np.isfinite(P_new) or P_new <= P_ATM * 0.2:
                choked = True
                break
            P = P_new
            if False:
                choked = True
                break
        if choked:
            break
        continue
        # acceleration term: rho v dv = -G^2/rho * d rho/rho; d rho ~ rho/P dP (isothermal ideal-gas approx)
        # implicit: dP (1 - G^2/(rho P)) = -(f dx/D + dK) G^2 /(2 rho)
        loss = (f * dx / line.D + dK) * G * G / (2 * rho)
        denom = 1.0 - G * G / (rho * P)
        if denom <= 0.02:
            choked = True
            break
        P = P - loss / denom
        if P <= P_ATM * 0.5:
            choked = True
            break
    if not np.isfinite(P) or P <= P_ATM * 0.2:
        choked = True
        P = max(P, P_ATM * 0.2) if np.isfinite(P) else P_ATM
    rho = PropsSI("D", "P", P, "T", T, "Oxygen")
    v = G / rho
    a = PropsSI("A", "P", P, "T", T, "Oxygen")
    if choked:
        return dict(P_out=None, M_out=None, v_out=v, choked=True, rho_out=rho)
    return dict(P_out=P, M_out=v / a, v_out=v, choked=False, rho_out=rho)


def jt_drop(P_bottle, T_bottle, P_out):
    """Isenthalpic throttling across the regulator: T_out from h(P_out) = h(P_bottle). Real-gas O2, CoolProp."""
    h = PropsSI("H", "P", P_bottle, "T", T_bottle, "Oxygen")
    return PropsSI("T", "P", P_out, "H", h, "Oxygen")
