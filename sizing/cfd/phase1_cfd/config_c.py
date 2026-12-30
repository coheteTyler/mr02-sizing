"""Configuration C: subsonic stator + turbine, 1D. PREDICTED. PENDING Laser sign-off.
Reuses phase1_trade model (gas properties, injector coupling, evaporation) and D_throat turbine equations."""
from __future__ import annotations
import json, math, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from scipy.optimize import brentq
from sizing.phase1_trade import model as P

IN = 0.0254
P_AMB = 101325.0
MDOT = 0.100
PSI_N, PSI_R, ALPHA1 = 0.95, 0.90, math.radians(18.0)
ETA_MECH = 0.85
U = math.pi * 5.75 * IN * 12500 / 60
CD_T = 0.97


def gas(p0, eta):
    return P.gas_at(p0, eta)


def c0_of(p0, pe, eta):
    g = gas(p0, eta)
    cp = g.gamma * g.r_eff / (g.gamma - 1)
    dh = cp * g.t0_k * (1 - (pe / p0) ** ((g.gamma - 1) / g.gamma))
    return math.sqrt(2 * dh), dh


def flux(p0, pe, eta):
    """Isentropic mass flux at exit static pe, capped at sonic (convergent stator)."""
    g = gas(p0, eta)
    gam = g.gamma
    rt0 = g.rt0_eff  # includes eta_c*^2
    rc = P.critical_ratio(gam)
    r = max(pe / p0, rc)
    return p0 / math.sqrt(rt0) * math.sqrt(2 * gam / (gam - 1) * (r ** (2 / gam) - r ** ((gam + 1) / gam)))


def exit_state(p0, pe, eta):
    g = gas(p0, eta)
    gam = g.gamma
    rc = P.critical_ratio(gam)
    choked = pe / p0 <= rc
    r = max(pe / p0, rc)
    m = math.sqrt(2 / (gam - 1) * (r ** (-(gam - 1) / gam) - 1))
    # static T uses actual T0 (eta_c* scales c* but temperature is the equilibrium T0; eta effect on T small, noted)
    ts = g.t0_k * r ** ((gam - 1) / gam)
    a = math.sqrt(gam * g.r_eff * ts)
    return dict(choked=choked, mach=m, T_exit_K=ts, a_exit_m_s=a, u_exit_m_s=m * a, p_exit_static_bar=(r * p0) / 1e5)


def turbine(p0, pe, eta):
    c0, dh = c0_of(p0, pe, eta)
    c1 = PSI_N * c0
    uc = U / c0
    eta_d = 2 * (1 + PSI_R) * (U / c0) * (PSI_N * math.cos(ALPHA1) - U / c0)
    ws = MDOT * dh
    return dict(c0_m_s=c0, c1_m_s=c1, U_over_c0=uc, eta_diag=eta_d, isentropic_power_kW=ws / 1e3,
                shaft_kW=ws * eta_d * ETA_MECH / 1e3)


def area_for(p0, pe, eta):
    return MDOT / (CD_T * flux(p0, pe, eta))


def pc_for_area(a_eff_geom, pe, eta):
    # solve p0: Cd*A*flux = mdot, p0 > pe
    f = lambda p0: CD_T * a_eff_geom * flux(p0, pe, eta) - MDOT
    return brentq(f, pe * (1 + 1e-9), 300e5)


def inj(p):
    c = P.injector_coupling(p)
    return dict(gox_choked=c["gox_choked"], gox_p0_bar=c["gox_p0_pa"] / 1e5, gox_mach=c["gox_mach"],
                J=c["J"], J_pressure_thrust=c["J_pressure_thrust"], We_g=c["We_g"],
                diesel_dp_bar=c["diesel_dp_pa"] / 1e5, diesel_manifold_bar=c["diesel_manifold_pa"] / 1e5,
                diesel_stiffness=c["diesel_stiffness"], gox_stiffness=c["gox_stiffness"])


def chamber_tau(p0, eta, bore_in=1.278):
    g = gas(p0, eta)
    rho = p0 / (g.r_eff * g.t0_k)
    v = P.area(bore_in * IN) * 18 * IN
    return rho * v / MDOT, rho


def main():
    out = {"status": "PREDICTED", "U_m_s": U, "assumptions": [
        "Stator modelled as a convergent restriction of geometric area A_s, Cd 0.97 (same as throat insert, D_throat).",
        "Impulse stage: stator exit static pressure = rotor inlet static = p_b; p_b = ambient unless the rotor adds back pressure.",
        "Chamber velocity neglected at stator inlet, so Pc (stagnation) = stator inlet total pressure.",
        "eta_c* applied as in phase1_trade (sqrt(R T0) scaled by eta).",
    ]}
    eta = 0.90
    # sound speeds
    ss = {}
    for p0 in (1.2e5, 2.0e5, 5.0e5):
        g = gas(p0, eta)
        ss[f"{p0/1e5:.1f} bar"] = dict(T0_K=g.t0_k, gamma=g.gamma, a0_m_s=math.sqrt(g.gamma * g.r_eff * g.t0_k))
    out["sound_speed"] = ss
    out["ideal_C_for_U_over_C_0.5_to_0.4"] = [U / 0.5, U / 0.4]
    # Pc that gives c0 = U/0.5 and U/0.4 expanding to ambient, and the exit Mach there
    match = []
    for uc in (0.5, 0.452, 0.4):
        target = U / uc
        for pe in (P_AMB,):
            p0 = brentq(lambda p: c0_of(p, pe, eta)[0] - target, pe * 1.0001, 20e5)
            es = exit_state(p0, pe, eta)
            tb = turbine(p0, pe, eta)
            a = area_for(p0, pe, eta)
            tau, rho = chamber_tau(p0, eta)
            ev = P.evaporation(p0, tau)
            match.append(dict(U_over_c0=uc, c0_target=target, pc_bar=p0 / 1e5, exit=es, turbine=tb,
                              stator_geom_area_mm2=a * 1e6, stator_equiv_diameter_in=math.sqrt(4 * a / math.pi) / IN,
                              tau_res_ms=tau * 1e3, rho_kg_m3=rho,
                              d_fully_evaporated_um=ev["d_fully_evaporated_um"], injector=inj(p0),
                              above_ignition_2bar=p0 >= 2.0e5))
    out["matched_points_exhaust_ambient"] = match
    # curve: Pc vs stator area for several back pressures
    curve = []
    for pb_bar in (1.01325, 1.5, 2.0):
        pb = pb_bar * 1e5
        for d_in in [x / 16 for x in range(6, 21)]:
            A = math.pi / 4 * (d_in * IN) ** 2
            p0 = pc_for_area(A, pb, eta)
            es = exit_state(p0, pb, eta)
            tb = turbine(p0, pb, eta)
            # sensitivity dPc/dpb
            dpb = 100.0
            sens = (pc_for_area(A, pb + dpb, eta) - pc_for_area(A, pb - dpb, eta)) / (2 * dpb) if pb - dpb > 0.5e5 else None
            curve.append(dict(p_back_bar=pb_bar, d_in=d_in, d_mm=d_in * IN * 1e3, area_mm2=A * 1e6,
                              pc_bar=p0 / 1e5, stator_choked=es["choked"], exit_mach=es["mach"],
                              exit_velocity_m_s=es["u_exit_m_s"], a_exit_m_s=es["a_exit_m_s"],
                              c0_m_s=tb["c0_m_s"], U_over_c0=tb["U_over_c0"], shaft_kW=tb["shaft_kW"],
                              dPc_dpb=sens, injector=inj(p0)))
    out["curve"] = curve
    # choked reference B
    ref = []
    for pc in (4.967e5, 5.0e5):
        tb = turbine(pc, P_AMB, eta)
        tau, rho = chamber_tau(pc, eta)
        ev = P.evaporation(pc, tau)
        ref.append(dict(pc_bar=pc / 1e5, turbine=tb, tau_res_ms=tau * 1e3, d_fully_evaporated_um=ev["d_fully_evaporated_um"], injector=inj(pc)))
    out["B_reference"] = ref
    # A residence/evap
    A = []
    for e in (0.9, 1.0):
        f = P.solve_fanno_open(bore_in=1.278, eta=e)
        A.append(dict(eta=e, face_static_bar=f["p_face_static_pa"] / 1e5, tau_res_ms=f["tau_res_s"] * 1e3))
    out["A_residence"] = A
    (HERE / "config_c.json").write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    o = main()
    print("U", o["U_m_s"], "ideal C", o["ideal_C_for_U_over_C_0.5_to_0.4"])
    print(json.dumps(o["sound_speed"]))
    for m in o["matched_points_exhaust_ambient"]:
        print("MATCH U/c0 %.3f c0 %.1f Pc %.3f bar exitM %.3f uexit %.1f a_exit %.1f choked %s As %.1f mm2 deq %.3f in shaft %.3f kW eta_d %.3f tau %.2f ms d_evap %.0f um | GOX choked %s P0 %.3f J %.3f Jpt %.3f stiff %.3f ign %s" % (
            m["U_over_c0"], m["c0_target"], m["pc_bar"], m["exit"]["mach"], m["exit"]["u_exit_m_s"], m["exit"]["a_exit_m_s"], m["exit"]["choked"],
            m["stator_geom_area_mm2"], m["stator_equiv_diameter_in"], m["turbine"]["shaft_kW"], m["turbine"]["eta_diag"], m["tau_res_ms"], m["d_fully_evaporated_um"],
            m["injector"]["gox_choked"], m["injector"]["gox_p0_bar"], m["injector"]["J"], m["injector"]["J_pressure_thrust"], m["injector"]["diesel_stiffness"], m["above_ignition_2bar"]))
    for b in o["B_reference"]:
        print("B Pc %.3f c0 %.1f U/c0 %.4f shaft %.3f eta %.3f tau %.2f d_evap %.0f GOX choked %s J %.3f" % (b["pc_bar"], b["turbine"]["c0_m_s"], b["turbine"]["U_over_c0"], b["turbine"]["shaft_kW"], b["turbine"]["eta_diag"], b["tau_res_ms"], b["d_fully_evaporated_um"], b["injector"]["gox_choked"], b["injector"]["J"]))
    print("A", o["A_residence"])
    for c in o["curve"]:
        print("C pb %.2f d %.4f in %.2f mm Pc %.3f choked %s M %.3f ue %.1f c0 %.1f U/C %.3f shaft %.3f dPc/dpb %s goxch %s J %.3f" % (
            c["p_back_bar"], c["d_in"], c["d_mm"], c["pc_bar"], c["stator_choked"], c["exit_mach"], c["exit_velocity_m_s"], c["c0_m_s"], c["U_over_c0"], c["shaft_kW"],
            None if c["dPc_dpb"] is None else round(c["dPc_dpb"], 3), c["injector"]["gox_choked"], c["injector"]["J"]))
