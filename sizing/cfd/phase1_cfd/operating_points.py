"""1D operating points for MR-02 configurations A (Phase 1 open pipe), B (Phase 2 choked stator),
C (subsonic stator + turbine). Reuses sizing/phase1_trade/model.py (D_phase1_trade.md) and
sizing/feed/feed_budget.py. All outputs PREDICTED. PENDING Laser sign-off.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SIZING = HERE.parents[1]
sys.path.insert(0, str(SIZING.parent))

from scipy.optimize import brentq  # noqa: E402
from sizing.phase1_trade import model as P  # noqa: E402
from sizing.feed.feed_budget import (GAMMA_GOX, R_GOX, T_GOX_K, solve_gox_orifice,  # noqa: E402
                                    solve_diesel_orifice, gas_critical_ratio)

IN = 0.0254
P_AMB = 101325.0
D_GOX = 5 / 32 * IN
A_GOX_ONE = math.pi / 4 * D_GOX ** 2
SIGMA_DIESEL = 0.0279  # N/m, constant/transportProperties of the sweep cases
RHO_DIESEL = 846.9


def fanno_profile(bore_in, eta, n=10):
    """Static pressure and Mach along the adiabatic pipe, face -> exit, from the phase1_trade Fanno solution."""
    f = P.solve_fanno_open(bore_in=bore_in, eta=eta)
    gas = P.gas_at(f["p_face_static_pa"], eta)
    gam = gas.gamma
    d = bore_in * IN
    L = f["length_m"]
    fld = f["f_l_over_d"]
    m1, m2 = f["m_inlet"], f["m_exit"]
    out = []
    for i in range(n + 1):
        x = L * i / n
        # Fanno: 4f(L-x)/D = F(M(x)) - F(M_exit), with F(M_exit) - F(M_inlet) = -... use parameter from inlet
        target = P.fanno_param(m1, gam) - fld * (x / L)
        m = brentq(lambda mm: P.fanno_param(mm, gam) - target, m1 * 0.999, 1.0 - 1e-12) if target > 0 else 1.0
        ps = P.fanno_static(m, 0.100 / P.area(d), gas)
        out.append(dict(x_mm=x * 1e3, mach=m, p_static_bar=ps / 1e5))
    return f, out


def gox_state(p_face, cd):
    o = solve_gox_orifice(mdot_o=0.0220, n_holes=2, d_hole_m=D_GOX, cd_o=cd, pc_pa=p_face)
    p0 = o["p0_pa"]
    rc = gas_critical_ratio(GAMMA_GOX)
    choked = o["choked"]
    pe = rc * p0 if choked else p_face
    # fully expanded jet: isentropic from P0 to face pressure
    g = GAMMA_GOX
    m_fe = math.sqrt(2 / (g - 1) * ((p0 / p_face) ** ((g - 1) / g) - 1))
    te_star = T_GOX_K * (pe / p0) ** ((g - 1) / g)
    t_fe = T_GOX_K * (p_face / p0) ** ((g - 1) / g)
    a_star_eff = cd * 2 * A_GOX_ONE  # effective sonic area
    # fully expanded area from isentropic area-Mach relation, per jet, using effective throat
    ar = (1 / m_fe) * ((2 / (g + 1)) * (1 + 0.5 * (g - 1) * m_fe ** 2)) ** ((g + 1) / (2 * (g - 1)))
    d_star_eff = math.sqrt(4 * cd * A_GOX_ONE / math.pi)
    d_fe = d_star_eff * math.sqrt(ar)
    npr = p0 / p_face
    # Crist, Sherman, Glass (1966): Mach disk x/D = 0.67 sqrt(P0/Pb), sonic nozzle, NPR ~ 2-100? 
    x_md = 0.67 * math.sqrt(npr) * D_GOX
    return dict(
        cd=cd, p0_bar=p0 / 1e5, choked=bool(choked), exit_mach=o["mach"],
        p_hole_exit_bar=pe / 1e5, p_hole_exit_over_p_face=pe / p_face,
        u_hole_exit_m_s=o["u_exit_m_s"], rho_hole_exit=o["rho_exit_kg_m3"], T_hole_exit_K=te_star,
        fully_expanded_mach=m_fe, fully_expanded_T_K=t_fe,
        d_eff_sonic_mm=d_star_eff * 1e3, fully_expanded_jet_diameter_mm=d_fe * 1e3,
        nozzle_pressure_ratio_p0_over_face=npr,
        mach_disk_distance_mm_crist=x_md * 1e3, mach_disk_distance_over_d=x_md / D_GOX,
    )


def injector(p_face, cd_gox):
    dd = solve_diesel_orifice(mdot_f=0.0780, n_holes=4, d_hole_m=IN / 16, cd_f=0.738, pc_pa=p_face)
    gs = gox_state(p_face, cd_gox)
    # J based on hole-exit momentum flux rho_e u_e^2 (phase1_trade convention)
    u_f = dd["u_vc_m_s"]
    J = gs["rho_hole_exit"] * gs["u_hole_exit_m_s"] ** 2 / (RHO_DIESEL * u_f ** 2)
    return dict(
        diesel_dp_bar=dd["dp_pa"] / 1e5, diesel_manifold_bar=dd["p_man_pa"] / 1e5,
        diesel_u_vc_m_s=u_f, diesel_stiffness_dp_over_pc=dd["dp_pa"] / p_face,
        gox=gs, J_hole_exit=J,
    )


def main():
    res = {"status": "PREDICTED", "pending": "Laser sign-off"}
    # ---------- A: Phase 1 open pipe
    A = {}
    for bore, name in ((1.278, "NPS 1-1/4 Sch 80S, ID 1.278 in (32.461 mm)"), (1.25, "1.25 in (31.750 mm) bore")):
        for eta in (0.90, 1.00):
            f, prof = fanno_profile(bore, eta)
            pf = f["p_face_static_pa"]
            key = f"{name}, eta_c* {eta:.2f}"
            A[key] = dict(
                face_static_bar=pf / 1e5, face_stag_bar=f["p_face_stag_pa"] / 1e5,
                m_face=f["m_inlet"], m_exit=f["m_exit"], rho_face_hot_kg_m3=f["rho_face_kg_m3"],
                tau_res_ms=f["tau_res_s"] * 1e3, profile=prof,
                injector_cd075=injector(pf, 0.75), injector_cd07727=injector(pf, 0.7727),
                injector_cd0738=injector(pf, 0.738),
            )
    res["A_phase1_open_pipe"] = A
    # cold GOX density at face for cold-flow CFD comparison
    for key in list(A):
        pf = A[key]["face_static_bar"] * 1e5
        A[key]["rho_face_cold_GOX_293K"] = pf / (R_GOX * T_GOX_K)

    # ---------- B: Phase 2 choked stator ~ 5 bar (phase1_trade 5/8 plate rows as proxy)
    B = {}
    for pc in (4.910e5, 5.0e5, 5.464e5):
        B[f"face static {pc/1e5:.3f} bar"] = dict(
            rho_face_cold_GOX_293K=pc / (R_GOX * T_GOX_K),
            injector_cd075=injector(pc, 0.75), injector_cd07727=injector(pc, 0.7727))
    a_plate = math.pi / 4 * (5 / 8 * IN) ** 2
    B["throat_area_5_8in_plate_mm2"] = a_plate * 1e6
    # required effective throat area for 5.0 bar: mdot = Cd At P / (eta c*) -> At_eff = mdot eta c* / P
    for eta in (0.9, 1.0):
        gas = P.gas_at(5.0e5, eta)
        at_eff = 0.100 * gas.cstar_eff / 5.0e5
        B[f"required_effective_throat_area_5bar_eta{eta}_mm2"] = at_eff * 1e6
        B[f"required_geometric_throat_area_5bar_eta{eta}_Cd0.97_mm2"] = at_eff * 1e6 / 0.97
    res["B_phase2_choked_stator"] = B

    # ---------- C: subsonic stator
    # stator exit static = p_b (back pressure downstream of stator, >= ambient). Subsonic isentropic nozzle.
    # mdot = Cd A rho_e u_e ; solve p0 (=Pc stagnation at stator inlet) for given A and p_b.
    C = {"curves": []}
    D_rot = 5.75 * IN
    U_tip = math.pi * D_rot * 12500 / 60
    C["rotor_pitchline_speed_m_s_at_12500rpm"] = U_tip
    for eta in (0.9, 1.0):
        gas = P.gas_at(2.0e5, eta)
        gam = gas.gamma
        a0 = math.sqrt(gam * gas.r_eff * gas.t0_k)
        C[f"stagnation_sound_speed_eta{eta}_m_s"] = a0
        C[f"T0_eta{eta}_K"] = gas.t0_k
    C["ideal_spouting_velocity_for_U_over_C_0.4_to_0.5"] = [U_tip / 0.5, U_tip / 0.4]
    rows = []
    eta = 0.9
    gas = P.gas_at(2.0e5, eta)
    gam = gas.gamma
    for pb_bar in (1.01325, 1.2, 1.5):
        pb = pb_bar * 1e5
        for d_in in (0.375, 0.4375, 0.5, 0.5625, 0.625, 0.75, 0.875, 1.0, 1.125):
            Ageo = math.pi / 4 * (d_in * IN) ** 2
            for cd in (0.97,):
                Aeff = cd * Ageo
                def mdot_of_p0(p0):
                    if p0 <= pb:
                        return 0.0
                    r = pb / p0
                    rc = (2 / (gam + 1)) ** (gam / (gam - 1))
                    if r <= rc:
                        # choked: use sonic flux
                        return Aeff * p0 * math.sqrt(gam / (gas.r_eff * gas.t0_k)) * (2 / (gam + 1)) ** ((gam + 1) / (2 * (gam - 1)))
                    return Aeff * p0 * math.sqrt(2 * gam / ((gam - 1) * gas.r_eff * gas.t0_k) * (r ** (2 / gam) - r ** ((gam + 1) / gam)))
                try:
                    p0 = brentq(lambda p0: mdot_of_p0(p0) - 0.100, pb * 1.0000001, 200e5)
                except ValueError:
                    continue
                r = pb / p0
                rc = (2 / (gam + 1)) ** (gam / (gam - 1))
                choked = r <= rc
                rr = max(r, rc)
                m = math.sqrt(2 / (gam - 1) * (rr ** (-(gam - 1) / gam) - 1))
                te = gas.t0_k * rr ** ((gam - 1) / gam)
                ue = m * math.sqrt(gam * gas.r_eff * te)
                # spouting velocity ideal: c0 = sqrt(2 cp T0 (1 - (pb/p0)^...))
                cp = gam * gas.r_eff / (gam - 1)
                c0 = math.sqrt(2 * cp * gas.t0_k * (1 - rr ** ((gam - 1) / gam)))
                inj = injector(p0, 0.75)
                rows.append(dict(p_back_bar=pb_bar, d_stator_exit_in=d_in, d_mm=d_in * IN * 1e3, cd=cd,
                                 pc_stag_bar=p0 / 1e5, choked=bool(choked), stator_exit_mach=m,
                                 stator_exit_velocity_m_s=ue, ideal_spouting_c0_m_s=c0,
                                 U_over_C=U_tip / c0 if c0 > 0 else None,
                                 gox_choked=inj["gox"]["choked"], J=inj["J_hole_exit"],
                                 diesel_stiffness=inj["diesel_stiffness_dp_over_pc"]))
    C["curves"] = rows
    res["C_subsonic_stator"] = C
    (HERE / "operating_points.json").write_text(json.dumps(res, indent=1))
    return res


if __name__ == "__main__":
    r = main()
    for k, v in r["A_phase1_open_pipe"].items():
        i = v["injector_cd075"]
        print("A", k, "face %.4f stag %.4f Mface %.3f Mexit %.3f rho_hot %.4f tau %.3f ms coldrho %.3f" % (
            v["face_static_bar"], v["face_stag_bar"], v["m_face"], v["m_exit"], v["rho_face_hot_kg_m3"], v["tau_res_ms"], v["rho_face_cold_GOX_293K"]))
        print("   diesel dp %.4f manifold %.4f u %.3f stiff %.3f | GOX P0 %.4f choked %s pe %.4f pe/pf %.3f Mfe %.3f dfe %.3f xmd %.3f | J %.3f" % (
            i["diesel_dp_bar"], i["diesel_manifold_bar"], i["diesel_u_vc_m_s"], i["diesel_stiffness_dp_over_pc"],
            i["gox"]["p0_bar"], i["gox"]["choked"], i["gox"]["p_hole_exit_bar"], i["gox"]["p_hole_exit_over_p_face"],
            i["gox"]["fully_expanded_mach"], i["gox"]["fully_expanded_jet_diameter_mm"], i["gox"]["mach_disk_distance_mm_crist"], i["J_hole_exit"]))
        for cd in ("injector_cd07727", "injector_cd0738"):
            g = v[cd]["gox"]
            print("   cd", g["cd"], "P0 %.4f pe %.4f pe/pf %.3f Mfe %.3f J %.3f" % (g["p0_bar"], g["p_hole_exit_bar"], g["p_hole_exit_over_p_face"], g["fully_expanded_mach"], v[cd]["J_hole_exit"]))
        print("   profile", [(round(p["x_mm"]), round(p["mach"], 3), round(p["p_static_bar"], 4)) for p in v["profile"][::2]])
    for k, v in r["B_phase2_choked_stator"].items():
        if isinstance(v, dict):
            i = v["injector_cd075"]
            print("B", k, "coldrho %.3f diesel dp %.4f manifold %.4f stiff %.3f GOX P0 %.4f choked %s Me %.3f J %.3f" % (
                v["rho_face_cold_GOX_293K"], i["diesel_dp_bar"], i["diesel_manifold_bar"], i["diesel_stiffness_dp_over_pc"],
                i["gox"]["p0_bar"], i["gox"]["choked"], i["gox"]["exit_mach"], i["J_hole_exit"]))
        else:
            print("B", k, round(v, 2))
    c = r["C_subsonic_stator"]
    print({k: v for k, v in c.items() if k != "curves"})
    for row in c["curves"]:
        print("C pb %.2f d %.4f in (%.2f mm) Pc %.3f choked %s M %.3f ue %.1f c0 %.1f U/C %.3f goxchoked %s J %.3f stiff %.3f" % (
            row["p_back_bar"], row["d_stator_exit_in"], row["d_mm"], row["pc_stag_bar"], row["choked"], row["stator_exit_mach"],
            row["stator_exit_velocity_m_s"], row["ideal_spouting_c0_m_s"], row["U_over_C"], row["gox_choked"], row["J"], row["diesel_stiffness"]))
