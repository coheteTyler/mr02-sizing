"""Build MR-02 one-page design point JSON and Markdown summary from live sizing modules.

All predictions are tagged PREDICTED. Every number traces to its derivation doc, test, or source.
"""
from __future__ import annotations

import json
from pathlib import Path

from sizing.chamber.chamber import PIPE_SPECS, diesel_droplet_evap_time_s, size_chamber
from sizing.cooling.cooling import MATERIALS, bartz_hg, dittus_boelter_hg, simulate_transient_wall
from sizing.feed.feed_budget import compute_feed_budget, controls_handoff_table
from sizing.thermo import equilibrium_state
from sizing.throat.throat import IN_TO_M, evaluate_turbine_match, size_throat
from sizing.validation.mr01_validation import run_mr01_validation

OUT_DIR = Path(__file__).resolve().parent


def compute_all() -> dict:
    # Verified MR-02 panel c operating point (b40e1d7): 0.100 kg/s, O/F 0.282, Pc 5 bar, 1.25 in bore
    mdot = 0.100
    of_ratio = 0.282
    pc_bar = 5.0
    eta_cstar = 0.90
    cd_t = 0.97

    gas_5_core = equilibrium_state(5e5, of_ratio, "DieselTyp")
    gas_5_wall_c = equilibrium_state(5e5, 0.260, "DieselTyp")
    gas_4_core = equilibrium_state(4e5, of_ratio, "DieselTyp")
    gas_6_core = equilibrium_state(6e5, of_ratio, "DieselTyp")

    # 1. Throat & sensitivity
    th_5 = size_throat(mdot, 5e5, of_ratio, eta_cstar=eta_cstar, cd_t=cd_t)
    throat_sweep = []
    for pc in (4.0, 5.0, 6.0):
        for eta in (1.0, 0.90, 0.80, 0.70):
            t = size_throat(mdot, pc * 1e5, of_ratio, eta_cstar=eta, cd_t=cd_t)
            throat_sweep.append({
                "pc_bar": pc,
                "eta_cstar": eta,
                "cd_t": cd_t,
                "a_t_mm2": round(t.a_t_m2 * 1e6, 2),
                "d_t_exact_mm": round(t.d_t_exact_m * 1e3, 2),
                "drill_label": t.drill_label,
                "d_t_drill_mm": round(t.d_t_drill_m * 1e3, 3),
                "pc_actual_bar": round(t.pc_actual_drill_pa / 1e5, 3),
                "contraction_ratio": round(t.contraction_ratio, 2),
            })

    cd_sweep = []
    for cd in (0.95, 0.97, 0.99):
        t = size_throat(mdot, 5e5, of_ratio, eta_cstar=eta_cstar, cd_t=cd)
        cd_sweep.append({
            "cd_t": cd,
            "d_t_exact_mm": round(t.d_t_exact_m * 1e3, 2),
            "drill_label": t.drill_label,
            "d_t_drill_mm": round(t.d_t_drill_m * 1e3, 3),
            "pc_actual_bar": round(t.pc_actual_drill_pa / 1e5, 3),
        })

    # 2. Turbine match (0.100 vs 0.400 kg/s)
    turb_010_5 = evaluate_turbine_match(0.100, 5e5)
    turb_040_5 = evaluate_turbine_match(0.400, 5e5)
    turb_010_4 = evaluate_turbine_match(0.100, 4e5)
    turb_010_6 = evaluate_turbine_match(0.100, 6e5)

    # 3. Chamber L* & pipes
    ch_nom_150 = size_chamber(1.50, "1.25_nominal_tube", mdot, 5e5, of_ratio, eta_cstar, cd_t)
    chamber_sweep = []
    for pk in ("1.25_nominal_tube", "NPS_1.25_Sch80S", "NPS_1.25_Sch40S", "NPS_2_Sch40S"):
        for lstar in (1.0, 1.5, 2.5, 4.27):
            c = size_chamber(lstar, pk, mdot, 5e5, of_ratio, eta_cstar, cd_t)
            chamber_sweep.append({
                "pipe_key": pk,
                "pipe_id_in": c.pipe.id_in,
                "pipe_id_mm": round(c.pipe.id_m * 1e3, 2),
                "lstar_m": lstar,
                "v_c_cm3": round(c.v_c_m3 * 1e6, 1),
                "l_cyl_mm": round(c.l_cyl_m * 1e3, 1),
                "l_cyl_in": round(c.l_cyl_in, 2),
                "tau_res_ms": round(c.tau_res_s * 1e3, 2),
                "mach_c": round(c.mach_c, 4),
                "u_c_m_s": round(c.u_c_m_s, 2),
                "rayleigh_p0_ratio": round(c.rayleigh_p0_ratio, 4),
                "re_chamber": round(c.re_chamber, 0),
            })

    evap_sweep = []
    for d_um in (50, 100, 150, 200):
        te, ke, bt = diesel_droplet_evap_time_s(d_um * 1e-6, ch_nom_150.throat.gas, rel_vel_m_s=15.0)
        evap_sweep.append({
            "d0_um": d_um,
            "b_t": round(bt, 2),
            "k_evap_mm2_s": round(ke * 1e6, 3),
            "t_evap_ms": round(te * 1e3, 2),
            "l_evap_mm": round(ch_nom_150.u_c_m_s * te * 1e3, 1),
        })

    # 4. Cooling (304 SS across pipe schedules, core vs panel c wall, plus 1/4 in throat insert)
    cooling_rows = []
    for pk in ("1.25_nominal_tube", "NPS_1.25_Sch40S", "NPS_1.25_Sch80S"):
        c = size_chamber(1.50, pk, mdot, 5e5, of_ratio, eta_cstar, cd_t)
        for of_lbl, of_val in (("core_0.282", 0.282), ("panel_c_wall_0.260", 0.260)):
            g = equilibrium_state(c.throat.pc_actual_drill_pa, of_val, "DieselTyp")
            r_rad = simulate_transient_wall(
                g, c.throat.pc_actual_drill_pa, c.throat.cstar_eff_m_s, c.throat.d_t_drill_m,
                0.5 * c.pipe.id_m, c.pipe.wall_m, c.throat.a_t_drill_m2 / c.pipe.area_m2,
                c.mach_c, "SS304", "chamber", include_soot_rad=True,
            )
            r_norad = simulate_transient_wall(
                g, c.throat.pc_actual_drill_pa, c.throat.cstar_eff_m_s, c.throat.d_t_drill_m,
                0.5 * c.pipe.id_m, c.pipe.wall_m, c.throat.a_t_drill_m2 / c.pipe.area_m2,
                c.mach_c, "SS304", "chamber", include_soot_rad=False,
            )
            hg_db = dittus_boelter_hg(g, c.u_c_m_s, c.pipe.id_m)
            cooling_rows.append({
                "pipe_key": pk,
                "wall_mm": round(c.pipe.wall_m * 1e3, 2),
                "of_case": of_lbl,
                "t_aw_k": round(r_rad.t_aw_k, 1),
                "hg_bartz0_w_m2k": round(r_rad.hg_initial_w_m2k, 1),
                "hg_db_w_m2k": round(hg_db, 1),
                "biot0": round(r_rad.biot_initial, 3),
                "q0_rad_kw_m2": round(r_rad.q_initial_w_m2 / 1e3, 1),
                "t_in_rad_k": {str(int(t)): round(v, 1) for t, v in zip(r_rad.times_s, r_rad.t_inner_k)},
                "t_out_rad_30s_k": round(r_rad.t_outer_k[-1], 1),
                "t_in_norad_30s_k": round(r_norad.t_inner_k[-1], 1),
                "survives_30s_oxidation": r_rad.survives_30s_oxidation,
                "survives_30s_creep_onset": r_rad.survives_30s_creep_onset,
            })

    r_th = simulate_transient_wall(
        gas_5_core, th_5.pc_actual_drill_pa, th_5.cstar_eff_m_s, th_5.d_t_drill_m,
        0.5 * th_5.d_t_drill_m, 0.25 * IN_TO_M, 1.0, 1.0,
        "SS304", "throat", dt_over_rc=4.0 / 3.0, include_soot_rad=True,
    )
    throat_thermal = {
        "wall_in": "1/4 in (6.35 mm) 304 SS insert",
        "t_aw_k": round(r_th.t_aw_k, 1),
        "hg_bartz0_w_m2k": round(r_th.hg_initial_w_m2k, 1),
        "biot0": round(r_th.biot_initial, 3),
        "q0_rad_kw_m2": round(r_th.q_initial_w_m2 / 1e3, 1),
        "t_in_rad_k": {str(int(t)): round(v, 1) for t, v in zip(r_th.times_s, r_th.t_inner_k)},
        "t_out_rad_30s_k": round(r_th.t_outer_k[-1], 1),
        "survives_30s_oxidation": r_th.survives_30s_oxidation,
        "survives_30s_creep_onset": r_th.survives_30s_creep_onset,
    }

    # 5. Feed budget
    feed_rows = []
    for pc in (4.0, 5.0, 6.0):
        for gox_line in ("1/2_OD_x_0.035", "1_OD_x_0.065"):
            b = compute_feed_budget(pc, mdot, of_ratio, gox_tube_key=gox_line)
            feed_rows.append({
                "pc_bar": pc,
                "gox_line": gox_line,
                "diesel_inj_dp_bar": round(b.diesel_inj_dp_bar, 3),
                "diesel_stiffness_pct": round(b.diesel_stiffness * 100.0, 1),
                "diesel_u_vc_m_s": round(b.diesel_u_vc_m_s, 2),
                "diesel_man_bar": round(b.diesel_man_bar, 3),
                "diesel_line_dp_bar": round(b.diesel_line_dp_bar, 3),
                "diesel_supply_req_bar_abs": round(b.diesel_supply_req_bar_abs, 3),
                "diesel_supply_req_psig": round(b.diesel_supply_req_psig, 1),
                "gox_inj_dp_bar": round(b.gox_inj_dp_bar, 3),
                "gox_stiffness_pct": round(b.gox_stiffness * 100.0, 1),
                "gox_mach": round(b.gox_mach, 3),
                "gox_u_exit_m_s": round(b.gox_u_exit_m_s, 1),
                "gox_choked": b.gox_choked,
                "gox_man_bar": round(b.gox_man_bar, 3),
                "gox_line_dp_bar": round(b.gox_line_dp_bar, 3),
                "gox_reg_req_bar_abs": round(b.gox_reg_outlet_req_bar_abs, 3),
                "gox_margin_2000psig_bar": round(b.gox_margin_2000psig_bar, 2),
                "gox_margin_200psig_bar": round(b.gox_margin_200psig_bar, 2),
                "argon_min_bar_abs": round(b.argon_min_supply_bar_abs, 2),
                "argon_min_psig": round(b.argon_min_supply_psig, 1),
            })

    b5_half = compute_feed_budget(5.0, mdot, of_ratio, gox_tube_key="1/2_OD_x_0.035")
    handoff = controls_handoff_table(b5_half)

    # 6. MR-01 validation
    mr01 = [
        {
            "label": r.label,
            "of_ratio": r.of_ratio,
            "pc_bar": r.pc_bar,
            "card": r.card_name,
            "t0_k": round(r.gas.t0_k, 1),
            "t0_c": round(r.t0_c, 1),
            "soot_pct": round(r.gas.y_soot * 100.0, 1),
            "exceeds_solidus_1420C": r.exceeds_mild_steel_solidus,
            "exceeds_liquidus_1525C": r.exceeds_mild_steel_liquidus,
            "wall_t_17s_c": round(r.wall_t_inner_17s_c, 1),
            "wall_t_34s_c": round(r.wall_t_inner_34s_c, 1),
        }
        for r in run_mr01_validation()
    ]

    return {
        "status": "PREDICTED — awaiting Laser sign-off",
        "operating_point": {
            "mdot_total_kg_s": mdot,
            "mdot_diesel_kg_s": round(mdot / (1.0 + of_ratio), 4),
            "mdot_gox_kg_s": round(mdot - mdot / (1.0 + of_ratio), 4),
            "of_ratio": of_ratio,
            "pc_design_bar": pc_bar,
            "pc_sweep_bar": [4.0, 5.0, 6.0],
            "bore_id_in": "1-1/4 in (31.75 mm) nominal; ASME NPS 1-1/4 Sch 80S = 1.278 in (32.46 mm), Sch 40S = 1.380 in (35.05 mm)",
            "injector_winner": "Panel c (b40e1d7): 4 x 1/16 in (1.588 mm) diesel like-doublets (L/d=4) + 2 x 5/32 in (3.969 mm) aimed GOX",
            "t0_core_k": round(gas_5_core.t0_k, 1),
            "t0_wall_panel_c_k": round(gas_5_wall_c.t0_k, 1),
            "cstar_fr_m_s": round(gas_5_core.cstar_fr_m_s, 1),
            "gamma_fr": round(gas_5_core.gamma_fr, 3),
            "m_1n_kg_kmol": round(gas_5_core.m_1n_kg_kmol, 2),
            "cp_fr_j_kgk": round(gas_5_core.cp_fr_j_kgk, 1),
            "soot_mass_pct": round(gas_5_core.y_soot * 100.0, 1),
        },
        "throat_baseline": {
            "eta_cstar": eta_cstar,
            "cd_t": cd_t,
            "d_t_exact_mm": round(th_5.d_t_exact_m * 1e3, 2),
            "drill_label": th_5.drill_label,
            "d_t_drill_mm": round(th_5.d_t_drill_m * 1e3, 3),
            "pc_actual_bar": round(th_5.pc_actual_drill_pa / 1e5, 3),
            "contraction_ratio": round(th_5.contraction_ratio, 2),
        },
        "throat_sweep": throat_sweep,
        "cd_t_sweep": cd_sweep,
        "turbine_match": {
            "mr02_010_5bar": {
                "pressure_ratio": round(turb_010_5.pressure_ratio, 2),
                "delta_h_s_kj_kg": round(turb_010_5.delta_h_s_j_kg / 1e3, 1),
                "c0_m_s": round(turb_010_5.c0_m_s, 1),
                "u_blade_m_s": round(turb_010_5.u_blade_m_s, 2),
                "u_over_c0": round(turb_010_5.u_over_c0, 4),
                "u_over_c0_opt": round(turb_010_5.u_over_c0_opt, 3),
                "eta_diag_impulse": round(turb_010_5.eta_diag_impulse, 3),
                "power_isentropic_kw": round(turb_010_5.power_isentropic_w / 1e3, 2),
                "power_shaft_12500rpm_kw": round(turb_010_5.power_shaft_matched_rpm_w / 1e3, 2),
                "power_shaft_opt_rpm_kw": round(turb_010_5.power_shaft_opt_rpm_w / 1e3, 2),
                "opt_rpm_at_5_75in": round(turb_010_5.opt_rpm_at_rotor_d, 0),
            },
            "chat_040_5bar": {
                "power_isentropic_kw": round(turb_040_5.power_isentropic_w / 1e3, 2),
                "power_shaft_12500rpm_kw": round(turb_040_5.power_shaft_matched_rpm_w / 1e3, 2),
                "power_shaft_opt_rpm_kw": round(turb_040_5.power_shaft_opt_rpm_w / 1e3, 2),
            },
            "mr02_010_4bar_isen_kw": round(turb_010_4.power_isentropic_w / 1e3, 2),
            "mr02_010_6bar_isen_kw": round(turb_010_6.power_isentropic_w / 1e3, 2),
        },
        "chamber_sweep": chamber_sweep,
        "droplet_evaporation": evap_sweep,
        "cooling_chamber": cooling_rows,
        "cooling_throat": throat_thermal,
        "feed_budget": feed_rows,
        "controls_handoff": handoff,
        "mr01_validation": mr01,
    }


if __name__ == "__main__":
    data = compute_all()
    out_json = OUT_DIR / "design_point.json"
    out_json.write_text(json.dumps(data, indent=2) + "\n")
    print(f"Wrote {out_json} ({len(json.dumps(data))} bytes)")
    print("OPERATING:", json.dumps(data["operating_point"]))
    print("THROAT:", json.dumps(data["throat_baseline"]))
    print("TURBINE:", json.dumps(data["turbine_match"]))
    print("CHAMBER (1.5 m L*):", json.dumps([r for r in data["chamber_sweep"] if r["lstar_m"] == 1.5]))
    print("EVAP:", json.dumps(data["droplet_evaporation"]))
    print("COOLING_CH (Sch40S & Sch80S):", json.dumps([r for r in data["cooling_chamber"] if r["pipe_key"] != "1.25_nominal_tube"]))
    print("COOLING_TH:", json.dumps(data["cooling_throat"]))
    print("FEED (5 bar):", json.dumps([r for r in data["feed_budget"] if r["pc_bar"] == 5.0]))
    print("MR01:", json.dumps(data["mr01_validation"]))
