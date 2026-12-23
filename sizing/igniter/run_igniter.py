"""Build results.json and igniter_trade.png for the MR-02 spark-torch igniter.

Run: cd /workspace/mr02/work && venv/bin/python -m sizing.igniter.run_igniter
All outputs PREDICTED.
"""
from __future__ import annotations

import json
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from sizing.igniter import model as m  # noqa: E402

# ---- design choices (justified in D_igniter.md) ----
FUEL = "propane"
THROAT = "5/64 in"
FUEL_ORIFICE = "1/32 in"
OX_ORIFICE = "1/32 in"
P_FUEL_REG_PA = 8.00 * m.BAR          # propane regulator set point, abs (below psat at 20 C = 8.36 bar)
P_OX_PA = m.P_GOX_SET_PA              # GOX 125 psig regulator set point, abs
BORE_TUBE = "3/8 in OD x 0.049 in wall"
BORE_ID_IN = 0.375 - 2 * 0.049
WALL_IN = 0.049
CHAMBER_LEN_IN = 1.25                 # face to start of throat convergence, recommendation
CD_ORIFICE = 0.70
CD_THROAT = 0.97
ETA_CSTAR = 0.90
CORE_OF = None                        # set to stoichiometric


def label(d_label: str) -> str:
    return m.drill_str(d_label, m.drill_by_label(d_label) / m.IN)


def op_dict(op: m.OperatingPoint) -> dict:
    q = m.heat_release_j_kg(FUEL, op.of_ratio, op.pc_pa)
    pm = MAIN_POWER_W
    return dict(pc_bar=op.pc_pa / m.BAR, of_ratio=op.of_ratio, t0_k=op.t0_k,
                cstar_eq_m_s=op.cstar_eq_m_s,
                mdot_fuel_g_s=op.mdot_fuel * 1e3, mdot_ox_g_s=op.mdot_ox * 1e3, mdot_total_g_s=op.mdot_total * 1e3,
                heat_release_mj_kg=q / 1e6, thermal_power_kw=op.mdot_total * q / 1e3,
                thermal_power_pct_of_main=100 * op.mdot_total * q / pm,
                stiffness_fuel=op.stiffness_fuel, stiffness_ox=op.stiffness_ox,
                fuel_injector_choked=op.fuel_choked, ox_injector_choked=op.ox_choked)


MAIN_Q = m.heat_release_j_kg("diesel", m.MAIN_OF, m.MAIN_PC_BAR * m.BAR)
MAIN_POWER_W = m.MAIN_MDOT * MAIN_Q


def build() -> dict:
    at = m.area(m.drill_by_label(THROAT))
    af = m.area(m.drill_by_label(FUEL_ORIFICE))
    ao = m.area(m.drill_by_label(OX_ORIFICE))
    op = m.solve_operating_point(FUEL, af, ao, at, P_FUEL_REG_PA, P_OX_PA,
                                 cd_fuel=CD_ORIFICE, cd_ox=CD_ORIFICE, cd_throat=CD_THROAT, eta_cstar=ETA_CSTAR)
    st = m.torch_state(FUEL, op.pc_pa, op.of_ratio)
    dt = m.drill_by_label(THROAT)
    bore = BORE_ID_IN * m.IN
    lc = CHAMBER_LEN_IN * m.IN
    vol = m.area(bore) * lc
    core_of = m.stoich_of(FUEL)

    # staged split: core fuel sized for stoichiometric core with all GOX; rest of fuel as sleeve/film
    mf_core = op.mdot_ox / core_of
    gf, rf = m.supply_props(FUEL, P_FUEL_REG_PA)
    a_core = m.orifice_area_for_mdot(mf_core, CD_ORIFICE, P_FUEL_REG_PA, op.pc_pa, m.T_SUPPLY_K, gf, rf)
    a_sleeve = m.orifice_area_for_mdot(op.mdot_fuel - mf_core, CD_ORIFICE, P_FUEL_REG_PA, op.pc_pa, m.T_SUPPLY_K, gf, rf)
    d_core = math.sqrt(4 * a_core / math.pi)
    d_sleeve = math.sqrt(4 * a_sleeve / math.pi)

    # fuel comparison at equal equivalence ratio and at stoichiometry
    phi = core_of / op.of_ratio
    comp = []
    for f in ("propane", "methane", "diesel"):
        ost = m.stoich_of(f)
        of_f = ost / phi
        s = m.torch_state(f, op.pc_pa, of_f)
        q = m.heat_release_j_kg(f, of_f, op.pc_pa)
        ss = m.torch_state(f, op.pc_pa, ost)
        qs = m.heat_release_j_kg(f, ost, op.pc_pa)
        onset = None
        try:
            from scipy.optimize import brentq
            onset = brentq(lambda o: m.torch_state(f, op.pc_pa, o).soot_mass_frac - 1e-4, 0.8, 1.4)
        except ValueError:
            pass
        row = dict(fuel=f, cea_card=m.FUELS[f], stoich_of=ost,
                   fuel_rich_of_equal_phi=of_f, phi=phi, t0_fuel_rich_k=s.t0_k, cstar_fuel_rich_m_s=s.cstar_eq_m_s,
                   heat_release_fuel_rich_mj_kg=q / 1e6, soot_fuel_rich=s.soot_mass_frac,
                   t0_stoich_k=ss.t0_k, cstar_stoich_m_s=ss.cstar_eq_m_s, heat_release_stoich_mj_kg=qs / 1e6,
                   mdot_for_same_power_g_s=op.mdot_total * m.heat_release_j_kg(FUEL, op.of_ratio, op.pc_pa) / q * 1e3,
                   soot_onset_of=onset, fuel_lhv_mj_kg=m.fuel_lhv_j_kg(f) / 1e6)
        if f in m.FLAMM_O2:
            lo, hi = m.FLAMM_O2[f]
            row["flammability_o2_vol_pct"] = [lo, hi]
            row["flammability_o2_of_range"] = [m.of_from_fuel_vol_pct(hi, f), m.of_from_fuel_vol_pct(lo, f)]
            row["mie_air_mj"] = m.MIE_AIR_MJ[f]
        comp.append(row)

    # sensitivity
    sens = []
    cases = []
    for tp in (15.0, 20.0, 25.0):
        for po, tag in ((m.P_GOX_DROOP_PA, "GOX droop 118.3 psig"), (m.P_GOX_SET_PA, "GOX set 125 psig")):
            cases.append((f"unregulated propane vapor, bottle {tp:.0f} C, {tag}", m.propane_vapor_pressure_pa(tp + 273.15), po, {}))
    for pf in (7.6, 7.8, 8.0, 8.2):
        for po, tag in ((m.P_GOX_DROOP_PA, "GOX droop 118.3 psig"), (m.P_GOX_SET_PA, "GOX set 125 psig")):
            cases.append((f"regulated propane {pf:.2f} bar abs, {tag}", pf * m.BAR, po, {}))
    for cd in (0.60, 0.80):
        cases.append((f"regulated propane 8.00 bar, GOX set, Cd fuel {cd:.2f}", P_FUEL_REG_PA, P_OX_PA, dict(cd_fuel=cd)))
        cases.append((f"regulated propane 8.00 bar, GOX set, Cd ox {cd:.2f}", P_FUEL_REG_PA, P_OX_PA, dict(cd_ox=cd)))
    for eta in (0.80, 1.00):
        for po, tag in ((m.P_GOX_DROOP_PA, "GOX droop"), (m.P_GOX_SET_PA, "GOX set")):
            cases.append((f"regulated propane 8.00 bar, {tag}, eta_c* {eta:.2f}", P_FUEL_REG_PA, po, dict(eta_cstar=eta)))
    for name, pf, po, kw in cases:
        try:
            o = m.solve_operating_point(FUEL, af, ao, at, pf, po, **kw)
            d = op_dict(o)
            d["case"] = name
            d["p_fuel_bar"] = pf / m.BAR
            d["p_ox_bar"] = po / m.BAR
            d["soot_mass_frac"] = m.torch_state(FUEL, o.pc_pa, o.of_ratio).soot_mass_frac
            sens.append(d)
        except Exception as e:  # no positive-flow solution
            sens.append(dict(case=name, error=str(e)))

    # back pressure sweep (main chamber filling / running)
    back = []
    for pb in (1.01325, 2.0, 3.0, 3.5, 4.0, 5.0, 6.0):
        r = m.solve_with_back_pressure(FUEL, af, ao, at, P_FUEL_REG_PA, P_OX_PA, pb * m.BAR,
                                       cd_throat=CD_THROAT, eta_cstar=ETA_CSTAR)
        r = {(k[:-3] + "_bar" if k.endswith("_pa") else k): (v / m.BAR if k.endswith("_pa") else v) for k, v in r.items()}
        r["p_back_bar"] = pb
        back.append(r)

    # wall transient
    thermal = {}
    for stn in ("throat", "chamber"):
        h = m.wall_transient(st, op.pc_pa, dt, bore, WALL_IN * m.IN, 10.0, stn, eta_cstar=ETA_CSTAR)
        idx = {t: h["times_s"].index(t) for t in (1.0, 2.0, 3.0)}
        thermal[stn] = dict(hg_initial_w_m2k=h["hg_initial"], biot_initial=h["biot_initial"], t_aw_k=h["t_aw_k"],
                            mach=h["mach"],
                            t_inner_1s_k=h["t_inner_k"][idx[1.0]], t_inner_2s_k=h["t_inner_k"][idx[2.0]],
                            t_inner_3s_k=h["t_inner_k"][idx[3.0]], t_outer_3s_k=h["t_outer_k"][idx[3.0]],
                            t_to_oxidation_limit_s=m.time_to_temperature(h, m.SS304["t_oxid"]),
                            t_to_solidus_s=m.time_to_temperature(h, m.SS304["t_melt"]))
    # thermal at the hotter back-pressured state (main at 6 bar)
    hot = [b for b in back if b["p_back_bar"] == 6.0][0]
    st_hot = m.torch_state(FUEL, hot["pc_bar"] * m.BAR, hot["of_ratio"])
    h = m.wall_transient(st_hot, hot["pc_bar"] * m.BAR, dt, bore, WALL_IN * m.IN, 10.0, "throat", eta_cstar=ETA_CSTAR)
    thermal["throat_if_held_with_main_at_6bar"] = dict(
        t0_k=st_hot.t0_k, of_ratio=hot["of_ratio"],
        t_to_oxidation_limit_s=m.time_to_temperature(h, m.SS304["t_oxid"]),
        t_to_solidus_s=m.time_to_temperature(h, m.SS304["t_melt"]))

    # diesel vapor
    diesel = dict(
        flash_point_min_c=52.0,
        lfl_ufl_air_vol_pct=[m.DIESEL_LFL_VOL_PCT, m.DIESEL_UFL_VOL_PCT],
        nc12_surrogate=[m.diesel_vapor_margin(t + 273.15) for t in (20.0, 25.0, 40.0, 52.0)],
        diesel_vapor_pressure_40c_kpa=[0.04, 0.4],
        jet_a_mie_mj_vs_temp_c={str(k): v for k, v in m.JET_A_MIE_MJ.items()},
    )

    res = dict(
        status="PREDICTED - awaiting Laser sign-off on D_igniter.md",
        main_gg=dict(mdot_kg_s=m.MAIN_MDOT, of_ratio=m.MAIN_OF, pc_bar=m.MAIN_PC_BAR,
                     heat_release_mj_kg=MAIN_Q / 1e6, thermal_power_kw=MAIN_POWER_W / 1e3,
                     band_1pct_kw=0.01 * MAIN_POWER_W / 1e3, band_5pct_kw=0.05 * MAIN_POWER_W / 1e3,
                     note="thermal power = LHV-basis equilibrium heat release (reactants -> products at 298.15 K, water vapor)"),
        design=dict(
            fuel="propane vapor (gas-phase card GC3H8, 298.15 K)",
            **op_dict(op),
            soot_mass_frac=st.soot_mass_frac,
            gamma_fr=st.gamma_fr,
            throat_critical_ratio=m.critical_ratio(st.gamma_fr),
            throat=label(THROAT), fuel_orifice=label(FUEL_ORIFICE), ox_orifice=label(OX_ORIFICE),
            bore=f"{BORE_TUBE} tube, ID {BORE_ID_IN:.3f} in ({bore * 1e3:.2f} mm)",
            contraction_ratio=(bore / dt) ** 2,
            chamber_length=f"{CHAMBER_LEN_IN:.2f} in ({lc * 1e3:.2f} mm)",
            lstar_mm=vol / at * 1e3, lstar_in=vol / at / m.IN,
            residence_ms=st.rho0 * vol / op.mdot_total * 1e3,
            p_fuel_feed_bar=P_FUEL_REG_PA / m.BAR, p_ox_feed_bar=P_OX_PA / m.BAR,
            p_ox_feed_psig=(P_OX_PA - m.ATM) / m.PSI, p_fuel_feed_psig=(P_FUEL_REG_PA - m.ATM) / m.PSI,
            propane_psat_bar={f"{t} C": m.propane_vapor_pressure_pa(t + 273.15) / m.BAR for t in (10, 15, 20, 25)},
            cd_orifice_assumed=CD_ORIFICE, cd_throat_assumed=CD_THROAT, eta_cstar_assumed=ETA_CSTAR,
            staged=dict(core_of=core_of, core_fuel_g_s=mf_core * 1e3, sleeve_fuel_g_s=(op.mdot_fuel - mf_core) * 1e3,
                        core_fuel_fraction=mf_core / op.mdot_fuel,
                        core_fuel_orifice_exact_mm=d_core * 1e3, core_fuel_orifice=m.drill_str(*m.nearest_drill(d_core)),
                        sleeve_fuel_orifice_exact_mm=d_sleeve * 1e3, sleeve_fuel_orifice=m.drill_str(*m.nearest_drill(d_sleeve)),
                        note="core + sleeve areas replace the single 1/32 in fuel orifice; split PREDICTED with Cd 0.70"),
        ),
        fuel_comparison=comp,
        sensitivity=sens,
        back_pressure_sweep=back,
        thermal_wall=thermal,
        diesel_ignitability=diesel,
    )
    return res


def plot(res: dict) -> None:
    """igniter_trade.png: T0, c*, torch thermal power vs O/F (top) and vs igniter Pc (bottom)."""
    fig, axs = plt.subplots(2, 3, figsize=(15, 8.6))
    ofs = np.linspace(0.9, 4.5, 37)
    colors = {"propane": "tab:red", "methane": "tab:blue", "diesel": "tab:gray"}
    pm = MAIN_POWER_W
    mdot_design = res["design"]["mdot_total_g_s"] * 1e-3
    for f in ("propane", "methane", "diesel"):
        t0 = [m.torch_state(f, 6.5 * m.BAR, float(of)).t0_k for of in ofs]
        cs = [m.torch_state(f, 6.5 * m.BAR, float(of)).cstar_eq_m_s for of in ofs]
        pw = [mdot_design * m.heat_release_j_kg(f, float(of), 6.5 * m.BAR) / 1e3 for of in ofs]
        axs[0, 0].plot(ofs, t0, color=colors[f], label=f"GOX/{f}")
        axs[0, 1].plot(ofs, cs, color=colors[f], label=f"GOX/{f}")
        axs[0, 2].plot(ofs, pw, color=colors[f], label=f"GOX/{f}")
    d = res["design"]
    axs[0, 0].axhline(m.SS304["t_melt"], color="k", ls=":", lw=1)
    axs[0, 0].text(2.6, m.SS304["t_melt"] + 40, "304 solidus 1673 K", fontsize=8)
    for ax in axs[0]:
        ax.axvline(d["of_ratio"], color="tab:red", ls="--", lw=0.8)
        ax.set_xlabel("igniter O/F (GOX/fuel)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    axs[0, 0].set_ylabel("T0 (K)")
    axs[0, 0].set_title("Equilibrium temperature vs O/F, Pc,ig = 6.5 bar")
    axs[0, 1].set_ylabel("c* equilibrium (m/s)")
    axs[0, 1].set_title("Characteristic velocity vs O/F, Pc,ig = 6.5 bar")
    axs[0, 2].set_ylabel("torch thermal power (kW)")
    axs[0, 2].set_title(f"Heat release vs O/F at design mdot {mdot_design * 1e3:.3f} g/s")
    axs[0, 2].axhspan(0.01 * pm / 1e3, 0.05 * pm / 1e3, color="g", alpha=0.12)
    axs[0, 2].text(2.8, 0.05 * pm / 1e3 + 0.3, "1-5% of main GG", fontsize=8)

    pcs = np.linspace(4.0, 9.0, 21)
    of_d = d["of_ratio"]
    at = m.area(m.drill_by_label(THROAT))
    t0p, csp, pwp = [], [], []
    for pc in pcs:
        s = m.torch_state(FUEL, pc * m.BAR, of_d)
        md = CD_THROAT * pc * m.BAR * at / (ETA_CSTAR * s.cstar_eq_m_s)
        t0p.append(s.t0_k)
        csp.append(s.cstar_eq_m_s)
        pwp.append(md * m.heat_release_j_kg(FUEL, of_d, pc * m.BAR) / 1e3)
    axs[1, 0].plot(pcs, t0p, color="tab:red")
    axs[1, 1].plot(pcs, csp, color="tab:red")
    axs[1, 2].plot(pcs, pwp, color="tab:red", label="5/64 in throat, propane O/F %.2f" % of_d)
    axs[1, 2].axhspan(0.01 * pm / 1e3, 0.05 * pm / 1e3, color="g", alpha=0.12)
    axs[1, 2].legend(fontsize=8)
    for ax in axs[1]:
        ax.axvline(d["pc_bar"], color="tab:red", ls="--", lw=0.8)
        ax.set_xlabel("igniter Pc (bar)")
        ax.grid(alpha=0.3)
    axs[1, 0].set_ylabel("T0 (K)")
    axs[1, 0].set_title("Temperature vs Pc,ig (weak dependence)")
    axs[1, 1].set_ylabel("c* equilibrium (m/s)")
    axs[1, 1].set_title("c* vs Pc,ig")
    axs[1, 2].set_ylabel("torch thermal power (kW)")
    axs[1, 2].set_title("Power vs Pc,ig for the fixed 5/64 in throat")
    fig.suptitle("MR-02 spark-torch igniter trade (PREDICTED, live RocketCEA). Dashed: design O/F %.2f, Pc,ig %.2f bar"
                 % (d["of_ratio"], d["pc_bar"]))
    fig.tight_layout()
    fig.savefig(m.HERE / "igniter_trade.png", dpi=130)

    fig2, ax = plt.subplots(1, 2, figsize=(11, 4.4))
    af = m.area(m.drill_by_label(FUEL_ORIFICE))
    ao = m.area(m.drill_by_label(OX_ORIFICE))
    pfs = np.linspace(7.2, 8.36, 25) * m.BAR
    for po, tag in ((m.P_GOX_DROOP_PA, "GOX droop 9.17 bar"), (m.P_GOX_SET_PA, "GOX set 9.63 bar")):
        pcl, ofr = [], []
        for pf in pfs:
            o = m.solve_operating_point(FUEL, af, ao, at, float(pf), po)
            pcl.append(o.pc_pa / m.BAR)
            ofr.append(o.of_ratio)
        ax[0].plot(pfs / m.BAR, pcl, label=tag)
        ax[1].plot(pfs / m.BAR, ofr, label=tag)
    ax[1].axhspan(1.085, 1.30, color="g", alpha=0.12)
    ax[1].text(7.25, 1.31, "target O/F 1.09-1.30", fontsize=8)
    ax[0].axhline(5.0, color="k", ls=":", lw=1)
    ax[0].axhline(6.0, color="k", ls="--", lw=1)
    ax[0].text(7.22, 5.03, "main Pc 5 bar", fontsize=8)
    ax[0].text(7.22, 6.03, "main Pc 6 bar", fontsize=8)
    ax[0].set_ylabel("igniter Pc (bar)")
    ax[1].set_ylabel("igniter O/F")
    for a in ax:
        a.set_xlabel("propane feed pressure (bar abs)")
        a.grid(alpha=0.3)
        a.legend(fontsize=8)
    fig2.suptitle("MR-02 igniter: 5/64 in throat, 1/32 in fuel + 1/32 in GOX orifices (PREDICTED)")
    fig2.tight_layout()
    fig2.savefig(m.HERE / "igniter_feed_sensitivity.png", dpi=130)


def main() -> None:
    res = build()
    (m.HERE / "results.json").write_text(json.dumps(res, indent=2, default=float))
    plot(res)
    d = res["design"]
    print(json.dumps({k: d[k] for k in ("pc_bar", "of_ratio", "t0_k", "mdot_total_g_s", "thermal_power_kw",
                                        "thermal_power_pct_of_main", "stiffness_fuel", "stiffness_ox")}, indent=1))


if __name__ == "__main__":
    main()
