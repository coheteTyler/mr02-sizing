"""Unit tests for MR-02 feed-system pressure ladder and Controls handoff."""
from sizing.feed.feed_budget import (
    compute_feed_budget,
    controls_handoff_table,
    haaland_friction_factor,
    solve_diesel_orifice,
    solve_gox_orifice,
)


def test_panel_c_diesel_and_gox_match_verified_point():
    d = solve_diesel_orifice(mdot_f=0.0780, pc_pa=5.0e5)
    # Verified b40e1d7 panel c: v = 15.76 m/s, dP = 1.052 bar, stiffness = 21.0%
    assert abs(d["u_vc_m_s"] - 15.76) < 0.05
    assert abs(d["dp_pa"] / 1e5 - 1.052) < 0.005
    assert abs(d["stiffness"] - 0.210) < 0.002

    g = solve_gox_orifice(mdot_o=0.0220, pc_pa=5.0e5)
    assert g["choked"] is False
    # Unchoked GOX at 2 x 5/32 in, Cd 0.75 -> ~175-185 m/s
    assert 170.0 < g["u_exit_m_s"] < 190.0
    assert g["p0_pa"] > 5.0e5


def test_feed_ladder_positive_margins_at_5bar():
    b5 = compute_feed_budget(pc_bar=5.0)
    assert b5.diesel_supply_req_bar_abs > b5.diesel_man_bar > 5.0
    assert b5.gox_reg_outlet_req_bar_abs > b5.gox_man_bar > 5.0
    # SR 700 at 125 psig has positive margin even down to 200 psig bottle!
    assert b5.gox_margin_2000psig_bar > 1.5
    assert b5.gox_margin_200psig_bar > 0.5
    # Argon purge exceeds both GOX manifold and Pc
    assert b5.argon_min_supply_bar_abs > b5.gox_man_bar
    assert b5.argon_min_supply_bar_abs > 5.0

    table = controls_handoff_table(b5)
    assert len(table) == 6


def test_haaland_laminar_and_turbulent():
    assert abs(haaland_friction_factor(1000.0, 1e-4) - 0.064) < 1e-12
    f_turb = haaland_friction_factor(1e5, 1e-4)
    assert 0.015 < f_turb < 0.022
