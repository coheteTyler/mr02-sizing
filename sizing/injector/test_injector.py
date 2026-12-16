import math
import numpy as np
import pytest
import orifice as o
import drills as dr
import options as op
import geometry as g
import geom_report as gr

# ---------------- orifice laws
def test_liquid_orifice_inversion():
    A = o.hole_area(1/16 * dr.IN, 6)
    dp = o.liquid_dp(op.MDOT_F, 0.75, A, op.RHO_D)
    mdot = 0.75 * A * math.sqrt(2 * op.RHO_D * dp)
    assert mdot == pytest.approx(op.MDOT_F, rel=1e-12)
    assert o.liquid_momentum_flux(dp) == pytest.approx(op.RHO_D * o.liquid_velocity_vena(dp, op.RHO_D) ** 2)

def test_gas_choked_transition_continuity():
    gam = o.GAMMA_GOX
    rc = o.critical_ratio(gam)
    P0 = 10e5
    Pc_star = rc * P0
    below = o.gas_mass_flux(P0, Pc_star * 0.999)
    above = o.gas_mass_flux(P0, Pc_star * 1.001)
    assert below == pytest.approx(above, rel=1e-4)
    assert o.gas_mass_flux(P0, 0.2 * P0) == pytest.approx(o.gas_choked_mass_flux(P0), rel=1e-12)
    # analytic choked flux equals the subsonic formula evaluated at the critical ratio
    r = rc
    sub = P0 * math.sqrt(2 * gam / ((gam - 1) * o.R_GOX * o.T_GOX) * (r ** (2 / gam) - r ** ((gam + 1) / gam)))
    assert sub == pytest.approx(o.gas_choked_mass_flux(P0), rel=1e-9)

def test_gas_incompressible_limit():
    # small dP/P: compressible mass flux -> sqrt(2 rho0 dP)
    pc = 5e5
    for frac in (1e-4, 1e-3):
        P0 = pc * (1 + frac)
        rho0 = P0 / (o.R_GOX * o.T_GOX)
        inc = math.sqrt(2 * rho0 * (P0 - pc))
        assert o.gas_mass_flux(P0, pc) == pytest.approx(inc, rel=2e-3)

def test_gas_orifice_roundtrip_and_choke_flag():
    A = o.hole_area(3/16 * dr.IN, 6)
    gg = o.gas_orifice(op.MDOT_O, 0.75, A, 5e5)
    assert not gg["choked"]
    assert o.gas_flow_at(gg["P0"], 5e5, 0.75, A) == pytest.approx(op.MDOT_O, rel=1e-9)
    A2 = o.hole_area(1/8 * dr.IN, 6)
    g2 = o.gas_orifice(op.MDOT_O, 0.75, A2, 5e5)
    assert g2["choked"] and g2["M"] == pytest.approx(1.0)

def test_choked_flow_independent_of_pc():
    A = o.hole_area(1/8 * dr.IN, 6)
    P0 = 12e5
    f1 = o.gas_flow_at(P0, 4e5, 0.75, A)
    f2 = o.gas_flow_at(P0, 5e5, 0.75, A)
    assert f1 == pytest.approx(f2, rel=1e-12)

# ---------------- drills
def test_drill_picks():
    f, alt = dr.pick(1.5875 / 25.4)
    assert f["label"] == "1/16 in" and alt is None
    f, alt = dr.pick(4.8 / 25.4)
    assert f["label"] == "3/16 in" and alt is None
    f, alt = dr.pick(2.5 / 25.4)
    assert alt is not None and alt["label"] == "#40"

# ---------------- geometry
def test_doublet_matches_hardware_layout_A():
    db = g.Doublet(0, "chat")
    pts = sorted((round(h[0] * 1e3, 2), round(h[1] * 1e3, 2)) for h in db.holes)
    assert pts == [(-3.97, 11.0), (3.97, 11.0)]
    assert db.z_imp * 1e3 == pytest.approx(6.87, abs=0.01)
    assert db.spacing * 1e3 == pytest.approx(7.94, abs=0.01)

def test_sheet_plane_orientation():
    # as drawn: sheet plane radial -> contains centreline; circumferential wording: tangential -> 11 mm from centreline
    for k in range(3):
        a = g.Doublet(k, "chat"); b = g.Doublet(k, "radial")
        assert abs(a.imp[:2] @ a.sheet_normal[:2]) < 1e-12
        assert abs(b.imp[:2] @ b.sheet_normal[:2]) == pytest.approx(11e-3)
        assert abs(a.sheet_normal @ a.sheet_tangent) < 1e-12

def test_radial_pair_outer_hole_web():
    hs = [h for k in range(3) for h in g.Doublet(k, "radial").holes]
    web = min(g.BORE_R - math.hypot(*h[:2]) - g.D_DIESEL / 2 for h in hs)
    assert web * 1e3 == pytest.approx(0.11, abs=0.01)

def test_solved_gox_hits_target_at_angle():
    db = g.Doublet(0, "chat")
    a, b = 11.70e-3, -7.31e-3
    for j in g.solve_gox_holes(db, a, b):
        # target lies on the sheet plane and 5 mm downstream
        assert abs((j.target - db.imp) @ db.sheet_normal) < 1e-12
        assert j.target[2] - db.imp[2] == pytest.approx(5e-3)
        # the jet line passes through the target by construction; check intersection reproduces it
        p = g.plane_crossing(j.hole, j.target, db)
        assert np.allclose(p, j.target)
    js = g.solve_gox_holes(db, a, b)
    assert js[0].angle_to_sheet_normal == pytest.approx(50.0, abs=0.1)

def test_hardware_aim_angle():
    cs = gr.hardware_current()
    assert len(cs) == 6
    for c in cs:
        assert c["alpha"] == pytest.approx(71.7, abs=0.2)
        assert c["downstream"] * 1e3 == pytest.approx(5.03, abs=0.02)

def test_solution_clearances_meet_minimum_web():
    import geom_solve as s
    for dg in (3/16 * dr.IN, 1/8 * dr.IN):
        b = gr.best_solution("chat", gr.RC, dg, 50.0)
        assert b is not None
        assert b[0] >= s.WEB_MIN - 1e-9
