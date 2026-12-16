"""Tests for the two-family layout (t31u). PREDICTED values."""
import math
import numpy as np
import pytest
import twofam as T
import twofam_report as TR
import twofam_sweep as S
import radial_layout as R
import breakup as B

IN = 0.0254
SPEC = TR.build(TR.RECOMMENDED)


def row(pc=4e5):
    return TR.evaluate(SPEC, pc)


def geo(td_deg=5, tox_deg=30, r_i=SPEC["r_i"], r_ox=SPEC["r_ox"], d_ox=SPEC["d_ox"]):
    return T.geometry(r_i, r_ox, math.radians(td_deg), math.radians(tox_deg), d_ox)


def test_scaling_check_matches_laser():
    r = row()
    assert r["dP_d_bar"] == pytest.approx(1.05, abs=0.01)
    assert r["u_d"] == pytest.approx(15.76, abs=0.05)
    assert 100 * r["dP_over_Pc"] == pytest.approx(26.3, abs=0.2)
    assert 100 * row(5e5)["dP_over_Pc"] == pytest.approx(21.0, abs=0.2)


def test_two_fold_radial_momentum_cancels_but_one_and_three_do_not_behave_alike():
    g = geo(); res = T.momenta_resultant(g, S.diesel_state()["Pd"], S.gox_state(SPEC["d_ox"], 4e5)[1])
    Mr, Mz = float(res["M"][0]), float(res["M"][1])
    net2 = T.net_radial_n(Mr, 2)
    assert np.allclose(net2, 0.0, atol=1e-12)
    assert abs(Mr) > 0.5                        # each element really carries radial momentum (N)
    assert np.linalg.norm(T.net_radial_n(Mr, 1)) == pytest.approx(abs(Mr))
    assert np.allclose(T.net_radial_n(Mr, 3), 0.0, atol=1e-12)
    assert Mz > 0                               # net thrust is downstream, so net exit is axial


def test_resultant_points_inward_and_hits_axis_at_zf():
    r = row()
    assert r["margin"] > 0                      # inward radial momentum (positive = toward axis)
    assert 0 < r["angle"] < 90
    assert r["z_axis"] == pytest.approx(SPEC["zf"], abs=1e-6)
    g = geo(); res = T.momenta_resultant(g, S.diesel_state()["Pd"], S.gox_state(SPEC["d_ox"], 4e5)[1])
    assert float(res["M"][0]) < 0               # r component negative = inward
    # flipping the GOX outward removes the inward margin
    g2 = geo(tox_deg=-30)
    res2 = T.momenta_resultant(g2, S.diesel_state()["Pd"], S.gox_state(SPEC["d_ox"], 4e5)[1])
    assert float(res2["margin"]) < float(res["margin"])


def test_gox_miss_crosses_axis_before_far_wall():
    m = T.gox_miss(SPEC["r_ox"], math.radians(SPEC["tox"]), bore_r=SPEC["bore_in"] / 2)
    g = geo()
    d = g["d"]; H = g["H"]
    lam = m["z_axis"] / d[1]
    assert H[0] + lam * d[0] == pytest.approx(0.0, abs=1e-9)          # straight line really reaches r = 0 there
    assert m["z_axis"] == pytest.approx(SPEC["r_ox"] / math.tan(math.radians(30)), rel=1e-9)
    assert m["z_axis"] < m["z_far_wall"]
    assert m["z_far_wall"] > SPEC["zf"]                                 # does not hit the wall before Zf
    assert abs(m["z_axis"] - SPEC["zf"]) < 0.1                          # crosses the axis near the design point
    # and a GOX jet aimed outward never crosses the axis
    assert not np.isfinite(T.gox_miss(SPEC["r_ox"], math.radians(-30))["z_axis"]) or T.gox_miss(SPEC["r_ox"], math.radians(-30))["z_axis"] < 0


def test_doublet_jets_actually_meet_at_impingement_point():
    # the fix for the earlier layout: holes on the face, jets straight, both pass through I
    g = geo()
    I = g["I"]
    for key, a in (("r_in", g["a1"]), ("r_out", g["a2"])):
        end = np.array([g[key] - I[1] * math.tan(a), I[1]])   # inward-positive angle: r falls with depth
        assert end[0] == pytest.approx(I[0], abs=1e-12)
    L = max(g["L1"], g["L2"])
    assert L / T.D_DIESEL == pytest.approx(T.LMAX_OVER_D, rel=1e-9)


def test_crossing_matches_radial_layout_for_zero_diesel_tilt():
    dz = R.Design(0.021 * IN, 0.104 * IN, 0.318 * IN, 0.161 * IN)
    old_imp = R.diesel_geometry(dz, 0.0)["imp"] / IN
    old_c = R.gox_crossing(dz, 0.0, math.radians(30))["point"] / IN        # old convention: positive = outward
    g = T.geometry(old_imp[0], 0.161, 0.0, math.radians(-30), 0.1)          # new convention: positive = inward
    assert np.allclose(g["C"], old_c, atol=1e-9)


def test_crossing_known_case_hand_computed():
    # td = 0: sheet is the plane r = r_I. GOX from r_ox at tox: r_ox - z tan(tox) = r_I -> z = (r_ox - r_I)/tan(tox)
    g = T.geometry(0.30, 0.55, 0.0, math.radians(30), 0.14)
    assert g["C"][0] == pytest.approx(0.30, abs=1e-12)
    assert g["C"][1] == pytest.approx(0.25 / math.tan(math.radians(30)), abs=1e-12)
    assert g["s"] == pytest.approx(g["C"][1] - g["z_i"], abs=1e-12)


def test_recommended_row_constraints_and_pc5_shift_small():
    r = row()
    assert 0 < r["s_over_ls"] < 0.6
    assert all(v >= 1.0 / 25.4 - 1e-9 for k, v in r["webs"].items() if k in ("gox_to_outer", "gox_to_wall", "inner_to_opposite"))
    assert r["gap_in"] >= 0.5 / 25.4
    assert r["C"][0] > SPEC["d_ox"] / (2 * math.cos(math.radians(SPEC["tox"])))      # GOX strip does not cross the axis at C
    assert not r["choked"] and row(5e5)["M"] < r["M"] < 1.0
    assert r["margin_200_bar"] > 1.0 and row(5e5)["margin_200_bar"] > 0.5
    assert abs(row(5e5)["z_axis"] - SPEC["zf"]) < 0.02
    assert r["edge"][30] < SPEC["bore_in"] / 2 - 1.0 / 25.4
    assert r["edge"][45] > SPEC["bore_in"] / 2                                     # honest: 45 deg fan hits the wall


def test_sweeney_branch_for_one_sixteenth_inch():
    sb = row()["sweeney"]
    assert sb["mode"] == "fully developed"
    assert sb["We"] == pytest.approx(1.20e4, rel=0.01)
    assert sb["ls_do"] * T.D_DIESEL * 25.4 == pytest.approx(29.58, abs=0.05)


def test_standalone_plot_script_agrees_with_model():
    import plot_2fam as P
    assert P.r_i == pytest.approx(SPEC["r_i"], abs=1e-4)
    assert P.G["angle"] == pytest.approx(row()["angle"], abs=0.05)
    assert P.G["z_axis"] == pytest.approx(1.0, abs=1e-6)
