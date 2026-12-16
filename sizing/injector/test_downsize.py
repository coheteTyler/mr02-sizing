import math
import numpy as np
import pytest
import downsize as D
import feed as fd
import radial_layout as R
import radial_sweep as S
import radial_family as F

IN = R.IN


# ---------------- regulator curve
def test_sr700_curve_monotone_and_capped():
    ps = [p[1] for p in D.SR700_D_2000[2:]]
    assert all(b < a for a, b in zip(ps, ps[1:]))
    assert D.regulator_delivery_psig(0.0) == 125.0
    # beyond digitised curve: no silent extrapolation
    assert D.regulator_delivery_psig(0.088) is None


def test_o2_flow_to_air_scfh():
    # 0.088 kg/s O2 ~ 8435 SCFH O2 at 70 F -> /0.95 ~ 8880 SCFH air
    assert D.o2_kg_s_to_air_scfh(0.088) == pytest.approx(8880, rel=0.01)


def test_downsized_point_has_margin_at_low_bottle():
    r = D.manifold_pressure(0.10, fd.Line("1 OD x 0.065", 6), "200")
    assert r["P_man"] > 7.48e5
    assert (r["P_man"] - 7.48e5) / 1e5 == pytest.approx(0.37, abs=0.05)
    r2 = D.manifold_pressure(0.10, fd.Line("1/2 OD x 0.035", 6), "200")
    assert 0 < (r2["P_man"] - 7.48e5) / 1e5 < 0.3


def test_full_scale_flow_is_off_chart():
    assert D.manifold_pressure(0.40, fd.Line("1 OD x 0.065", 6), "2000") is None


# ---------------- radial topology
DZ = R.Design(0.0210 * IN, 0.1040 * IN, 0.333 * IN, 0.15 * IN)


def test_resultant_inward_when_margin_positive():
    res = R.resultant(DZ, math.radians(40), math.radians(5), 2.096, 2.214)
    assert res["margin"] > 0
    assert res["angle_deg"] > 0            # inward
    assert res["M"][0] < 0                 # radial component toward axis


def test_resultant_sign_flips_when_gox_outward_momentum_dominates():
    # very large outward GOX tilt and large GOX momentum: resultant turns outward
    res = R.resultant(DZ, math.radians(30), math.radians(15), 0.5, 5.0)
    assert res["margin"] < 0
    assert res["angle_deg"] < 0


def test_zero_net_radial_momentum_three_elements():
    res = R.resultant(DZ, math.radians(40), math.radians(5), 2.096, 2.214)
    assert np.linalg.norm(R.net_radial_3fold(res["M"])) < 1e-12


def test_resultant_line_crosses_axis_at_reported_depth():
    # the line of action passes through (0, z_axis): check moment condition r*Mz - z*Mr = L there
    res = R.resultant(DZ, math.radians(40), math.radians(5), 2.096, 2.214)
    M, L = res["M"], res["L"]
    assert 0 * M[1] - res["z_axis"] * M[0] == pytest.approx(L, rel=1e-9)


def test_diesel_impingement_upstream_of_gox_crossing():
    e = F.solve_rc(0.75, 40, 5, 0.15, 2.096, 2.214)
    assert e is not None and e["ok"]
    assert e["z_imp"] < e["z_cross"] < e["z_axis"]
    assert e["s_down"] > 0


def test_no_wall_hit_for_recommended_rows():
    for zf, td, tox in ((0.5, 55, 5), (0.75, 40, 5), (1.0, 35, 5)):
        e = F.solve_rc(zf, td, tox, 0.15, 2.096, 2.214)
        assert e is not None and e["ok"], (zf, td, tox)
        assert abs(e["z_axis"] - zf) < 1e-6
        assert e["clear"]["wall_web"] >= R.WEB_MIN / IN
        assert e["clear"]["web_gox_inner"] >= R.WEB_MIN / IN
        # a GOX jet that misses and is tilted outward reaches the wall only far downstream, or never if axial
        assert e["gox_wall_z"] is None or e["gox_wall_z"] > zf + 1.0
    # sheet edge at 30 deg assumed half-angle: inside the 0.625 in bore at Zf 0.5 and 0.75, outside at Zf 1.0
    assert F.solve_rc(0.5, 55, 5, 0.15, 2.096, 2.214)["edge_dist_30"] < 0.625
    assert F.solve_rc(0.75, 40, 5, 0.15, 2.096, 2.214)["edge_dist_30"] < 0.625
    assert F.solve_rc(1.0, 35, 5, 0.15, 2.096, 2.214)["edge_dist_30"] > 0.625


def test_gox_axial_jet_never_reaches_wall():
    assert R.gox_wall_travel(DZ, 0.0) is None
    w = R.gox_wall_travel(DZ, math.radians(15))
    assert w["z_wall"] > 0
