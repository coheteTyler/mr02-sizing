"""Tests for the t19u breakup-length constraint. PREDICTED values."""
import math, pickle, os
import numpy as np
import pytest
import radial_layout as R
import breakup as B
import downsize_geom as G

IN = R.IN
HERE = os.path.dirname(os.path.abspath(__file__))


def test_breakup_correlation_reproduces_transition_consistency():
    # at the transition We the two mode correlations must agree (Sweeney eq. 4.4 was derived by equating them)
    th = math.radians(30)
    we_tp = 455 * math.sin(th) ** -2.5
    rs = 3.47 * we_tp ** 0.22 * math.sin(th) ** -0.42
    fd = 51.28 * we_tp ** -0.22 * math.sin(th) ** -1.52
    assert rs == pytest.approx(fd, rel=0.01)


def test_breakup_length_value_and_outside_range():
    b = B.sheet_breakup(G.momenta()["uf"], 0.021 * IN)
    assert b["We"] > 1.0e5
    assert b["mode"] == "fully developed"
    assert b["ls"] * 1e3 == pytest.approx(5.78, abs=0.02)
    assert not b["inside"]


def _rows(pc):
    return pickle.load(open(os.path.join(HERE, "breakup_limit_pc%d.pkl" % pc), "rb"))


@pytest.mark.parametrize("pc", [4, 5])
def test_limit_rows_satisfy_constraint(pc):
    ls_in = B.sheet_breakup(G.momenta()["uf"], 0.021 * IN)["ls"] / IN
    rows = _rows(pc)
    assert rows
    for r in rows:
        assert 0 < r["s_down"] < ls_in
        assert r["s_down"] / ls_in == pytest.approx(r["frac"], abs=1e-6)
        assert r["edge_gap"] > 0
        assert r["margin"] > 0
        assert r["z_axis"] == pytest.approx(r["zf"], abs=1e-6)


def test_edge_clearance_sign_changes_when_gox_aimed_at_impingement():
    # GOX hole placed so its line passes through the diesel impingement point -> overlap (negative gap)
    dz = R.Design(0.021 * IN, 0.104 * IN, 0.30 * IN, 0.15 * IN)
    g = R.diesel_geometry(dz, math.radians(50))
    tox = math.atan2(g["imp"][0] - dz.r_ox, g["imp"][1])
    cl = B.gox_edge_clearance(dz, math.radians(50), tox)
    assert min(c["gap"] for c in cl) < 0
    # far inboard axial GOX: clear
    dz2 = R.Design(0.021 * IN, 0.104 * IN, 0.30 * IN, 0.05 * IN)
    cl2 = B.gox_edge_clearance(dz2, math.radians(50), 0.0)
    assert min(c["gap"] for c in cl2) > 0


def test_recommended_row_geometry():
    rows = _rows(4)
    e = [r for r in rows if r["zf"] == 0.5 and r["td"] == 50 and r["tox"] == 5 and r["gox"] == "#37"][0]
    assert e["s_down"] * 25.4 == pytest.approx(2.60, abs=0.03)
    assert e["frac"] == pytest.approx(0.45, abs=0.01)
    assert e["edge_gap"] >= 0.0197
    assert e["edge_dist_30"] < 0.625
    # resultant passes through the axis point
    dz = R.Design(0.021 * IN, 0.104 * IN, e["rc"] * IN, e["r_ox_solved"] * IN)
    res = R.resultant(dz, math.radians(50), math.radians(5), e["Pd"], e["Pox"])
    assert res["z_axis"] / IN == pytest.approx(0.5, abs=1e-6)
    assert np.linalg.norm(R.net_radial_3fold(res["M"])) < 1e-9
