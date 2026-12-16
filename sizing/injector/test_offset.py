"""Tests for the azimuthally offset GOX ports (pt35u). PREDICTED values."""
import math
import numpy as np
import pytest
import offset3d as O, offset_sweep as Q, offset_fixed as Fx, offset_hotspot as Hh, twofam as T

PD, POX, LS = Q.setup(4.0)


def test_zero_offset_reproduces_planar_baseline():
    e = [x for x in Fx.run(4.0, "A", psis=[0])][0]
    assert e["rho"] == pytest.approx(0.488, abs=2e-4)
    assert e["z_axis"] == pytest.approx(1.0, abs=1e-6)
    assert e["gap"] * 25.4 == pytest.approx(0.51, abs=0.01)
    assert e["webs"]["gox_to_outer"] * 25.4 == pytest.approx(1.21, abs=0.01)
    g = T.geometry(Fx.R_I, 0.488, math.radians(-5), math.radians(30), 5 / 32, lmax=4.0)
    assert e["C"][0] == pytest.approx(float(g["C"][0]), abs=1e-6)
    assert e["C"][2] == pytest.approx(float(g["C"][1]), abs=1e-6)


@pytest.mark.parametrize("psi", [0, 5, 10, 20, 30, 45])
def test_reaimed_gox_gives_zero_axial_angular_momentum_and_axis_hit(psi):
    e = [x for x in Fx.run(4.0, "A", psis=[psi])][0]
    assert abs(e["Lz"]) < 1e-9
    assert e["hits_axis"]
    assert e["miss"] < 1e-9
    assert e["z_axis"] == pytest.approx(1.0, abs=1e-6)


def test_angular_momentum_formula_and_parallel_aim_misses_axis():
    rho, psi = 0.488, 20.0
    H = O.gox_hole(rho, psi)
    for beta in (0.0, 7.0, 20.0):
        d = O.gox_dir(30, beta)
        expect = POX * rho * math.sin(math.radians(30)) * math.sin(math.radians(psi - beta))
        assert O.axial_angular_momentum(H, d, POX) == pytest.approx(expect, abs=1e-12)
    rho = [x for x in Fx.run(4.0, "A", psis=[20])][0]["rho"]
    r = Q.element(Fx.R_I, rho, 20, 0.0, 4.0, PD, POX)[4]
    assert not r["hits_axis"]
    assert r["miss_distance"] == pytest.approx(0.173, abs=0.002)


def test_rotational_pair_cancels_lateral_momentum_but_mirror_pair_does_not():
    e = [x for x in Fx.run(4.0, "A", psis=[10])][0]
    r1 = Q.element(e["r_i"], e["rho"], 10, 10, 4.0, PD, POX)[4]
    m2 = O.rotate_z(r1["M"], math.pi)
    assert np.linalg.norm((r1["M"] + m2)[:2]) < 1e-9
    r2 = Q.element(e["r_i"], e["rho"], -10, -10, 4.0, PD, POX)[4]
    m2m = O.rotate_z(r2["M"], math.pi)
    s = r1["M"] + m2m
    assert math.hypot(s[0], s[1]) / s[2] == pytest.approx(0.0766, abs=0.001)


def test_offset_relieves_spacing_and_recommendation_keeps_gox_on_sheet_at_30deg():
    rows = {x["psi"]: x for x in Fx.run(4.0, "A", psis=[0, 10, 15])}
    assert rows[10]["gap"] > rows[0]["gap"]
    assert rows[10]["webs"]["gox_to_outer"] > rows[0]["webs"]["gox_to_outer"]
    assert Hh.metrics(rows[10], 30)["on"] == pytest.approx(1.0)
    assert Hh.metrics(rows[15], 30)["on"] < 1.0
    assert Hh.metrics(rows[10], 20)["on"] < 1.0       # sensitivity: narrow fan lets GOX pass beside the sheet
    assert rows[10]["clear30"] * 25.4 > 1.0
