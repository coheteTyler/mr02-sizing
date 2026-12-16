import math, pickle, os
import numpy as np
import pytest
import feed as fd
import twostage as t
import orifice as o

HERE = os.path.dirname(os.path.abspath(__file__))
T = fd.f_to_k(91.3)


# ---------------- feed line
def test_zero_length_no_fittings_no_loss():
    ln = fd.Line("1 OD x 0.065", 0, n_ball=0, n_check=0, n_elbow=0)
    # entrance/exit K are always included in K_fittings; build a truly lossless line by zeroing them temporarily
    ke, kx = fd.K_ENTRANCE, fd.K_EXIT
    fd.K_ENTRANCE = fd.K_EXIT = 0.0
    try:
        r = fd.line_profile(fd.P_REG_ABS, ln, T)
    finally:
        fd.K_ENTRANCE, fd.K_EXIT = ke, kx
    assert r["P_out"] == pytest.approx(fd.P_REG_ABS)
    assert not r["choked"]


def test_loss_increases_with_length_and_never_exceeds_supply():
    ps = [fd.line_profile(fd.P_REG_ABS, fd.Line("1 OD x 0.065", L), T)["P_out"] for L in (0, 3, 6, 10, 20)]
    assert all(p <= fd.P_REG_ABS + 1e-6 for p in ps)
    assert all(b < a for a, b in zip(ps, ps[1:]))


def test_small_tubes_cannot_pass_design_flow():
    assert fd.line_profile(fd.P_REG_ABS, fd.Line("1/4 OD x 0.035", 6), T)["choked"]
    assert fd.line_profile(fd.P_REG_ABS, fd.Line("3/8 OD x 0.035", 6), T)["choked"]
    assert not fd.line_profile(fd.P_REG_ABS, fd.Line("1 OD x 0.065", 6), T)["choked"]


def test_regulator_125_psig_is_9_63_bar_abs():
    assert fd.P_REG_ABS / 1e5 == pytest.approx(9.632, abs=1e-3)


def test_choking_at_6_bar_impossible_from_125_psig():
    assert 6e5 / o.critical_ratio() > fd.P_REG_ABS
    assert 5e5 / o.critical_ratio() < fd.P_REG_ABS


def test_jt_cooling_lowers_temperature():
    Tout = fd.jt_drop(2400 * fd.PSI + fd.P_ATM, T, fd.P_REG_ABS)
    assert Tout < T
    # low bottle pressure: small JT drop
    assert fd.jt_drop(500 * fd.PSI + fd.P_ATM, T, fd.P_REG_ABS) > Tout


# ---------------- momentum resultant
def test_resultant_line_through_point_condition():
    # single force along z through origin: line passes through (0,0,5), not through (1,0,5)
    M = np.array([0.0, 0.0, 2.0]); L = np.zeros(3)
    assert t.miss_distance(M, L, 5.0) == pytest.approx(0.0)
    A = np.array([1.0, 0.0, 5.0])
    assert np.linalg.norm(t.miss_vector(M, L, 5.0) - np.cross(A, M) / 2) == pytest.approx(1.0)


def test_momentum_balance_matches_hand_sum():
    el = t.Element(0, math.radians(20))
    p = t.Params("two", math.radians(20), 4e-3, 5e-3, 5e-3, 12e-3, 2e-3, 5e-3)
    built = t.build(p, 0.136 * t.IN)
    el, js = built[0]
    Pd, Pg = 3.0, 2.0
    M, L = t.momentum_system(el, js, Pd, Pg)
    M2 = Pd * el.bis + sum(Pg * j.dir for j in js)
    assert np.allclose(M, M2)
    L2 = np.cross(el.imp, Pd * el.bis) + sum(np.cross(j.target, Pg * j.dir) for j in js)
    assert np.allclose(L, L2)


def _sweep():
    rows = []
    for nm in ("twostage_sweep_one.pkl", "twostage_sweep_two.pkl"):
        fn = os.path.join(HERE, nm)
        if os.path.exists(fn):
            rows += pickle.load(open(fn, "rb"))
    if not rows:
        pytest.skip("run sweep_zf.py first")
    return rows


def test_sweep_three_resultants_120_symmetric_and_report_miss():
    rows = _sweep()
    for r in rows:
        if "built" not in r:
            continue
        built = r["built"]
        dirs = []
        for el, js in built:
            M, L = t.momentum_system(el, js, 3.786136042756665, 4.218 if r["layout"] != "one" else 8.757)
            dirs.append(M / np.linalg.norm(M))
        # 120 deg rotational symmetry: rotating element k direction by 120 deg gives element k+1
        for k in range(3):
            a = dirs[k]; b = dirs[(k + 1) % 3]
            c, s = math.cos(2 * math.pi / 3), math.sin(2 * math.pi / 3)
            ar = np.array([c * a[0] - s * a[1], s * a[0] + c * a[1], a[2]])
            assert np.allclose(ar, b, atol=1e-9)
        assert r["miss_mm"] < 0.01, r   # momentum solve itself converges (feasibility is separate)
        # resultant of each element: the line passes within 0.01 mm of the common axis point
        for el, js in built:
            Pg = 4.218 if r["layout"] != "one" else 8.757
            M, L = t.momentum_system(el, js, 3.786136042756665, Pg)
            assert t.miss_distance(M, L, r["zf_in"] * t.IN) < 1e-5


def test_plan_crossing_detector():
    assert t.seg_intersect_2d(np.array([0, 0.]), np.array([1, 1.]), np.array([0, 1.]), np.array([1, 0.]))
    assert not t.seg_intersect_2d(np.array([0, 0.]), np.array([1, 0.]), np.array([0, 1.]), np.array([1, 1.]))
