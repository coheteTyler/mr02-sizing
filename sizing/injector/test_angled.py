"""Tests for the general 3D angled element (D_injector.md section 20). PREDICTED model; tests check the math, not the physics."""
import json, math, os
import numpy as np
import pytest
import gen3d as G

HERE = os.path.dirname(os.path.abspath(__file__))
PC5 = G.loads(5e5)


def base():
    Pd, Pox, ls = PC5
    return G.evaluate(0.22007692, -5, 0, 0, 4.0, 0.0, 1.0, Pd, Pox, ls)


def test_reproduces_b40e1d7():
    e = base()
    assert e["rho"] == pytest.approx(0.4880, abs=5e-4)
    assert e["s_b"] == pytest.approx(0.2260, abs=5e-4)
    w = e["webs"]
    assert w["D2-G"] * 25.4 == pytest.approx(1.21, abs=0.01)
    assert w["G-wall"] * 25.4 == pytest.approx(1.19, abs=0.01)
    assert w["D1-D1'"] * 25.4 == pytest.approx(1.96, abs=0.01)
    assert e["gap"] * 25.4 == pytest.approx(0.51, abs=0.01)
    assert e["clear30"] * 25.4 == pytest.approx(3.49, abs=0.01)
    assert e["clear35"] * 25.4 == pytest.approx(0.86, abs=0.01)
    assert e["clear40"] * 25.4 == pytest.approx(-2.12, abs=0.01)
    assert e["cov30"] == pytest.approx(0.780, abs=0.001)
    assert e["angle"] == pytest.approx(22.8, abs=0.05)
    assert G.off_design(e, 4e5)["z_axis"] == pytest.approx(0.972, abs=0.001)


@pytest.mark.parametrize("chi", [0, 30, 60, 90])
@pytest.mark.parametrize("lam", [0, 10, 25])
def test_doublet_momentum_along_b(lam, chi):
    dd = G.doublet(0.15, -5, lam, chi, 4.0)
    s = dd["e1"] + dd["e2"]
    assert np.allclose(s / np.linalg.norm(s), dd["b"], atol=1e-12)
    assert math.degrees(math.acos(dd["e1"] @ dd["e2"])) == pytest.approx(60.0, abs=1e-9)
    for k, e in (("H1", "e1"), ("H2", "e2")):       # each jet from its hole reaches I
        H = dd[k]
        assert H[2] == pytest.approx(0.0, abs=1e-12)
        t = (dd["I"][2] - H[2]) / dd[e][2]
        assert np.allclose(H + t * dd[e], dd["I"], atol=1e-12)
    assert max(dd["L1"], dd["L2"]) / G.D_D == pytest.approx(4.0, abs=1e-9)


@pytest.mark.parametrize("args", [(0.10, 0, 15, 60, 4.0, 0.38), (0.18, -10, 0, 30, 4.0, 0.24), (0.15, -5, 20, 90, 5.0, 0.25)])
def test_solution_meets_axis_anti_radial(args):
    r_i, td, lam, chi, L, sb = args
    Pd, Pox, ls = PC5
    dd = G.doublet(r_i, td, lam, chi, L)
    rho, psi = G.solve_sb(dd, sb, 1.0, Pd, Pox, (0.45, 0.55 * lam))
    Gp, C, d = G.gox(dd, sb, rho, psi)
    M = Pd * dd["b"] + Pox * d
    assert np.cross(C, M)[2] == pytest.approx(0.0, abs=1e-9)
    t = -C[0] / M[0]
    A = C + t * M
    assert t > 0 and abs(A[0]) < 1e-9 and abs(A[1]) < 1e-9 and A[2] == pytest.approx(1.0, abs=1e-9)
    # GOX on the sheet centreline (centred shear)
    assert np.cross(C - dd["I"], dd["b"]) == pytest.approx(np.zeros(3), abs=1e-12)


def test_lean_required_for_gox_offset():
    """Lemma 9: lam = 0 forces psi = 0 for every chi and s_b."""
    Pd, Pox, ls = PC5
    for chi in (0, 30, 60, 90):
        dd = G.doublet(0.18, -10, 0, chi, 4.0)
        for sb in (0.2, 0.25, 0.3):
            rho, psi = G.solve_sb(dd, sb, 1.0, Pd, Pox, (0.45, 5.0))
            assert psi == pytest.approx(0.0, abs=1e-7)


def test_pc_dependence_closed_form():
    """Lemma 10: L_z(Pc) = P_d r_I sin(lam) (1 - P_ox(Pc)/P_ox(5 bar)); lam = 0 is exact at every Pc."""
    Pd, Pox5, ls = PC5
    _, Pox4, _ = G.loads(4e5)
    for (r_i, td, lam, chi, sb) in ((0.10, 0, 15, 60, 0.38), (0.15, -5, 20, 90, 0.25), (0.18, -10, 0, 30, 0.24)):
        dd = G.doublet(r_i, td, lam, chi, 4.0)
        rho, psi = G.solve_sb(dd, sb, 1.0, Pd, Pox5, (0.45, 0.55 * lam))
        e = G.evaluate(r_i, td, lam, chi, 4.0, psi, 1.0, Pd, Pox5, ls, sol=(sb, rho))
        lz4 = G.off_design(e, 4e5)["Lz"]
        assert lz4 == pytest.approx(Pd * r_i * math.sin(math.radians(lam)) * (1 - Pox4 / Pox5), abs=1e-9)


def test_rotation_cancels_lateral_and_keeps_lz():
    Pd, Pox, ls = PC5
    dd = G.doublet(0.10, 0, 15, 60, 4.0)
    rho, psi = G.solve_sb(dd, 0.38, 1.0, Pd, Pox, (0.45, 8.0))
    Gp, C, d = G.gox(dd, 0.38, rho, psi)
    M = Pd * dd["b"] + Pox * d
    M2, C2 = G.rot180(M), G.rot180(C)
    assert (M + M2)[:2] == pytest.approx([0, 0], abs=1e-12)
    assert np.cross(C2, M2)[2] == pytest.approx(np.cross(C, M)[2], abs=1e-12)


def test_webs_symmetric_and_match_planar():
    e = base()
    w = e["webs"]
    assert w["D1-D2"] == pytest.approx(w["D1'-D2'"], abs=1e-12)
    assert w["D2-G"] == pytest.approx(w["D2'-G'"], abs=1e-12)


def test_on_sheet_chord():
    """Section 20.8: with d perpendicular to f the chord is the GOX radius."""
    Pd, Pox, ls = PC5
    e = base()
    dd = G.doublet(0.22007692, -5, 0, 0, 4.0)
    Gp, C, d = G.gox(dd, e["s_b"], e["rho"], 0.0)
    assert abs(dd["f"] @ d) < 1e-12
    on, hit, hw = G.gox_on_sheet(dd, C, d, 30)
    assert hit == pytest.approx((G.D_OX / 2) / hw, abs=1e-12)


def test_fan_touch_base_is_zf():
    e = base()
    dd = G.doublet(0.22007692, -5, 0, 0, 4.0)
    assert G.fan_touch(dd, np.array(e["C"]), e["z_axis"], 30) == pytest.approx(1.0, abs=1e-9)


def test_recommended_rows_file():
    p = os.path.join(HERE, "angled_rows.json")
    if not os.path.exists(p):
        pytest.skip("angled_rows.json not built")
    rows = json.load(open(p))
    Pd, Pox, ls = PC5
    for name, r in rows.items():
        e = G.evaluate(r["r_i"], r["td"], r["lam"], r["chi"], r["lmax"], r["psi"], 1.0, Pd, Pox, ls, sol=(r["s_b"], r["rho"]))
        assert e["miss"] < 1e-8 and e["inward"]
        assert e["web_min"] == pytest.approx(r["web_min"], abs=1e-9)
        assert e["gap"] == pytest.approx(r["gap"], abs=1e-9)
        assert e["web_min"] * 25.4 >= 1.0 and e["gap"] * 25.4 >= 0.5 and e["clear30"] * 25.4 >= 1.0
        assert e["on30"] >= 0.9999 and e["on20"] >= 0.9999 and e["cov30"] >= 0.780
