"""Tests for Laser's picked row: 1.25 in bore, L/d 4, 5/32 GOX, design Pc 5 bar, fan half-angle balance. PREDICTED values."""
import math, os, pickle
import numpy as np
import pytest
import twofam as T
import fan_final as F

HERE = os.path.dirname(os.path.abspath(__file__))
pytestmark = pytest.mark.skipif(not os.path.exists(os.path.join(HERE, "fan_candidates.json")), reason="candidate file missing")


def test_final_row_solved_at_design_pc5_hits_axis_at_zf():
    e = F.final_rows()[5e5]
    assert e["z_axis"] == pytest.approx(1.0, abs=1e-4)
    assert e["bore_in"] == 1.25
    assert e["d_ox"] == pytest.approx(5 / 32)
    assert max(e["L1_d"], e["L2_d"]) == pytest.approx(4.0, rel=1e-6)


def test_final_row_constraints_hold():
    e = F.final_rows()[5e5]
    assert 0 < e["s_over_ls"] < 0.6
    assert min(e["webs"][k] for k in ("gox_to_outer", "gox_to_wall", "inner_to_opposite")) >= 1.0 / 25.4
    assert e["gap_in"] >= 0.5 / 25.4
    assert e["C"][0] >= e["d_ox"] / (2 * math.cos(math.radians(e["tox"])))    # GOX strips do not cross the axis
    assert not e["choked"]
    assert e["margin_200_bar"] > 1.0


def test_offdesign_pc4_shifts_zf_little_and_keeps_margin():
    rows = F.final_rows()
    assert abs(rows[4e5]["z_axis"] - 1.0) < 0.05
    assert rows[4e5]["margin_200_bar"] > rows[5e5]["margin_200_bar"]
    assert not rows[4e5]["choked"]


def test_two_fans_do_not_overlap_before_the_axis_point():
    # opposite fans are separated in x by 2 r; they meet only where r = 0 (the axis point), whatever the half-angle
    C = F.candidates()
    r = [x for x in C if x["td"] == -5 and abs(x["zf"] - 1.0) < 1e-6 and abs(x["r_ox"] - 0.488) < 1e-6][0]
    pts, seg = F.path(r)
    assert np.all(pts[:-1, 0] > 0)
    assert pts[-1, 0] == pytest.approx(0.0, abs=1e-9)


def test_chosen_half_angle_30_is_largest_step_with_wall_margin_on_final_hardware():
    C = [x for x in F.candidates() if F.fam_key(x) == (-5, 30, 1.0)]
    assert F.family_best(C, 30) is not None
    assert F.family_best(C, 35) is None
    r, f = F.family_best(C, 30)
    assert f["cov"] == pytest.approx(0.78, abs=0.01)
    assert f["clear"] * 25.4 == pytest.approx(3.49, abs=0.05)


def test_tradeoff_is_monotone_in_half_angle_for_fixed_hardware():
    C = [x for x in F.candidates() if F.fam_key(x) == (-5, 30, 1.0)]
    r = C[0]
    cov = [F.fan(r, p)["cov"] for p in F.HALVES]
    clear = [F.fan(r, p)["clear"] for p in F.HALVES]
    assert all(b > a for a, b in zip(cov, cov[1:]))
    assert all(b < a for a, b in zip(clear, clear[1:]))


def test_gox_spans_full_sheet_only_for_narrow_fans():
    C = [x for x in F.candidates() if F.fam_key(x) == (-5, 30, 1.0) and abs(x["r_ox"] - 0.488) < 1e-6]
    r = C[0]
    assert F.interactions(r, 10)["gox_past_sheet"] > 0
    assert F.interactions(r, 30)["gox_past_sheet"] == 0
    assert F.interactions(r, 30)["gox_on_sheet"] == pytest.approx(0.60, abs=0.02)


def test_standalone_plot_matches_final_row():
    import plot_2fam as P
    e = F.final_rows()[5e5]
    assert P.r_i == pytest.approx(e["r_i"], abs=1e-4)
    assert P.G["angle"] == pytest.approx(e["angle"], abs=0.05)
    assert P.BORE_R == pytest.approx(0.625)
