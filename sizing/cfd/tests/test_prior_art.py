"""Unit tests for Track 5: correlations_prior_art.py and literature_benchmarks.py."""
from __future__ import annotations

import math
from pathlib import Path

from cfd import correlations_prior_art as cp
from cfd.literature_benchmarks import benchmark_results, render_benchmark_markdown


def test_sp8089_tables_and_stiffness():
    t2 = cp.sp8089_table_ii()
    t3 = cp.sp8089_table_iii()
    assert isinstance(t2, dict) and len(t2) > 0
    assert isinstance(t3, dict) and len(t3) > 0
    low = cp.sp8089_stiffness_check(0.10)
    mid = cp.sp8089_stiffness_check(0.20)
    high = cp.sp8089_stiffness_check(0.35)
    assert not low["inside_band"]
    assert mid["inside_band"]
    assert not high["inside_band"]


def test_lichtarowicz_and_sp8089_cd():
    cd4 = cp.lichtarowicz_cd(4.0, 6595.0)
    cd6 = cp.lichtarowicz_cd(6.0, 6595.0)
    assert 0.70 < cd4 < 0.85
    assert cd6 < cd4
    assert cp.sp8089_fig15_in_digitized_range(4.0)
    assert 0.75 < cp.sp8089_fig15_cd(4.0) < 0.85


def test_taylor_hasson_sheet_and_ryan_sweeney():
    phi90 = cp.taylor_hasson_half_angle_deg(0.90, 30.0)
    assert 30.0 < phi90 < 65.0
    mf = cp.taylor_hasson_mass_fraction(phi90, 30.0)
    assert math.isclose(mf, 0.90, rel_tol=1e-2)
    h0 = cp.hasson_peck_sheet_thickness_m(0.006, 1.5875e-3, 0.0, 30.0)
    h30 = cp.hasson_peck_sheet_thickness_m(0.006, 1.5875e-3, 30.0, 30.0)
    assert h0 > h30 > 0.0
    lb = cp.ryan_breakup_length_over_d(5000.0, 30.0, 6.286 / 830.0)
    dd = cp.ryan_drop_diameter_over_d(5000.0, 30.0, 6.286 / 830.0)
    assert lb > 0.0 and dd > 0.0
    sw = cp.sweeney_intact_jet_regime(2.0)
    assert isinstance(sw, dict)
    sb = cp.sweeney_sheet_breakup(15.76, 1.5875e-3)
    assert isinstance(sb, dict)


def test_lefebvre_avulapati_xia_watson_bajura_rupe():
    smd_slow = cp.lefebvre_1990_smd_m(0.2e-3, 830.0, 90.0, 0.028, 0.28)
    smd_fast = cp.lefebvre_1990_smd_m(0.2e-3, 830.0, 180.0, 0.028, 0.28)
    assert 0.0 < smd_fast < smd_slow
    av_mr02 = cp.avulapati_regime(15.76, 0.28, 0.973)
    av_low = cp.avulapati_regime(4.0, 0.28, 0.973)
    assert av_mr02 != av_low
    xia = cp.xia_2017_radial_smd_anchors()
    assert isinstance(xia, dict) and len(xia) > 0
    w2 = cp.watson_radial_film(0.002, 1.5875e-3, 15.76, 2.5e-3 / 830.0)
    w6 = cp.watson_radial_film(0.006, 1.5875e-3, 15.76, 2.5e-3 / 830.0)
    assert w2["h_watson_dev_m"] > w6["h_watson_dev_m"] > 0.0
    bj = cp.bajura_jones_maldistribution_parameter(5000.0, 80000.0)
    assert bj > 0.0
    em_u = cp.rupe_mixing_efficiency_percent([1.0, 1.0], [0.22, 0.22], 0.22)
    em_s = cp.rupe_mixing_efficiency_percent([0.22, 0.78], [1.0, 0.0], 0.22)
    assert math.isclose(em_u, 100.0, abs_tol=1e-9)
    assert math.isclose(em_s, 0.0, abs_tol=1e-9)


def test_literature_benchmarks_real_and_empty(tmp_path: Path):
    empty = benchmark_results(tmp_path)
    assert empty["n_benchmarks"] == 0
    md_empty = render_benchmark_markdown(empty)
    assert "PREDICTED" in md_empty

    real = benchmark_results()
    assert real["n_benchmarks"] >= 6
    md = render_benchmark_markdown(real)
    assert "Lichtarowicz (1965)" in md
    assert "Taylor (1960)" in md