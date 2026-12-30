"""Tests for the overnight A -> C -> B runner and compressible generator (no CFD run)."""
import json
import sys
from pathlib import Path

import pytest

SWEEP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SWEEP))

import generate_case as G  # noqa: E402
import generate_compressible as GC  # noqa: E402
import metrics as M  # noqa: E402
import run_overnight as RO  # noqa: E402


def test_sch80s_bore_everywhere():
    assert G.R_WALL_MM == pytest.approx(16.2305, abs=1e-4)
    assert M.R_MM == pytest.approx(16.2305, abs=1e-4)
    assert GC.R_WALL_MM == pytest.approx(16.2305, abs=1e-4)
    assert GC.BORE_IN == pytest.approx(1.278, abs=1e-4)


def test_overnight_plan_order_A_C_B():
    plan = RO.build_overnight_plan(quick=False)
    groups = [c["group"] for c in plan]
    first_a = groups.index("A_phase1_open_pipe")
    first_c = groups.index("C_subsonic_stator")
    first_b = groups.index("B_phase2_stator")
    assert first_a < first_c < first_b
    assert groups.count("A_phase1_open_pipe") == 4
    assert groups.count("C_subsonic_stator") == 2  # + stage-2 full-pipe C
    assert groups.count("B_phase2_stator") == 19  # + stage-2 full-pipe B
    assert len(plan) == 25  # 23 stage-1 + 2 stage-2


def test_generate_compressible_case_files(tmp_path):
    meta = GC.generate_compressible_case(
        tmp_path / "c", "geometry_D", "coarse", 1.1451, 1.130, n_procs=14,
    )
    c = tmp_path / "c"
    assert meta["bore_in"] == 1.278
    assert meta["r_wall_mm"] == pytest.approx(16.2305)
    assert "waveTransmissive" in (c / "0/p_rgh").read_text()
    assert "scalarTransport" in (c / "system/controlDict").read_text()
    assert "limitedLinearV 1" in (c / "system/fvSchemes").read_text()
    assert "transonic yes;" in (c / "system/fvSolution").read_text()
    assert "numberOfSubdomains 14;" in (c / "system/decomposeParDict").read_text()
    assert (c / "0/Y_gox").exists()


def test_stage2_fullpipe_cases_appended_last():
    plan = RO.build_overnight_plan(quick=False)
    ids = [c["id"] for c in plan]
    assert len(plan) == 25
    assert ids[-2:] == ["B_stator__geometry_D__fullpipe__pc5", "C_subsonic__geometry_D__fullpipe__pc1p065"]
    assert len(set(ids)) == 25
    b, c = plan[-2], plan[-1]
    assert b["compressible"] and b["grid"] == "fullpipe" and b["gox_inlet"] == "unchoked"
    assert b["pc_bar"] == 5.0 and b["p_out_bar"] == 5.0
    assert c["compressible"] and c["grid"] == "fullpipe" and c["pc_bar"] == 1.065
    a_full = next(x for x in plan if x["id"] == "A_open__geometry_D__fullpipe__pc1p145")
    assert b["end_time_s"] == a_full["end_time_s"] == c["end_time_s"]
    assert [x["group"] for x in plan[:23]].count("B_phase2_stator") == 18


def test_b_fullpipe_unchoked_gox_inlet(tmp_path):
    meta = GC.generate_compressible_case(
        tmp_path / "b", "geometry_D", "fullpipe", 5.0, 5.0,
        config_group="B_phase2_stator", gox_inlet="unchoked", n_procs=14,
    )
    f = meta["flow"]
    # injector/orifice.py gas_orifice at Cd 0.75, T0 293.15 K, Pc 5 bar (DESIGN_POINT.md: 170.8 m/s, dP 1.088 bar)
    assert meta["gox_choked"] is False
    assert f["u_gox_m_s"] == pytest.approx(170.82, abs=0.01)
    assert f["p_gox_exit_bar"] == pytest.approx(5.0, abs=1e-6)
    assert f["T_gox_exit_K"] == pytest.approx(277.25, abs=0.01)
    assert f["rho_gox_exit_kg_m3"] == pytest.approx(6.9405, abs=1e-3)
    assert meta["gox_P0_bar"] == pytest.approx(6.0883, abs=1e-3)
    assert meta["gox_exit_mach"] == pytest.approx(0.5388, abs=1e-3)
    assert f["rho_gox_exit_kg_m3"] * f["u_gox_m_s"] * 0.75 * 2.4741576e-5 == pytest.approx(0.022, rel=1e-6)
    b = tmp_path / "b"
    assert "gox { type fixedValue; value uniform 500000.0; }" in (b / "0/p_rgh").read_text()
    assert "fieldInf 500000.0;" in (b / "0/p_rgh").read_text()
    assert meta["local_box_mm"][5] == pytest.approx(457.2)
    with pytest.raises(ValueError):
        GC.unchoked_gox_inlet(1.1451)


def test_shear_reads_compressible_properties(tmp_path):
    import shear as S
    GC.generate_compressible_case(tmp_path / "c", "geometry_D", "quick", 1.1451, 1.130)
    p = S.transport_props(tmp_path / "c")
    assert p["mu_gas"] == pytest.approx(2.08e-5)
    assert p["rho_diesel"] == pytest.approx(846.9)
    assert p["sigma"] == pytest.approx(0.0279)
    assert p["rho_gas"] == pytest.approx(3.980, abs=1e-3)


def test_build_solver_sources_bashrc_before_strict_mode():
    for name in ("build_solver.sh", "overnight.sh"):
        lines = [ln.strip() for ln in (SWEEP / name).read_text().splitlines()
                 if ln.strip() and not ln.strip().startswith("#")]
        i_set = next(i for i, ln in enumerate(lines) if ln.startswith("set -"))
        i_src = next(i for i, ln in enumerate(lines) if ln.startswith("source ") or ln.startswith(". "))
        assert i_src < i_set, name
