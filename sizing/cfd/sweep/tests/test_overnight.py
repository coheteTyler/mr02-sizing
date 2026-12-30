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
    assert groups.count("C_subsonic_stator") == 1
    assert groups.count("B_phase2_stator") == 18
    assert len(plan) == 23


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
