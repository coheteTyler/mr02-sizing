"""Tests for the MR-02 sweep tooling. No CFD is run here."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

SWEEP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SWEEP))

import generate_case as G  # noqa: E402
import run_sweep as R  # noqa: E402
import shear as S  # noqa: E402
import metrics as M  # noqa: E402


def test_config_default_has_18_cases():
    cfg = R.load_config(SWEEP / "sweep_config.json")
    cases = R.expand_cases(cfg)
    assert len(cases) == 18
    assert len({c["id"] for c in cases}) == 18
    assert "geometry_D__fine__pc5" in {c["id"] for c in cases}


def test_config_skip_and_unknown():
    cfg = R.load_config(SWEEP / "sweep_config.json")
    cfg["skip"] = ["baseline_panel_c__coarse__pc4"]
    assert len(R.expand_cases(cfg)) == 17
    cfg["skip"] = ["nope"]
    with pytest.raises(ValueError):
        R.expand_cases(cfg)


def test_optional_physics_disabled():
    cfg = json.loads((SWEEP / "sweep_config.json").read_text())
    opt = cfg["optional_physics_checks"]
    assert opt["compressible_check"]["enabled"] is False
    assert opt["reacting_spray"]["enabled"] is False
    assert opt["turbulence_model"]["enabled"] is False


@pytest.mark.parametrize("geo", G.GEOMETRIES)
def test_generate_case_tracer_and_drills(tmp_path, geo):
    meta = G.generate_case(tmp_path / "c", geo, "coarse", 5.0, n_procs=6)
    c = tmp_path / "c"
    y = (c / "0/Y_gox").read_text()
    assert "gox { type fixedValue; value uniform 1; }" in y
    assert "diesel1 { type fixedValue; value uniform 0; }" in y
    assert "application interFoamGox;" in (c / "system/controlDict").read_text()
    assert "div(phiG,Ygox)" in (c / "system/fvSchemes").read_text()
    assert "Y_gox" in (c / "system/fvSolution").read_text()
    assert "simulationType laminar;" in (c / "constant/turbulenceProperties").read_text()
    assert meta["d_diesel_in"] == pytest.approx(1 / 16)
    assert meta["d_gox_in"] == pytest.approx(5 / 32)
    assert "method simple;" in (c / "system/decomposeParDict").read_text()
    if geo == "geometry_D":
        bm = (c / "system/blockMeshDict").read_text()
        assert "(20 20)" not in bm


def test_pc_scaling_constant_mass_flow():
    a = G.flow_point(4.0)
    b = G.flow_point(6.0)
    assert a["u_diesel_m_s"] == b["u_diesel_m_s"] == 15.76
    assert a["u_gox_m_s"] == pytest.approx(180.5 * 5 / 4)
    assert b["u_gox_m_s"] == pytest.approx(180.5 * 5 / 6)
    assert a["rho_gox_kg_m3"] < b["rho_gox_kg_m3"]


def test_commands_use_tracer_solver():
    cmds = dict(R.case_commands(6, True))
    assert "interFoamGox" in cmds
    assert cmds["interFoamGox"][:4] == ["mpirun", "--oversubscribe", "-np", "6"]
    assert "-noFunctionObjects" in cmds["interFoamGox"]
    cmds = dict(R.case_commands(1, False))
    assert cmds["interFoamGox"] == ["interFoamGox"]
    assert "solver/bin" in R.shell_line(None, ["blockMesh"])


def test_simple_split():
    for n in (1, 2, 4, 6, 8):
        nx, ny, nz = G.simple_split(n)
        assert nx * ny * nz == n


def test_resume_skip(tmp_path):
    cdir = tmp_path / "cases" / "x"
    cdir.mkdir(parents=True)
    (cdir / "CASE_DONE").write_text("done\n")
    (cdir / "status.json").write_text(json.dumps({"id": "x", "status": "completed"}))

    class A:
        force = False
    out = R.run_case({"id": "x", "geometry": "geometry_D", "grid": "coarse", "pc_bar": 5.0},
                     tmp_path, {}, A(), None, True, None, lambda m: None)
    assert out["skipped_resume"] is True
    assert (cdir / "CASE_DONE").exists()


def test_gradient_linear_field_exact():
    case = None
    # use a generated mesh-free check: build grid from smoke if present, else skip
    smoke = G.CFD_ROOT / "runs/sweep/smoke/cases/geometry_D__coarse__pc5"
    if not (smoke / "constant/polyMesh/points").exists():
        pytest.skip("smoke mesh not present")
    grid = M.Grid(smoke)
    F = S.Fields(grid)
    A = np.array([[1.0, 2, 3], [4, 5, 6], [7, 8, 9]])
    Gten = F.grad_vector(grid.cc @ A.T)
    assert np.abs(Gten - A).max() < 1e-3
    gs = F.grad_scalar(2 * grid.cc[:, 0] + grid.cc[:, 2])
    assert np.abs(gs - [2, 0, 1]).max() < 1e-3
