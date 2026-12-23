"""OpenFOAM 3D blockMesh/checkMesh tests for Track 6: platelet_3d.py and splash_plate_3d.py."""
from __future__ import annotations

from pathlib import Path

from cfd.geometries.platelet_3d import Platelet3DSpec, build_platelet_3d_case, platelet_3d_metrics
from cfd.geometries.splash_plate_3d import SplashPlate3DSpec, build_splash_plate_3d_case
from cfd.openfoam import parse_check_mesh, run_foam_cmd


def test_platelet_3d_mesh_and_metrics(tmp_path: Path):
    spec = Platelet3DSpec(n_slots=3)
    m = platelet_3d_metrics(spec)
    assert m["status"] == "PREDICTED"
    assert m["hydraulic_diameter_mm"] > 0.0 and m["expected_dP_bar"] > 0.0

    cdir = tmp_path / "platelet3d"
    info = build_platelet_3d_case(cdir, spec)
    assert info["solver"] == "simpleFoam"
    assert (cdir / "Allrun").exists() and (cdir / "Allclean").exists()
    rc1, _ = run_foam_cmd(cdir, ["blockMesh"], "log.blockMesh")
    rc2, log_cm = run_foam_cmd(cdir, ["checkMesh"], "log.checkMesh")
    assert rc1 == 0 and rc2 == 0
    cm = parse_check_mesh(log_cm)
    assert cm["ok"] and cm["cells"] > 1000


def test_splash_plate_3d_vof_mesh(tmp_path: Path):
    spec = SplashPlate3DSpec(gox_cant_deg=15.0)
    cdir = tmp_path / "splash3d"
    info = build_splash_plate_3d_case(cdir, spec, compressible=False, n_procs=4)
    assert info["solver"] == "interFoam"
    assert (cdir / "0/alpha.diesel").exists() and (cdir / "system/decomposeParDict").exists()
    rc1, _ = run_foam_cmd(cdir, ["blockMesh"], "log.blockMesh")
    rc2, log_cm = run_foam_cmd(cdir, ["checkMesh"], "log.checkMesh")
    assert rc1 == 0 and rc2 == 0
    cm = parse_check_mesh(log_cm)
    assert cm["ok"] and cm["cells"] > 1000