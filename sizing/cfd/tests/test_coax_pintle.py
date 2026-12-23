"""Unit & OpenFOAM blockMesh/checkMesh tests for Track 4: coax_shear.py and pintle.py."""
from __future__ import annotations

import math
from pathlib import Path

from cfd.geometries.coax_shear import CoaxShearSpec, build_coax_shear_case, coax_shear_metrics
from cfd.geometries.pintle import PintleSpec, build_pintle_case, pintle_metrics
from cfd.openfoam import parse_check_mesh, run_foam_cmd


def test_coax_shear_metrics_and_mesh(tmp_path: Path):
    spec = CoaxShearSpec(recess_over_di=0.5)
    m = coax_shear_metrics(spec)
    assert m["status"] == "PREDICTED"
    assert m["J"] > 0.0 and m["VR"] > 1.0
    assert math.isclose(m["lasheras_hopfinger_Lb_over_di"], 6.0 / math.sqrt(m["J"]), rel_tol=1e-9)

    cdir = tmp_path / "coax_recessed"
    info = build_coax_shear_case(cdir, spec, tier=2)
    assert info["solver"] == "interFoam"
    assert (cdir / "Allrun").exists() and (cdir / "0/alpha.diesel").exists()
    rc1, _ = run_foam_cmd(cdir, ["blockMesh"], "log.blockMesh")
    assert rc1 == 0
    rc2, log_cm = run_foam_cmd(cdir, ["checkMesh"], "log.checkMesh")
    assert rc2 == 0
    cm = parse_check_mesh(log_cm)
    assert cm["ok"] and cm["cells"] > 500


def test_coax_shear_flush_mesh(tmp_path: Path):
    cdir = tmp_path / "coax_flush"
    info = build_coax_shear_case(cdir, CoaxShearSpec(recess_over_di=0.0), tier=1)
    assert info["solver"] == "simpleFoam"
    rc1, _ = run_foam_cmd(cdir, ["blockMesh"], "log.blockMesh")
    rc2, log_cm = run_foam_cmd(cdir, ["checkMesh"], "log.checkMesh")
    assert rc1 == 0 and rc2 == 0 and parse_check_mesh(log_cm)["ok"]


def test_pintle_metrics_and_mesh(tmp_path: Path):
    spec = PintleSpec(blockage_factor=0.75)
    m = pintle_metrics(spec)
    assert m["status"] == "PREDICTED"
    assert m["TMR"] > 0.0
    assert math.isclose(m["LMR"], m["TMR"] / 0.75, rel_tol=1e-9)
    expected_angle = math.degrees(math.acos(1.0 / (1.0 + m["TMR"])))
    assert math.isclose(m["spray_half_angle_deg"], expected_angle, rel_tol=1e-9)

    cdir = tmp_path / "pintle_vof"
    info = build_pintle_case(cdir, spec, tier=2)
    assert info["solver"] == "interFoam"
    assert (cdir / "Allrun").exists() and (cdir / "0/alpha.diesel").exists()
    rc1, _ = run_foam_cmd(cdir, ["blockMesh"], "log.blockMesh")
    rc2, log_cm = run_foam_cmd(cdir, ["checkMesh"], "log.checkMesh")
    assert rc1 == 0 and rc2 == 0
    cm = parse_check_mesh(log_cm)
    assert cm["ok"] and cm["cells"] > 500