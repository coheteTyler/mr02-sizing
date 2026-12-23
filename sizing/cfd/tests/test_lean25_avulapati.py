"""Geometry, VOF summary, and WSL deck checks for the 2.5 deg lean candidate and Avulapati 2012 pair."""
from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pytest

SIZING = Path(__file__).resolve().parents[2]
if str(SIZING) not in sys.path:
    sys.path.insert(0, str(SIZING))

from cfd.geometries.lean25_and_avulapati import (  # noqa: E402
    AVU_U_LOW,
    AVU_U_MR02,
    LEAN25_CHI_DEG,
    LEAN25_LAM_DEG,
    LEAN25_LMAX,
    LEAN25_R_I_IN,
    LEAN25_S_MM,
    LEAN25_TD_DEG,
    avulapati_point,
    compute_lean25_evaluation,
    lean25_frame,
    lean25_screen,
    tier2_grid,
)
from cfd.openfoam import parse_check_mesh, parse_vof_log  # noqa: E402
from cfd.schema import IN_TO_M  # noqa: E402
from cfd.wsl_export.generate_wsl_deck import generate_decks, load_config  # noqa: E402

CFD = SIZING / "cfd"
SUMMARY = CFD / "results" / "lean25_avulapati_summary.json"
MILESTONE2 = CFD / "results" / "milestone2_summary.json"
PLOT = CFD / "plots" / "lean25_and_avulapati_vof.png"
LEAN_CASE = CFD / "runs" / "vof_lean25_lam2p5"
AVU_LOW = CFD / "runs" / "vof_avulapati_ul5"
AVU_HIGH = CFD / "runs" / "vof_avulapati_ul15p76"
WSL_LEAN = CFD / "wsl_export" / "decks" / "lean25"
EVIDENCE = CFD / "results" / "run_evidence"


def evidence_file(case: Path, rel: str) -> Path:
    """Return the live run file when runs/ is present, else the committed copy under results/run_evidence.

    runs/ and *.log are not synced to the repo, so a clean checkout reads the archived evidence:
    log.checkMesh -> checkMesh.txt, log.interFoam -> interFoam_trace.txt (Time/Courant lines + End).
    """
    live = case / rel
    if live.is_file():
        return live
    archived = {"log.checkMesh": "checkMesh.txt", "log.interFoam": "interFoam_trace.txt"}.get(rel, rel)
    base = EVIDENCE / ("wsl_lean25" if case == WSL_LEAN else case.name)
    return base / archived
README = CFD / "wsl_export" / "README.md"

COMPARE_KEYS = (
    "phi_pre_alpha05_deg",
    "phi_pre_alpha01_deg",
    "phi_post_alpha01_deg",
    "gox_bypass_vof_a005_pct",
    "gox_bypass_vof_a010_pct",
    "spray_deflection_deg",
    "diesel_wall_clearance_mm",
    "gox_wall_clearance_mm",
    "sheet_normal_shift_mm",
    "wall_hit_diesel",
)


def _summary() -> dict:
    assert SUMMARY.is_file(), "Run run_lean25_and_avulapati.py before this test"
    return json.loads(SUMMARY.read_text())


def test_lean25_geometry_matches_gen3d():
    ev = compute_lean25_evaluation()
    frame = lean25_frame()
    screen = lean25_screen(ev)
    for key in ("H1", "H2", "G", "C", "I"):
        got = np.asarray(frame[key], dtype=float)
        exp = np.asarray(ev[key], dtype=float) * IN_TO_M
        assert np.allclose(got, exp, atol=1e-12, rtol=0.0)
    assert frame["s_b_m"] == pytest.approx(LEAN25_S_MM * 1e-3, abs=1e-6)
    assert float(np.dot(frame["C"] - frame["I"], frame["b"])) == pytest.approx(frame["s_b_m"], abs=1e-12)
    assert LEAN25_LAM_DEG == 2.5
    assert LEAN25_CHI_DEG == 35.0
    assert LEAN25_TD_DEG == -15.0
    assert LEAN25_R_I_IN == 0.165
    assert LEAN25_LMAX == 4.0
    assert screen["L1_over_d"] == pytest.approx(4.0, abs=1e-9)
    assert screen["feasible"] is True
    assert screen["web_min_mm"] > 1.0
    assert screen["gap_mm"] > 0.5
    assert frame["theta_half_deg"] == pytest.approx(30.0, abs=0.05)
    d1 = np.asarray(frame["d1"], dtype=float)
    aim = np.asarray(frame["I"] - frame["H1"], dtype=float)
    assert np.linalg.norm(d1) == pytest.approx(1.0, abs=1e-12)
    assert np.allclose(d1, aim / np.linalg.norm(aim), atol=1e-12)
    basis = [np.asarray(frame[k], dtype=float) for k in ("b", "n", "f")]
    for vec in basis:
        assert np.linalg.norm(vec) == pytest.approx(1.0, abs=1e-12)
    for i, a in enumerate(basis):
        for b in basis[i + 1 :]:
            assert abs(float(np.dot(a, b))) < 1e-12


def test_summary_copies_milestone2_panels_and_matches_logs():
    data = _summary()
    milestone = json.loads(MILESTONE2.read_text())
    panels = data["comparison_to_milestone2"]["panels"]
    for pid in ("a", "c", "e"):
        saved = milestone["mr02_tier2_panels"][pid]
        for key in COMPARE_KEYS:
            assert panels[pid][key] == saved[key]
    lean = data["lean25"]
    assert data["openfoam"]["n_procs"] == 4
    assert data["openfoam"]["flag"] == "-noFunctionObjects"
    assert lean["grid"]["cells_expected"] == 54 * 55 * 50
    assert lean["grid"]["dims"] == [54, 55, 50]
    assert lean["grid"]["end_time_s"] == pytest.approx(0.0018)
    mesh_log = parse_check_mesh(evidence_file(LEAN_CASE, "log.checkMesh").read_text())
    vof_log = parse_vof_log(evidence_file(LEAN_CASE, "log.interFoam").read_text())
    assert lean["mesh"]["cells"] == mesh_log["cells"] == 148500
    assert lean["mesh"]["ok"] is True
    assert lean["vof"]["n_steps"] == vof_log["n_steps"]
    assert lean["vof"]["end_time_s"] == vof_log["end_time_s"]
    assert lean["vof"]["completed"] is True
    assert lean["vof"]["end_time_s"] == pytest.approx(0.0018, abs=1e-6)
    assert lean["vof"]["max_co"] < 1.0
    assert lean["vof"]["max_co"] == pytest.approx(vof_log["max_co"])
    for stamp in (1.2, 1.5, 1.8):
        assert any(abs(t - stamp) < 1e-6 for t in lean["snapshots_ms"])
    for key in ("phi_pre_alpha05_deg", "phi_pre_alpha01_deg", "phi_post_alpha01_deg"):
        assert 0.0 < lean[key] < 90.0
    for key in ("gox_bypass_vof_a005_pct", "gox_bypass_vof_a010_pct"):
        assert 0.0 <= lean[key] <= 100.0
    for key in ("diesel_wall_clearance_mm", "gox_wall_clearance_mm", "spray_deflection_deg"):
        assert math.isfinite(lean[key])
    assert isinstance(lean["wall_hit_diesel"], bool)
    assert "-noFunctionObjects" in evidence_file(LEAN_CASE, "Allrun").read_text()
    block = evidence_file(LEAN_CASE, "system/blockMeshDict").read_text()
    assert "hex (0 1 2 3 4 5 6 7) (54 55 50)" in block
    assert panels["lean25"]["gox_bypass_vof_a005_pct"] == lean["gox_bypass_vof_a005_pct"]


def test_avulapati_pair_is_physical_and_matches_logs():
    data = _summary()["avulapati_2012"]
    low_in = avulapati_point(AVU_U_LOW)
    high_in = avulapati_point(AVU_U_MR02)
    assert data["inputs_low_5ms"]["u_liquid_m_s"] == 5.0
    assert data["inputs_15p76ms"]["u_liquid_m_s"] == pytest.approx(15.76)
    j_ratio = data["inputs_low_5ms"]["momentum_flux_ratio_J"] / data["inputs_15p76ms"]["momentum_flux_ratio_J"]
    assert j_ratio == pytest.approx((15.76 / 5.0) ** 2, rel=1e-9)
    assert data["inputs_low_5ms"]["momentum_flux_ratio_J"] == pytest.approx(low_in["momentum_flux_ratio_J"], rel=1e-9)
    assert data["inputs_15p76ms"]["u_gas_m_s"] == pytest.approx(high_in["u_gas_m_s"], rel=1e-9)
    for label, case, block in (
        ("low_5ms", AVU_LOW, data["low_5ms"]),
        ("mr02_15p76ms", AVU_HIGH, data["mr02_15p76ms"]),
    ):
        mesh_log = parse_check_mesh(evidence_file(case, "log.checkMesh").read_text())
        vof_log = parse_vof_log(evidence_file(case, "log.interFoam").read_text())
        assert block["mesh"]["cells"] == mesh_log["cells"] == 18 * 28 * 32
        assert block["mesh"]["ok"] is True
        assert block["vof"]["completed"] is True
        assert block["vof"]["n_steps"] == vof_log["n_steps"]
        assert block["vof"]["end_time_s"] == pytest.approx(vof_log["end_time_s"], abs=1e-8)
        assert block["vof"]["end_time_s"] == pytest.approx(1.5e-3, abs=1e-6)
        assert block["vof"]["max_co"] < 1.5
        assert -0.05 <= block["alpha_min"] <= 1.05
        assert -0.05 <= block["alpha_max"] <= 1.05
        assert block["liquid_max_s_mm"] > 1.0
        assert 0.0 <= block["phi_sheet_plane_deg"] <= 90.0
        assert 0.0 <= block["phi_jet_plane_deg"] <= 90.0
        assert block["h_taylor_mm"] > 0.0
        if block["liquid_max_s_mm"] > block["station_mm"]:
            assert block["h_cfd_mm"] > 0.0
        assert math.isfinite(block["normal_deflection_deg"])
        assert math.isfinite(block["sheet_uz_m_s"])
        assert label
    low = data["low_5ms"]
    high = data["mr02_15p76ms"]
    assert high["sheet_uz_m_s"] > low["sheet_uz_m_s"]
    assert high["u_liquid_m_s"] > low["u_liquid_m_s"]


def test_wsl_deck_generation_and_validated_lean25_mesh(tmp_path: Path):
    config = load_config()
    out = tmp_path / "decks"
    written = generate_decks(out, config)
    assert [p.name for p in written] == ["a", "c", "e", "lean25"]
    for panel in ("a", "c", "e", "lean25"):
        case = out / panel
        nx, ny, nz = tier2_grid(panel, float(config["dx_m"]))
        block = (case / "system" / "blockMeshDict").read_text()
        assert f"hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz})" in block
        allrun = (case / "Allrun").read_text()
        assert "compressibleInterFoam" in allrun
        assert "-noFunctionObjects" in allrun
        assert (case / "Allclean").is_file()
        assert "perfectGas" in (case / "constant" / "thermophysicalProperties.gas").read_text()
        assert "rhoConst" in (case / "constant" / "thermophysicalProperties.diesel").read_text()
        assert (case / "0" / "T").is_file()
        decomp16 = (case / "system" / "decomposeParDict.16").read_text()
        assert "numberOfSubdomains 16;" in decomp16
        assert "n (4 2 2);" in decomp16
        decomp8 = (case / "system" / "decomposeParDict.8").read_text()
        assert "numberOfSubdomains 8;" in decomp8
        assert "n (2 2 2);" in decomp8
        assert "purgeWrite 3;" in (case / "system" / "controlDict").read_text()
    topo = (out / "lean25" / "system" / "topoSetDict").read_text()
    frame = lean25_frame()
    cylinders = re.findall(
        r"p1 \(([-0-9.eE+]+) ([-0-9.eE+]+) ([-0-9.eE+]+)\);\s*p2 \(([-0-9.eE+]+) ([-0-9.eE+]+) ([-0-9.eE+]+)\);",
        topo,
    )
    assert len(cylinders) >= 3
    g = np.asarray(frame["G"], dtype=float)

    def _seg_dist(nums: tuple[str, ...]) -> float:
        p1 = np.array([float(nums[0]), float(nums[1]), float(nums[2])])
        p2 = np.array([float(nums[3]), float(nums[4]), float(nums[5])])
        axis = p2 - p1
        t = float(np.dot(g - p1, axis) / np.dot(axis, axis))
        t = min(1.0, max(0.0, t))
        return float(np.linalg.norm(g - (p1 + t * axis)))

    assert min(_seg_dist(c) for c in cylinders) < 1e-6
    readme = README.read_text()
    assert "-noFunctionObjects" in readme
    assert "0.20 mm" in readme
    check = evidence_file(WSL_LEAN, "log.checkMesh").read_text()
    info = parse_check_mesh(check)
    assert info["ok"] is True
    assert "Mesh OK." in check
    assert info["cells"] == 108 * 110 * 100
    saved = _summary()["wsl_fine_grid"]
    assert saved["mesh"]["cells"] == info["cells"]
    assert saved["validated_panel"] == "lean25"
    assert saved["dx_m"] == pytest.approx(0.0002)


def test_plot_png_exists():
    raw = PLOT.read_bytes()
    assert raw.startswith(b"\x89PNG\r\n\x1a\n")
    assert len(raw) > 20_000
