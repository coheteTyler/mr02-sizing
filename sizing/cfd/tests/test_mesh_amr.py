"""Unit tests for Track 7: mesh_convergence.py and amr_templates.py."""
from __future__ import annotations

import math
from pathlib import Path

from cfd import mesh_convergence as mc
from cfd.amr_templates import (
    AMRConfig,
    estimate_vof_sheet_amr_cells,
    patch_case_for_amr,
    render_dynamic_mesh_dict,
)


def test_gci_exact_second_order_uniform():
    h = [0.1, 0.2, 0.4]
    phi = [1.0 + 2.0 * x**2 for x in h]
    res = mc.grid_convergence(phi, h=h, quantity="Cd")
    assert math.isclose(res.observed_order, 2.0, rel_tol=1e-6)
    assert math.isclose(res.phi_ext, 1.0, rel_tol=1e-6)
    assert res.gci_fine < res.gci_32
    assert res.in_asymptotic_range


def test_gci_non_uniform_refinement_and_celik_order():
    h = [0.10, 0.15, 0.24]
    p_true = 1.5
    phi = [5.0 + 3.0 * (x ** p_true) for x in h]
    res = mc.grid_convergence(phi, h=h, quantity="dP")
    assert math.isclose(res.observed_order, p_true, rel_tol=1e-4)
    assert math.isclose(res.phi_ext, 5.0, rel_tol=1e-4)


def test_gci_oscillatory_detection():
    frac = mc.oscillatory_fraction(1.01, 0.98, 1.05)
    assert frac == 1.0


def test_yplus_estimator_mr02_diesel_and_gox():
    report = mc.mr02_wall_spacing()
    assert isinstance(report, dict) and len(report) >= 2
    md = mc.format_mr02_wall_markdown(report)
    assert "y+" in md or "diesel" in md.lower()

    est = mc.estimate_yplus(
        rho=mc.DIESEL_RHO_KG_M3,
        mu=mc.DIESEL_MU_PA_S,
        u_m_s=mc.DIESEL_JET_U_M_S,
        length_m=4.0 * 1.5875e-3,
        diameter_m=1.5875e-3,
        fluid="diesel",
    )
    assert est.u_tau_m_s > 0.0
    assert est.targets[0].first_cell_height_m < est.targets[1].first_cell_height_m < est.targets[2].first_cell_height_m
    stack = mc.design_prism_stack(est.targets[0].first_cell_height_m, 2.0e-4, growth=1.2)
    assert stack.n_layers >= 1 and stack.total_thickness_m >= 2.0e-4


def test_amr_dict_and_case_patching(tmp_path: Path):
    cfg = AMRConfig(field="alpha.diesel", max_refinement=2, compressible=True)
    txt = render_dynamic_mesh_dict(cfg)
    assert "dynamicRefineFvMesh;" in txt
    assert "alpha.diesel;" in txt
    assert "lowerRefineLevel    0.01;" in txt
    assert "upperRefineLevel    0.99;" in txt
    assert "alphaRhoPhi.diesel" in txt

    (tmp_path / "system").mkdir()
    (tmp_path / "system" / "controlDict").write_text("application interFoam;\n")
    info = patch_case_for_amr(tmp_path, cfg)
    assert Path(info["dynamicMeshDict"]).exists()
    assert info["controlDict_updated"]
    ctrl = (tmp_path / "system" / "controlDict").read_text()
    assert "maxAlphaCo" in ctrl

    est = estimate_vof_sheet_amr_cells(base_cells=150_000, base_dx_mm=0.40, max_refinement=2)
    assert est["finest_dx_mm"] == 0.10
    assert est["finest_cells_across_sheet"] == 2.0
    assert est["estimated_total_cells"] > 150_000