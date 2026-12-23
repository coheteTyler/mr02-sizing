"""Unit tests for Track 3 (MSE-8) multi-injector CFD and panel c GCI/off-design helpers."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

from cfd.run_multi_injector_cfd import (
    RESULTS_DIR,
    compute_maldistribution_pct,
    compute_orifice_cd,
    compute_total_dp_and_cd,
    extract_pintle_spray_angle,
    extract_vof_core_length,
    parse_interfoam_log,
)
from cfd.run_panel_c_gci_offdesign import (
    compute_offdesign_flow_point,
    evaluate_stability_margins,
)


def test_orifice_cd_and_total_dp() -> None:
    rho = 830.0
    u = 20.0
    # Ideal frictionless orifice: dp_static = 0 -> dp0 = 0.5*rho*u^2 -> Cd = 1.0
    dp0, cd = compute_total_dp_and_cd(u, 0.0, rho)
    assert math.isclose(dp0, 0.5 * rho * u ** 2, rel_tol=1e-9)
    assert math.isclose(cd, 1.0, rel_tol=1e-9)

    # With viscous loss dp_static = 0.5*rho*u^2 -> dp0 = rho*u^2 -> Cd = 1/sqrt(2)
    dp0_loss, cd_loss = compute_total_dp_and_cd(u, 0.5 * rho * u ** 2, rho)
    assert math.isclose(cd_loss, 1.0 / math.sqrt(2.0), rel_tol=1e-9)
    assert compute_orifice_cd(0.0, 1e5, rho) == 0.0
    assert compute_orifice_cd(u, -10.0, rho) == 0.0


def test_maldistribution_pct() -> None:
    assert compute_maldistribution_pct([5.0, 5.0, 5.0]) == pytest.approx(0.0)
    # [4, 5, 6] -> (6-4)/5 * 100 = 40%
    assert compute_maldistribution_pct([4.0, 5.0, 6.0]) == pytest.approx(40.0)
    assert compute_maldistribution_pct([]) == 0.0


def test_extract_vof_core_length_synthetic() -> None:
    d_post = 1.6e-3
    xs = np.linspace(0.0, 20.0e-3, 100)
    rs = np.linspace(0.0, 5.0e-3, 25)
    X, R = np.meshgrid(xs, rs)
    # Intact liquid core up to x = 10 mm within r <= 0.5 * d_post
    alpha = np.where((X <= 10.0e-3) & (R <= 0.5 * d_post), 1.0, 0.0)
    res = extract_vof_core_length(X.ravel(), R.ravel(), alpha.ravel(), x_exit_m=0.0, d_post_m=d_post)
    assert 8.5e-3 <= res["Lb_m"] <= 11.5e-3
    assert res["Lb_over_di"] == pytest.approx(res["Lb_m"] / d_post, rel=1e-6)


def test_extract_pintle_spray_angle_synthetic() -> None:
    # Liquid sheet along a 45-degree cone starting at (x_slot=3 mm, r_pintle=3 mm)
    x_slot = 3.0e-3
    r_p = 3.0e-3
    s = np.linspace(1.5e-3, 11.0e-3, 50)
    xs = x_slot + s
    rs = r_p + s  # tan(theta) = 1 -> 45 deg
    alpha = np.ones_like(s)
    res = extract_pintle_spray_angle(xs, rs, alpha, x_slot_m=x_slot, r_pintle_m=r_p)
    assert res["spray_half_angle_deg"] == pytest.approx(45.0, abs=0.5)
    assert res["max_r_mm"] == pytest.approx((r_p + 11.0e-3) * 1e3, abs=0.1)


def test_parse_interfoam_log() -> None:
    sample = (
        "Time = 0.0005\n"
        "Courant Number mean: 0.05 max: 0.42\n"
        "Interface Courant Number mean: 0.01 max: 0.31\n"
        "ExecutionTime = 10.5 s  ClockTime = 11 s\n"
        "Time = 0.001\n"
        "Courant Number mean: 0.06 max: 0.48\n"
        "Interface Courant Number mean: 0.02 max: 0.35\n"
        "ExecutionTime = 21.0 s  ClockTime = 22 s\n"
        "End\n"
    )
    parsed = parse_interfoam_log(sample)
    assert parsed["completed"] is True
    assert parsed["n_steps"] == 2
    assert parsed["end_time_s"] == pytest.approx(0.001)
    assert parsed["max_co"] == pytest.approx(0.48)
    assert parsed["max_alpha_co"] == pytest.approx(0.35)


def test_offdesign_flow_scaling_and_stability() -> None:
    f4 = compute_offdesign_flow_point(4.0)
    f5 = compute_offdesign_flow_point(5.0)
    f6 = compute_offdesign_flow_point(6.0)
    # At constant mdot_gox, rho_g ~ Pc, u_g ~ 1/Pc, J ~ 1/Pc
    assert f4["rho_gox_kg_m3"] < f5["rho_gox_kg_m3"] < f6["rho_gox_kg_m3"]
    assert f4["u_gox_m_s"] > f5["u_gox_m_s"] > f6["u_gox_m_s"]
    assert f4["J"] / f5["J"] == pytest.approx(5.0 / 4.0, rel=1e-3)
    assert f6["J"] / f5["J"] == pytest.approx(5.0 / 6.0, rel=1e-3)

    s4 = evaluate_stability_margins(4.0)
    s5 = evaluate_stability_margins(5.0)
    s6 = evaluate_stability_margins(6.0)
    assert s4["dp_over_pc"] > s5["dp_over_pc"] > s6["dp_over_pc"] > 0.20
    assert s4["helmholtz_chug_hz"] < s5["helmholtz_chug_hz"] < s6["helmholtz_chug_hz"]
    assert s5["hewitt_status"] == "pass"


def test_multi_injector_summary_artifact_valid() -> None:
    p = RESULTS_DIR / "multi_injector_cfd_summary.json"
    assert p.exists(), "multi_injector_cfd_summary.json must exist"
    data = json.loads(p.read_text())
    assert data["status"] == "PREDICTED"
    for arch in ("coax_shear", "pintle", "platelet_3d", "splash_plate_3d"):
        assert arch in data
    assert data["coax_shear"]["tier2_vof"]["vof_log"]["completed"] is True
    assert data["pintle"]["tier2_vof"]["vof_log"]["completed"] is True
    assert data["platelet_3d"]["converged"] is True
    assert data["splash_plate_3d"]["vof_log"]["completed"] is True
