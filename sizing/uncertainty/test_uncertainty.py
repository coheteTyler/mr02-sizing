"""Verification of the MR-02 uncertainty model. All physical outputs are PREDICTED."""
import json
from dataclasses import replace

import numpy as np
import pytest

from sizing.uncertainty import model as m
from sizing.uncertainty.fast import OUTPUT_KEYS, evaluate_batch


@pytest.fixture(scope="module")
def thermo():
    return m.ThermoTable()


@pytest.fixture(scope="module")
def saved():
    return json.loads((m.HERE / "results.json").read_text())


def test_lhs_reproducible_and_stratified():
    n = 200
    u, xs = m.lhs_inputs(n, seed=42)
    u2, xs2 = m.lhs_inputs(n, seed=42)
    u3, _ = m.lhs_inputs(n, seed=43)
    np.testing.assert_array_equal(u, u2)
    assert xs == xs2
    assert not np.array_equal(u, u3)
    for k, p in enumerate(m.UNCERTAIN):
        np.testing.assert_array_equal(np.sort(np.floor(u[:, k] * n).astype(int)), np.arange(n))
        vals = np.array([getattr(x, p.name) for x in xs])
        assert vals.min() >= p.lo and vals.max() <= p.hi


@pytest.mark.parametrize("workers", [1, 2])
def test_fast_matches_scalar_reference(thermo, workers):
    _, xs = m.lhs_inputs(10000, seed=42)
    idx = np.random.default_rng(123).choice(len(xs), size=6, replace=False)
    subset = [m.Inputs()] + [xs[i] for i in idx]
    fast = evaluate_batch(subset, thermo, workers=workers)
    assert not np.any(fast["error_code"])
    for i, x in enumerate(subset):
        ref = m.evaluate(x, thermo)
        for k in OUTPUT_KEYS:
            if k.startswith("t_") and k.endswith("_k") or k == "t0_k":
                assert fast[k][i] == pytest.approx(ref[k], abs=1e-4), (i, k)
            else:
                assert fast[k][i] == pytest.approx(float(ref[k]), rel=2e-5, abs=2e-8), (i, k)


def test_choked_gox_branch_matches_scalar(thermo):
    x = replace(m.Inputs(), cd_gox=0.40, p_gox_reg_pa=10.0e5, d_throat_err_in=0.1)
    ref = m.evaluate(x, thermo, walls=False)
    fast = evaluate_batch([x], thermo, walls=False, workers=1)
    assert ref["gox_choked"]
    assert fast["error_code"][0] == 0
    assert bool(fast["gox_choked"][0])
    for k in ("pc_bar", "of", "mdot_total", "J", "gox_stiffness"):
        assert fast[k][0] == pytest.approx(ref[k], rel=2e-5), k


def test_out_of_range_is_reported(thermo):
    x = replace(m.Inputs(), p_diesel_reg_pa=1.5e5, p_gox_reg_pa=1.5e5)
    with pytest.raises((RuntimeError, ValueError)):
        m.evaluate(x, thermo, walls=False)
    fast = evaluate_batch([x], thermo, walls=False, workers=1)
    assert fast["error_code"][0] != 0


def test_worker_limit(thermo):
    with pytest.raises(ValueError):
        evaluate_batch([m.Inputs()], thermo, workers=3)


def test_conservation_and_residence(thermo):
    _, xs = m.lhs_inputs(50, seed=7)
    r = evaluate_batch(xs, thermo, walls=False)
    assert not np.any(r["error_code"])
    mt = r["mdot_diesel"] + r["mdot_gox"]
    np.testing.assert_allclose(r["mdot_total"], mt, rtol=1e-12)
    np.testing.assert_allclose(r["of"], r["mdot_gox"] / r["mdot_diesel"], rtol=1e-12)
    for i, x in enumerate(xs):
        pc = r["pc_bar"][i] * 1e5
        g = thermo.state(r["of"][i], pc)
        at = 0.25 * np.pi * x.d_throat_m ** 2
        assert pc == pytest.approx(mt[i] * x.eta_cstar * g.cstar_fr_m_s / (x.cd_throat * at), rel=1e-6)
        assert r["tau_res_ms"][i] / 1000 == pytest.approx(
            g.rho_mix_kg_m3 * m.PIPE_SPECS["NPS_1.25_Sch80S"].area_m2 * m.CHAMBER_LENGTH / mt[i], rel=1e-10)
    assert np.all(r["throat_choked"] == 1)


@pytest.mark.parametrize("of,pc", [(0.2825, 5.13e5), (0.245, 4.77e5), (0.337, 5.31e5)])
def test_thermo_interpolation_against_cantera(thermo, of, pc):
    live = m.equilibrium_state(pc, of)
    assert thermo.get("t0_k", of, pc) == pytest.approx(live.t0_k, abs=2.0)
    assert thermo.get("cstar_fr_m_s", of, pc) == pytest.approx(live.cstar_fr_m_s, rel=2e-3)
    assert thermo.get("gamma_fr", of, pc) == pytest.approx(live.gamma_fr, rel=2e-3)


def test_turbine_table_against_live(thermo):
    a = m.evaluate(m.Inputs(), thermo, walls=False)
    b = m.evaluate(m.Inputs(), thermo, walls=False, live_turbine=True)
    assert a["turbine_shaft_kw"] == pytest.approx(b["turbine_shaft_kw"], rel=2e-3)


def test_portable_thermo_table(thermo, monkeypatch, tmp_path):
    import shutil
    shutil.copy(m.HERE / "thermo_table.json", tmp_path / "thermo_table.json")
    monkeypatch.setattr(m, "HERE", tmp_path)
    other = m.ThermoTable()
    for k in thermo.KEYS:
        np.testing.assert_array_equal(other.tab[k], thermo.tab[k])


def test_diesel_density_and_monotonic_pressure(thermo):
    assert m.diesel_density(35.0) < m.diesel_density(15.0)
    xs = [m.Inputs(), replace(m.Inputs(), eta_cstar=0.96), replace(m.Inputs(), d_throat_err_in=0.003)]
    r = evaluate_batch(xs, thermo, walls=False)
    assert r["pc_bar"][1] > r["pc_bar"][0] > r["pc_bar"][2]


def test_saved_results_reproduce(saved, thermo):
    assert saved["n_requested"] == saved["n_ok"] == 10000
    assert saved["n_failed"] == 0
    assert saved["seed"] == 42
    assert 1 <= saved["workers"] <= 2
    assert "PREDICTED" in saved["status"]
    _, xs = m.lhs_inputs(saved["n_requested"], saved["seed"])
    r = evaluate_batch(xs, thermo, walls=False)
    for key in ("pc_bar", "of", "t0_k", "mdot_total", "gox_stiffness", "tau_res_ms"):
        p = np.percentile(r[key], [5, 50, 95, 99])
        st = saved["statistics"][key]
        np.testing.assert_allclose(p, [st["p05"], st["p50"], st["p95"], st["p99"]], rtol=1e-10)
    for key, st in saved["statistics"].items():
        assert st["status"] == "PREDICTED"
        assert st["min"] <= st["p05"] <= st["p50"] <= st["p95"] <= st["p99"] <= st["max"]
    for key, _, fn in m.LIMITS:
        pr = saved["limit_probabilities"][key]
        assert pr["probability"] == pr["count"] / pr["n"]
        assert pr["wilson95"][0] <= pr["probability"] <= pr["wilson95"][1]
        if key in ("pc_above_6bar", "pc_below_4bar", "diesel_stiffness_below_15pct", "gox_choked"):
            assert int(np.count_nonzero(fn(r))) == pr["count"]


def test_sensitivity_results(saved):
    for key in ("pc_bar", "of", "t_wall_30s_SS304_k"):
        rho = saved["sensitivity"][key]["spearman"]
        assert set(rho) == {p.name for p in m.UNCERTAIN}
        assert all(-1 <= v <= 1 for v in rho.values())
        sob = saved["sobol"]["outputs"][key]
        assert sum(sob["first_order"].values()) == pytest.approx(1.0, abs=0.15)
    assert saved["sensitivity"]["of"]["spearman"]["p_gox_reg_pa"] > 0
    assert saved["sensitivity"]["of"]["spearman"]["p_diesel_reg_pa"] < 0
    assert (m.HERE / "uncertainty_summary.png").stat().st_size > 10000
    doc = (m.HERE / "D_uncertainty.md").read_text()
    assert "PREDICTED" in doc and "Laser sign-off" in doc
