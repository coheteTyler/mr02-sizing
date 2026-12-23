"""Unit tests for MR-01 hot-fire validation."""
from sizing.validation.mr01_validation import run_mr01_validation


def test_mr01_validation_physics():
    cases = run_mr01_validation()
    assert len(cases) == 5
    by_label = {c.label: c for c in cases}

    bulk5 = by_label["MR-01 bulk O/F 1.0, Pc 5 bar (DieselTyp)"]
    # Bulk DieselTyp at O/F 1.0 is ~1398 C (1672 K), just below 1420 C mild-steel solidus
    assert 1390.0 < bulk5.t0_c < 1410.0

    upper5 = by_label["MR-01 bulk O/F 1.0, Pc 5 bar (DieselS1 upper band)"]
    # DieselS1 upper band (~1614 C) exceeds mild-steel liquidus (~1525 C)
    assert upper5.exceeds_mild_steel_solidus
    assert upper5.exceeds_mild_steel_liquidus

    hotspot = by_label["MR-01 local hot spot O/F 2.5, Pc 5 bar (near-stoich streak)"]
    # Local hot spot easily melts mild steel within a 17-34 s burn
    assert hotspot.t0_c > 2500.0
    assert hotspot.wall_t_inner_34s_c > 1420.0
