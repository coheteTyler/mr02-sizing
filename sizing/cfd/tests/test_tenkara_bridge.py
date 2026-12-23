"""Read-only Tenkara bridge and CFD comparison-report tests."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import pytest

from cfd.dashboard_report import generate_comparison_report, render_comparison_report
from cfd.schema import IN_TO_M, load_mr02_spec
from cfd.tenkara_bridge import (
    MR02_CHAMBER_ID_IN,
    MR02_GG_MDOT_KG_S,
    MR02_GG_OF,
    MR02_GG_PC_BAR,
    NUMBER_DRILL_IN,
    PREDICTED,
    TENKARA_DATACLASS_PY,
    TENKARA_HARDWARE_YAML,
    TENKARA_INPUTS,
    drill_diameter_m,
    element_spec_matching_existing_cases,
    equivalent_hole_count,
    export_bridge_yaml,
    export_spec_yaml,
    format_length_in,
    format_length_mm,
    import_bridge_yaml,
    import_spec_yaml,
    load_tenkara_hardware,
    map_lox_ipa,
    map_mr02_diesel_gox,
    split_gg_to_copies,
    crosscheck_dataclass,
)

RESULTS = Path("/workspace/mr02/work/sizing/cfd/results")


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _close(left, right) -> None:
    if isinstance(left, float) or isinstance(right, float):
        if isinstance(left, float) and isinstance(right, float) and math.isnan(left) and math.isnan(right):
            return
        assert float(left) == pytest.approx(float(right))
        return
    if isinstance(left, dict):
        assert set(left) == set(right)
        for key in left:
            _close(left[key], right[key])
        return
    if isinstance(left, list):
        assert len(left) == len(right)
        for a, b in zip(left, right):
            _close(a, b)
        return
    assert left == right


def test_number_drills_match_injector_table():
    from injector.drills import NUMBER

    assert NUMBER_DRILL_IN == {int(k): float(v) for k, v in NUMBER.items()}
    assert drill_diameter_m("#68") == pytest.approx(0.0310 * IN_TO_M)
    assert drill_diameter_m("3/64 in") == pytest.approx((3.0 / 64.0) * IN_TO_M)


def test_fractional_inch_callouts():
    assert format_length_in(1.0 / 16.0) == "1/16 in (1.588 mm)"
    assert format_length_in(5.0 / 32.0) == "5/32 in (3.969 mm)"
    assert format_length_in(1.25) == "1-1/4 in (31.750 mm)"
    text = format_length_mm(0.8)
    assert "0.800 mm" in text
    assert "1/32 in" in text
    assert "off the stated length" in text


def test_real_yaml_parse_is_read_only():
    before = {path: _sha(path) for path in TENKARA_INPUTS.iterdir() if path.is_file()}
    assert not (TENKARA_INPUTS / "__pycache__").exists()
    hardware = load_tenkara_hardware()
    notes = crosscheck_dataclass(hardware)
    after = {path: _sha(path) for path in TENKARA_INPUTS.iterdir() if path.is_file()}
    assert before == after
    assert not (TENKARA_INPUTS / "__pycache__").exists()
    assert hardware.path == str(TENKARA_HARDWARE_YAML)
    assert hardware.dataclass_path == str(TENKARA_DATACLASS_PY)
    assert hardware.sha256 == before[TENKARA_HARDWARE_YAML]
    assert hardware.raw["LOx_Cda"] == pytest.approx(1.28e-6)
    assert hardware.raw["IPA_Cda"] == pytest.approx(3.23e-6)
    assert hardware.raw["IPA_rho"] == 785
    assert hardware.raw["LOx_rho"] == 1141
    assert hardware.raw["GG_fuel_type"] == "Isopropanol"
    assert hardware.raw["GG_ox_type"] == "LO2"
    assert hardware.raw["Cstar_eff"] == pytest.approx(0.7)
    assert hardware.raw["Chamber_combustion_volume"] == pytest.approx(0.0001393)
    assert hardware.raw["GOx_gamma"] == pytest.approx(1.395)
    assert hardware.raw["GOx_R"] == pytest.approx(259.84)
    assert hardware.lox_cd == pytest.approx(0.44)
    assert hardware.ipa_cd == pytest.approx(0.48)
    assert hardware.lox_drill_label == "#68"
    assert hardware.ipa_drill_label == "3/64 in"
    assert hardware.missing_operating_fields == ("Pc", "O/F", "mdot", "chamber_id", "chamber_length")
    lox_n = equivalent_hole_count(1.28e-6, 0.44, 0.0310 * IN_TO_M)
    ipa_n = equivalent_hole_count(3.23e-6, 0.48, (3.0 / 64.0) * IN_TO_M)
    assert hardware.lox_n_eq == pytest.approx(lox_n)
    assert hardware.ipa_n_eq == pytest.approx(ipa_n)
    assert lox_n != pytest.approx(6.0, abs=1e-6)
    assert ipa_n != pytest.approx(6.0, abs=1e-6)
    mismatches = [note for note in notes if note.severity == "mismatch" and note.field == "LOx_Cda"]
    assert mismatches == []
    film20 = [note for note in notes if note.field == "Film_Cda[20] comment Cd"]
    assert film20
    assert "0.71" in film20[0].yaml_value
    assert "0.68" in film20[0].dataclass_value
    assert any(note.field == "duplicate_assignment" and "IPA_venturi_inlet_area" in note.dataclass_value for note in notes)
    assert any(note.field == "H2_gamma" and note.severity == "comment_mismatch" for note in notes)
    stator = [note for note in notes if note.field == "Stator_area"]
    assert stator and stator[0].severity == "match"


def test_lox_ipa_mapping_leaves_yaml_gaps_empty():
    hardware = load_tenkara_hardware()
    result = map_lox_ipa(hardware)
    spec = result.spec
    assert result.mode == "tenkara_lox_ipa"
    assert result.operating_point_source == "absent_from_tenkara_yaml"
    assert result.missing_yaml_fields == ("Pc", "O/F", "mdot", "chamber_id", "chamber_length")
    assert spec.injector_type == "tenkara_lox_ipa"
    assert spec.operating_point.fuel.name == "Isopropanol"
    assert spec.operating_point.fuel.phase == "liquid"
    assert spec.operating_point.fuel.rho == 785
    assert math.isnan(spec.operating_point.fuel.mu)
    assert spec.operating_point.ox.name == "LO2"
    assert spec.operating_point.ox.phase == "liquid"
    assert spec.operating_point.ox.rho == 1141
    assert spec.operating_point.ox.gamma is None
    assert spec.operating_point.ox.R is None
    assert math.isnan(spec.operating_point.pc_pa)
    assert math.isnan(spec.operating_point.mdot_fuel_kg_s)
    assert math.isnan(spec.operating_point.mdot_ox_kg_s)
    assert math.isnan(spec.operating_point.chamber_id_m)
    assert spec.fuel_orifice.drill_label == "3/64 in"
    assert spec.fuel_orifice.cd_assumed == pytest.approx(0.48)
    assert spec.fuel_orifice.count == 1
    assert math.isnan(spec.fuel_orifice.l_over_d)
    assert spec.ox_orifice is not None
    assert spec.ox_orifice.drill_label == "#68"
    assert spec.ox_orifice.cd_assumed == pytest.approx(0.44)
    assert spec.extra["torch_GOx_gamma"] == pytest.approx(1.395)
    assert spec.extra["chamber_combustion_volume_m3"] == pytest.approx(0.0001393)
    assert spec.extra["cfd_ready"] is False
    assert "not stated" in spec.extra["count_status"]
    assert spec.operating_point.fuel.rho != pytest.approx(846.9)
    assert any(PREDICTED in line for line in result.predictions)
    fields = {item.field for item in result.differences}
    for name in ("fuel_name", "ox_phase", "fuel_drill", "ox_drill", "chamber_id", "mdot_total", "of_ratio", "Pc", "cstar_eff"):
        assert name in fields
    cstar = next(item for item in result.differences if item.field == "cstar_eff")
    assert cstar.predicted is True
    assert PREDICTED in cstar.note


def test_lox_ipa_uses_only_caller_supplied_operating_point():
    hardware = load_tenkara_hardware()
    result = map_lox_ipa(
        hardware,
        pc_pa=2.0e6,
        mdot_total_kg_s=0.285,
        of_ratio=0.5,
        chamber_id_m=0.05,
        chamber_length_m=0.08,
    )
    spec = result.spec
    assert result.operating_point_source == "caller"
    assert result.missing_yaml_fields == ()
    assert spec.operating_point.pc_pa == pytest.approx(2.0e6)
    assert spec.operating_point.mdot_fuel_kg_s == pytest.approx(0.285 / 1.5)
    assert spec.operating_point.mdot_ox_kg_s == pytest.approx(0.285 * 0.5 / 1.5)
    assert spec.operating_point.of_ratio == pytest.approx(0.5)
    assert spec.operating_point.chamber_id_m == pytest.approx(0.05)
    assert spec.extra["chamber_length_m"] == pytest.approx(0.08)
    assert spec.operating_point.fuel.rho == 785
    assert any("supplied by the caller" in note for note in result.notes)
    partial = map_lox_ipa(hardware, pc_pa=1.5e6)
    assert partial.operating_point_source == "absent_from_tenkara_yaml"
    assert partial.spec.operating_point.pc_pa == pytest.approx(1.5e6)
    assert math.isnan(partial.spec.operating_point.mdot_fuel_kg_s)
    assert "mdot" in partial.missing_yaml_fields
    assert "O/F" in partial.missing_yaml_fields


def test_mr02_diesel_gox_override_keeps_stated_defaults():
    hardware = load_tenkara_hardware()
    result = map_mr02_diesel_gox(hardware)
    spec = result.spec
    assert result.mode == "mr02_diesel_gox"
    assert result.operating_point_source == "mr02_stated_defaults"
    assert spec.injector_type == "mr02_doublet_gox"
    assert spec.operating_point.mdot_total_kg_s == pytest.approx(MR02_GG_MDOT_KG_S)
    assert spec.operating_point.of_ratio == pytest.approx(MR02_GG_OF)
    assert spec.extra["gg_of_ratio_specified"] == MR02_GG_OF
    assert spec.extra["gg_mdot_total_specified_kg_s"] == MR02_GG_MDOT_KG_S
    assert spec.operating_point.pc_pa == pytest.approx(MR02_GG_PC_BAR * 1.0e5)
    assert spec.operating_point.chamber_id_m == pytest.approx(MR02_CHAMBER_ID_IN * IN_TO_M)
    assert spec.extra["chamber_id_callout"] == "1-1/4 in (31.750 mm)"
    assert spec.operating_point.fuel.name == "Diesel_No2"
    assert spec.operating_point.ox.name == "GOX"
    assert spec.operating_point.ox.phase == "gas"
    assert spec.fuel_orifice.drill_label == "1/16 in"
    assert spec.fuel_orifice.count == 4
    assert spec.ox_orifice is not None
    assert spec.ox_orifice.drill_label == "5/32 in"
    assert spec.ox_orifice.count == 2
    assert spec.extra["flow_scope"] == "gas_generator_total"
    assert spec.extra["orifice_scope"] == "schema.load_mr02_spec"
    assert spec.extra["tenkara_cstar_eff_not_applied"] == pytest.approx(0.7)
    assert spec.extra["cfd_use_label"] == PREDICTED
    assert any(PREDICTED in line for line in result.predictions)
    element = element_spec_matching_existing_cases()
    assert element.operating_point.mdot_fuel_kg_s == pytest.approx(0.078)
    assert element.operating_point.mdot_ox_kg_s == pytest.approx(0.022)
    quarter = split_gg_to_copies(spec, 4)
    assert quarter.operating_point.mdot_fuel_kg_s == pytest.approx(spec.operating_point.mdot_fuel_kg_s / 4.0)
    assert quarter.operating_point.mdot_ox_kg_s == pytest.approx(spec.operating_point.mdot_ox_kg_s / 4.0)
    assert quarter.operating_point.mdot_ox_kg_s != pytest.approx(0.022)
    assert quarter.fuel_orifice.count == 4
    mdot = next(item for item in result.differences if item.field == "mdot_total")
    assert "0.4" in mdot.mr02
    assert "0.1" in mdot.mr02
    of_row = next(item for item in result.differences if item.field == "of_ratio")
    assert "0.28" in of_row.mr02
    assert "0.282" in of_row.mr02


def test_yaml_round_trip_and_tenkara_write_refused(tmp_path: Path):
    hardware = load_tenkara_hardware()
    lox = map_lox_ipa(hardware)
    mr02 = map_mr02_diesel_gox(hardware)
    element = load_mr02_spec()
    for spec in (lox.spec, mr02.spec, element):
        path = tmp_path / f"{spec.name}.yaml"
        export_spec_yaml(spec, path)
        loaded = import_spec_yaml(path)
        _close(spec.to_dict(), loaded.to_dict())
    bundle = tmp_path / "bridge.yaml"
    export_bridge_yaml(mr02, bundle)
    restored = import_bridge_yaml(bundle)
    assert restored.mode == mr02.mode
    assert restored.operating_point_source == mr02.operating_point_source
    assert [item.field for item in restored.differences] == [item.field for item in mr02.differences]
    assert any(PREDICTED in line for line in restored.predictions)
    _close(mr02.spec.to_dict(), restored.spec.to_dict())
    forbidden = TENKARA_INPUTS / "should_not_write.yaml"
    with pytest.raises(PermissionError):
        export_spec_yaml(mr02.spec, forbidden)
    with pytest.raises(PermissionError):
        export_bridge_yaml(mr02, TENKARA_INPUTS / "bridge.yaml")
    assert not forbidden.exists()


def _section(text: str, heading: str, following: str) -> str:
    assert heading in text
    return text.split(heading, 1)[1].split(following, 1)[0]


def test_report_default_path_and_empty_directory(tmp_path: Path):
    text = generate_comparison_report(results_dir=tmp_path)
    out = tmp_path / "cfd_comparison_report.md"
    assert out.is_file()
    assert out.read_text(encoding="utf-8") == text
    assert "No JSON files" in text
    assert "Architectural trade-off" in text
    assert PREDICTED in text
    assert "1/16 in (1.588 mm)" in text
    assert "5/32 in (3.969 mm)" in text
    assert "1-1/4 in (31.750 mm)" in text
    assert "1/32 in" in text
    assert "0.79375 mm" in text
    splash = _section(text, "## 5. Splash-plate", "## 6. Platelet")
    assert "No scanned JSON object was classified into this section." in splash


def test_report_synthetic_fixtures_and_bad_json(tmp_path: Path):
    (tmp_path / "validation.json").write_text(
        json.dumps(
            {
                "validation1": [
                    {
                        "l_over_d": 4.0,
                        "Re_d": 1000.0,
                        "cells": 10,
                        "Cd_cfd": 0.7012,
                        "Cd_lichtarowicz": 0.7700,
                        "diff_vs_lichtarowicz_pct": -8.94,
                        "Cd_sp8089": 0.8200,
                        "diff_vs_sp8089_pct": -14.49,
                        "mass_error_pct": 0.01,
                        "converged": True,
                    }
                ]
            }
        ),
        encoding="utf-8",
    )
    (tmp_path / "coax.json").write_text(
        json.dumps(
            {
                "kind": "coax_shear",
                "name": "synthetic liquid-centered",
                "post_id_drill": "1/8 in",
                "post_wall_drill": "1/32 in",
                "gap_drill": "1/64 in",
                "J": 1.04,
            }
        ),
        encoding="utf-8",
    )
    (tmp_path / "pintle.json").write_text(
        json.dumps(
            {
                "kind": "pintle",
                "name": "synthetic pintle",
                "hole_drill": "3/32 in",
                "gap_in": 0.015625,
                "spray_angle_deg": 40.0,
            }
        ),
        encoding="utf-8",
    )
    (tmp_path / "tier3.json").write_text(
        json.dumps(
            {
                "tier3_mixing": {
                    "name": "synthetic chamber",
                    "hole_drill": "1/16 in",
                    "gap_drill": "1/32 in",
                    "stations": [
                        {"z_mm": 10.0, "mixing_index": 0.25, "mean_local_OF": 0.40},
                        {"z_mm": 40.0, "mixing_index": 0.80, "mean_local_OF": 0.30},
                    ],
                }
            }
        ),
        encoding="utf-8",
    )
    (tmp_path / "panels.json").write_text(
        json.dumps(
            {
                "mr02_tier2_panels": {
                    "f": {
                        "panel_id": "f",
                        "row_key": "synthetic row",
                        "graze_deg": 20.0,
                        "s_b_mm": 5.0,
                        "gox_bypass_vof_a005_pct": 12.34,
                        "gox_bypass_vof_a010_pct": 18.0,
                        "spray_deflection_deg": 10.0,
                        "diesel_wall_clearance_mm": 2.5,
                        "wall_hit_diesel": False,
                        "gox_wall_clearance_mm": 4.0,
                    }
                }
            }
        ),
        encoding="utf-8",
    )
    (tmp_path / "broken.json").write_text("{ this is not json", encoding="utf-8")
    out = tmp_path / "nested" / "report.md"
    text = generate_comparison_report(results_dir=tmp_path, output_path=out)
    assert out.read_text(encoding="utf-8") == text
    assert "parse error" in text
    assert "broken.json" in text
    assert "0.7012" in text
    assert "Lichtarowicz" in text
    coax = _section(text, "## 7. Coaxial shear", "## 8. Pintle")
    assert "1/8 in (3.175 mm)" in coax
    assert "1/32 in (0.794 mm)" in coax
    assert "1/64 in (0.397 mm)" in coax
    assert "1.04" in coax
    assert PREDICTED in coax
    pintle = _section(text, "## 8. Pintle", "## 9. Tier 3")
    assert "3/32 in (2.381 mm)" in pintle
    assert "1/64 in" in pintle
    assert "40.00" in pintle
    tier3 = _section(text, "## 9. Tier 3 mixing", "## 10. Other")
    assert "0.25" in tier3
    assert "0.8" in tier3
    assert "1/16 in" in tier3
    panels = _section(text, "## 4. MR-02 Tier 2 panels", "## 5. Splash-plate")
    assert "panel f" in panels
    assert "12.34" in panels
    assert "Additional panels present beyond a, c, and e: f." in panels
    splash = _section(text, "## 5. Splash-plate", "## 6. Platelet")
    assert "No scanned JSON object was classified into this section." in splash
    assert "Architectural trade-off" in text


def test_report_renders_real_results_without_clobbering(tmp_path: Path):
    before = {path.name: _sha(path) for path in RESULTS.glob("*.json")}
    default_report = RESULTS / "cfd_comparison_report.md"
    default_existed = default_report.exists()
    text = generate_comparison_report(results_dir=RESULTS, output_path=tmp_path / "cfd_comparison_report.md")
    after = {path.name: _sha(path) for path in RESULTS.glob("*.json")}
    assert before == after
    assert default_report.exists() == default_existed
    assert PREDICTED in text
    assert "Architectural trade-off" in text
    assert "1/16 in" in text
    assert "5/32 in" in text
    assert "Lichtarowicz" in text
    rendered_again = render_comparison_report(RESULTS)
    assert rendered_again == text

    milestone1 = RESULTS / "milestone1_summary.json"
    if milestone1.is_file():
        data = json.loads(milestone1.read_text(encoding="utf-8"))
        for row in data["validation1"]:
            assert f"{row['Cd_cfd']:.4f}" in text
            assert f"{row['l_over_d']:.1f}" in text
        assert f"{data['mr02_diesel_1_16_Ld4']['Cd_cfd']:.4f}" in text
        assert f"{data['mr02_gox_5_32_Ld4']['Cd_cfd']:.4f}" in text
        assert f"{data['splash_plate_tier1']['Cp_stag']:.4f}" in text
        assert f"{data['platelet_tier1']['Cd_overall']:.4f}" in text
        assert "Splash-plate" in text
        assert "Platelet" in text
    else:
        assert "No scanned JSON object was classified into this section." in _section(
            text, "## 1. Tier 1 validation", "## 2. MR-02"
        )

    milestone2 = RESULTS / "milestone2_summary.json"
    if milestone2.is_file():
        data = json.loads(milestone2.read_text(encoding="utf-8"))
        panels = _section(text, "## 4. MR-02 Tier 2 panels", "## 5. Splash-plate")
        for pid, panel in data["mr02_tier2_panels"].items():
            assert f"panel {pid}" in panels
            assert f"{panel['gox_bypass_vof_a005_pct']:.2f}" in panels
        assert "Watson" in text
        assert f"{data['validation2_doublet_vof']['phi_at_gox_station_alpha05_deg']:.2f}" in text
        if data["mr02_tier2_panels"]["e"].get("wall_hit_diesel") is True:
            assert "Panel e stores wall_hit_diesel true" in text
    else:
        assert "No scanned JSON object was classified into this section." in _section(
            text, "## 4. MR-02 Tier 2 panels", "## 5. Splash-plate"
        )
