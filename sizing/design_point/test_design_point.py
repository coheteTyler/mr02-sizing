"""End-to-end consistency and traceability tests for MR-02 design_point.json & DESIGN_POINT.md."""
import json
from pathlib import Path
from sizing.design_point.build_design_point import compute_all

DP_DIR = Path(__file__).resolve().parent


def test_design_point_json_matches_live_computation():
    json_path = DP_DIR / "design_point.json"
    assert json_path.exists(), "design_point.json missing"
    saved = json.loads(json_path.read_text())
    live = compute_all()
    assert saved == live, "design_point.json is out of sync with live modules"


def test_design_point_key_invariants():
    data = json.loads((DP_DIR / "design_point.json").read_text())
    op = data["operating_point"]
    assert abs(op["mdot_diesel_kg_s"] + op["mdot_gox_kg_s"] - op["mdot_total_kg_s"]) < 1e-6
    assert data["throat_baseline"]["drill_label"] == "5/8 in"
    assert 4.9 < data["throat_baseline"]["pc_actual_bar"] < 5.05
    # Exact 4x turbine power scaling between 0.100 and 0.400 kg/s
    tm = data["turbine_match"]
    assert abs(tm["chat_040_5bar"]["power_isentropic_kw"] / tm["mr02_010_5bar"]["power_isentropic_kw"] - 4.0) < 0.01
    # Uncooled 304 SS chamber survives 30 s oxidation limit across all pipe schedules
    for row in data["cooling_chamber"]:
        assert row["survives_30s_oxidation"] is True
    assert data["cooling_throat"]["survives_30s_oxidation"] is True
    # Controls handoff covers all 6 channels
    assert len(data["controls_handoff"]) == 6


def test_all_derivation_docs_exist_and_tag_predicted():
    sizing_root = DP_DIR.parent
    docs = [
        sizing_root / "chamber" / "D_chamber.md",
        sizing_root / "throat" / "D_throat.md",
        sizing_root / "cooling" / "D_cooling.md",
        sizing_root / "feed" / "D_feed.md",
        sizing_root / "validation" / "D_mr01_validation.md",
        DP_DIR / "DESIGN_POINT.md",
    ]
    for d in docs:
        assert d.exists(), f"Missing derivation doc: {d}"
        txt = d.read_text()
        assert "PREDICTED" in txt, f"{d.name} must explicitly label predictions PREDICTED"
        assert "Marlin V2" not in txt or "unrelated to PURPL Marlin V2" in txt
