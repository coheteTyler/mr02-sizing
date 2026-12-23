"""Engineer-to-engineer Markdown comparison of CFD result JSON files.

Scans ``results/*.json`` (top level only). Missing files and unknown keys are
reported. CFD numbers are copied from the JSON and labeled PREDICTED. Prior-art
columns already stored in the JSON (Lichtarowicz 1965, NASA SP-8089 Fig. 15,
Watson 1964, Taylor/Hasson) stay labeled as those stored comparisons.

Hole, post, and gap sizes are written as fractional-inch drills with millimetres.
A length that is not a drill keeps its true value and names the nearest 1/64
shop label separately.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

from .tenkara_bridge import PREDICTED, assert_outside_tenkara, format_length_in, format_length_mm

CFD_ROOT = Path("/workspace/mr02/work/sizing/cfd")
DEFAULT_RESULTS_DIR = CFD_ROOT / "results"
DEFAULT_REPORT_NAME = "cfd_comparison_report.md"

# Case-key tokens that encode a drill. The diameter is the token, not a fit.
_KEY_DRILLS = (
    ("1_16", "1/16 in", (1.0 / 16.0)),
    ("5_32", "5/32 in", (5.0 / 32.0)),
    ("3_64", "3/64 in", (3.0 / 64.0)),
    ("1_8", "1/8 in", (1.0 / 8.0)),
    ("1_32", "1/32 in", (1.0 / 32.0)),
    ("1_4", "1/4 in", (1.0 / 4.0)),
)

_CONTEXT_KEYS = {"openfoam", "plots", "schema"}
_ABSENT = "No scanned JSON object was classified into this section."


def _fmt(value: Any, digits: int = 4) -> str:
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, int) and not isinstance(value, bool):
        return str(value)
    if isinstance(value, float):
        if math.isnan(value):
            return "n/a"
        return f"{value:.{digits}f}"
    return str(value)


def _fmt_key(key: str, value: Any) -> str:
    if isinstance(value, bool) or value is None:
        return _fmt(value)
    if not isinstance(value, (int, float)):
        return str(value)
    lower = key.lower()
    if any(token in lower for token in ("pct", "deg", "angle", "phi")):
        return f"{float(value):.2f}"
    if "cd" in lower or lower.endswith("_of"):
        return f"{float(value):.4f}"
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value)


def _md_cell(value: Any) -> str:
    return str(value).replace("|", "/").replace("\n", " ")


def _table(headers: list[str], rows: list[list[Any]]) -> str:
    head = "| " + " | ".join(headers) + " |"
    rule = "| " + " | ".join("---" for _ in headers) + " |"
    body = ["| " + " | ".join(_md_cell(cell) for cell in row) + " |" for row in rows]
    return "\n".join([head, rule, *body])


def _drill_from_key(key: str) -> str | None:
    for token, label, inches in _KEY_DRILLS:
        if token in key:
            return f"{label} ({format_length_in(inches)})"
    return None


def _length_from_pair(key: str, value: Any) -> str | None:
    """Render a length-like field. Returns None when the field is not a length."""
    lower = key.lower()
    if isinstance(value, str) and lower.endswith("_drill"):
        return _render_drill_token(value)
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        return None
    number = float(value)
    if lower.endswith("_in") or lower.endswith("_drill_in"):
        return format_length_in(number)
    if lower.endswith("_mm"):
        return format_length_mm(number)
    if lower.endswith("_m") and "mdot" not in lower and "time" not in lower:
        return format_length_mm(number * 1e3)
    return None


def _render_drill_token(token: str) -> str:
    text = token.strip()
    from .tenkara_bridge import drill_diameter_m

    diameter = drill_diameter_m(text)
    if diameter is None:
        return text
    pretty = text if text.endswith("in") or text.startswith("#") else f"{text} in"
    return f"{pretty} ({diameter * 1e3:.3f} mm)"


def load_json_documents(results_dir: Path) -> tuple[list[dict[str, Any]], list[str]]:
    """Load top-level ``*.json``. Parse failures become notes, not exceptions."""
    documents: list[dict[str, Any]] = []
    notes: list[str] = []
    if not results_dir.is_dir():
        notes.append(f"Results directory is not present: {results_dir}")
        return documents, notes
    paths = sorted(results_dir.glob("*.json"))
    if not paths:
        notes.append(f"No JSON files in {results_dir}")
        return documents, notes
    for path in paths:
        try:
            loaded = json.loads(path.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            notes.append(f"JSON parse error in {path.name}: {exc.msg} (line {exc.lineno})")
            continue
        documents.append({"filename": path.name, "data": loaded})
    return documents, notes


def _bucket_name(text: str) -> str | None:
    lower = text.lower()
    if "coax" in lower:
        return "coax_shear"
    if "pintle" in lower:
        return "pintle"
    if "tier3" in lower or "tier_3" in lower or "mixing" in lower:
        return "tier3_mixing"
    if "splash" in lower:
        return "splash"
    if "platelet" in lower:
        return "platelet"
    if "validation2" in lower or "like_doublet" in lower or "doublet_vof" in lower:
        return "like_doublet"
    if lower.startswith("validation1") or "val1" in lower:
        return "validation1"
    if "gox" in lower and ("tier1" in lower or "ld" in lower or "orifice" in lower):
        return "mr02_gox"
    if "diesel" in lower and ("tier1" in lower or "ld" in lower or "orifice" in lower):
        return "mr02_diesel"
    if "panel" in lower:
        return "tier2_panels"
    return None


_WRAPPERS = {
    "validation1": "validation1",
    "mr02_diesel_1_16_Ld4": "mr02_diesel",
    "mr02_gox_5_32_Ld4": "mr02_gox",
    "splash_plate_tier1": "splash",
    "platelet_tier1": "platelet",
    "tier2_vof_scaffold_mesh": "tier2_scaffold",
    "validation2_doublet_vof": "like_doublet",
    "mr02_tier2_panels": "tier2_panels",
    "splash_plate_tier2_vof": "splash",
    "splash_sweep": "splash",
    "platelet_optimizer": "platelet",
    "coax_shear": "coax_shear",
    "pintle": "pintle",
    "tier3_mixing": "tier3_mixing",
    "tier3": "tier3_mixing",
    "chamber_mixing": "tier3_mixing",
}


def _panel_map(value: Any) -> dict[str, dict[str, Any]]:
    if isinstance(value, dict) and "panel_id" in value and not any(
        isinstance(item, dict) and "panel_id" in item for item in value.values()
    ):
        pid = str(value.get("panel_id"))
        return {pid: value}
    if isinstance(value, dict):
        panels: dict[str, dict[str, Any]] = {}
        for key, item in value.items():
            if isinstance(item, dict):
                panels[str(item.get("panel_id", key))] = item
        return panels
    if isinstance(value, list):
        panels = {}
        for index, item in enumerate(value):
            if isinstance(item, dict):
                panels[str(item.get("panel_id", index))] = item
        return panels
    return {}


def classify_documents(documents: list[dict[str, Any]]) -> dict[str, list[dict[str, Any]]]:
    """Group JSON objects into report sections. Unknown objects stay visible."""
    buckets: dict[str, list[dict[str, Any]]] = {}

    def add(bucket: str, filename: str, key: str, value: Any) -> None:
        buckets.setdefault(bucket, []).append({"filename": filename, "key": key, "value": value})

    for doc in documents:
        filename = str(doc["filename"])
        data = doc["data"]
        if not isinstance(data, dict):
            add("other", filename, "<root>", data)
            continue
        consumed: set[str] = set()
        kind = data.get("kind") or data.get("architecture") or data.get("injector_family")
        if isinstance(kind, str) and len(data) <= 24 and _bucket_name(kind):
            add(_bucket_name(kind) or "other", filename, kind, data)
            continue
        for key, value in data.items():
            if key in _CONTEXT_KEYS:
                add("context", filename, key, value)
                consumed.add(key)
                continue
            if key in _WRAPPERS:
                add(_WRAPPERS[key], filename, key, value)
                consumed.add(key)
                continue
            guessed = _bucket_name(key)
            if guessed:
                add(guessed, filename, key, value)
                consumed.add(key)
        if "gci" in filename.lower():
            # The panel c GCI / off-design file is named after panel c but holds
            # grid-convergence objects, not Tier 2 panel rows.
            for bucket in list(buckets):
                buckets[bucket] = [
                    item for item in buckets[bucket]
                    if not (item["filename"] == filename and item["key"] != "<file>")
                ]
            for key in list(consumed):
                consumed.discard(key)
            add("gci_offdesign", filename, "<file>", data)
            consumed = set(data)
            continue
        if "panels" in data and "tier3" in filename.lower():
            # Tier 3 stores its panel results under the generic key "panels",
            # which the name guess otherwise files under the Tier 2 panels.
            for bucket in list(buckets):
                buckets[bucket] = [
                    item for item in buckets[bucket]
                    if not (item["filename"] == filename and item["key"] == "panels")
                ]
            add("tier3_mixing", filename, "panels", data["panels"])
            consumed.add("panels")
        if not consumed:
            guessed = _bucket_name(Path(filename).stem)
            add(guessed or "other", filename, "<file>", data)
        else:
            for key, value in data.items():
                if key in consumed or key in _CONTEXT_KEYS:
                    continue
                add("other", filename, key, value)
    return buckets


def _records(bucket: list[dict[str, Any]] | None) -> list[dict[str, Any]]:
    return list(bucket or [])


def _section_absent(title: str) -> str:
    return f"## {title}\n\n{_ABSENT}\n"


def _source_line(item: dict[str, Any]) -> str:
    return f"Source: `{item['filename']}` key `{item['key']}`."


def _validation_section(items: list[dict[str, Any]]) -> str:
    if not items:
        return _section_absent("1. Tier 1 validation — Cd versus L/d")
    lines = [
        "## 1. Tier 1 validation — Cd versus L/d",
        "",
        (
            f"Status: {PREDICTED}. OpenFOAM Cd is the CFD column. "
            "Cd_lichtarowicz is Lichtarowicz, Duggins and Markland (1965), "
            "J. Mech. Eng. Sci. 7(2):210-219, as stored in the JSON. "
            "Cd_sp8089 is NASA SP-8089 (1976) Fig. 15, as stored in the JSON."
        ),
        "",
    ]
    for item in items:
        lines.append(_source_line(item))
        rows_in = item["value"]
        if isinstance(rows_in, dict):
            rows_in = [rows_in]
        if not isinstance(rows_in, list):
            lines.append("Validation payload is not a list of rows.")
            lines.append("")
            continue
        drill = _drill_from_key(item["key"]) or _drill_from_key(item["filename"])
        if drill:
            lines.append(f"Drill encoded in the result key: {drill}.")
        else:
            lines.append(
                "These rows do not name a drill. The validation case generator "
                "uses the MR-02 diesel orifice, 1/16 in (1.588 mm), L/d swept "
                "(geometries/mr02_doublet_gox.py, schema fuel orifice)."
            )
        table_rows = []
        for row in rows_in:
            if not isinstance(row, dict):
                continue
            table_rows.append(
                [
                    _fmt(row.get("l_over_d"), 1),
                    _fmt(row.get("Re_d"), 1),
                    row.get("cells", ""),
                    _fmt(row.get("Cd_cfd"), 4),
                    _fmt(row.get("Cd_lichtarowicz"), 4),
                    _fmt(row.get("diff_vs_lichtarowicz_pct"), 2),
                    _fmt(row.get("Cd_sp8089"), 4),
                    _fmt(row.get("diff_vs_sp8089_pct"), 2),
                    _fmt(row.get("mass_error_pct"), 4),
                    "yes" if row.get("converged") else "no",
                ]
            )
        lines.append("")
        lines.append(
            _table(
                [
                    "L/d",
                    "Re_d",
                    "cells",
                    "Cd CFD",
                    "Lichtarowicz",
                    "diff %",
                    "SP-8089",
                    "diff %",
                    "mass err %",
                    "converged",
                ],
                table_rows,
            )
        )
        lines.append("")
        lines.append(f"CFD Cd values above are {PREDICTED}.")
        lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def _orifice_section(title: str, items: list[dict[str, Any]], hole_hint: str) -> str:
    if not items:
        return _section_absent(title)
    lines = [f"## {title}", "", f"Status: {PREDICTED}.", ""]
    for item in items:
        lines.append(_source_line(item))
        drill = _drill_from_key(item["key"]) or _drill_from_key(item["filename"])
        lines.append(f"Hole: {drill or hole_hint}. No coax post and no annulus gap in this orifice case.")
        value = item["value"]
        if not isinstance(value, dict):
            lines.append("Payload is not an object.")
            continue
        rows = []
        for key in (
            "l_over_d",
            "Cd_cfd",
            "dP_bar",
            "mass_error_pct",
            "converged",
            "u_vena_max_m_s",
            "u_bulk_m_s",
            "x_vena_over_d",
            "p0_run_bar",
            "pc_bar",
            "mdot_cfd_kg_s",
            "required_P0_bar_for_target_mdot",
            "required_dP_bar_for_target_mdot",
            "mach_max_orifice",
            "mach_exit_centerline",
            "u_exit_centerline_m_s",
            "T_min_k",
            "T_max_k",
            "cells",
            "iterations",
        ):
            if key in value:
                rows.append([key, _fmt_key(key, value[key])])
        lines.append("")
        lines.append(_table(["field", "value"], rows))
        lines.append("")
    lines.append(f"These orifice metrics are {PREDICTED}.")
    lines.append("")
    return "\n".join(lines)


def _like_doublet_section(items: list[dict[str, Any]]) -> str:
    if not items:
        return _section_absent("3. Tier 2 like-doublet VOF")
    lines = [
        "## 3. Tier 2 like-doublet VOF",
        "",
        (
            f"Status: {PREDICTED}. Sheet angles are the CFD result. "
            "JSON fields taylor_hasson_mass_within_30deg_pct and taylor_hasson_phi_90pct_deg "
            "are the prior-art comparison stored beside the CFD angles "
            "(Taylor 1960 / Hasson and Peck 1964, as named in D_cfd.md section 6.1)."
        ),
        "",
    ]
    for item in items:
        lines.append(_source_line(item))
        value = item["value"] if isinstance(item["value"], dict) else {}
        lines.append(
            "Holes: 1/16 in (1.588 mm) diesel like-doublet in the validation case. "
            "No coax post. Included-angle reference stored as "
            f"assumed_straight_ray_deg = {_fmt_key('assumed_straight_ray_deg', value.get('assumed_straight_ray_deg'))}."
        )
        scalar_keys = [
            "phi_at_gox_station_alpha05_deg",
            "phi_at_gox_station_flux90_deg",
            "phi_mean_4_10mm_alpha05_deg",
            "phi_mean_4_10mm_flux90_deg",
            "assumed_straight_ray_deg",
            "taylor_hasson_mass_within_30deg_pct",
            "taylor_hasson_phi_90pct_deg",
        ]
        rows = [[key, _fmt_key(key, value[key])] for key in scalar_keys if key in value]
        mesh = value.get("mesh") if isinstance(value.get("mesh"), dict) else {}
        vof = value.get("vof") if isinstance(value.get("vof"), dict) else {}
        for key in ("cells", "ok", "max_non_orthogonality", "max_aspect_ratio"):
            if key in mesh:
                rows.append([f"mesh.{key}", _fmt_key(key, mesh[key])])
        for key in ("completed", "end_time_s", "max_co", "max_alpha_co", "n_steps"):
            if key in vof:
                rows.append([f"vof.{key}", _fmt_key(key, vof[key])])
        lines.append("")
        if rows:
            lines.append(_table(["field", "value"], rows))
        stations = value.get("stations")
        if isinstance(stations, list) and stations:
            station_rows = []
            for station in stations:
                if not isinstance(station, dict):
                    continue
                station_rows.append(
                    [
                        _fmt_key("s_mm", station.get("s_mm")),
                        _fmt_key("phi_alpha05_deg", station.get("phi_alpha05_deg")),
                        _fmt_key("phi_flux90_deg", station.get("phi_flux90_deg")),
                    ]
                )
            lines.append("")
            lines.append(_table(["s mm", "phi alpha 0.5 deg", "phi flux 90% deg"], station_rows))
        lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def _panel_rows(panels: dict[str, dict[str, Any]]) -> list[list[Any]]:
    rows = []
    for pid in sorted(panels):
        panel = panels[pid]
        clearance = panel.get("diesel_wall_clearance_mm")
        clearance_txt = _fmt_key("diesel_wall_clearance_mm", clearance) if clearance is not None else ""
        if isinstance(clearance, (int, float)):
            clearance_txt = f"{clearance_txt} mm ({format_length_mm(float(clearance))})"
        rows.append(
            [
                pid,
                panel.get("row_key", ""),
                _fmt_key("graze_deg", panel.get("graze_deg")),
                _fmt_key("s_b_mm", panel.get("s_b_mm")),
                _fmt_key("gox_bypass_vof_a005_pct", panel.get("gox_bypass_vof_a005_pct")),
                _fmt_key("gox_bypass_vof_a010_pct", panel.get("gox_bypass_vof_a010_pct")),
                _fmt_key("spray_deflection_deg", panel.get("spray_deflection_deg")),
                clearance_txt,
                "yes" if panel.get("wall_hit_diesel") else "no",
                _fmt_key("gox_wall_clearance_mm", panel.get("gox_wall_clearance_mm")),
            ]
        )
    return rows


def _tier2_panel_section(items: list[dict[str, Any]]) -> str:
    if not items:
        return _section_absent("4. MR-02 Tier 2 panels")
    lines = [
        "## 4. MR-02 Tier 2 panels",
        "",
        (
            f"Status: {PREDICTED}. Cold-flow VOF. Diesel hole 1/16 in (1.588 mm), "
            "GOX hole 5/32 in (3.969 mm), from the MR-02 orifice spec used to build the panels. "
            "These panels have no coax post. Impingement distance s_b is a station, not a drill."
        ),
        "",
    ]
    all_panels: dict[str, dict[str, Any]] = {}
    for item in items:
        lines.append(_source_line(item))
        panels = _panel_map(item["value"])
        for pid, panel in panels.items():
            if "gox_bypass_vof_a005_pct" in panel or pid not in all_panels:
                all_panels[pid] = panel
    if not all_panels:
        lines.append("Panel payload did not contain panel objects.")
        return "\n".join(lines) + "\n"
    lines.append("")
    lines.append(
        _table(
            [
                "panel",
                "row",
                "graze deg",
                "s_b mm",
                "GOX bypass alpha<0.05 %",
                "GOX bypass alpha<0.10 %",
                "spray deflection deg",
                "diesel wall clearance",
                "diesel wall contact",
                "GOX wall clearance mm",
            ],
            _panel_rows(all_panels),
        )
    )
    lines.append("")
    ranked = [
        (pid, float(panel["gox_bypass_vof_a005_pct"]))
        for pid, panel in all_panels.items()
        if isinstance(panel.get("gox_bypass_vof_a005_pct"), (int, float))
    ]
    if ranked:
        ranked.sort(key=lambda pair: pair[1])
        order = ", ".join(f"panel {pid} at {value:.2f}%" for pid, value in ranked)
        lines.append(f"Stored GOX bypass (alpha<0.05), low to high: {order}. {PREDICTED}.")
    for pid, panel in sorted(all_panels.items()):
        if panel.get("wall_hit_diesel") is True:
            clearance = panel.get("diesel_wall_clearance_mm")
            lines.append(
                f"Panel {pid} stores wall_hit_diesel true"
                + (f" with diesel wall clearance {clearance} mm." if clearance is not None else ".")
            )
    known = {"a", "c", "e"}
    extra = [pid for pid in sorted(all_panels) if pid not in known]
    if extra:
        lines.append("Additional panels present beyond a, c, and e: " + ", ".join(extra) + ".")
    lines.append("")
    return "\n".join(lines)


def _film_table(profile: Any) -> str | None:
    if not isinstance(profile, list) or not profile:
        return None
    rows = []
    for station in profile:
        if not isinstance(station, dict):
            continue
        r_mm = station.get("r_mm")
        r_txt = _fmt_key("r_mm", r_mm)
        if isinstance(r_mm, (int, float)):
            r_txt = f"{r_txt} ({format_length_mm(float(r_mm))})"
        rows.append(
            [
                r_txt,
                _fmt_key("h_cfd_mm", station.get("h_cfd_mm")),
                _fmt_key("h_watson_mm", station.get("h_watson_mm")),
                _fmt_key("diff_vs_watson_pct", station.get("diff_vs_watson_pct")),
                _fmt_key("u_r_cfd_m_s", station.get("u_r_cfd_m_s")),
                _fmt_key("u_r_watson_m_s", station.get("u_r_watson_m_s")),
            ]
        )
    if not rows:
        return None
    return _table(
        ["r", "h CFD mm", "h Watson mm", "diff %", "u_r CFD m/s", "u_r Watson m/s"],
        rows,
    )


def _splash_section(items: list[dict[str, Any]]) -> str:
    if not items:
        return _section_absent("5. Splash-plate Tier 1 and Tier 2")
    lines = [
        "## 5. Splash-plate Tier 1 and Tier 2",
        "",
        (
            f"Status: {PREDICTED}. h_watson_mm and u_r_watson_m_s are the Watson (1964) "
            "comparison stored in the JSON, as named in D_cfd.md section 6.3."
        ),
        "",
    ]
    tier1 = [item for item in items if "tier2" not in item["key"] and "sweep" not in item["key"]]
    tier2 = [item for item in items if item not in tier1]
    if not tier1:
        lines.append("Splash-plate Tier 1: no matching JSON object.")
        lines.append("")
    for item in tier1:
        lines.append("### Tier 1")
        lines.append("")
        lines.append(_source_line(item))
        value = item["value"] if isinstance(item["value"], dict) else {}
        lines.append(
            "The Tier 1 JSON does not store a jet drill. The splash-plate case plot title "
            "in post.py identifies the Tier 1 jet as 1/16 in at H/d = 2 and D/d = 8. "
            "H/d = 2 on a 1/16 in jet is a standoff of 1/8 in (3.175 mm). "
            "D/d = 8 is a plate diameter of 1/2 in (12.700 mm)."
        )
        rows = [
            [key, _fmt_key(key, value[key])]
            for key in (
                "Cp_stag",
                "p_stag_bar",
                "q_dyn_bar",
                "ur_outlet_max_m_s",
                "mass_error_pct",
                "cells",
                "converged",
            )
            if key in value
        ]
        if rows:
            lines.append("")
            lines.append(_table(["field", "value"], rows))
        lines.append("")
    if not tier2:
        lines.append("Splash-plate Tier 2: no matching JSON object.")
        lines.append("")
    for item in tier2:
        lines.append("### Tier 2 / sweep")
        lines.append("")
        lines.append(_source_line(item))
        value = item["value"]
        cases = None
        if isinstance(value, dict) and isinstance(value.get("cases"), list):
            cases = value["cases"]
        elif isinstance(value, dict):
            cases = [value]
        elif isinstance(value, list):
            cases = value
        else:
            cases = []
        for case in cases:
            if not isinstance(case, dict):
                continue
            name = case.get("name", item["key"])
            lines.append(f"#### {name}")
            lines.append("")
            bits = []
            for key in ("standoff_mm", "plate_radius_mm", "jet_diameter_mm", "jet_diameter_in"):
                if key in case:
                    rendered = _length_from_pair(key, case[key])
                    bits.append(f"{key}: {rendered or case[key]}")
            if "standoff_over_d" in case:
                bits.append(f"H/d: {case['standoff_over_d']}")
            if bits:
                lines.append("Lengths: " + "; ".join(bits) + ".")
            rows = [
                [key, _fmt_key(key, case[key])]
                for key in (
                    "rim_detachment_angle_deg",
                    "rim_free_sheet_ur_m_s",
                    "rim_free_sheet_ux_m_s",
                    "mean_abs_watson_error_pct",
                    "radial_sheet_speed_m_s",
                    "coanda_wrap_around",
                    "completed",
                )
                if key in case
            ]
            vof = case.get("vof") if isinstance(case.get("vof"), dict) else {}
            mesh = case.get("mesh") if isinstance(case.get("mesh"), dict) else {}
            if "max_co" in vof:
                rows.append(["vof.max_co", _fmt_key("max_co", vof["max_co"])])
            if "cells" in mesh:
                rows.append(["mesh.cells", mesh["cells"]])
            if rows:
                lines.append("")
                lines.append(_table(["field", "value"], rows))
            film = _film_table(case.get("film_profile"))
            if film:
                lines.append("")
                lines.append(film)
            lines.append("")
    lines.append(f"Splash-plate CFD metrics are {PREDICTED}.")
    lines.append("")
    return "\n".join(lines)


def _platelet_section(items: list[dict[str, Any]]) -> str:
    if not items:
        return _section_absent("6. Platelet Tier 1")
    lines = [
        "## 6. Platelet Tier 1",
        "",
        (
            f"Status: {PREDICTED}. The Tier 1 JSON does not store slot width. "
            "geometries/platelet.py defaults orifice_width_m to 0.8e-3 m "
            f"({format_length_mm(0.8)}). That default is the case generator, not a JSON field. "
            "A platelet slot is not a coax post."
        ),
        "",
    ]
    for item in items:
        lines.append(_source_line(item))
        value = item["value"]
        if isinstance(value, dict) and "Cd_overall" in value:
            rows = [
                [key, _fmt_key(key, value[key])]
                for key in ("Cd_overall", "dP_bar", "maldistribution_pct", "mass_error_pct", "cells", "converged")
                if key in value
            ]
            if "port_flow_pct" in value:
                flows = ", ".join(_fmt(v, 2) for v in value["port_flow_pct"])
                rows.append(["port_flow_pct", flows])
            lines.append("")
            lines.append(_table(["field", "value"], rows))
            lines.append("")
        optimum = value.get("optimum") if isinstance(value, dict) else None
        if isinstance(optimum, dict):
            lines.append("Optimizer optimum stored in the JSON:")
            lines.append("")
            rows = [
                [key, _fmt_key(key, optimum[key])]
                for key in ("name", "feed", "taper_ratio", "Cd_overall", "dP_bar", "maldistribution_pct", "converged")
                if key in optimum
            ]
            lines.append(_table(["field", "value"], rows))
            geometry = optimum.get("geometry")
            if isinstance(geometry, dict):
                lines.append("")
                lines.append(_geometry_lengths(geometry))
            lines.append("")
        cases = value.get("cases") if isinstance(value, dict) else None
        if isinstance(cases, list) and cases and "Cd_overall" not in value:
            rows = []
            for case in cases:
                if not isinstance(case, dict):
                    continue
                rows.append(
                    [
                        case.get("name", ""),
                        case.get("feed", case.get("feed_key", "")),
                        _fmt_key("taper_ratio", case.get("taper_ratio")),
                        _fmt_key("Cd_overall", case.get("Cd_overall")),
                        _fmt_key("maldistribution_pct", case.get("maldistribution_pct")),
                    ]
                )
            if rows:
                lines.append(_table(["name", "feed", "taper", "Cd", "maldistribution %"], rows[:12]))
                if len(rows) > 12:
                    lines.append(f"{len(rows) - 12} further platelet rows omitted from this table.")
                lines.append("")
    lines.append(f"Platelet CFD metrics are {PREDICTED}.")
    lines.append("")
    return "\n".join(lines)


def _geometry_lengths(geometry: dict[str, Any]) -> str:
    rows = []
    for key, value in geometry.items():
        if isinstance(value, dict) and "nearest_64th_in" in value:
            mm = value.get("mm")
            rows.append(
                [
                    key,
                    value.get("nearest_64th_in"),
                    _fmt_key("mm", mm) if isinstance(mm, (int, float)) else "",
                    "shop label from the result JSON; the meshed size is the millimetre column",
                ]
            )
    if not rows:
        return ""
    return _table(["feature", "nearest 1/64", "mm", "note"], rows)


def _tier3_section(items: list[dict[str, Any]]) -> str:
    """Tier 3 chamber mixing table: exit mixing index and wall O/F per panel."""
    lines = ["## 9. Tier 3 mixing", "", f"Status: {PREDICTED}. Cold-flow steady or time-averaged RANS mixing.", ""]
    rows = []
    for item in items:
        lines.append(_source_line(item))
        for pid, panel in _panel_map(item["value"]).items():
            axial = panel.get("axial") or []
            wall = panel.get("wall_of") or []
            if not axial or not wall:
                continue
            flow = panel.get("flow") or {}
            scalar = panel.get("scalar") or {}
            solver = flow.get("solver", "simpleFoam")
            rows.append([
                str(pid),
                str(panel.get("row_key", "")),
                "yes" if flow.get("converged") else "no",
                "yes" if scalar.get("converged") else "no",
                "transient mean" if "pimpleFoam" in str(solver) else "steady",
                _fmt_key("mixing_index", axial[0].get("mixing_index")),
                _fmt_key("mixing_index", axial[-1].get("mixing_index")),
                _fmt_key("mean_OF", wall[0].get("mean_OF")),
                _fmt_key("mean_OF", wall[-1].get("mean_OF")),
                _fmt_key("mean_OF", max(r.get("mean_OF", 0.0) for r in wall)),
                _fmt_key("max_OF", max(r.get("max_OF", 0.0) for r in wall)),
            ])
    lines.append("")
    lines.append(_table(
        ["panel", "row", "flow converged", "scalar converged", "flow solution",
         "mixing index z=5 mm", "mixing index exit", "wall mean O/F z=5 mm",
         "wall mean O/F exit", "peak wall mean O/F", "peak wall max O/F"],
        rows,
    ))
    lines.append("")
    lines.append(f"Metrics in this section are {PREDICTED}.")
    lines.append("")
    return "\n".join(lines)


def _architecture_blob(title: str, items: list[dict[str, Any]], empty_note: str) -> str:
    if not items:
        return f"## {title}\n\n{_ABSENT}\n\n{empty_note}\n"
    lines = [f"## {title}", "", f"Status: {PREDICTED}.", ""]
    for item in items:
        lines.append(_source_line(item))
        value = item["value"]
        blocks = value if isinstance(value, list) else [value]
        for block in blocks:
            if not isinstance(block, dict):
                lines.append(str(block))
                continue
            if block.get("name"):
                lines.append(f"### {block['name']}")
                lines.append("")
            length_bits = []
            metric_rows = []
            flat: dict[str, Any] = {}
            for key, item_value in block.items():
                if isinstance(item_value, dict) and key not in ("kind", "architecture", "injector_family"):
                    # Nested result groups (geometry, theory, tier1_steady, tier2_vof)
                    # are shown with a "group.key" name instead of being dropped.
                    for sub_key, sub_value in item_value.items():
                        if isinstance(sub_value, (int, float, str, bool)):
                            flat[f"{key}.{sub_key}"] = sub_value
                else:
                    flat[key] = item_value
            for key, item_value in flat.items():
                if key in ("kind", "architecture", "injector_family", "stations", "film_profile", "cases"):
                    continue
                rendered = _length_from_pair(key, item_value)
                if rendered is not None:
                    length_bits.append(f"{key}: {rendered}")
                elif isinstance(item_value, (int, float, str, bool)):
                    metric_rows.append([key, _fmt_key(key, item_value)])
            if length_bits:
                lines.append("Holes, posts, and gaps: " + "; ".join(length_bits) + ".")
            if metric_rows:
                lines.append("")
                lines.append(_table(["field", "value"], metric_rows))
            stations = block.get("stations")
            if isinstance(stations, list) and stations and isinstance(stations[0], dict):
                headers = list(stations[0].keys())[:8]
                rows = [[_fmt_key(header, station.get(header)) for header in headers] for station in stations[:16]]
                lines.append("")
                lines.append(_table(headers, rows))
            lines.append("")
    lines.append(f"Metrics in this section are {PREDICTED}.")
    lines.append("")
    return "\n".join(lines)


def _other_section(items: list[dict[str, Any]]) -> str:
    if not items:
        return "## 10. Other JSON objects\n\nNo unclassified JSON objects.\n"
    lines = [
        "## 10. Other JSON objects",
        "",
        "These keys were in the scan and did not match a named injector section.",
        "",
    ]
    for item in items:
        lines.append(f"- `{item['filename']}` key `{item['key']}`: {_short_desc(item['value'])}")
    lines.append("")
    return "\n".join(lines)


def _short_desc(value: Any) -> str:
    if isinstance(value, dict):
        scalars = [f"{key}={_fmt_key(key, item)}" for key, item in value.items() if isinstance(item, (int, float, str, bool))]
        preview = ", ".join(scalars[:8])
        return f"object with {len(value)} keys" + (f" ({preview})" if preview else "")
    if isinstance(value, list):
        return f"list of {len(value)}"
    return _fmt_key("value", value)


def _context_section(items: list[dict[str, Any]]) -> str:
    if not items:
        return ""
    lines = ["## Run context stored in the JSON", ""]
    for item in items:
        if item["key"] == "openfoam" and isinstance(item["value"], dict):
            flavor = item["value"].get("flavor", "")
            version = item["value"].get("version", "")
            lines.append(f"- `{item['filename']}` OpenFOAM {flavor} {version}".rstrip())
        elif item["key"] == "plots":
            lines.append(f"- `{item['filename']}` records plot paths: {item['value']}")
        else:
            lines.append(f"- `{item['filename']}` `{item['key']}`: {_short_desc(item['value'])}")
    lines.append("")
    return "\n".join(lines)


def _matrix_cell_from_items(items: list[dict[str, Any]], fallback: str) -> str:
    if not items:
        return "no CFD result in this scan"
    bits = []
    for item in items[:4]:
        value = item["value"]
        if isinstance(value, list) and value and isinstance(value[0], dict):
            cds = [
                row["Cd_cfd"]
                for row in value
                if isinstance(row, dict) and isinstance(row.get("Cd_cfd"), (int, float))
            ]
            if cds:
                label = "Cd CFD " + ", ".join(f"{cd:.4f}" for cd in cds)
            else:
                label = _short_desc(value)
        elif isinstance(value, dict):
            interesting = []
            for key in (
                "Cd_cfd",
                "Cd_overall",
                "gox_bypass_vof_a005_pct",
                "maldistribution_pct",
                "Cp_stag",
                "mixing_index",
                "J",
                "phi_at_gox_station_alpha05_deg",
                "rim_detachment_angle_deg",
            ):
                if key in value:
                    interesting.append(f"{key} {_fmt_key(key, value[key])}")
            if "optimum" in value and isinstance(value["optimum"], dict):
                opt = value["optimum"]
                if "maldistribution_pct" in opt:
                    interesting.append(f"optimum maldistribution {_fmt_key('maldistribution_pct', opt['maldistribution_pct'])}%")
            label = ", ".join(interesting[:3]) or _short_desc(value)
        else:
            label = _short_desc(value)
        bits.append(f"{item['key']}: {label}")
    text = "; ".join(bits)
    return text or fallback


def _tradeoff(buckets: dict[str, list[dict[str, Any]]]) -> str:
    panels = {}
    for item in _records(buckets.get("tier2_panels")):
        panels.update(_panel_map(item["value"]))
    panel_summary = "no CFD result in this scan"
    if panels:
        parts = []
        for pid in sorted(panels):
            bypass = panels[pid].get("gox_bypass_vof_a005_pct")
            clearance = panels[pid].get("diesel_wall_clearance_mm")
            hit = "wall contact" if panels[pid].get("wall_hit_diesel") else "no wall contact"
            parts.append(
                f"panel {pid}: bypass {_fmt_key('gox_bypass_vof_a005_pct', bypass)}%, "
                f"diesel clearance {_fmt_key('diesel_wall_clearance_mm', clearance)} mm, {hit}"
            )
        panel_summary = "; ".join(parts)

    coax_items = _records(buckets.get("coax_shear"))
    coax_dims = "no post or gap in the scan"
    if coax_items:
        coax_dims = "see coaxial section"
    else:
        coax_dims = (
            "no CFD post or gap. injector/options_tables.md states a post wall of "
            "1/32 in (0.794 mm) ASSUMED for coax layouts. Exact 1/32 in is 0.79375 mm. "
            "That sizing note is not a CFD result."
        )

    rows = [
        [
            "Sharp orifice validation",
            "yes" if buckets.get("validation1") else "no",
            "1/16 in (1.588 mm) hole; no post; no gap",
            "steady incompressible orifice Cd versus L/d",
            _matrix_cell_from_items(_records(buckets.get("validation1")), "Cd versus L/d"),
            PREDICTED,
        ],
        [
            "MR-02 diesel orifice",
            "yes" if buckets.get("mr02_diesel") else "no",
            "1/16 in (1.588 mm) hole, L/d 4; no post; no gap",
            "steady incompressible single hole",
            _matrix_cell_from_items(_records(buckets.get("mr02_diesel")), ""),
            PREDICTED,
        ],
        [
            "MR-02 GOX orifice",
            "yes" if buckets.get("mr02_gox") else "no",
            "5/32 in (3.969 mm) hole, L/d 4; no post; no gap",
            "steady compressible GOX orifice",
            _matrix_cell_from_items(_records(buckets.get("mr02_gox")), ""),
            PREDICTED,
        ],
        [
            "Like-doublet VOF",
            "yes" if buckets.get("like_doublet") else "no",
            "1/16 in (1.588 mm) holes; no post; no gap",
            "cold-flow sheet angle",
            _matrix_cell_from_items(_records(buckets.get("like_doublet")), ""),
            PREDICTED,
        ],
        [
            "MR-02 doublet + aimed GOX",
            "yes" if panels else "no",
            "diesel 1/16 in (1.588 mm); GOX 5/32 in (3.969 mm); no coax post",
            "3D cold-flow VOF, panels a, c, e, and any other panel in the JSON",
            panel_summary,
            PREDICTED,
        ],
        [
            "Splash plate",
            "yes" if buckets.get("splash") else "no",
            "Tier 2 JSON standoff and plate radius when present; Tier 1 case is 1/16 in jet, standoff 1/8 in (3.175 mm), plate diameter 1/2 in (12.700 mm)",
            "impingement, film, rim detachment",
            _matrix_cell_from_items(_records(buckets.get("splash")), ""),
            PREDICTED,
        ],
        [
            "Etched platelet",
            "yes" if buckets.get("platelet") else "no",
            f"case-generator slot default 0.8 mm ({format_length_mm(0.8)}); no post",
            "manifold Cd and port maldistribution",
            _matrix_cell_from_items(_records(buckets.get("platelet")), ""),
            PREDICTED,
        ],
        [
            "Coaxial shear",
            "yes" if coax_items else "no",
            coax_dims,
            "shear-coax mixing when a coax_shear JSON is present",
            _matrix_cell_from_items(coax_items, "no CFD result in this scan"),
            PREDICTED if coax_items else "no CFD result",
        ],
        [
            "Pintle",
            "yes" if buckets.get("pintle") else "no",
            "hole and gap only when the pintle JSON stores them",
            "pintle spray when a pintle JSON is present",
            _matrix_cell_from_items(_records(buckets.get("pintle")), "no CFD result in this scan"),
            PREDICTED if buckets.get("pintle") else "no CFD result",
        ],
        [
            "Tier 3 mixing",
            "yes" if buckets.get("tier3_mixing") else "no",
            "hole and gap only when the mixing JSON stores them",
            "chamber mixing index and local O/F when a Tier 3 JSON is present",
            _matrix_cell_from_items(_records(buckets.get("tier3_mixing")), "no CFD result in this scan"),
            PREDICTED if buckets.get("tier3_mixing") else "no CFD result",
        ],
    ]
    lines = [
        "## 11. Architectural trade-off matrix",
        "",
        (
            f"Every CFD metric in this matrix is {PREDICTED}. "
            "Empty rows mean the scan had no JSON for that architecture. "
            "The matrix does not rank a missing architecture."
        ),
        "",
        _table(
            ["architecture", "result in scan", "holes, posts, gaps", "what was solved", "stored headline", "label"],
            rows,
        ),
        "",
    ]
    return "\n".join(lines)


def _dimension_section(buckets: dict[str, list[dict[str, Any]]]) -> str:
    lines = [
        "## 12. Hole, post, and gap dimensions",
        "",
        "Fractional-inch sizes below are exact n/64 conversions. Nearest-drill notes are shop labels.",
        "",
        "- MR-02 diesel hole: 1/16 in (1.588 mm). Result keys `mr02_diesel_1_16_Ld4` encode 1/16.",
        "- MR-02 GOX hole: 5/32 in (3.969 mm). Result keys `mr02_gox_5_32_Ld4` encode 5/32.",
        "- MR-02 chamber ID used by the schema: 1.25 in, which is 1-1/4 in (31.750 mm).",
        "- Splash-plate standoff at H/d = 2 on a 1/16 in jet: 1/8 in (3.175 mm).",
        "- Splash-plate diameter at D/d = 8: 1/2 in (12.700 mm). Radius 1/4 in (6.350 mm).",
        f"- Platelet case-generator slot width default: {format_length_mm(0.8)}.",
        (
            "- Coax post wall, sizing note only (injector/options_tables.md): "
            "1/32 in (0.794 mm) ASSUMED. Exact conversion of 1/32 in is 0.79375 mm. "
            "Use a coax_shear JSON dimension when one is in the scan."
        ),
        "",
    ]
    found = []
    for bucket_name in ("coax_shear", "pintle", "tier3_mixing", "splash", "platelet", "tier2_panels"):
        for item in _records(buckets.get(bucket_name)):
            value = item["value"]
            blocks = []
            if isinstance(value, dict) and _panel_map(value) and bucket_name == "tier2_panels":
                blocks = list(_panel_map(value).values())
            elif isinstance(value, dict):
                blocks = [value]
            elif isinstance(value, list):
                blocks = [entry for entry in value if isinstance(entry, dict)]
            for block in blocks:
                for key, item_value in block.items():
                    rendered = _length_from_pair(key, item_value)
                    if rendered:
                        found.append(f"- `{item['filename']}` {key}: {rendered}")
    if found:
        lines.append("Lengths stored on the scanned objects:")
        lines.append("")
        lines.extend(found[:40])
        lines.append("")
    return "\n".join(lines)



def _gci_offdesign_section(items: list[dict[str, Any]]) -> str:
    """Panel c 3-grid GCI and Pc = 4-6 bar off-design sweep, read from the JSON."""
    title = "10a. Panel c grid convergence (GCI) and Pc = 4-6 bar off-design sweep"
    if not items:
        return ""
    lines = [f"## {title}", "", f"Status: {PREDICTED}. Cold-flow 3D VOF (interFoam).", ""]
    for item in items:
        data = item["value"]
        lines.append(_source_line(item))
        lines.append("")
        grids = data.get("gci_grids", {})
        rows = []
        for name in ("coarse", "medium", "fine"):
            g = grids.get(name, {})
            rows.append([
                name, g.get("case_name"), g.get("h_mm"), (g.get("mesh") or {}).get("cells"),
                g.get("gox_bypass_vof_a005_pct"), g.get("diesel_wall_clearance_mm"),
                g.get("phi_pre_alpha05_deg"), "yes" if g.get("wall_hit_diesel") else "no",
            ])
        lines.append(_table(
            ["grid", "case", "h mm", "cells", "GOX bypass alpha<0.05 %", "diesel wall clearance mm",
             "pre-hit half-angle deg", "diesel wall contact"],
            rows,
        ))
        lines.append("")
        rows = []
        for key, g in data.get("gci_analysis", {}).items():
            rows.append([
                key, g.get("convergence"), _fmt_key("p", g.get("observed_order")),
                _fmt_key("ext", g.get("phi_ext")),
                _fmt_key("gci", None if g.get("gci_fine") is None else 100.0 * g["gci_fine"]),
                "yes" if g.get("in_asymptotic_range") else "no",
                "yes" if g.get("gci_reliable") else "no",
            ])
        lines.append(_table(
            ["quantity", "convergence", "observed order p", "Richardson phi_ext", "GCI_fine %",
             "in asymptotic range", "GCI reliable"],
            rows,
        ))
        lines.append("")
        rows = []
        for r in data.get("offdesign_pc_sweep", []):
            f, c, st = r.get("flow", {}), r.get("cfd", {}), r.get("stability", {})
            rows.append([
                f.get("pc_bar"), _fmt_key("u", f.get("u_gox_m_s")), _fmt_key("J", f.get("J")),
                c.get("gox_bypass_vof_a005_pct"), c.get("diesel_wall_clearance_mm"),
                c.get("phi_pre_alpha05_deg"), st.get("dp_over_pc"), st.get("stiffness_screen"),
                st.get("helmholtz_chug_hz"), st.get("hewitt_status"),
            ])
        lines.append(_table(
            ["Pc bar", "u_GOX m/s", "J", "GOX bypass alpha<0.05 %", "diesel wall clearance mm",
             "pre-hit half-angle deg", "dP/Pc", "stiffness screen", "Helmholtz chug Hz", "Hewitt"],
            rows,
        ))
        lines.append("")
    lines.append(f"Metrics in this section are {PREDICTED}.")
    lines.append("")
    return "\n".join(lines)


def render_comparison_report(results_dir: str | Path | None = None) -> str:
    """Build the Markdown report. Does not write a file."""
    directory = Path(results_dir) if results_dir is not None else DEFAULT_RESULTS_DIR
    documents, notes = load_json_documents(directory)
    buckets = classify_documents(documents)
    scanned = ", ".join(f"`{doc['filename']}`" for doc in documents) or "none"
    parts = [
        "# CFD injector comparison",
        "",
        (
            f"Status: {PREDICTED}. This note compares cold-flow OpenFOAM results. "
            "It is not a hot-fire measurement and it does not add numbers that are absent from the JSON."
        ),
        "",
        f"Scanned directory: `{directory}`",
        f"JSON files read: {scanned}",
        "",
    ]
    if notes:
        parts.append("Scan notes:")
        parts.append("")
        parts.extend(f"- {note}" for note in notes)
        parts.append("")
    parts.append(_context_section(_records(buckets.get("context"))))
    parts.append(_validation_section(_records(buckets.get("validation1"))))
    parts.append(
        _orifice_section(
            "2. MR-02 Tier 1 diesel orifice",
            _records(buckets.get("mr02_diesel")),
            "1/16 in (1.588 mm)",
        )
    )
    parts.append(
        _orifice_section(
            "2b. MR-02 Tier 1 GOX orifice",
            _records(buckets.get("mr02_gox")),
            "5/32 in (3.969 mm)",
        )
    )
    scaffold = _records(buckets.get("tier2_scaffold"))
    if scaffold:
        parts.append("## Tier 2 scaffold mesh")
        parts.append("")
        parts.append("Mesh check only. This object is not a VOF solution.")
        parts.append("")
        for item in scaffold:
            parts.append(_source_line(item))
            if isinstance(item["value"], dict):
                rows = [[key, _fmt_key(key, value)] for key, value in item["value"].items() if not isinstance(value, (dict, list))]
                parts.append(_table(["field", "value"], rows))
                parts.append("")
    parts.append(_like_doublet_section(_records(buckets.get("like_doublet"))))
    parts.append(_tier2_panel_section(_records(buckets.get("tier2_panels"))))
    parts.append(_splash_section(_records(buckets.get("splash"))))
    parts.append(_platelet_section(_records(buckets.get("platelet"))))
    parts.append(
        _architecture_blob(
            "7. Coaxial shear",
            _records(buckets.get("coax_shear")),
            (
                "injector/options_tables.md states a coax post wall of 1/32 in (0.794 mm) ASSUMED. "
                "Exact 1/32 in is 0.79375 mm. That note is not a CFD result."
            ),
        )
    )
    parts.append(
        _architecture_blob(
            "8. Pintle",
            _records(buckets.get("pintle")),
            "No pintle hole or gap is stated by the scanned JSON.",
        )
    )
    parts.append(
        _tier3_section(_records(buckets.get("tier3_mixing")))
        if any(isinstance(i["value"], dict) and any(isinstance(v, dict) and "wall_of" in v for v in i["value"].values()) for i in _records(buckets.get("tier3_mixing")))
        else _architecture_blob(
            "9. Tier 3 mixing",
            _records(buckets.get("tier3_mixing")),
            "No Tier 3 mixing index is stated by the scanned JSON.",
        )
    )
    parts.append(_gci_offdesign_section(_records(buckets.get("gci_offdesign"))))
    parts.append(_other_section(_records(buckets.get("other"))))
    parts.append(_tradeoff(buckets))
    parts.append(_dimension_section(buckets))
    parts.append("## 13. Labels")
    parts.append("")
    parts.append(
        f"Every OpenFOAM discharge coefficient, sheet angle, bypass fraction, film thickness, "
        f"maldistribution, and mixing index in this report is {PREDICTED}."
    )
    parts.append(
        "Lichtarowicz (1965), NASA SP-8089 Fig. 15, Watson (1964), and the Taylor/Hasson fields "
        "are the prior-art comparisons already stored in the JSON, cited from correlations.py and D_cfd.md."
    )
    parts.append("")
    return "\n".join(part for part in parts if part is not None).replace("\n\n\n", "\n\n")


def generate_comparison_report(
    results_dir: str | Path | None = None,
    output_path: str | Path | None = None,
) -> str:
    """Render the report and write it.

    Default output is ``<results_dir>/cfd_comparison_report.md``. Tests should
    pass ``output_path`` so the real results directory is left unchanged.
    """
    directory = Path(results_dir) if results_dir is not None else DEFAULT_RESULTS_DIR
    text = render_comparison_report(directory)
    if output_path is None:
        target = directory / DEFAULT_REPORT_NAME
    else:
        target = Path(output_path)
    target = assert_outside_tenkara(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text, encoding="utf-8")
    return text
