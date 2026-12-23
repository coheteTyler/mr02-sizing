"""Read-only Tenkara GG hardware bridge into the CFD injector schema.

Reads ``GG_hardware_definition.yaml`` and ``Gas_Generator_DataClass.py`` as text.
The Tenkara tree is never imported (import would write ``__pycache__`` beside the
source) and never opened for write.

Tenkara's hardware file stores CdA, densities, chamber volume, and a torch gas
model. It does not store Pc, O/F, mdot, chamber ID, or chamber length. Those
gaps stay gaps. The MR-02 diesel/GOX path uses the stated GG defaults
(0.40 kg/s, O/F 0.28, Pc 5 bar, 1.25 in ID) and the orifice geometry from
``schema.load_mr02_spec``.

Hole count is not stated. Where a comment gives Cd and a drill, the bridge
reports the algebraic equivalent count

    N_eq = CdA / (Cd * pi/4 * d_drill^2)

and does not round it to an integer. Unvalidated use of the mapped point as a
CFD prediction is labeled PREDICTED.
"""
from __future__ import annotations

import hashlib
import math
import re
from dataclasses import asdict, dataclass, fields
from pathlib import Path
from typing import Any, Mapping

import yaml

from .schema import (
    BAR_TO_PA,
    IN_TO_M,
    FluidProps,
    InjectorSpec,
    OperatingPoint,
    OrificeSpec,
    load_mr02_spec,
    mr02_diesel_props,
    mr02_gox_props,
)

PREDICTED = "PREDICTED"

TENKARA_ROOT = Path("/workspace/mr02/tenkara")
TENKARA_INPUTS = (
    TENKARA_ROOT
    / "MARLIN V2"
    / "Tenkara"
    / "4 - Subteams"
    / "Gas Generator"
    / "Inputs"
)
TENKARA_HARDWARE_YAML = TENKARA_INPUTS / "GG_hardware_definition.yaml"
TENKARA_DATACLASS_PY = TENKARA_INPUTS / "Gas_Generator_DataClass.py"

# Stated MR-02 gas-generator defaults for the diesel/GOX override.
# schema.load_mr02_spec is a different scope: 0.078 + 0.022 = 0.100 kg/s
# through 4 diesel holes and 2 GOX holes (see schema.py).
MR02_GG_MDOT_KG_S = 0.40
MR02_GG_OF = 0.28
MR02_GG_PC_BAR = 5.0
MR02_CHAMBER_ID_IN = 1.25

# Machinery's Handbook number-drill diameters, inches. Same table as
# sizing/injector/drills.py NUMBER. Used only to turn a YAML drill comment
# such as "#68" into a diameter. Fractional drills are exact n/64 arithmetic.
NUMBER_DRILL_IN: dict[int, float] = {
    80: 0.0135, 79: 0.0145, 78: 0.0160, 77: 0.0180, 76: 0.0200, 75: 0.0210,
    74: 0.0225, 73: 0.0240, 72: 0.0250, 71: 0.0260, 70: 0.0280, 69: 0.0292,
    68: 0.0310, 67: 0.0320, 66: 0.0330, 65: 0.0350, 64: 0.0360, 63: 0.0370,
    62: 0.0380, 61: 0.0390, 60: 0.0400, 59: 0.0410, 58: 0.0420, 57: 0.0430,
    56: 0.0465, 55: 0.0520, 54: 0.0550, 53: 0.0595, 52: 0.0635, 51: 0.0670,
    50: 0.0700, 49: 0.0730, 48: 0.0760, 47: 0.0785, 46: 0.0810, 45: 0.0820,
    44: 0.0860, 43: 0.0890, 42: 0.0935, 41: 0.0960, 40: 0.0980, 39: 0.0995,
    38: 0.1015, 37: 0.1040, 36: 0.1065, 35: 0.1100, 34: 0.1110, 33: 0.1130,
    32: 0.1160, 31: 0.1200, 30: 0.1285, 29: 0.1360, 28: 0.1405, 27: 0.1440,
    26: 0.1470, 25: 0.1495, 24: 0.1520, 23: 0.1540, 22: 0.1570, 21: 0.1590,
    20: 0.1610, 19: 0.1660, 18: 0.1695, 17: 0.1730, 16: 0.1770, 15: 0.1800,
    14: 0.1820, 13: 0.1850, 12: 0.1890, 11: 0.1910, 10: 0.1935, 9: 0.1960,
    8: 0.1990, 7: 0.2010, 6: 0.2040, 5: 0.2055, 4: 0.2090, 3: 0.2130,
    2: 0.2210, 1: 0.2280,
}

_MISSING_OP_FIELDS = ("Pc", "O/F", "mdot", "chamber_id", "chamber_length")

_CD_RE = re.compile(r"Cd of\s+([0-9]*\.?[0-9]+)", re.IGNORECASE)
_DRILL_RE = re.compile(r"(#\s*\d+|\d+\s*/\s*\d+)\s+drill", re.IGNORECASE)
_Q_RE = re.compile(
    r"Q_\(\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*,\s*'([^']*)'\s*\)"
)
_ASSIGN_RE = re.compile(r"^    ([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+?)\s*$")
_FILM_Q_RE = re.compile(
    r"['\"]([^'\"]+)['\"]\s*:\s*Q_\(\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*,\s*'([^']*)'"
)


def _strip_comment(line: str) -> str:
    if "#" not in line:
        return line
    return line.split("#", 1)[0]


def assert_outside_tenkara(path: str | Path) -> Path:
    """Refuse any write whose resolved path sits inside the Tenkara tree."""
    target = Path(path).expanduser()
    if not target.is_absolute():
        target = Path.cwd() / target
    resolved = target.resolve()
    root = TENKARA_ROOT.resolve()
    if resolved == root or root in resolved.parents:
        raise PermissionError(f"read-only Tenkara tree, write refused: {resolved}")
    return resolved


def _read_text(path: Path) -> str:
    with path.open("r", encoding="utf-8") as handle:
        return handle.read()


def _sha256(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def fractional_inch_label(inches: float, denom: int = 64) -> str:
    """Nearest 1/64 shop label. Sizes of 1 in and up use a mixed number."""
    num = int(round(inches * denom))
    if num == 0:
        return "0 in"
    sign = "-" if num < 0 else ""
    num = abs(num)
    g = math.gcd(num, denom)
    num //= g
    den = denom // g
    whole, rem = divmod(num, den)
    if rem == 0:
        return f"{sign}{whole} in"
    if whole == 0:
        return f"{sign}{rem}/{den} in"
    return f"{sign}{whole}-{rem}/{den} in"


def format_length_mm(mm: float, tol_mm: float = 0.001) -> str:
    """Fractional-inch drill label when the length is that drill, else nearest.

    Exact match (within tol_mm) is reported as the drill size with millimetres.
    Anything else keeps the true millimetres and names the nearest 1/64 label
    as a shop label, not as the meshed size.
    """
    inches = mm / 25.4
    label = fractional_inch_label(inches)
    nearest_in = round(inches * 64.0) / 64.0
    err_mm = (inches - nearest_in) * 25.4
    if abs(err_mm) <= tol_mm:
        from decimal import Decimal, ROUND_HALF_UP
        mm_dec = (Decimal(round(inches * 64.0)) * Decimal("25.4") / Decimal(64)).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP)
        return f"{label} ({mm_dec} mm)"
    near_mm = nearest_in * 25.4
    return (
        f"{mm:.3f} mm ({inches:.4f} in); nearest fractional drill {label} "
        f"({near_mm:.3f} mm), {abs(err_mm):.3f} mm off the stated length"
    )


def format_length_in(inches: float, tol_in: float | None = None) -> str:
    tol_mm = 0.001 if tol_in is None else tol_in * 25.4
    return format_length_mm(inches * 25.4, tol_mm=tol_mm)


def drill_diameter_m(label: str) -> float | None:
    """Diameter for a '#68' or '3/64 in' label. None if the label is unknown."""
    text = label.strip()
    number = re.fullmatch(r"#\s*(\d+)", text)
    if number:
        n = int(number.group(1))
        if n not in NUMBER_DRILL_IN:
            return None
        return NUMBER_DRILL_IN[n] * IN_TO_M
    frac = re.fullmatch(r"(\d+)\s*/\s*(\d+)(?:\s*in)?", text)
    if frac:
        return (int(frac.group(1)) / int(frac.group(2))) * IN_TO_M
    return None


def equivalent_hole_count(cda_m2: float, cd: float, diameter_m: float) -> float:
    """N_eq = CdA / (Cd * A_drill). Algebra on the stated CdA, Cd, and drill."""
    if cd <= 0.0 or diameter_m <= 0.0:
        raise ValueError("Cd and drill diameter must be positive")
    area = 0.25 * math.pi * diameter_m * diameter_m
    return cda_m2 / (cd * area)


@dataclass(frozen=True)
class DrillNote:
    """Cd and drill parsed from a hardware-file comment. Both can be absent."""

    cd: float | None
    drill_token: str | None
    drill_label: str | None
    qualifier: str | None
    comment: str


@dataclass(frozen=True)
class TenkaraHardware:
    """Parsed GG hardware. ``raw`` is yaml.safe_load of the hardware file."""

    path: str
    sha256: str
    raw: dict[str, Any]
    comments: dict[str, DrillNote]
    dataclass_path: str | None = None
    dataclass_sha256: str | None = None
    missing_operating_fields: tuple[str, ...] = _MISSING_OP_FIELDS

    @property
    def lox_cda_m2(self) -> float:
        return float(self.raw["LOx_Cda"])

    @property
    def ipa_cda_m2(self) -> float:
        return float(self.raw["IPA_Cda"])

    @property
    def lox_cd(self) -> float | None:
        note = self.comments.get("LOx_Cda")
        return None if note is None else note.cd

    @property
    def ipa_cd(self) -> float | None:
        note = self.comments.get("IPA_Cda")
        return None if note is None else note.cd

    @property
    def lox_drill_label(self) -> str | None:
        note = self.comments.get("LOx_Cda")
        return None if note is None else note.drill_label

    @property
    def ipa_drill_label(self) -> str | None:
        note = self.comments.get("IPA_Cda")
        return None if note is None else note.drill_label

    @property
    def lox_drill_diameter_m(self) -> float | None:
        label = self.lox_drill_label
        return None if label is None else drill_diameter_m(label)

    @property
    def ipa_drill_diameter_m(self) -> float | None:
        label = self.ipa_drill_label
        return None if label is None else drill_diameter_m(label)

    @property
    def lox_n_eq(self) -> float | None:
        d = self.lox_drill_diameter_m
        cd = self.lox_cd
        if d is None or cd is None:
            return None
        return equivalent_hole_count(self.lox_cda_m2, cd, d)

    @property
    def ipa_n_eq(self) -> float | None:
        d = self.ipa_drill_diameter_m
        cd = self.ipa_cd
        if d is None or cd is None:
            return None
        return equivalent_hole_count(self.ipa_cda_m2, cd, d)


@dataclass(frozen=True)
class FieldDifference:
    field: str
    tenkara: str
    mr02: str
    note: str
    predicted: bool = False


@dataclass(frozen=True)
class ConsistencyNote:
    field: str
    severity: str
    yaml_value: str
    dataclass_value: str
    note: str


@dataclass(frozen=True)
class BridgeResult:
    """Mapped injector plus the Tenkara-versus-MR-02 difference list."""

    mode: str
    spec: InjectorSpec
    differences: tuple[FieldDifference, ...]
    missing_yaml_fields: tuple[str, ...]
    predictions: tuple[str, ...]
    sources: tuple[str, ...]
    notes: tuple[str, ...]
    operating_point_source: str
    hardware_sha256: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "mode": self.mode,
            "operating_point_source": self.operating_point_source,
            "hardware_sha256": self.hardware_sha256,
            "missing_yaml_fields": list(self.missing_yaml_fields),
            "predictions": list(self.predictions),
            "sources": list(self.sources),
            "notes": list(self.notes),
            "differences": [asdict(item) for item in self.differences],
            "spec": self.spec.to_dict(),
        }


def _drill_note(comment: str) -> DrillNote:
    cd_match = _CD_RE.search(comment)
    drill_match = _DRILL_RE.search(comment)
    cd = float(cd_match.group(1)) if cd_match else None
    token = None
    label = None
    if drill_match:
        token = re.sub(r"\s+", "", drill_match.group(1))
        if token.startswith("#"):
            label = f"#{token[1:]}"
        else:
            label = f"{token} in" if not token.endswith("in") else token
            if " " in drill_match.group(1):
                label = f"{token} in"
    qualifier = None
    lower = comment.lower()
    if "leakage" in lower:
        qualifier = "leakage"
    elif "measured" in lower:
        qualifier = "Measured"
    elif "assumed" in lower:
        qualifier = "Assumed"
    return DrillNote(
        cd=cd,
        drill_token=token,
        drill_label=label,
        qualifier=qualifier,
        comment=comment.strip(),
    )


def _comment_map(text: str) -> dict[str, DrillNote]:
    """Map YAML or dataclass keys to the comment on the same line."""
    notes: dict[str, DrillNote] = {}
    for line in text.splitlines():
        if "#" not in line:
            continue
        code, _, comment = line.partition("#")
        key_match = re.search(r"['\"]?([A-Za-z0-9_]+)['\"]?\s*:", code)
        if key_match is None:
            key_match = re.search(r"([A-Za-z_][A-Za-z0-9_]*)\s*=", code)
        if key_match is None:
            continue
        notes[key_match.group(1)] = _drill_note(comment)
    return notes


def load_tenkara_hardware(
    path: str | Path | None = None,
    dataclass_path: str | Path | None = None,
) -> TenkaraHardware:
    """Parse the Tenkara GG YAML. Read-only. Does not import the dataclass."""
    yaml_path = Path(path) if path is not None else TENKARA_HARDWARE_YAML
    text = _read_text(yaml_path)
    loaded = yaml.safe_load(text)
    if not isinstance(loaded, dict):
        raise ValueError(f"{yaml_path} did not parse to a mapping")
    py_path = Path(dataclass_path) if dataclass_path is not None else TENKARA_DATACLASS_PY
    py_hash = None
    if py_path.is_file():
        py_hash = _sha256(_read_text(py_path))
    return TenkaraHardware(
        path=str(yaml_path),
        sha256=_sha256(text),
        raw=loaded,
        comments=_comment_map(text),
        dataclass_path=str(py_path) if py_path.is_file() else None,
        dataclass_sha256=py_hash,
    )


def _to_si(value: float, unit: str) -> tuple[float, str]:
    u = unit.replace(" ", "")
    table = {
        "m^2": (value, "m^2"),
        "mm^2": (value * 1.0e-6, "m^2"),
        "m": (value, "m"),
        "m^3": (value, "m^3"),
        "kg/m^3": (value, "kg/m^3"),
        "dimensionless": (value, "dimensionless"),
        "J/(kg*K)": (value, "J/(kg*K)"),
    }
    return table.get(u, (value, unit))


@dataclass
class _DataclassParse:
    values: dict[str, tuple[float | str, str]]
    film: dict[str, tuple[float, str]]
    film_comments: dict[str, DrillNote]
    duplicates: tuple[str, ...]
    comments: dict[str, DrillNote]


def parse_dataclass_text(text: str) -> _DataclassParse:
    """Parse Gas_Generator_DataClass.py as text. Does not execute it."""
    values: dict[str, tuple[float | str, str]] = {}
    duplicates: list[str] = []
    film: dict[str, tuple[float, str]] = {}
    film_comments: dict[str, DrillNote] = {}
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        match = _ASSIGN_RE.match(lines[i])
        if match is None:
            i += 1
            continue
        name, expr = match.group(1), match.group(2)
        if name in values or (name == "Film_Cda" and film):
            duplicates.append(name)
        if expr.startswith("Q_"):
            q = _Q_RE.search(expr)
            if q is None:
                raise ValueError(f"unparsed quantity for {name}: {expr}")
            values[name] = _to_si(float(q.group(1)), q.group(2))
            i += 1
            continue
        if expr.startswith(("'", '"')):
            values[name] = (expr.strip("'\""), "str")
            i += 1
            continue
        if expr.startswith("{"):
            block_lines = [lines[i]]
            while not _strip_comment(block_lines[-1]).rstrip().endswith("}"):
                i += 1
                if i >= len(lines):
                    break
                block_lines.append(lines[i])
            for film_line in block_lines:
                film_match = _FILM_Q_RE.search(film_line)
                if film_match is None:
                    continue
                key = film_match.group(1)
                si, unit = _to_si(float(film_match.group(2)), film_match.group(3))
                film[key] = (si, unit)
                if "#" in film_line:
                    film_comments[key] = _drill_note(film_line.split("#", 1)[1])
            values[name] = ("<dict>", "dict")
            i += 1
            continue
        values[name] = (expr.strip(), "expr")
        i += 1
    return _DataclassParse(
        values=values,
        film=film,
        film_comments=film_comments,
        duplicates=tuple(duplicates),
        comments=_comment_map(text),
    )


def crosscheck_dataclass(
    hardware: TenkaraHardware,
    dataclass_path: str | Path | None = None,
) -> tuple[ConsistencyNote, ...]:
    """Compare YAML numbers with the dataclass text. Read-only."""
    path = Path(dataclass_path) if dataclass_path is not None else TENKARA_DATACLASS_PY
    parsed = parse_dataclass_text(_read_text(path))
    notes: list[ConsistencyNote] = []
    if parsed.duplicates:
        notes.append(
            ConsistencyNote(
                field="duplicate_assignment",
                severity="mismatch",
                yaml_value="",
                dataclass_value=", ".join(parsed.duplicates),
                note="Gas_Generator_DataClass.py assigns these names more than once. The later assignment is the one Python would keep.",
            )
        )
    yaml_items: dict[str, Any] = {}
    for key, value in hardware.raw.items():
        if isinstance(value, dict):
            continue
        yaml_items[key] = value
    dc_by_fold = {name.casefold(): name for name in parsed.values}
    for key, value in yaml_items.items():
        dc_name = dc_by_fold.get(key.casefold())
        if dc_name is None:
            notes.append(
                ConsistencyNote(
                    field=key,
                    severity="mismatch",
                    yaml_value=str(value),
                    dataclass_value="<absent>",
                    note="Present in the YAML and absent from the dataclass text.",
                )
            )
            continue
        dc_value, dc_unit = parsed.values[dc_name]
        if isinstance(value, str):
            severity = "match" if value == dc_value else "mismatch"
            notes.append(
                ConsistencyNote(
                    field=key,
                    severity=severity,
                    yaml_value=value,
                    dataclass_value=str(dc_value),
                    note="String field." if severity == "match" else "String field differs.",
                )
            )
            continue
        if isinstance(dc_value, str):
            notes.append(
                ConsistencyNote(
                    field=key,
                    severity="mismatch",
                    yaml_value=str(value),
                    dataclass_value=dc_value,
                    note="YAML value is numeric and the dataclass value is not a parsed quantity.",
                )
            )
            continue
        if abs(float(value) - float(dc_value)) <= 1e-12 * max(1.0, abs(float(value))):
            spell = ""
            if dc_name != key:
                spell = f" Names differ: YAML {key}, dataclass {dc_name}."
            unit_note = ""
            if dc_unit not in ("m^2", "m", "m^3", "kg/m^3", "dimensionless", "J/(kg*K)", "str"):
                unit_note = f" Dataclass unit {dc_unit} was compared on the raw magnitude."
            notes.append(
                ConsistencyNote(
                    field=key,
                    severity="match",
                    yaml_value=repr(value),
                    dataclass_value=f"{dc_value} {dc_unit}".strip(),
                    note=("Numeric values agree after unit normalization." + spell + unit_note).strip(),
                )
            )
        else:
            notes.append(
                ConsistencyNote(
                    field=key,
                    severity="mismatch",
                    yaml_value=repr(value),
                    dataclass_value=f"{dc_value} {dc_unit}".strip(),
                    note="Numeric values differ.",
                )
            )
    film_yaml = hardware.raw.get("Film_Cda", {})
    if isinstance(film_yaml, dict):
        for key, value in film_yaml.items():
            dc = parsed.film.get(str(key))
            if dc is None:
                notes.append(
                    ConsistencyNote(
                        field=f"Film_Cda[{key}]",
                        severity="mismatch",
                        yaml_value=str(value),
                        dataclass_value="<absent>",
                        note="Film insert present in the YAML only.",
                    )
                )
                continue
            if abs(float(value) - float(dc[0])) <= 1e-12 * max(1.0, abs(float(value))):
                notes.append(
                    ConsistencyNote(
                        field=f"Film_Cda[{key}]",
                        severity="match",
                        yaml_value=repr(value),
                        dataclass_value=f"{dc[0]} {dc[1]}",
                        note="Film CdA agrees.",
                    )
                )
            else:
                notes.append(
                    ConsistencyNote(
                        field=f"Film_Cda[{key}]",
                        severity="mismatch",
                        yaml_value=repr(value),
                        dataclass_value=f"{dc[0]} {dc[1]}",
                        note="Film CdA differs.",
                    )
                )
            yaml_note = hardware.comments.get(str(key))
            dc_note = parsed.film_comments.get(str(key))
            if yaml_note and dc_note and yaml_note.cd is not None and dc_note.cd is not None:
                if yaml_note.cd != dc_note.cd:
                    notes.append(
                        ConsistencyNote(
                            field=f"Film_Cda[{key}] comment Cd",
                            severity="comment_mismatch",
                            yaml_value=f"{yaml_note.qualifier or ''} Cd {yaml_note.cd}".strip(),
                            dataclass_value=f"{dc_note.qualifier or ''} Cd {dc_note.cd}".strip(),
                            note="CdA numbers agree. The Cd written in the comments does not. CdA is the stored hardware value. The comment Cd is not a separate measurement in the file.",
                        )
                    )
    for key, note in hardware.comments.items():
        if note.comment and "methane" in note.comment.lower() and key.startswith("H2"):
            notes.append(
                ConsistencyNote(
                    field=key,
                    severity="comment_mismatch",
                    yaml_value=note.comment,
                    dataclass_value=parsed.comments.get(key).comment if key in parsed.comments else "",
                    note="The YAML comment on the hydrogen field says Methane. The field name is H2. The stored number is used as labeled by the field name.",
                )
            )
    return tuple(notes)


def _nan() -> float:
    return float("nan")


def _split_mdot(mdot_total: float, of_ratio: float) -> tuple[float, float]:
    """Fuel and oxidizer flows from total mdot and O/F = mdot_ox / mdot_fuel."""
    if of_ratio < 0.0:
        raise ValueError("O/F must be non-negative")
    fuel = mdot_total / (1.0 + of_ratio)
    ox = mdot_total - fuel
    return fuel, ox


def _ipa_fluid(hardware: TenkaraHardware) -> FluidProps:
    return FluidProps(
        name=str(hardware.raw.get("GG_fuel_type", "Isopropanol")),
        phase="liquid",
        rho=float(hardware.raw["IPA_rho"]),
        mu=_nan(),
        sigma=None,
        T_ref=_nan(),
        source=(
            "GG_hardware_definition.yaml IPA_rho. Dynamic viscosity and surface "
            "tension are not in the YAML and are left unset."
        ),
    )


def _lox_fluid(hardware: TenkaraHardware) -> FluidProps:
    # Torch GOx_gamma / GOx_R belong to the torch oxidizer, not to GG LOX.
    return FluidProps(
        name=str(hardware.raw.get("GG_ox_type", "LO2")),
        phase="liquid",
        rho=float(hardware.raw["LOx_rho"]),
        mu=_nan(),
        sigma=None,
        gamma=None,
        R=None,
        T_ref=_nan(),
        source=(
            "GG_hardware_definition.yaml LOx_rho. Dynamic viscosity is not in "
            "the YAML and is left unset. Torch GOx_gamma and GOx_R are not copied onto GG LOX."
        ),
    )


def _tenkara_orifice(
    name: str,
    drill_label: str | None,
    diameter_m: float | None,
    cd: float | None,
    cda: float,
    n_eq: float | None,
) -> OrificeSpec:
    label = drill_label or "drill not stated in YAML comment"
    diameter = diameter_m if diameter_m is not None else _nan()
    cd_value = cd if cd is not None else _nan()
    return OrificeSpec(
        name=name,
        drill_label=label,
        diameter_m=diameter,
        count=1,
        l_over_d=_nan(),
        cd_assumed=cd_value,
        tilt_deg=0.0,
    )


def _tenkara_extra(hardware: TenkaraHardware, *, chamber_length_m: float | None) -> dict[str, Any]:
    film = hardware.raw.get("Film_Cda", {})
    return {
        "cfd_ready": False,
        "cfd_use_label": PREDICTED,
        "count_status": (
            "Hole count is not stated in GG_hardware_definition.yaml. "
            "OrificeSpec.count is 1 so the drill diameter stays the commented drill. "
            "N_eq = CdA / (Cd * pi/4 * d_drill^2) is the algebraic equivalent count "
            "and is not an integer hardware fact."
        ),
        "ipa_n_eq": hardware.ipa_n_eq,
        "lox_n_eq": hardware.lox_n_eq,
        "ipa_cda_m2": hardware.ipa_cda_m2,
        "lox_cda_m2": hardware.lox_cda_m2,
        "ipa_area_from_cda_over_cd_m2": (
            None if hardware.ipa_cd in (None, 0) else hardware.ipa_cda_m2 / float(hardware.ipa_cd)
        ),
        "lox_area_from_cda_over_cd_m2": (
            None if hardware.lox_cd in (None, 0) else hardware.lox_cda_m2 / float(hardware.lox_cd)
        ),
        "chamber_combustion_volume_m3": hardware.raw.get("Chamber_combustion_volume"),
        "chamber_length_m": chamber_length_m,
        "cstar_eff": hardware.raw.get("Cstar_eff"),
        "cstar_eff_source": "GG_hardware_definition.yaml comment: Estimated C* efficiency",
        "film_cda_m2": dict(film) if isinstance(film, dict) else film,
        "stator_area_m2": hardware.raw.get("Stator_area"),
        "torch_GOx_gamma": hardware.raw.get("GOx_gamma"),
        "torch_GOx_R_J_kgK": hardware.raw.get("GOx_R"),
        "torch_H2_gamma": hardware.raw.get("H2_gamma"),
        "torch_H2_R_J_kgK": hardware.raw.get("H2_R"),
        "cp_IPA_l_kJ_molK": hardware.raw.get("cp_IPA_l"),
        "h_vap_IPA_kJ_mol": hardware.raw.get("h_vap_IPA"),
        "nearest_fractional_drill_lox": (
            None
            if hardware.lox_drill_diameter_m is None
            else fractional_inch_label(hardware.lox_drill_diameter_m / IN_TO_M)
        ),
        "ipa_drill_callout": (
            None
            if hardware.ipa_drill_diameter_m is None
            else format_length_in(hardware.ipa_drill_diameter_m / IN_TO_M)
        ),
        "lox_drill_callout": (
            None
            if hardware.lox_drill_diameter_m is None
            else (
                f"{hardware.lox_drill_label} "
                f"({hardware.lox_drill_diameter_m / IN_TO_M:.4f} in, "
                f"{hardware.lox_drill_diameter_m * 1e3:.3f} mm)"
            )
        ),
    }


def map_lox_ipa(
    hardware: TenkaraHardware,
    *,
    pc_pa: float | None = None,
    mdot_total_kg_s: float | None = None,
    of_ratio: float | None = None,
    chamber_id_m: float | None = None,
    chamber_length_m: float | None = None,
) -> BridgeResult:
    """Map Tenkara LOX/IPA hardware into an InjectorSpec.

    Operating numbers are used only when the caller supplies them. The YAML
    does not contain them, and they are not filled from the MR-02 defaults.
    """
    supplied = {
        "Pc": pc_pa is not None,
        "O/F": of_ratio is not None,
        "mdot": mdot_total_kg_s is not None,
        "chamber_id": chamber_id_m is not None,
        "chamber_length": chamber_length_m is not None,
    }
    missing = tuple(name for name, ok in supplied.items() if not ok)
    if mdot_total_kg_s is not None and of_ratio is not None:
        mdot_fuel, mdot_ox = _split_mdot(mdot_total_kg_s, of_ratio)
        op_source = "caller"
    else:
        mdot_fuel, mdot_ox = _nan(), _nan()
        op_source = "absent_from_tenkara_yaml"
    op = OperatingPoint(
        name="Tenkara_LOX_IPA",
        pc_pa=pc_pa if pc_pa is not None else _nan(),
        mdot_fuel_kg_s=mdot_fuel,
        mdot_ox_kg_s=mdot_ox,
        fuel=_ipa_fluid(hardware),
        ox=_lox_fluid(hardware),
        chamber_id_m=chamber_id_m if chamber_id_m is not None else _nan(),
        T_fuel_k=_nan(),
        T_ox_k=_nan(),
    )
    fuel_orf = _tenkara_orifice(
        "tenkara_ipa",
        hardware.ipa_drill_label,
        hardware.ipa_drill_diameter_m,
        hardware.ipa_cd,
        hardware.ipa_cda_m2,
        hardware.ipa_n_eq,
    )
    ox_orf = _tenkara_orifice(
        "tenkara_lox",
        hardware.lox_drill_label,
        hardware.lox_drill_diameter_m,
        hardware.lox_cd,
        hardware.lox_cda_m2,
        hardware.lox_n_eq,
    )
    extra = _tenkara_extra(hardware, chamber_length_m=chamber_length_m)
    extra["operating_point_source"] = op_source
    extra["caller_supplied_fields"] = [name for name, ok in supplied.items() if ok]
    spec = InjectorSpec(
        name="Tenkara_LOX_IPA",
        injector_type="tenkara_lox_ipa",
        operating_point=op,
        fuel_orifice=fuel_orf,
        ox_orifice=ox_orf,
        extra=extra,
    )
    notes = [
        "IPA and LOX densities, CdA, and the comment Cd and drill are copied from GG_hardware_definition.yaml.",
        "Pc, O/F, mdot, chamber ID, and chamber length are not keys in that YAML.",
        "L/d is not in the YAML. OrificeSpec.l_over_d is unset.",
        "Viscosity and surface tension are not in the YAML. FluidProps.mu is unset. The spec is not CFD-ready.",
    ]
    if op_source == "caller":
        notes.append(
            "Pc, mdot, and O/F on this spec were supplied by the caller. They are not Tenkara YAML fields."
        )
    predictions = (
        f"{PREDICTED}: a CFD run of this LOX/IPA spec would be unvalidated. "
        "Viscosity, L/d, hole count, and the operating point are not a measured CFD case.",
    )
    differences = _differences_vs_mr02(hardware)
    return BridgeResult(
        mode="tenkara_lox_ipa",
        spec=spec,
        differences=differences,
        missing_yaml_fields=missing,
        predictions=predictions,
        sources=(
            str(TENKARA_HARDWARE_YAML),
            str(TENKARA_DATACLASS_PY),
            "schema.py mr02_diesel_props / mr02_gox_props / load_mr02_spec",
        ),
        notes=tuple(notes),
        operating_point_source=op_source,
        hardware_sha256=hardware.sha256,
    )


def _fmt(value: Any) -> str:
    if isinstance(value, float):
        if math.isnan(value):
            return "unset"
        return f"{value:.6g}"
    return str(value)


def _differences_vs_mr02(hardware: TenkaraHardware) -> tuple[FieldDifference, ...]:
    diesel = mr02_diesel_props()
    gox = mr02_gox_props(pc_pa=MR02_GG_PC_BAR * BAR_TO_PA)
    element = load_mr02_spec(pc_bar=MR02_GG_PC_BAR)
    element_of = element.operating_point.of_ratio
    element_mdot = element.operating_point.mdot_total_kg_s
    fuel_drill = hardware.ipa_drill_label or "unset"
    ox_drill = hardware.lox_drill_label or "unset"
    ipa_call = (
        format_length_in(hardware.ipa_drill_diameter_m / IN_TO_M)
        if hardware.ipa_drill_diameter_m is not None
        else fuel_drill
    )
    n_ipa = "unset" if hardware.ipa_n_eq is None else f"{hardware.ipa_n_eq:.4f}"
    n_lox = "unset" if hardware.lox_n_eq is None else f"{hardware.lox_n_eq:.4f}"
    if hardware.lox_drill_diameter_m is None:
        lox_call = ox_drill
    else:
        lox_call = (
            f"{ox_drill} ({hardware.lox_drill_diameter_m / IN_TO_M:.4f} in, "
            f"{hardware.lox_drill_diameter_m * 1e3:.3f} mm); nearest fraction "
            f"{fractional_inch_label(hardware.lox_drill_diameter_m / IN_TO_M)}"
        )
    rows = [
        FieldDifference(
            "fuel_name",
            str(hardware.raw.get("GG_fuel_type")),
            diesel.name,
            "Tenkara GG fuel is isopropanol. MR-02 fuel is No. 2 diesel.",
        ),
        FieldDifference(
            "fuel_density",
            f"{hardware.raw.get('IPA_rho')} kg/m^3",
            f"{diesel.rho} kg/m^3",
            "Densities are the values stored on each source. IPA_rho is the YAML number. Diesel rho is schema.mr02_diesel_props.",
        ),
        FieldDifference(
            "ox_name",
            str(hardware.raw.get("GG_ox_type")),
            gox.name,
            "Tenkara GG oxidizer is LO2. MR-02 oxidizer is gaseous oxygen.",
        ),
        FieldDifference(
            "ox_phase",
            "liquid",
            gox.phase,
            "LOX is stored as a liquid density. MR-02 GOX is an ideal gas at the stated Pc and T_ox.",
        ),
        FieldDifference(
            "ox_density",
            f"{hardware.raw.get('LOx_rho')} kg/m^3",
            f"{gox.rho:.6g} kg/m^3 at {MR02_GG_PC_BAR:g} bar, T = {gox.T_ref:g} K",
            "LOX density is the YAML number. GOX density is pc/(R T) from schema.mr02_gox_props.",
        ),
        FieldDifference(
            "fuel_drill",
            f"{ipa_call}, comment Cd {hardware.ipa_cd}, CdA {hardware.ipa_cda_m2:.6g} m^2, N_eq {n_ipa}",
            (
                f"{element.fuel_orifice.drill_label} "
                f"({element.fuel_orifice.diameter_m * 1e3:.3f} mm), "
                f"count {element.fuel_orifice.count}, L/d {element.fuel_orifice.l_over_d:g}, "
                f"Cd {element.fuel_orifice.cd_assumed}"
            ),
            "Tenkara IPA drill and Cd are the YAML comment. N_eq is algebraic and is not a stated hole count. MR-02 diesel holes are the schema orifice.",
        ),
        FieldDifference(
            "ox_drill",
            f"{lox_call}, comment Cd {hardware.lox_cd}, CdA {hardware.lox_cda_m2:.6g} m^2, N_eq {n_lox}",
            (
                f"{element.ox_orifice.drill_label} "
                f"({element.ox_orifice.diameter_m * 1e3:.3f} mm), "
                f"count {element.ox_orifice.count}, L/d {element.ox_orifice.l_over_d:g}, "
                f"Cd {element.ox_orifice.cd_assumed}"
                if element.ox_orifice is not None
                else "unset"
            ),
            "Tenkara LOX drill is the YAML comment (#68 is a number drill, Machinery's Handbook diameter 0.0310 in). MR-02 GOX holes are the schema orifice.",
        ),
        FieldDifference(
            "chamber_id",
            "not in GG_hardware_definition.yaml",
            f"{MR02_CHAMBER_ID_IN:g} in ({format_length_in(MR02_CHAMBER_ID_IN)})",
            "MR-02 chamber ID is the schema default, 1.25 in.",
        ),
        FieldDifference(
            "chamber_length",
            "not in GG_hardware_definition.yaml",
            "not in schema.OperatingPoint",
            f"Tenkara stores Chamber_combustion_volume = {hardware.raw.get('Chamber_combustion_volume')} m^3. Length is not recovered from volume, because the YAML does not give a cross-section.",
        ),
        FieldDifference(
            "Pc",
            "not in GG_hardware_definition.yaml",
            f"{MR02_GG_PC_BAR:g} bar",
            "MR-02 chamber pressure used by the CFD cases and by this override.",
        ),
        FieldDifference(
            "mdot_total",
            "not in GG_hardware_definition.yaml",
            (
                f"GG default {MR02_GG_MDOT_KG_S:g} kg/s. "
                f"schema.load_mr02_spec is {element_mdot:.4g} kg/s "
                f"({element.operating_point.mdot_fuel_kg_s:g} fuel + {element.operating_point.mdot_ox_kg_s:g} ox) "
                f"through {element.fuel_orifice.count} diesel holes and "
                f"{element.ox_orifice.count if element.ox_orifice else 0} GOX holes."
            ),
            (
                f"Scale check only: {MR02_GG_MDOT_KG_S:g} / {element_mdot:.4g} = "
                f"{MR02_GG_MDOT_KG_S / element_mdot:.4g}. "
                "That ratio is arithmetic. Neither file states it as an element count."
            ),
        ),
        FieldDifference(
            "of_ratio",
            "not in GG_hardware_definition.yaml",
            (
                f"stated GG O/F {MR02_GG_OF:g}. "
                f"schema element O/F {element.operating_point.mdot_ox_kg_s:g}/"
                f"{element.operating_point.mdot_fuel_kg_s:g} = {element_of:.6g}"
            ),
            "The stated GG O/F and the schema element O/F are different numbers. Both are reported.",
        ),
        FieldDifference(
            "cstar_eff",
            f"{hardware.raw.get('Cstar_eff')} (YAML comment: Estimated)",
            "not applied to the MR-02 diesel/GOX spec",
            (
                f"{PREDICTED}: treating Tenkara Cstar_eff as a diesel/GOX combustion efficiency "
                "would be an unvalidated prediction. The override does not copy it onto the spec."
            ),
            predicted=True,
        ),
        FieldDifference(
            "film_cooling",
            f"Film_Cda has {len(hardware.raw.get('Film_Cda', {}))} inserts",
            "MR-02 CFD spec has no film-cooling CdA",
            "Film CdA stays on the Tenkara hardware record.",
        ),
        FieldDifference(
            "temperature",
            "fuel and oxidizer temperatures are not in the YAML",
            f"schema T_fuel {element.operating_point.T_fuel_k:g} K, T_ox {element.operating_point.T_ox_k:g} K",
            "MR-02 temperatures are the schema defaults (T_ox comment: 91.3 F design supply).",
        ),
    ]
    return tuple(rows)


def map_mr02_diesel_gox(
    hardware: TenkaraHardware,
    *,
    mdot_total_kg_s: float = MR02_GG_MDOT_KG_S,
    of_ratio: float = MR02_GG_OF,
    pc_bar: float = MR02_GG_PC_BAR,
    chamber_id_in: float = MR02_CHAMBER_ID_IN,
) -> BridgeResult:
    """MR-02 diesel/GOX override at the stated GG defaults.

    Orifice diameters, counts, and L/d come from ``schema.load_mr02_spec``.
    The operating point carries the GG total flow. Those are different scopes.
    Existing CFD cases were run at the schema element flow, not at 0.40 kg/s
    through one 4-hole diesel set. See ``element_spec_matching_existing_cases``.
    """
    element = load_mr02_spec(pc_bar=pc_bar)
    mdot_fuel, mdot_ox = _split_mdot(mdot_total_kg_s, of_ratio)
    op = OperatingPoint(
        name="MR-02_diesel_GOX_GG",
        pc_pa=pc_bar * BAR_TO_PA,
        mdot_fuel_kg_s=mdot_fuel,
        mdot_ox_kg_s=mdot_ox,
        fuel=element.operating_point.fuel,
        ox=mr02_gox_props(pc_pa=pc_bar * BAR_TO_PA, T_k=element.operating_point.T_ox_k),
        chamber_id_m=chamber_id_in * IN_TO_M,
        T_fuel_k=element.operating_point.T_fuel_k,
        T_ox_k=element.operating_point.T_ox_k,
    )
    extra = dict(element.extra)
    extra.update(
        {
            "flow_scope": "gas_generator_total",
            "orifice_scope": "schema.load_mr02_spec",
            "gg_mdot_total_specified_kg_s": mdot_total_kg_s,
            "gg_of_ratio_specified": of_ratio,
            "gg_pc_bar_specified": pc_bar,
            "chamber_id_in_specified": chamber_id_in,
            "chamber_id_callout": format_length_in(chamber_id_in),
            "schema_element_mdot_fuel_kg_s": element.operating_point.mdot_fuel_kg_s,
            "schema_element_mdot_ox_kg_s": element.operating_point.mdot_ox_kg_s,
            "schema_element_of_ratio": element.operating_point.of_ratio,
            "schema_element_mdot_total_kg_s": element.operating_point.mdot_total_kg_s,
            "cfd_use_label": PREDICTED,
            "tenkara_cstar_eff_not_applied": hardware.raw.get("Cstar_eff"),
            "fuel_hole_callout": format_length_in(element.fuel_orifice.diameter_m / IN_TO_M),
            "ox_hole_callout": (
                format_length_in(element.ox_orifice.diameter_m / IN_TO_M)
                if element.ox_orifice is not None
                else None
            ),
        }
    )
    spec = InjectorSpec(
        name="MR-02_diesel_GOX_override",
        injector_type=element.injector_type,
        operating_point=op,
        fuel_orifice=element.fuel_orifice,
        ox_orifice=element.ox_orifice,
        extra=extra,
    )
    predictions = (
        (
            f"{PREDICTED}: CFD that uses this mapped diesel/GOX point is an unvalidated "
            "prediction. The GG flow, O/F, Pc, and chamber ID are stated defaults, not Tenkara YAML fields."
        ),
        (
            f"{PREDICTED}: Tenkara Cstar_eff = {hardware.raw.get('Cstar_eff')} is an estimated "
            "LOX/IPA value from the YAML comment. It is not a diesel/GOX measurement and is not copied onto this spec."
        ),
    )
    notes = (
        "Orifice geometry is schema.load_mr02_spec. Operating point is the stated GG total.",
        (
            f"schema element total is {element.operating_point.mdot_total_kg_s:.4g} kg/s at O/F "
            f"{element.operating_point.of_ratio:.6g}. GG total is {mdot_total_kg_s:g} kg/s at O/F {of_ratio:g}."
        ),
        "Do not run the existing single-element meshes at the GG total without splitting the flow.",
    )
    return BridgeResult(
        mode="mr02_diesel_gox",
        spec=spec,
        differences=_differences_vs_mr02(hardware),
        missing_yaml_fields=_MISSING_OP_FIELDS,
        predictions=predictions,
        sources=(
            str(TENKARA_HARDWARE_YAML),
            "schema.load_mr02_spec",
            "schema.mr02_diesel_props",
            "schema.mr02_gox_props",
            "stated MR-02 defaults: 0.40 kg/s, O/F 0.28, Pc 5 bar, 1.25 in ID",
        ),
        notes=notes,
        operating_point_source="mr02_stated_defaults",
        hardware_sha256=hardware.sha256,
    )


def element_spec_matching_existing_cases(pc_bar: float = MR02_GG_PC_BAR) -> InjectorSpec:
    """The injector point the current CFD cases use (schema element flow)."""
    return load_mr02_spec(pc_bar=pc_bar)


def split_gg_to_copies(spec: InjectorSpec, n_copies: int) -> InjectorSpec:
    """Divide fuel and oxidizer flow by ``n_copies``. The caller chooses n.

    Orifice geometry is unchanged. ``n_copies`` is not read from Tenkara or
    from the schema.
    """
    if n_copies < 1:
        raise ValueError("n_copies must be >= 1")
    op = spec.operating_point
    scaled = OperatingPoint(
        name=f"{op.name}_x{n_copies}",
        pc_pa=op.pc_pa,
        mdot_fuel_kg_s=op.mdot_fuel_kg_s / n_copies,
        mdot_ox_kg_s=op.mdot_ox_kg_s / n_copies,
        fuel=op.fuel,
        ox=op.ox,
        chamber_id_m=op.chamber_id_m,
        T_fuel_k=op.T_fuel_k,
        T_ox_k=op.T_ox_k,
    )
    extra = dict(spec.extra)
    extra["flow_scope"] = f"gg_total_divided_by_{n_copies}"
    extra["n_copies"] = n_copies
    return InjectorSpec(
        name=f"{spec.name}_x{n_copies}",
        injector_type=spec.injector_type,
        operating_point=scaled,
        fuel_orifice=spec.fuel_orifice,
        ox_orifice=spec.ox_orifice,
        extra=extra,
    )


def _fluid_from_dict(data: Mapping[str, Any]) -> FluidProps:
    names = {item.name for item in fields(FluidProps)}
    return FluidProps(**{key: data[key] for key in names if key in data})


def _orifice_from_dict(data: Mapping[str, Any]) -> OrificeSpec:
    names = {item.name for item in fields(OrificeSpec)}
    return OrificeSpec(**{key: data[key] for key in names if key in data})


def _operating_point_from_dict(data: Mapping[str, Any]) -> OperatingPoint:
    payload = dict(data)
    payload["fuel"] = _fluid_from_dict(payload["fuel"])
    payload["ox"] = _fluid_from_dict(payload["ox"])
    names = {item.name for item in fields(OperatingPoint)}
    return OperatingPoint(**{key: payload[key] for key in names if key in payload})


def injector_spec_from_dict(data: Mapping[str, Any]) -> InjectorSpec:
    """Rebuild an InjectorSpec saved by ``export_spec_yaml``."""
    payload = dict(data)
    payload["operating_point"] = _operating_point_from_dict(payload["operating_point"])
    payload["fuel_orifice"] = _orifice_from_dict(payload["fuel_orifice"])
    if payload.get("ox_orifice") is not None:
        payload["ox_orifice"] = _orifice_from_dict(payload["ox_orifice"])
    if payload.get("extra") is None:
        payload["extra"] = {}
    names = {item.name for item in fields(InjectorSpec)}
    return InjectorSpec(**{key: payload[key] for key in names if key in payload})


def export_spec_yaml(spec: InjectorSpec, path: str | Path) -> Path:
    """Write an InjectorSpec YAML that ``import_spec_yaml`` can load."""
    target = assert_outside_tenkara(path)
    spec.save_yaml(target)
    return target


def import_spec_yaml(path: str | Path) -> InjectorSpec:
    """Load an InjectorSpec YAML written by ``export_spec_yaml`` or ``save_yaml``."""
    loaded = yaml.safe_load(_read_text(Path(path)))
    if not isinstance(loaded, dict) or "operating_point" not in loaded:
        raise ValueError(f"{path} is not an InjectorSpec YAML")
    return injector_spec_from_dict(loaded)


def export_bridge_yaml(result: BridgeResult, path: str | Path) -> Path:
    """Write the mapped spec, differences, and PREDICTED labels."""
    target = assert_outside_tenkara(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(yaml.safe_dump(result.to_dict(), sort_keys=False))
    return target


def import_bridge_yaml(path: str | Path) -> BridgeResult:
    """Load a bundle written by ``export_bridge_yaml``."""
    loaded = yaml.safe_load(_read_text(Path(path)))
    if not isinstance(loaded, dict) or "spec" not in loaded:
        raise ValueError(f"{path} is not a bridge bundle")
    differences = tuple(FieldDifference(**item) for item in loaded.get("differences", []))
    return BridgeResult(
        mode=str(loaded["mode"]),
        spec=injector_spec_from_dict(loaded["spec"]),
        differences=differences,
        missing_yaml_fields=tuple(loaded.get("missing_yaml_fields", ())),
        predictions=tuple(loaded.get("predictions", ())),
        sources=tuple(loaded.get("sources", ())),
        notes=tuple(loaded.get("notes", ())),
        operating_point_source=str(loaded.get("operating_point_source", "")),
        hardware_sha256=str(loaded.get("hardware_sha256", "")),
    )
