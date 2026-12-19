"""Tenkara-aligned operating-point, fluid-property, and injector-geometry dataclasses.

Pulls MR-02 defaults from the verified sizing model (/workspace/mr02/work/sizing/injector/)
and follows Tenkara's Gas_Generator_DataClass.py / GG_hardware_definition.yaml naming
conventions (read-only reference; never modifies Tenkara).
"""
from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import yaml

IN_TO_M = 0.0254
BAR_TO_PA = 1e5


@dataclass(frozen=True)
class FluidProps:
    """Thermophysical properties of a propellant stream (SI units)."""
    name: str
    phase: str  # "liquid" or "gas"
    rho: float  # kg/m^3 (nominal density; for ideal gas, reference at P_ref, T_ref)
    mu: float  # Pa*s dynamic viscosity
    sigma: float | None = None  # N/m surface tension (liquids)
    gamma: float | None = None  # cp/cv (gases)
    R: float | None = None  # J/(kg*K) specific gas constant (gases)
    cp: float | None = None  # J/(kg*K) (gases)
    mol_weight: float | None = None  # g/mol (gases)
    Pr: float = 0.71  # Prandtl number (gases)
    T_ref: float = 293.15  # K
    source: str = ""

    @property
    def nu(self) -> float:
        """Kinematic viscosity m^2/s."""
        return self.mu / self.rho


@dataclass(frozen=True)
class OperatingPoint:
    """Gas-generator / injector operating point (Tenkara-compatible schema)."""
    name: str
    pc_pa: float  # chamber static pressure, Pa
    mdot_fuel_kg_s: float  # total fuel mass flow, kg/s
    mdot_ox_kg_s: float  # total oxidizer mass flow, kg/s
    fuel: FluidProps
    ox: FluidProps
    chamber_id_m: float = 1.25 * IN_TO_M
    T_fuel_k: float = 293.15
    T_ox_k: float = 306.094  # 91.3 F design supply T (downsize.py T_DESIGN)

    @property
    def mdot_total_kg_s(self) -> float:
        return self.mdot_fuel_kg_s + self.mdot_ox_kg_s

    @property
    def of_ratio(self) -> float:
        return self.mdot_ox_kg_s / self.mdot_fuel_kg_s


@dataclass(frozen=True)
class OrificeSpec:
    """Single orifice family specification with imperial drill label and SI meters."""
    name: str
    drill_label: str  # e.g. "1/16 in", "5/32 in"
    diameter_m: float  # actual drill diameter in meters
    count: int
    l_over_d: float
    cd_assumed: float = 0.738  # SP-8089 Fig 15 (0.82) * 0.9 derate
    tilt_deg: float = 0.0

    @property
    def length_m(self) -> float:
        return self.l_over_d * self.diameter_m

    @property
    def area_single_m2(self) -> float:
        return 0.25 * math.pi * self.diameter_m ** 2

    @property
    def area_total_m2(self) -> float:
        return self.count * self.area_single_m2


@dataclass(frozen=True)
class InjectorSpec:
    """Top-level injector specification supporting MR-02 doublet+GOX, splash-plate, and platelet."""
    name: str
    injector_type: str  # "mr02_doublet_gox" | "splash_plate" | "platelet"
    operating_point: OperatingPoint
    fuel_orifice: OrificeSpec
    ox_orifice: OrificeSpec | None = None
    extra: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    def save_yaml(self, path: str | Path) -> Path:
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(yaml.safe_dump(self.to_dict(), sort_keys=False))
        return p


def mr02_diesel_props() -> FluidProps:
    """No. 2 diesel properties from MR-02 DIESEL_PROPERTIES.md / options.py / breakup.py."""
    rho = 846.9
    nu = 2.8e-6  # m^2/s at 40 C mid-range (2.2e-6 to 3.2e-6 m^2/s)
    return FluidProps(
        name="Diesel_No2",
        phase="liquid",
        rho=rho,
        mu=rho * nu,
        sigma=0.0279,
        T_ref=293.15,
        source="MR-02 DIESEL_PROPERTIES.md / options.py / breakup.py",
    )


def mr02_gox_props(pc_pa: float = 5.0 * BAR_TO_PA, T_k: float = 306.094) -> FluidProps:
    """GOX properties from MR-02 orifice.py / Tenkara GG_hardware_definition.yaml."""
    gamma = 1.395
    R = 259.84
    cp = gamma * R / (gamma - 1.0)
    rho_nom = pc_pa / (R * T_k)
    return FluidProps(
        name="GOX",
        phase="gas",
        rho=rho_nom,
        mu=2.08e-5,  # O2 dynamic viscosity at ~306 K (NIST)
        gamma=gamma,
        R=R,
        cp=cp,
        mol_weight=31.9988,
        Pr=0.71,
        T_ref=T_k,
        source="MR-02 orifice.py / Tenkara GG_hardware_definition.yaml / NIST O2 mu",
    )


def load_mr02_spec(
    pc_bar: float = 5.0,
    angled_row_key: str = "A yaw only (recommended)",
    angled_rows_path: str | Path = "/workspace/mr02/work/sizing/injector/angled_rows.json",
) -> InjectorSpec:
    """Build the MR-02 InjectorSpec from verified MR-02 sizing inputs and angled_rows.json."""
    pc_pa = pc_bar * BAR_TO_PA
    diesel = mr02_diesel_props()
    gox = mr02_gox_props(pc_pa=pc_pa)
    op = OperatingPoint(
        name=f"MR-02_Pc{int(pc_bar)}bar",
        pc_pa=pc_pa,
        mdot_fuel_kg_s=0.0780,  # 4 x 0.0195 kg/s
        mdot_ox_kg_s=0.0220,  # 2 x 0.0110 kg/s
        fuel=diesel,
        ox=gox,
        chamber_id_m=1.25 * IN_TO_M,
    )
    fuel_orf = OrificeSpec(
        name="diesel_doublet",
        drill_label="1/16 in",
        diameter_m=(1.0 / 16.0) * IN_TO_M,  # 1.5875 mm
        count=4,
        l_over_d=4.0,
        cd_assumed=0.738,
    )
    ox_orf = OrificeSpec(
        name="gox_jet",
        drill_label="5/32 in",
        diameter_m=(5.0 / 32.0) * IN_TO_M,  # 3.96875 mm
        count=2,
        l_over_d=4.0,
        cd_assumed=0.738,
    )
    extra: dict[str, Any] = {"angled_row_key": angled_row_key}
    p = Path(angled_rows_path)
    if p.exists():
        rows = json.loads(p.read_text())
        if angled_row_key in rows:
            extra["angled_row"] = rows[angled_row_key]
    return InjectorSpec(
        name=f"MR-02_{angled_row_key.split()[0]}_Pc{int(pc_bar)}bar",
        injector_type="mr02_doublet_gox",
        operating_point=op,
        fuel_orifice=fuel_orf,
        ox_orifice=ox_orf,
        extra=extra,
    )
