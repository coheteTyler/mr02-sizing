"""OpenFOAM ESI v1912 Adaptive Mesh Refinement (AMR) Templates for VOF Sheets.

Generates constant/dynamicMeshDict for interFoam / compressibleInterFoam refining
on the alpha.diesel liquid-gas interface (0.01 < alpha < 0.99), patches existing
case directories cleanly, and estimates cell counts for 0.40 -> 0.20 -> 0.10 mm
MR-02 diesel sheet resolution (undisturbed sheet thickness ~0.15-0.25 mm).
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .openfoam import foam_header


@dataclass(frozen=True)
class AMRConfig:
    """Parameters for OpenFOAM ESI v1912 dynamicRefineFvMesh."""
    field: str = "alpha.diesel"
    refine_interval: int = 2
    lower_refine_level: float = 0.01
    upper_refine_level: float = 0.99
    unrefine_level: float = 0.005
    n_buffer_layers: int = 2
    max_refinement: int = 2
    max_cells: int = 1_500_000
    dump_level: bool = True
    compressible: bool = False


def render_dynamic_mesh_dict(cfg: AMRConfig | None = None) -> str:
    """Render an OpenFOAM ESI v1912 constant/dynamicMeshDict for VOF AMR."""
    c = cfg or AMRConfig()
    if c.lower_refine_level <= 0.0 or c.upper_refine_level >= 1.0:
        raise ValueError("Refinement bounds must lie strictly inside (0, 1).")
    if c.lower_refine_level >= c.upper_refine_level:
        raise ValueError("lower_refine_level must be < upper_refine_level.")
    if c.max_refinement < 1:
        raise ValueError("max_refinement must be >= 1.")
    if c.max_cells < 1000:
        raise ValueError("max_cells must be >= 1000.")

    flux_entries = [
        "        (phi none)",
        "        (nHatf none)",
        "        (rhoPhi none)",
        "        (alphaPhi0.diesel none)",
        "        (ghf none)",
    ]
    if c.compressible:
        flux_entries.extend([
            "        (alphaRhoPhi.diesel none)",
            "        (alphaRhoPhi.gox none)",
            "        (phiAlpha none)",
        ])
    flux_block = "\n".join(flux_entries)
    dump_str = "true" if c.dump_level else "false"

    return (
        foam_header("dictionary", "dynamicMeshDict", "constant")
        + "dynamicFvMesh   dynamicRefineFvMesh;\n\n"
        + "dynamicRefineFvMeshCoeffs\n{\n"
        + f"    refineInterval      {c.refine_interval};\n"
        + f"    field               {c.field};\n"
        + f"    lowerRefineLevel    {c.lower_refine_level};\n"
        + f"    upperRefineLevel    {c.upper_refine_level};\n"
        + f"    unrefineLevel       {c.unrefine_level};\n"
        + f"    nBufferLayers       {c.n_buffer_layers};\n"
        + f"    maxRefinement       {c.max_refinement};\n"
        + f"    maxCells            {c.max_cells};\n"
        + "    correctFluxes\n    (\n"
        + flux_block
        + "\n    );\n"
        + f"    dumpLevel           {dump_str};\n"
        + "}\n"
    )


def patch_case_for_amr(
    case_dir: Path | str,
    cfg: AMRConfig | None = None,
    *,
    max_co: float = 0.5,
    max_alpha_co: float = 0.5,
) -> dict[str, Any]:
    """Add constant/dynamicMeshDict and update system/controlDict for VOF AMR."""
    c = cfg or AMRConfig()
    cdir = Path(case_dir)
    const_dir = cdir / "constant"
    sys_dir = cdir / "system"
    const_dir.mkdir(parents=True, exist_ok=True)
    sys_dir.mkdir(parents=True, exist_ok=True)

    dm_path = const_dir / "dynamicMeshDict"
    dm_path.write_text(render_dynamic_mesh_dict(c))

    ctrl_path = sys_dir / "controlDict"
    ctrl_updated = False
    if ctrl_path.exists():
        txt = ctrl_path.read_text()
        additions: list[str] = []
        if "adjustTimeStep" not in txt:
            additions.append("adjustTimeStep  yes;")
        if "maxCo" not in txt:
            additions.append(f"maxCo           {max_co};")
        if "maxAlphaCo" not in txt:
            additions.append(f"maxAlphaCo      {max_alpha_co};")
        if additions:
            ctrl_path.write_text(txt.rstrip() + "\n\n// AMR time-step controls\n" + "\n".join(additions) + "\n")
            ctrl_updated = True

    return {
        "dynamicMeshDict": str(dm_path),
        "controlDict_updated": ctrl_updated,
        "field": c.field,
        "max_refinement": c.max_refinement,
        "max_cells": c.max_cells,
    }


def estimate_vof_sheet_amr_cells(
    base_cells: int = 150_000,
    base_dx_mm: float = 0.40,
    sheet_area_mm2: float = 120.0,
    sheet_thickness_mm: float = 0.20,
    max_refinement: int = 2,
    n_buffer_layers: int = 2,
) -> dict[str, Any]:
    """Estimate fine cell size, cells across MR-02 diesel sheet, and total AMR cells."""
    if base_cells <= 0 or base_dx_mm <= 0.0 or max_refinement < 0:
        raise ValueError("base_cells and base_dx_mm must be positive; max_refinement >= 0.")
    levels: list[dict[str, Any]] = []
    added_cells = 0
    for lvl in range(max_refinement + 1):
        dx = base_dx_mm / (2 ** lvl)
        cells_across = sheet_thickness_mm / dx
        if lvl == 0:
            lvl_cells = base_cells
        else:
            band_thickness = sheet_thickness_mm + 2.0 * n_buffer_layers * dx
            vol_band = sheet_area_mm2 * band_thickness
            lvl_cells = int(math.ceil(vol_band / (dx ** 3)))
            added_cells += lvl_cells
        levels.append({
            "level": lvl,
            "dx_mm": round(dx, 4),
            "cells_across_sheet": round(cells_across, 2),
            "estimated_level_cells": lvl_cells,
        })
    finest_dx = base_dx_mm / (2 ** max_refinement)
    return {
        "status": "PREDICTED",
        "base_cells": base_cells,
        "base_dx_mm": base_dx_mm,
        "sheet_thickness_mm": sheet_thickness_mm,
        "finest_dx_mm": round(finest_dx, 4),
        "finest_cells_across_sheet": round(sheet_thickness_mm / finest_dx, 2),
        "estimated_total_cells": base_cells + added_cells,
        "levels": levels,
    }