"""Pintle Injector CFD Geometry & Case Generator (Tier 1 & Tier 2).

Generates parameterized axisymmetric 5-deg wedge OpenFOAM cases for a central-pintle
injector (radial annular fuel slot + outer axial GOX annulus) with portable WSL
Allrun/Allclean scripts.

Prior-art metrics (labeled PREDICTED):
- Total Momentum Ratio: TMR = (mdot_r * v_r) / (mdot_a * v_a)
- Local Momentum Ratio: LMR = TMR / BF  (BF = blockage factor in (0, 1])
- Spray half-angle (Cheng et al. 2017 / Sakaki et al. 2017):
  cos(alpha) = 1 / (1 + TMR)  =>  alpha = arccos(1 / (1 + TMR)).
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..openfoam import foam_header, write_case_files
from ..schema import FluidProps, IN_TO_M, mr02_diesel_props, mr02_gox_props

WEDGE_ANGLE_DEG = 5.0


@dataclass(frozen=True)
class PintleSpec:
    """Parameterized pintle injector geometry and flow."""
    name: str = "mr02_pintle_default"
    pintle_od_m: float = (1.0 / 4.0) * IN_TO_M
    slot_height_m: float = (1.0 / 64.0) * IN_TO_M
    gox_annulus_gap_m: float = (1.0 / 16.0) * IN_TO_M
    skip_distance_m: float = (1.0 / 8.0) * IN_TO_M
    tip_length_m: float = (1.0 / 16.0) * IN_TO_M
    blockage_factor: float = 1.0
    chamber_radius_m: float = 0.625 * IN_TO_M
    chamber_length_m: float = 1.5 * IN_TO_M
    mdot_fuel_kg_s: float = 0.312
    mdot_ox_kg_s: float = 0.088
    pc_pa: float = 5.0e5


def pintle_metrics(
    spec: PintleSpec,
    fuel: FluidProps | None = None,
    ox: FluidProps | None = None,
) -> dict[str, Any]:
    """Compute TMR, LMR, and analytical spray half-angle (PREDICTED)."""
    if not (0.0 < spec.blockage_factor <= 1.0):
        raise ValueError("blockage_factor must lie in (0, 1].")
    f = fuel or mr02_diesel_props()
    o = ox or mr02_gox_props(spec.pc_pa)
    r_p = 0.5 * spec.pintle_od_m
    r_ox = r_p + spec.gox_annulus_gap_m
    a_slot = math.pi * spec.pintle_od_m * spec.slot_height_m * spec.blockage_factor
    a_ann = math.pi * (r_ox ** 2 - r_p ** 2)
    v_r = spec.mdot_fuel_kg_s / (f.rho * a_slot)
    v_a = spec.mdot_ox_kg_s / (o.rho * a_ann)
    tmr = (spec.mdot_fuel_kg_s * v_r) / (spec.mdot_ox_kg_s * v_a)
    lmr = tmr / spec.blockage_factor
    spray_half_angle_deg = math.degrees(math.acos(1.0 / (1.0 + tmr)))
    return {
        "status": "PREDICTED",
        "pintle_od_callout": f"{spec.pintle_od_m / IN_TO_M:.4f} in ({spec.pintle_od_m * 1e3:.3f} mm)",
        "slot_height_callout": f"{spec.slot_height_m / IN_TO_M:.4f} in ({spec.slot_height_m * 1e3:.3f} mm)",
        "gox_annulus_callout": f"{spec.gox_annulus_gap_m / IN_TO_M:.4f} in ({spec.gox_annulus_gap_m * 1e3:.3f} mm)",
        "v_radial_m_s": v_r,
        "v_axial_m_s": v_a,
        "TMR": tmr,
        "LMR": lmr,
        "blockage_factor": spec.blockage_factor,
        "spray_half_angle_deg": spray_half_angle_deg,
        "formula": "cos(alpha) = 1 / (1 + TMR)",
        "citation": "Cheng et al. (2017) / Sakaki et al. (2017), pintle momentum balance",
    }


def build_pintle_case(
    case_dir: Path | str,
    spec: PintleSpec | None = None,
    *,
    tier: int = 1,
    compressible: bool = False,
    fuel: FluidProps | None = None,
    ox: FluidProps | None = None,
    n_procs: int = 1,
) -> dict[str, Any]:
    """Generate an axisymmetric 5-deg wedge OpenFOAM case for a pintle injector."""
    s = spec or PintleSpec()
    f = fuel or mr02_diesel_props()
    o = ox or mr02_gox_props(s.pc_pa)
    metrics = pintle_metrics(s, f, o)

    r_p = 0.5 * s.pintle_od_m
    r_ox = r_p + s.gox_annulus_gap_m
    r_ch = max(s.chamber_radius_m, r_ox + 2.0 * s.gox_annulus_gap_m)
    L_ann = 4.0 * s.gox_annulus_gap_m
    x0, x1 = -L_ann, 0.0
    x2 = s.skip_distance_m
    x3 = x2 + s.slot_height_m
    x4 = x3 + s.tip_length_m
    x5 = max(s.chamber_length_m, x4 + 4.0 * r_p)
    xs = [x0, x1, x2, x3, x4, x5]
    rs = [0.0, r_p, r_ox, r_ch]

    half_rad = math.radians(0.5 * WEDGE_ANGLE_DEG)
    cos_a, sin_a = math.cos(half_rad), math.sin(half_rad)

    verts: list[str] = []
    idx_a: dict[int, int] = {}
    idx_n: dict[tuple[int, int], int] = {}
    idx_p: dict[tuple[int, int], int] = {}
    for ix, x in enumerate(xs):
        idx_a[ix] = len(verts)
        verts.append(f"({x:.9e} 0 0)")
        for ir in range(1, len(rs)):
            r = rs[ir]
            idx_n[(ix, ir)] = len(verts)
            verts.append(f"({x:.9e} {r * cos_a:.9e} {-r * sin_a:.9e})")
            idx_p[(ix, ir)] = len(verts)
            verts.append(f"({x:.9e} {r * cos_a:.9e} {r * sin_a:.9e})")

    blocks: list[str] = []
    front_faces: list[str] = []
    back_faces: list[str] = []
    wall_faces: list[str] = []

    def add_blk(ix0: int, ix1: int, ir0: int, ir1: int, nx: int, nr: int) -> None:
        if ir0 == 0:
            v0, v1, v4, v5 = idx_a[ix0], idx_a[ix1], idx_a[ix0], idx_a[ix1]
            front_faces.append(f"({idx_a[ix0]} {idx_a[ix1]} {idx_p[(ix1, ir1)]} {idx_p[(ix0, ir1)]})")
            back_faces.append(f"({idx_a[ix0]} {idx_n[(ix0, ir1)]} {idx_n[(ix1, ir1)]} {idx_a[ix1]})")
        else:
            v0, v1 = idx_n[(ix0, ir0)], idx_n[(ix1, ir0)]
            v4, v5 = idx_p[(ix0, ir0)], idx_p[(ix1, ir0)]
            front_faces.append(f"({v4} {v5} {idx_p[(ix1, ir1)]} {idx_p[(ix0, ir1)]})")
            back_faces.append(f"({v0} {idx_n[(ix0, ir1)]} {idx_n[(ix1, ir1)]} {v1})")
        v2, v3 = idx_n[(ix1, ir1)], idx_n[(ix0, ir1)]
        v6, v7 = idx_p[(ix1, ir1)], idx_p[(ix0, ir1)]
        blocks.append(f"    hex ({v0} {v1} {v2} {v3} {v4} {v5} {v6} {v7}) ({nx} {nr} 1) simpleGrading (1 1 1)")

    add_blk(0, 1, 1, 2, 12, 10)
    wall_faces.append(f"({idx_n[(0, 1)]} {idx_p[(0, 1)]} {idx_p[(1, 1)]} {idx_n[(1, 1)]})")
    wall_faces.append(f"({idx_n[(0, 2)]} {idx_n[(1, 2)]} {idx_p[(1, 2)]} {idx_p[(0, 2)]})")

    for ix0, ix1, nx in [(1, 2, 10), (2, 3, 6), (3, 4, 8)]:
        add_blk(ix0, ix1, 1, 2, nx, 10)
        add_blk(ix0, ix1, 2, 3, nx, 14)
        wall_faces.append(f"({idx_n[(ix0, 3)]} {idx_n[(ix1, 3)]} {idx_p[(ix1, 3)]} {idx_p[(ix0, 3)]})")
    wall_faces.append(f"({idx_n[(1, 1)]} {idx_p[(1, 1)]} {idx_p[(2, 1)]} {idx_n[(2, 1)]})")
    wall_faces.append(f"({idx_n[(3, 1)]} {idx_p[(3, 1)]} {idx_p[(4, 1)]} {idx_n[(4, 1)]})")
    wall_faces.append(f"({idx_n[(1, 2)]} {idx_n[(1, 3)]} {idx_p[(1, 3)]} {idx_p[(1, 2)]})")
    wall_faces.append(f"({idx_a[4]} {idx_n[(4, 1)]} {idx_p[(4, 1)]} {idx_a[4]})")

    add_blk(4, 5, 0, 1, 24, 10)
    add_blk(4, 5, 1, 2, 24, 10)
    add_blk(4, 5, 2, 3, 24, 14)
    wall_faces.append(f"({idx_n[(4, 3)]} {idx_n[(5, 3)]} {idx_p[(5, 3)]} {idx_p[(4, 3)]})")

    s_fuel = f"({idx_n[(2, 1)]} {idx_p[(2, 1)]} {idx_p[(3, 1)]} {idx_n[(3, 1)]})"
    s_ox = f"({idx_n[(0, 1)]} {idx_n[(0, 2)]} {idx_p[(0, 2)]} {idx_p[(0, 1)]})"
    s_out = " ".join([
        f"({idx_a[5]} {idx_p[(5, 1)]} {idx_n[(5, 1)]} {idx_a[5]})",
        f"({idx_n[(5, 1)]} {idx_p[(5, 1)]} {idx_p[(5, 2)]} {idx_n[(5, 2)]})",
        f"({idx_n[(5, 2)]} {idx_p[(5, 2)]} {idx_p[(5, 3)]} {idx_n[(5, 3)]})",
    ])
    s_wall = " ".join(wall_faces)
    s_front = " ".join(front_faces)
    s_back = " ".join(back_faces)
    v_str = "\n".join(f"    {v} // {i}" for i, v in enumerate(verts))
    bm = (
        foam_header("dictionary", "blockMeshDict", "system")
        + "scale 1;\n\n"
        + f"vertices\n(\n{v_str}\n);\n\n"
        + "blocks\n(\n" + "\n".join(blocks) + "\n);\n\n"
        + "edges ();\n\n"
        + "boundary\n(\n"
        + f"    fuelInlet {{ type patch; faces ({s_fuel}); }}\n"
        + f"    oxInlet   {{ type patch; faces ({s_ox}); }}\n"
        + f"    outlet    {{ type patch; faces ({s_out}); }}\n"
        + f"    walls     {{ type wall;  faces ({s_wall}); }}\n"
        + "    axis      { type empty; faces (); }\n"
        + f"    front     {{ type wedge; faces ({s_front}); }}\n"
        + f"    back      {{ type wedge; faces ({s_back}); }}\n"
        + ");\n\nmergePatchPairs ();\n"
    )

    solver = ("compressibleInterFoam" if compressible else "interFoam") if tier == 2 else ("rhoSimpleFoam" if compressible else "simpleFoam")
    v_r, v_a = metrics["v_radial_m_s"], metrics["v_axial_m_s"]
    files: dict[str, str] = {"system/blockMeshDict": bm}
    files["0/U"] = (
        foam_header("volVectorField", "U", "0")
        + "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField {\n"
        + f"    fuelInlet {{ type fixedValue; value uniform (0 {v_r:.6e} 0); }}\n"
        + f"    oxInlet   {{ type fixedValue; value uniform ({v_a:.6e} 0 0); }}\n"
        + "    outlet    { type pressureInletOutletVelocity; value uniform (0 0 0); }\n"
        + "    walls     { type noSlip; }\n    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    p_name = "p_rgh" if tier == 2 else "p"
    p_dim = "[1 -1 -2 0 0 0 0]" if (tier == 2 or compressible) else "[0 2 -2 0 0 0 0]"
    p_val = s.pc_pa if (tier == 2 or compressible) else 0.0
    files[f"0/{p_name}"] = (
        foam_header("volScalarField", p_name, "0")
        + f"dimensions {p_dim};\ninternalField uniform {p_val:.6e};\nboundaryField {{\n"
        + "    fuelInlet { type zeroGradient; }\n    oxInlet { type zeroGradient; }\n"
        + f"    outlet    {{ type fixedValue; value uniform {p_val:.6e}; }}\n"
        + "    walls     { type zeroGradient; }\n    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    if tier == 2:
        files["0/alpha.diesel"] = (
            foam_header("volScalarField", "alpha.diesel", "0")
            + "dimensions [0 0 0 0 0 0 0];\ninternalField uniform 0;\nboundaryField {\n"
            + "    fuelInlet { type fixedValue; value uniform 1; }\n    oxInlet { type fixedValue; value uniform 0; }\n"
            + "    outlet    { type inletOutlet; inletValue uniform 0; value uniform 0; }\n"
            + "    walls     { type zeroGradient; }\n    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
        )
    files["system/controlDict"] = (
        foam_header("dictionary", "controlDict", "system")
        + f"application     {solver};\nstartFrom       startTime;\nstartTime       0;\nstopAt          endTime;\n"
        + ("endTime         0.002;\ndeltaT          1e-6;\nwriteControl    adjustableRunTime;\nwriteInterval   5e-4;\nadjustTimeStep  yes;\nmaxCo           0.5;\nmaxAlphaCo      0.5;\n" if tier == 2 else "endTime         800;\ndeltaT          1;\nwriteControl    timeStep;\nwriteInterval   400;\n")
        + "writeFormat     ascii;\nwritePrecision  8;\n"
    )
    files["system/fvSchemes"] = foam_header("dictionary", "fvSchemes", "system") + "ddtSchemes { default " + ("Euler;" if tier == 2 else "steadyState;") + " }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; div(phi,U) Gauss upwind; }\nlaplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n"
    files["system/fvSolution"] = foam_header("dictionary", "fvSolution", "system") + "solvers { p { solver GAMG; tolerance 1e-6; relTol 0.01; } p_rgh { solver GAMG; tolerance 1e-6; relTol 0.01; } U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-6; relTol 0.1; } }\n"
    write_case_files(Path(case_dir), files, solver=solver, n_procs=n_procs)
    return {"case_dir": str(case_dir), "solver": solver, "tier": tier, "metrics": metrics}