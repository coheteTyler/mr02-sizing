"""Splash-Plate Injector CFD Geometry & Case Generator.

Tier 1: Axisymmetric 5-deg wedge steady RANS (simpleFoam, kOmegaSST) of a circular
liquid jet exiting an orifice (L/d) and impinging normally onto a flat splash plate
at standoff H/d, forming a radial wall jet.
Tier 2: 3D VOF scaffold (interFoam) ready for Milestone 2.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any

from ..openfoam import foam_header, write_case_files
from ..schema import FluidProps

WEDGE_ANGLE_DEG = 5.0


def build_splash_plate_case(
    case_dir: Path,
    jet_diameter_m: float,
    l_over_d: float = 4.0,
    standoff_over_d: float = 2.0,
    plate_diameter_over_d: float = 8.0,
    mdot_kg_s: float = 0.0195,
    fluid: FluidProps | None = None,
    max_iter: int = 1200,
) -> dict[str, Any]:
    """Generate an axisymmetric single-phase splash-plate impingement case (simpleFoam)."""
    if fluid is None:
        from ..schema import mr02_diesel_props
        fluid = mr02_diesel_props()

    d = jet_diameter_m
    r_o = 0.5 * d
    L = l_over_d * d
    H = standoff_over_d * d
    R_p = 0.5 * plate_diameter_over_d * d
    area_o = math.pi * r_o ** 2
    u_bulk = mdot_kg_s / (fluid.rho * area_o)
    re_d = u_bulk * d / fluid.nu

    half_rad = math.radians(0.5 * WEDGE_ANGLE_DEG)
    cos_a, sin_a = math.cos(half_rad), math.sin(half_rad)

    def va(x: float) -> str:
        return f"({x:.9e} 0 0)"

    def vp(x: float, r: float) -> str:
        return f"({x:.9e} {r * cos_a:.9e} {r * sin_a:.9e})"

    def vn(x: float, r: float) -> str:
        return f"({x:.9e} {r * cos_a:.9e} {-r * sin_a:.9e})"

    # 3 blocks:
    #   Block 0: orifice bore x=[-L, 0], y=[0, r_o]
    #   Block 1: impingement core x=[0, H], y=[0, r_o]
    #   Block 2: radial wall-jet x=[0, H], y=[r_o, R_p]
    verts = [
        va(-L), va(0.0), va(H),            # 0, 1, 2
        vn(-L, r_o), vn(0.0, r_o), vn(H, r_o),  # 3, 4, 5
        vp(-L, r_o), vp(0.0, r_o), vp(H, r_o),  # 6, 7, 8
        vn(0.0, R_p), vn(H, R_p),          # 9, 10
        vp(0.0, R_p), vp(H, R_p),          # 11, 12
    ]
    v_str = "\n".join(f"    {v} // {i}" for i, v in enumerate(verts))

    bm = (
        foam_header("dictionary", "blockMeshDict", "system")
        + "scale 1;\n\n"
        + f"vertices\n(\n{v_str}\n);\n\n"
        + "blocks\n(\n"
        + "    hex (0 1 4 3 0 1 7 6) (32 20 1) simpleGrading (1 0.3 1)\n"
        + "    hex (1 2 5 4 1 2 8 7) (32 20 1) simpleGrading (0.3 0.3 1)\n"
        + "    hex (4 5 10 9 7 8 12 11) (32 48 1) simpleGrading (0.3 3.0 1)\n"
        + ");\n\n"
        + "edges ();\n\n"
        + "boundary\n(\n"
        + "    inlet       { type patch; faces ((0 3 6 0)); }\n"
        + "    outlet      { type patch; faces ((9 10 12 11)); }\n"
        + "    splashPlate { type wall;  faces ((2 8 5 2) (5 8 12 10)); }\n"
        + "    walls       { type wall;  faces ((3 4 7 6) (4 9 11 7)); }\n"
        + "    axis        { type empty; faces (); }\n"
        + "    front       { type wedge; faces ((0 1 7 6) (1 2 8 7) (7 8 12 11)); }\n"
        + "    back        { type wedge; faces ((0 3 4 1) (1 4 5 2) (4 9 10 5)); }\n"
        + ");\n\nmergePatchPairs ();\n"
    )

    k_in = 1.5 * (0.05 * u_bulk) ** 2
    omega_in = math.sqrt(k_in) / (0.09 ** 0.25 * 0.07 * d)
    nut_in = k_in / max(omega_in, 1e-6)

    files: dict[str, str] = {"system/blockMeshDict": bm}
    files["0/U"] = (
        foam_header("volVectorField", "U", "0")
        + "dimensions [0 1 -1 0 0 0 0];\n"
        + f"internalField uniform ({u_bulk:.6e} 0 0);\n"
        + "boundaryField {\n"
        + f"    inlet       {{ type fixedValue; value uniform ({u_bulk:.6e} 0 0); }}\n"
        + "    outlet      { type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }\n"
        + "    splashPlate { type noSlip; }\n"
        + "    walls       { type noSlip; }\n"
        + "    axis        { type empty; }\n"
        + "    front       { type wedge; }\n"
        + "    back        { type wedge; }\n"
        + "}\n"
    )
    files["0/p"] = (
        foam_header("volScalarField", "p", "0")
        + "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\n"
        + "boundaryField {\n"
        + "    inlet       { type zeroGradient; }\n"
        + "    outlet      { type fixedValue; value uniform 0; }\n"
        + "    splashPlate { type zeroGradient; }\n"
        + "    walls       { type zeroGradient; }\n"
        + "    axis        { type empty; }\n"
        + "    front       { type wedge; }\n"
        + "    back        { type wedge; }\n"
        + "}\n"
    )
    files["0/k"] = (
        foam_header("volScalarField", "k", "0")
        + f"dimensions [0 2 -2 0 0 0 0];\ninternalField uniform {k_in:.6e};\n"
        + "boundaryField {\n"
        + f"    inlet       {{ type fixedValue; value uniform {k_in:.6e}; }}\n"
        + f"    outlet      {{ type inletOutlet; inletValue uniform {k_in:.6e}; value uniform {k_in:.6e}; }}\n"
        + f"    splashPlate {{ type kqRWallFunction; value uniform {k_in:.6e}; }}\n"
        + f"    walls       {{ type kqRWallFunction; value uniform {k_in:.6e}; }}\n"
        + "    axis        { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    files["0/omega"] = (
        foam_header("volScalarField", "omega", "0")
        + f"dimensions [0 0 -1 0 0 0 0];\ninternalField uniform {omega_in:.6e};\n"
        + "boundaryField {\n"
        + f"    inlet       {{ type fixedValue; value uniform {omega_in:.6e}; }}\n"
        + f"    outlet      {{ type inletOutlet; inletValue uniform {omega_in:.6e}; value uniform {omega_in:.6e}; }}\n"
        + f"    splashPlate {{ type omegaWallFunction; value uniform {omega_in:.6e}; }}\n"
        + f"    walls       {{ type omegaWallFunction; value uniform {omega_in:.6e}; }}\n"
        + "    axis        { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    files["0/nut"] = (
        foam_header("volScalarField", "nut", "0")
        + f"dimensions [0 2 -1 0 0 0 0];\ninternalField uniform {nut_in:.6e};\n"
        + "boundaryField {\n"
        + f"    inlet       {{ type calculated; value uniform {nut_in:.6e}; }}\n"
        + f"    outlet      {{ type calculated; value uniform {nut_in:.6e}; }}\n"
        + "    splashPlate { type nutkWallFunction; value uniform 0; }\n"
        + "    walls       { type nutkWallFunction; value uniform 0; }\n"
        + "    axis        { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    files["constant/transportProperties"] = (
        foam_header("dictionary", "transportProperties", "constant")
        + f"transportModel Newtonian;\nnu [0 2 -1 0 0 0 0] {fluid.nu:.6e};\n"
    )
    files["constant/turbulenceProperties"] = (
        foam_header("dictionary", "turbulenceProperties", "constant")
        + "simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }\n"
    )
    files["system/controlDict"] = (
        foam_header("dictionary", "controlDict", "system")
        + f"application simpleFoam;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime {max_iter};\n"
        + f"deltaT 1;\nwriteControl timeStep;\nwriteInterval {max_iter};\npurgeWrite 2;\n"
        + "writeFormat ascii;\nwritePrecision 8;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 6;\n"
    )
    files["system/fvSchemes"] = (
        foam_header("dictionary", "fvSchemes", "system")
        + "ddtSchemes { default steadyState; }\n"
        + "gradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; }\n"
        + "divSchemes {\n"
        + "    default none;\n"
        + "    div(phi,U) bounded Gauss linearUpwindV grad(U);\n"
        + "    div(phi,k) bounded Gauss limitedLinear 1;\n"
        + "    div(phi,omega) bounded Gauss limitedLinear 1;\n"
        + "    div((nuEff*dev2(T(grad(U))))) Gauss linear;\n"
        + "}\n"
        + "laplacianSchemes { default Gauss linear corrected; }\n"
        + "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n"
        + "wallDist { method meshWave; }\n"
    )
    files["system/fvSolution"] = (
        foam_header("dictionary", "fvSolution", "system")
        + "solvers {\n"
        + "    p { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.05; }\n"
        + '    "(U|k|omega)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-7; relTol 0.1; }\n'
        + "}\nSIMPLE {\n"
        + "    nNonOrthogonalCorrectors 0; consistent yes;\n"
        + '    residualControl { p 1e-5; U 1e-5; "(k|omega)" 1e-5; }\n'
        + "}\nrelaxationFactors { fields { p 0.3; } equations { U 0.6; k 0.6; omega 0.6; } }\n"
    )

    write_case_files(case_dir, files, solver="simpleFoam")
    return {
        "case_dir": str(case_dir),
        "jet_diameter_m": d,
        "l_over_d": l_over_d,
        "standoff_over_d": standoff_over_d,
        "plate_diameter_over_d": plate_diameter_over_d,
        "mdot_kg_s": mdot_kg_s,
        "u_bulk": u_bulk,
        "re_d": re_d,
        "rho": fluid.rho,
        "wedge_fraction": WEDGE_ANGLE_DEG / 360.0,
    }
