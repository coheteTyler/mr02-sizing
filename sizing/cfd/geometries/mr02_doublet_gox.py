"""MR-02 Diesel Like-Doublet + GOX Injector CFD Geometry & Case Generators.

Tier 1: Axisymmetric 5-deg wedge internal orifice cases:
  - Incompressible (simpleFoam, kOmegaSST) for diesel 1/16 in (1.5875 mm) and Validation 1
  - Compressible (rhoPimpleFoam localEuler LTS, kOmegaSST, ideal gas O2) for GOX 5/32 in (3.96875 mm)
Tier 2: 3D single-element VOF scaffold (interFoam) ready for Milestone 2.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any

from ..openfoam import foam_header, write_case_files
from ..schema import FluidProps

WEDGE_ANGLE_DEG = 5.0


def _axisymmetric_orifice_blockmesh(
    d_m: float,
    l_over_d: float,
    rp_over_d: float = 4.0,
    lp_over_d: float = 5.0,
    rc_over_d: float = 4.0,
    lc_over_d: float = 8.0,
    n_rad_orf: int = 24,
    n_rad_outer: int = 28,
    n_ax_plenum: int = 30,
    n_ax_orf_per_d: int = 16,
    n_ax_chamber: int = 48,
) -> str:
    """5-block 5-deg axisymmetric wedge blockMeshDict for plenum -> sharp-edged orifice -> chamber."""
    r_o = 0.5 * d_m
    r_p = rp_over_d * d_m
    r_c = rc_over_d * d_m
    x0 = -lp_over_d * d_m
    x1 = 0.0
    x2 = l_over_d * d_m
    x3 = x2 + lc_over_d * d_m

    half_rad = math.radians(0.5 * WEDGE_ANGLE_DEG)
    cos_a = math.cos(half_rad)
    sin_a = math.sin(half_rad)

    def v_axis(x: float) -> str:
        return f"({x:.9e} 0 0)"

    def v_pos(x: float, r: float) -> str:
        return f"({x:.9e} {r * cos_a:.9e} {r * sin_a:.9e})"

    def v_neg(x: float, r: float) -> str:
        return f"({x:.9e} {r * cos_a:.9e} {-r * sin_a:.9e})"

    verts = [
        v_axis(x0), v_axis(x1), v_axis(x2), v_axis(x3),
        v_neg(x0, r_o), v_neg(x1, r_o), v_neg(x2, r_o), v_neg(x3, r_o),
        v_pos(x0, r_o), v_pos(x1, r_o), v_pos(x2, r_o), v_pos(x3, r_o),
        v_neg(x0, r_p), v_neg(x1, r_p),
        v_pos(x0, r_p), v_pos(x1, r_p),
        v_neg(x2, r_c), v_neg(x3, r_c),
        v_pos(x2, r_c), v_pos(x3, r_c),
    ]
    n_ax_orf = max(16, int(round(n_ax_orf_per_d * l_over_d)))
    vert_str = "\n".join(f"    {v} // {i}" for i, v in enumerate(verts))

    return (
        foam_header("dictionary", "blockMeshDict", "system")
        + "scale 1;\n\n"
        + f"vertices\n(\n{vert_str}\n);\n\n"
        + "blocks\n(\n"
        + f"    hex (0 1 5 4 0 1 9 8) ({n_ax_plenum} {n_rad_orf} 1) simpleGrading (0.2 0.25 1)\n"
        + f"    hex (4 5 13 12 8 9 15 14) ({n_ax_plenum} {n_rad_outer} 1) simpleGrading (0.2 5.0 1)\n"
        + f"    hex (1 2 6 5 1 2 10 9) ({n_ax_orf} {n_rad_orf} 1) simpleGrading (2.0 0.25 1)\n"
        + f"    hex (2 3 7 6 2 3 11 10) ({n_ax_chamber} {n_rad_orf} 1) simpleGrading (4.0 0.25 1)\n"
        + f"    hex (6 7 17 16 10 11 19 18) ({n_ax_chamber} {n_rad_outer} 1) simpleGrading (4.0 5.0 1)\n"
        + ");\n\n"
        + "edges ();\n\n"
        + "boundary\n(\n"
        + "    inlet  { type patch; faces ((0 4 8 0) (4 12 14 8)); }\n"
        + "    outlet { type patch; faces ((3 11 7 3) (7 11 19 17)); }\n"
        + "    walls  { type wall;  faces ((12 13 15 14) (5 13 15 9) (5 6 10 9) (6 16 18 10) (16 17 19 18)); }\n"
        + "    axis   { type empty; faces (); }\n"
        + "    front  { type wedge; faces ((0 1 9 8) (8 9 15 14) (1 2 10 9) (2 3 11 10) (10 11 19 18)); }\n"
        + "    back   { type wedge; faces ((0 4 5 1) (4 12 13 5) (1 5 6 2) (2 6 7 3) (6 16 17 7)); }\n"
        + ");\n\nmergePatchPairs ();\n"
    )


def build_incompressible_orifice_case(
    case_dir: Path,
    d_m: float,
    l_over_d: float,
    mdot_kg_s: float,
    fluid: FluidProps,
    rp_over_d: float = 4.0,
    max_iter: int = 1200,
) -> dict[str, Any]:
    """Generate an axisymmetric incompressible sharp-edged orifice case (simpleFoam, kOmegaSST)."""
    r_o = 0.5 * d_m
    r_p = rp_over_d * d_m
    area_o = math.pi * r_o ** 2
    area_p = math.pi * r_p ** 2
    u_bulk = mdot_kg_s / (fluid.rho * area_o)
    u_in = mdot_kg_s / (fluid.rho * area_p)
    re_d = u_bulk * d_m / fluid.nu

    k_in = 1.5 * (0.05 * max(u_in, 0.05)) ** 2
    l_turb = 0.07 * (2.0 * r_p)
    omega_in = math.sqrt(k_in) / (0.09 ** 0.25 * l_turb)
    nut_in = k_in / max(omega_in, 1e-6)

    files: dict[str, str] = {}
    files["system/blockMeshDict"] = _axisymmetric_orifice_blockmesh(
        d_m=d_m, l_over_d=l_over_d, rp_over_d=rp_over_d
    )
    files["0/U"] = (
        foam_header("volVectorField", "U", "0")
        + f"dimensions [0 1 -1 0 0 0 0];\ninternalField uniform ({u_in:.6e} 0 0);\n"
        + "boundaryField {\n"
        + f"    inlet  {{ type fixedValue; value uniform ({u_in:.6e} 0 0); }}\n"
        + "    outlet { type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }\n"
        + "    walls  { type noSlip; }\n    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    files["0/p"] = (
        foam_header("volScalarField", "p", "0")
        + "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\n"
        + "boundaryField {\n"
        + "    inlet  { type zeroGradient; }\n"
        + "    outlet { type fixedValue; value uniform 0; }\n"
        + "    walls  { type zeroGradient; }\n    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    files["0/k"] = (
        foam_header("volScalarField", "k", "0")
        + f"dimensions [0 2 -2 0 0 0 0];\ninternalField uniform {k_in:.6e};\n"
        + "boundaryField {\n"
        + f"    inlet  {{ type fixedValue; value uniform {k_in:.6e}; }}\n"
        + f"    outlet {{ type inletOutlet; inletValue uniform {k_in:.6e}; value uniform {k_in:.6e}; }}\n"
        + f"    walls  {{ type kqRWallFunction; value uniform {k_in:.6e}; }}\n"
        + "    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    files["0/omega"] = (
        foam_header("volScalarField", "omega", "0")
        + f"dimensions [0 0 -1 0 0 0 0];\ninternalField uniform {omega_in:.6e};\n"
        + "boundaryField {\n"
        + f"    inlet  {{ type fixedValue; value uniform {omega_in:.6e}; }}\n"
        + f"    outlet {{ type inletOutlet; inletValue uniform {omega_in:.6e}; value uniform {omega_in:.6e}; }}\n"
        + f"    walls  {{ type omegaWallFunction; value uniform {omega_in:.6e}; }}\n"
        + "    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    files["0/nut"] = (
        foam_header("volScalarField", "nut", "0")
        + f"dimensions [0 2 -1 0 0 0 0];\ninternalField uniform {nut_in:.6e};\n"
        + "boundaryField {\n"
        + f"    inlet  {{ type calculated; value uniform {nut_in:.6e}; }}\n"
        + f"    outlet {{ type calculated; value uniform {nut_in:.6e}; }}\n"
        + "    walls  { type nutkWallFunction; value uniform 0; }\n"
        + "    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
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
        + "}\nrelaxationFactors { fields { p 0.3; } equations { U 0.7; k 0.7; omega 0.7; } }\n"
    )

    write_case_files(case_dir, files, solver="simpleFoam")
    return {
        "case_dir": str(case_dir),
        "d_m": d_m,
        "l_over_d": l_over_d,
        "mdot_kg_s": mdot_kg_s,
        "u_bulk": u_bulk,
        "u_in": u_in,
        "re_d": re_d,
        "rho": fluid.rho,
        "nu": fluid.nu,
        "wedge_fraction": WEDGE_ANGLE_DEG / 360.0,
    }


def build_compressible_gox_orifice_case(
    case_dir: Path,
    d_m: float,
    l_over_d: float,
    p0_in_pa: float,
    pc_pa: float,
    T0_k: float,
    fluid: FluidProps,
    rp_over_d: float = 4.0,
    max_iter: int = 4500,
) -> dict[str, Any]:
    """Generate an axisymmetric compressible GOX orifice case (rhoPimpleFoam localEuler LTS, kOmegaSST)."""
    r_o = 0.5 * d_m
    r_p = rp_over_d * d_m
    gamma = fluid.gamma or 1.395
    R_gas = fluid.R or 259.84
    cp = fluid.cp or (gamma * R_gas / (gamma - 1.0))
    mol_w = fluid.mol_weight or 31.9988

    k_in = 1.5 * (0.05 * 2.0) ** 2
    omega_in = math.sqrt(k_in) / (0.09 ** 0.25 * 0.07 * (2.0 * r_p))

    files: dict[str, str] = {}
    files["system/blockMeshDict"] = _axisymmetric_orifice_blockmesh(
        d_m=d_m, l_over_d=l_over_d, rp_over_d=rp_over_d
    )
    files["0/U"] = (
        foam_header("volVectorField", "U", "0")
        + "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\n"
        + "boundaryField {\n"
        + "    inlet  { type zeroGradient; }\n"
        + "    outlet { type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }\n"
        + "    walls  { type noSlip; }\n    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    files["0/p"] = (
        foam_header("volScalarField", "p", "0")
        + f"dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform {pc_pa:.2f};\n"
        + "boundaryField {\n"
        + f"    inlet  {{ type totalPressure; p0 uniform {p0_in_pa:.2f}; gamma {gamma:.4f}; psi thermo:psi; value uniform {p0_in_pa:.2f}; }}\n"
        + f"    outlet {{ type fixedValue; value uniform {pc_pa:.2f}; }}\n"
        + "    walls  { type zeroGradient; }\n    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    files["0/T"] = (
        foam_header("volScalarField", "T", "0")
        + f"dimensions [0 0 0 1 0 0 0];\ninternalField uniform {T0_k:.3f};\n"
        + "boundaryField {\n"
        + f"    inlet  {{ type totalTemperature; T0 uniform {T0_k:.3f}; gamma {gamma:.4f}; value uniform {T0_k:.3f}; }}\n"
        + f"    outlet {{ type inletOutlet; inletValue uniform {T0_k:.3f}; value uniform {T0_k:.3f}; }}\n"
        + "    walls  { type zeroGradient; }\n    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    files["0/k"] = (
        foam_header("volScalarField", "k", "0")
        + f"dimensions [0 2 -2 0 0 0 0];\ninternalField uniform {k_in:.6e};\n"
        + "boundaryField {\n"
        + f"    inlet  {{ type fixedValue; value uniform {k_in:.6e}; }}\n"
        + f"    outlet {{ type inletOutlet; inletValue uniform {k_in:.6e}; value uniform {k_in:.6e}; }}\n"
        + f"    walls  {{ type kqRWallFunction; value uniform {k_in:.6e}; }}\n"
        + "    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    files["0/omega"] = (
        foam_header("volScalarField", "omega", "0")
        + f"dimensions [0 0 -1 0 0 0 0];\ninternalField uniform {omega_in:.6e};\n"
        + "boundaryField {\n"
        + f"    inlet  {{ type fixedValue; value uniform {omega_in:.6e}; }}\n"
        + f"    outlet {{ type inletOutlet; inletValue uniform {omega_in:.6e}; value uniform {omega_in:.6e}; }}\n"
        + f"    walls  {{ type omegaWallFunction; value uniform {omega_in:.6e}; }}\n"
        + "    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    files["0/nut"] = (
        foam_header("volScalarField", "nut", "0")
        + "dimensions [0 2 -1 0 0 0 0];\ninternalField uniform 1e-5;\n"
        + "boundaryField {\n"
        + "    inlet  { type calculated; value uniform 1e-5; }\n"
        + "    outlet { type calculated; value uniform 1e-5; }\n"
        + "    walls  { type nutkWallFunction; value uniform 0; }\n"
        + "    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    files["0/alphat"] = (
        foam_header("volScalarField", "alphat", "0")
        + "dimensions [1 -1 -1 0 0 0 0];\ninternalField uniform 0;\n"
        + "boundaryField {\n"
        + "    inlet  { type calculated; value uniform 0; }\n"
        + "    outlet { type calculated; value uniform 0; }\n"
        + "    walls  { type compressible::alphatWallFunction; Prt 0.85; value uniform 0; }\n"
        + "    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }\n}\n"
    )
    files["constant/thermophysicalProperties"] = (
        foam_header("dictionary", "thermophysicalProperties", "constant")
        + "thermoType {\n"
        + "    type hePsiThermo; mixture pureMixture; transport const;\n"
        + "    thermo hConst; equationOfState perfectGas; specie specie; energy sensibleEnthalpy;\n"
        + "}\n"
        + "mixture {\n"
        + f"    specie {{ molWeight {mol_w:.4f}; }}\n"
        + f"    thermodynamics {{ Cp {cp:.4f}; Hf 0; }}\n"
        + f"    transport {{ mu {fluid.mu:.6e}; Pr {fluid.Pr:.3f}; }}\n"
        + "}\n"
    )
    files["constant/turbulenceProperties"] = (
        foam_header("dictionary", "turbulenceProperties", "constant")
        + "simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }\n"
    )
    files["constant/fvOptions"] = (
        foam_header("dictionary", "fvOptions", "constant")
        + "limitT { type limitTemperature; active yes; selectionMode all; min 150; max 500; }\n"
    )
    files["system/controlDict"] = (
        foam_header("dictionary", "controlDict", "system")
        + f"application rhoPimpleFoam;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime {max_iter};\n"
        + f"deltaT 1;\nwriteControl timeStep;\nwriteInterval {max_iter};\npurgeWrite 2;\n"
        + "writeFormat ascii;\nwritePrecision 8;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 6;\n"
    )
    files["system/fvSchemes"] = (
        foam_header("dictionary", "fvSchemes", "system")
        + "ddtSchemes { default localEuler; }\n"
        + "gradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; }\n"
        + "divSchemes {\n"
        + "    default none;\n"
        + "    div(phi,U) Gauss linearUpwind grad(U);\n"
        + "    div(phi,h) Gauss upwind;\n"
        + "    div(phi,K) Gauss linear;\n"
        + "    div(phid,p) Gauss upwind;\n"
        + "    div(phi,k) Gauss upwind;\n"
        + "    div(phi,omega) Gauss upwind;\n"
        + "    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;\n"
        + "}\n"
        + "laplacianSchemes { default Gauss linear corrected; }\n"
        + "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n"
        + "wallDist { method meshWave; }\n"
    )
    files["system/fvSolution"] = (
        foam_header("dictionary", "fvSolution", "system")
        + "solvers {\n"
        + '    "rho.*" { solver diagonal; }\n'
        + "    p { solver PBiCGStab; preconditioner DILU; tolerance 1e-7; relTol 0.05; }\n"
        + "    pFinal { $p; relTol 0; }\n"
        + '    "(U|h|k|omega).*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-7; relTol 0.1; }\n'
        + "}\nPIMPLE {\n"
        + "    nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; transonic yes;\n"
        + "    pMin 100000; pMax 1000000; maxCo 1.5;\n"
        + "    rDeltaTSmoothingCoeff 0.05; rDeltaTDampingCoeff 0.5;\n"
        + "    nAlphaSpreadIter 0; nAlphaSweepIter 0; maxDeltaT 1e-4;\n"
        + "}\nrelaxationFactors {\n"
        + "    fields { p 0.5; rho 0.5; }\n"
        + "    equations { U 0.7; h 0.7; k 0.7; omega 0.7; }\n"
        + "}\n"
    )

    write_case_files(case_dir, files, solver="rhoPimpleFoam")
    return {
        "case_dir": str(case_dir),
        "d_m": d_m,
        "l_over_d": l_over_d,
        "p0_in_pa": p0_in_pa,
        "pc_pa": pc_pa,
        "T0_k": T0_k,
        "gamma": gamma,
        "R": R_gas,
        "wedge_fraction": WEDGE_ANGLE_DEG / 360.0,
    }


def build_tier2_vof_scaffold(
    case_dir: Path,
    d_diesel_m: float = (1.0 / 16.0) * 0.0254,
    fluid_diesel: FluidProps | None = None,
    domain_xyz_m: tuple[float, float, float] = (0.020, 0.020, 0.030),
    cells_xyz: tuple[int, int, int] = (20, 20, 30),
) -> dict[str, Any]:
    """Tier 2 3D VOF scaffold (interFoam) for Milestone 2 (Sweeney/Avulapati & MR-02 fan/bypass)."""
    rho_l = fluid_diesel.rho if fluid_diesel else 846.9
    nu_l = fluid_diesel.nu if fluid_diesel else 2.8e-6
    sigma = (fluid_diesel.sigma if fluid_diesel and fluid_diesel.sigma else 0.0279)
    lx, ly, lz = domain_xyz_m
    nx, ny, nz = cells_xyz

    files: dict[str, str] = {}
    files["system/blockMeshDict"] = (
        foam_header("dictionary", "blockMeshDict", "system")
        + "scale 1;\nvertices (\n"
        + f"    ({-0.5*lx:.6e} {-0.5*ly:.6e} 0)\n    ({0.5*lx:.6e} {-0.5*ly:.6e} 0)\n"
        + f"    ({0.5*lx:.6e} {0.5*ly:.6e} 0)\n    ({-0.5*lx:.6e} {0.5*ly:.6e} 0)\n"
        + f"    ({-0.5*lx:.6e} {-0.5*ly:.6e} {lz:.6e})\n    ({0.5*lx:.6e} {-0.5*ly:.6e} {lz:.6e})\n"
        + f"    ({0.5*lx:.6e} {0.5*ly:.6e} {lz:.6e})\n    ({-0.5*lx:.6e} {0.5*ly:.6e} {lz:.6e})\n);\n"
        + f"blocks ( hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1) );\nedges ();\n"
        + "boundary (\n"
        + "    injectorFace { type wall; faces ((0 3 2 1)); }\n"
        + "    outlet       { type patch; faces ((4 5 6 7)); }\n"
        + "    sides        { type patch; faces ((0 1 5 4) (1 2 6 5) (2 3 7 6) (3 0 4 7)); }\n"
        + ");\nmergePatchPairs ();\n"
    )
    files["constant/transportProperties"] = (
        foam_header("dictionary", "transportProperties", "constant")
        + "phases (diesel gox);\n"
        + f"diesel {{ transportModel Newtonian; nu [0 2 -1 0 0 0 0] {nu_l:.6e}; rho [1 -3 0 0 0 0 0] {rho_l:.2f}; }}\n"
        + "gox    { transportModel Newtonian; nu [0 2 -1 0 0 0 0] 3.30e-6; rho [1 -3 0 0 0 0 0] 6.29; }\n"
        + f"sigma  [1 0 -2 0 0 0 0] {sigma:.5f};\n"
    )
    files["constant/g"] = (
        foam_header("uniformDimensionedVectorField", "g", "constant")
        + "dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n"
    )
    files["system/controlDict"] = (
        foam_header("dictionary", "controlDict", "system")
        + "application interFoam;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\n"
        + "endTime 0.002;\ndeltaT 1e-6;\nwriteControl adjustableRunTime;\nwriteInterval 0.0005;\n"
        + "adjustTimeStep yes;\nmaxCo 0.5;\nmaxAlphaCo 0.5;\nmaxDeltaT 1e-5;\n"
    )
    files["system/fvSchemes"] = (
        foam_header("dictionary", "fvSchemes", "system")
        + "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
        + "divSchemes {\n"
        + "    div(rhoPhi,U) Gauss linearUpwind grad(U);\n"
        + "    div(phi,alpha) Gauss vanLeer;\n    div(phirb,alpha) Gauss linear;\n"
        + "    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;\n}\n"
        + "laplacianSchemes { default Gauss linear corrected; }\n"
        + "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n"
    )
    files["system/fvSolution"] = (
        foam_header("dictionary", "fvSolution", "system")
        + 'solvers {\n    "alpha.diesel.*" { nAlphaCorr 2; nAlphaSubCycles 1; cAlpha 1; }\n'
        + "    p_rgh { solver GAMG; tolerance 1e-7; relTol 0.05; smoother DIC; }\n"
        + "    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-6; relTol 0.1; }\n}\n"
        + "PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }\n"
    )
    write_case_files(case_dir, files, solver="interFoam")
    return {"case_dir": str(case_dir), "status": "scaffold_ready_for_milestone_2", "d_diesel_m": d_diesel_m}
