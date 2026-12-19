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


def _splash_plate_vof_blockmesh(
    d_m: float,
    standoff_over_d: float = 2.0,
    plate_diameter_over_d: float = 8.0,
    plate_thick_over_d: float = 1.0,
    r_dom_over_d: float = 9.0,
    x_down_over_d: float = 5.5,
) -> str:
    """7-block 5-deg axisymmetric wedge blockMeshDict for VOF splash-plate jet + rim detachment.

    Geometry:
      x = 0: nozzle exit (jet enters at r in [0, d/2], ambient gas at r in [d/2, r_dom])
      x = H: splash plate top face (r in [0, R_p])
      x in [H, H + t_p], r in [0, R_p]: solid splash plate (excluded from fluid mesh)
      x in [H + t_p, H + t_p + x_down], r in [0, r_dom]: downstream ambient gas
    """
    r_j = 0.5 * d_m
    r_p = 0.5 * plate_diameter_over_d * d_m
    r_d = r_dom_over_d * d_m
    x0 = 0.0
    x1 = standoff_over_d * d_m
    x2 = x1 + plate_thick_over_d * d_m
    x3 = x2 + x_down_over_d * d_m

    half_rad = math.radians(0.5 * WEDGE_ANGLE_DEG)
    cy, sy = math.cos(half_rad), math.sin(half_rad)

    def wp(x: float, r: float) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
        return (x, r * cy, -r * sy), (x, r * cy, r * sy)

    # 4 axial planes (x0, x1, x2, x3) x 4 radial stations (0, r_j, r_p, r_d)
    xs = [x0, x1, x2, x3]
    rs = [0.0, r_j, r_p, r_d]
    verts: list[tuple[float, float, float]] = []
    idx: dict[tuple[int, int, str], int] = {}
    for ix, xv in enumerate(xs):
        for ir, rv in enumerate(rs):
            if rv == 0.0:
                idx[(ix, ir, "b")] = len(verts)
                idx[(ix, ir, "f")] = len(verts)
                verts.append((xv, 0.0, 0.0))
            else:
                vb, vf = wp(xv, rv)
                idx[(ix, ir, "b")] = len(verts)
                verts.append(vb)
                idx[(ix, ir, "f")] = len(verts)
                verts.append(vf)

    def v(ix: int, ir: int, side: str) -> int:
        return idx[(ix, ir, side)]

    def blk(ix0: int, ix1: int, ir0: int, ir1: int, nx: int, nr: int, gx: float = 1.0, gr: float = 1.0) -> str:
        pts = (
            v(ix0, ir0, "b"), v(ix1, ir0, "b"), v(ix1, ir1, "b"), v(ix0, ir1, "b"),
            v(ix0, ir0, "f"), v(ix1, ir0, "f"), v(ix1, ir1, "f"), v(ix0, ir1, "f"),
        )
        return f"    hex ({' '.join(map(str, pts))}) ({nx} {nr} 1) simpleGrading ({gx} {gr} 1)"

    def qf(a: int, b: int, c: int, d: int) -> str:
        return f"({a} {b} {c} {d})"

    # Fine axial grading toward plate top face x1 (gx=0.12 gives ~0.015 mm cell at plate!)
    # and fine radial cells across jet and rim
    nx_gap = 48
    nx_plate = 12
    nx_down = 36
    nr_jet = 16
    nr_plate = 56
    nr_out = 48

    blocks = [
        # Above plate (x0 -> x1)
        blk(0, 1, 0, 1, nx_gap, nr_jet, gx=0.15, gr=1.0),
        blk(0, 1, 1, 2, nx_gap, nr_plate, gx=0.15, gr=1.2),
        blk(0, 1, 2, 3, nx_gap, nr_out, gx=0.15, gr=2.5),
        # Beside plate rim (x1 -> x2, r >= R_p)
        blk(1, 2, 2, 3, nx_plate, nr_out, gx=1.0, gr=2.5),
        # Downstream of plate (x2 -> x3)
        blk(2, 3, 0, 1, nx_down, nr_jet, gx=3.0, gr=1.0),
        blk(2, 3, 1, 2, nx_down, nr_plate, gx=3.0, gr=1.2),
        blk(2, 3, 2, 3, nx_down, nr_out, gx=3.0, gr=2.5),
    ]

    # Boundary faces
    jet_inlet = [qf(v(0, 0, "b"), v(0, 0, "f"), v(0, 1, "f"), v(0, 1, "b"))]
    top_amb = [
        qf(v(0, 1, "b"), v(0, 1, "f"), v(0, 2, "f"), v(0, 2, "b")),
        qf(v(0, 2, "b"), v(0, 2, "f"), v(0, 3, "f"), v(0, 3, "b")),
    ]
    plate_wall = [
        # Top face of plate (x1, r in [0, R_p])
        qf(v(1, 0, "b"), v(1, 1, "b"), v(1, 1, "f"), v(1, 0, "f")),
        qf(v(1, 1, "b"), v(1, 2, "b"), v(1, 2, "f"), v(1, 1, "f")),
        # Rim edge of plate (r = R_p, x in [x1, x2])
        qf(v(1, 2, "b"), v(2, 2, "b"), v(2, 2, "f"), v(1, 2, "f")),
        # Back face of plate (x2, r in [0, R_p])
        qf(v(2, 0, "b"), v(2, 0, "f"), v(2, 1, "f"), v(2, 1, "b")),
        qf(v(2, 1, "b"), v(2, 1, "f"), v(2, 2, "f"), v(2, 2, "b")),
    ]
    outlet = [
        # Outer radial boundary (r = r_d)
        qf(v(0, 3, "b"), v(0, 3, "f"), v(1, 3, "f"), v(1, 3, "b")),
        qf(v(1, 3, "b"), v(1, 3, "f"), v(2, 3, "f"), v(2, 3, "b")),
        qf(v(2, 3, "b"), v(2, 3, "f"), v(3, 3, "f"), v(3, 3, "b")),
        # Downstream axial boundary (x = x3)
        qf(v(3, 0, "b"), v(3, 1, "b"), v(3, 1, "f"), v(3, 0, "f")),
        qf(v(3, 1, "b"), v(3, 2, "b"), v(3, 2, "f"), v(3, 1, "f")),
        qf(v(3, 2, "b"), v(3, 3, "b"), v(3, 3, "f"), v(3, 2, "f")),
    ]

    block_defs = [(0, 1, 0, 1), (0, 1, 1, 2), (0, 1, 2, 3), (1, 2, 2, 3), (2, 3, 0, 1), (2, 3, 1, 2), (2, 3, 2, 3)]
    wedge_back = [
        qf(v(a, c, "b"), v(a, d, "b"), v(b, d, "b"), v(b, c, "b"))
        for (a, b, c, d) in block_defs
    ]
    wedge_front = [
        qf(v(a, c, "f"), v(b, c, "f"), v(b, d, "f"), v(a, d, "f"))
        for (a, b, c, d) in block_defs
    ]

    v_lines = "\n".join(f"    ({x:.8e} {y:.8e} {z:.8e})" for x, y, z in verts)
    b_lines = "\n".join(blocks)
    return (
        foam_header("dictionary", "blockMeshDict", "system")
        + "scale 1;\n\n"
        + f"vertices\n(\n{v_lines}\n);\n\n"
        + f"blocks\n(\n{b_lines}\n);\n\n"
        + "edges ();\n\n"
        + "boundary\n(\n"
        + f"    jetInlet {{ type patch; faces ( {' '.join(jet_inlet)} ); }}\n"
        + f"    topAmbient {{ type patch; faces ( {' '.join(top_amb)} ); }}\n"
        + f"    splashPlate {{ type wall; faces ( {' '.join(plate_wall)} ); }}\n"
        + f"    outlet {{ type patch; faces ( {' '.join(outlet)} ); }}\n"
        + f"    wedgeBack {{ type wedge; faces ( {' '.join(wedge_back)} ); }}\n"
        + f"    wedgeFront {{ type wedge; faces ( {' '.join(wedge_front)} ); }}\n"
        + ");\n\nmergePatchPairs ();\n"
    )


def build_splash_plate_vof_case(
    case_dir: Path,
    jet_diameter_m: float,
    u_jet_m_s: float = 15.76,
    standoff_over_d: float = 2.0,
    plate_diameter_over_d: float = 8.0,
    liquid: FluidProps | None = None,
    gas: FluidProps | None = None,
    end_time_s: float = 3.0e-3,
    write_interval_s: float = 0.5e-3,
    n_procs: int = 1,
) -> dict[str, Any]:
    """Generate an axisymmetric interFoam VOF splash-plate case (diesel jet in 5-bar gas)."""
    from ..schema import mr02_diesel_props, mr02_gox_props

    liquid = liquid or mr02_diesel_props()
    gas = gas or mr02_gox_props(pc_pa=5.0e5)
    d = jet_diameter_m
    re_d = u_jet_m_s * d / liquid.nu
    we_d = liquid.rho * (u_jet_m_s ** 2) * d / (liquid.sigma or 0.0279)

    files: dict[str, str] = {}
    files["system/blockMeshDict"] = _splash_plate_vof_blockmesh(
        d_m=d,
        standoff_over_d=standoff_over_d,
        plate_diameter_over_d=plate_diameter_over_d,
    )
    files["constant/g"] = (
        foam_header("uniformDimensionedVectorField", "g", "constant")
        + "dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n"
    )
    files["constant/transportProperties"] = (
        foam_header("dictionary", "transportProperties", "constant")
        + "phases (diesel gas);\n"
        + f"diesel {{ transportModel Newtonian; nu [0 2 -1 0 0 0 0] {liquid.nu:.6e}; rho [1 -3 0 0 0 0 0] {liquid.rho:.4f}; }}\n"
        + f"gas {{ transportModel Newtonian; nu [0 2 -1 0 0 0 0] {gas.nu:.6e}; rho [1 -3 0 0 0 0 0] {gas.rho:.4f}; }}\n"
        + f"sigma [1 0 -2 0 0 0 0] {(liquid.sigma or 0.0279):.6f};\n"
    )
    files["constant/turbulenceProperties"] = (
        foam_header("dictionary", "turbulenceProperties", "constant")
        + "simulationType laminar;\n"
    )
    files["0/alpha.diesel"] = (
        foam_header("volScalarField", "alpha.diesel", "0")
        + "dimensions [0 0 0 0 0 0 0];\ninternalField uniform 0;\n"
        + "boundaryField {\n"
        + "    jetInlet { type fixedValue; value uniform 1; }\n"
        + "    topAmbient { type inletOutlet; inletValue uniform 0; value uniform 0; }\n"
        + "    splashPlate { type zeroGradient; }\n"
        + "    outlet { type inletOutlet; inletValue uniform 0; value uniform 0; }\n"
        + "    wedgeBack { type wedge; }\n"
        + "    wedgeFront { type wedge; }\n"
        + "}\n"
    )
    files["0/U"] = (
        foam_header("volVectorField", "U", "0")
        + "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\n"
        + "boundaryField {\n"
        + f"    jetInlet {{ type fixedValue; value uniform ({u_jet_m_s:.6f} 0 0); }}\n"
        + "    topAmbient { type pressureInletOutletVelocity; value uniform (0 0 0); }\n"
        + "    splashPlate { type noSlip; }\n"
        + "    outlet { type pressureInletOutletVelocity; value uniform (0 0 0); }\n"
        + "    wedgeBack { type wedge; }\n"
        + "    wedgeFront { type wedge; }\n"
        + "}\n"
    )
    files["0/p_rgh"] = (
        foam_header("volScalarField", "p_rgh", "0")
        + "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 0;\n"
        + "boundaryField {\n"
        + "    jetInlet { type fixedFluxPressure; value uniform 0; }\n"
        + "    topAmbient { type totalPressure; p0 uniform 0; }\n"
        + "    splashPlate { type fixedFluxPressure; value uniform 0; }\n"
        + "    outlet { type totalPressure; p0 uniform 0; }\n"
        + "    wedgeBack { type wedge; }\n"
        + "    wedgeFront { type wedge; }\n"
        + "}\n"
    )
    files["system/controlDict"] = (
        foam_header("dictionary", "controlDict", "system")
        + "application interFoam;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\n"
        + f"endTime {end_time_s:.6e};\ndeltaT 1e-6;\n"
        + f"writeControl adjustableRunTime;\nwriteInterval {write_interval_s:.6e};\npurgeWrite 0;\n"
        + "writeFormat ascii;\nwritePrecision 7;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 6;\n"
        + "adjustTimeStep yes;\nmaxCo 0.5;\nmaxAlphaCo 0.5;\nmaxDeltaT 1e-5;\n"
    )
    files["system/fvSchemes"] = (
        foam_header("dictionary", "fvSchemes", "system")
        + "ddtSchemes { default Euler; }\n"
        + "gradSchemes { default Gauss linear; }\n"
        + "divSchemes {\n"
        + "    div(rhoPhi,U) Gauss linearUpwind grad(U);\n"
        + "    div(phi,alpha) Gauss vanLeer;\n"
        + "    div(phirb,alpha) Gauss linear;\n"
        + "    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;\n"
        + "}\n"
        + "laplacianSchemes { default Gauss linear corrected; }\n"
        + "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n"
    )
    files["system/fvSolution"] = (
        foam_header("dictionary", "fvSolution", "system")
        + "solvers {\n"
        + '    "alpha.diesel.*" { nAlphaCorr 2; nAlphaSubCycles 2; cAlpha 1; MULESCorr yes; nLimiterIter 5; solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }\n'
        + "    pcorr { solver PCG; preconditioner DIC; tolerance 1e-6; relTol 0; }\n    pcorrFinal { $pcorr; relTol 0; }\n"
        + "    p_rgh { solver GAMG; smoother DICGaussSeidel; tolerance 1e-7; relTol 0.05; }\n"
        + "    p_rghFinal { $p_rgh; relTol 0; }\n"
        + "    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-6; relTol 0.1; }\n"
        + "    UFinal { $U; relTol 0; }\n"
        + "}\nPIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }\n"
    )
    if n_procs > 1:
        files["system/decomposeParDict"] = (
            foam_header("dictionary", "decomposeParDict", "system")
            + f"numberOfSubdomains {n_procs};\nmethod hierarchical;\nhierarchicalCoeffs {{ n ({n_procs} 1 1); delta 0.001; order xyz; }}\n"
        )

    write_case_files(case_dir, files, solver="interFoam", n_procs=n_procs)
    return {
        "case_dir": str(case_dir),
        "jet_diameter_m": d,
        "u_jet_m_s": u_jet_m_s,
        "standoff_over_d": standoff_over_d,
        "plate_diameter_over_d": plate_diameter_over_d,
        "plate_radius_m": 0.5 * plate_diameter_over_d * d,
        "standoff_m": standoff_over_d * d,
        "re_d": re_d,
        "we_d": we_d,
        "rho_liquid": liquid.rho,
        "rho_gas": gas.rho,
    }
