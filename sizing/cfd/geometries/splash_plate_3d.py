"""3D Splash-Plate Injector with Outer GOX Co-Flow / Cross-Flow Ports.

Generates a vertex-aligned 3D OpenFOAM VOF case (interFoam / compressibleInterFoam)
with a central diesel jet impinging on an internal splash plate (omitted solid block)
surrounded by 4 discrete outer GOX ports (co-flow or angled cross-flow) and portable
WSL Allrun/Allclean + decomposeParDict.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..openfoam import foam_header, write_case_files
from ..schema import FluidProps, IN_TO_M, mr02_diesel_props, mr02_gox_props


@dataclass(frozen=True)
class SplashPlate3DSpec:
    """3D splash-plate + outer GOX port injector parameters."""
    name: str = "mr02_splash_plate_3d_default"
    d_diesel_m: float = (1.0 / 16.0) * IN_TO_M     # 1/16 in (1.588 mm)
    d_gox_port_m: float = (3.0 / 32.0) * IN_TO_M   # 3/32 in (2.381 mm)
    n_gox_ports: int = 4
    standoff_over_d: float = 2.0
    plate_width_over_d: float = 4.0
    plate_thickness_over_d: float = 0.5
    gox_cant_deg: float = 15.0                     # 0 = pure co-flow, >0 = inward cross-flow
    chamber_half_width_m: float = 0.5 * 1.25 * IN_TO_M
    chamber_length_m: float = 1.0 * IN_TO_M
    mdot_fuel_kg_s: float = 0.078
    mdot_ox_kg_s: float = 0.022
    pc_pa: float = 5.0e5


def build_splash_plate_3d_case(
    case_dir: Path | str,
    spec: SplashPlate3DSpec | None = None,
    *,
    compressible: bool = False,
    fuel: FluidProps | None = None,
    ox: FluidProps | None = None,
    n_procs: int = 4,
) -> dict[str, Any]:
    """Generate a 3D splash-plate + outer GOX VOF OpenFOAM case."""
    s = spec or SplashPlate3DSpec()
    f = fuel or mr02_diesel_props()
    o = ox or mr02_gox_props(s.pc_pa)

    d = s.d_diesel_m
    hw_jet = 0.5 * d
    hw_plate = 0.5 * s.plate_width_over_d * d
    hw_gox_out = min(hw_plate + s.d_gox_port_m, 0.85 * s.chamber_half_width_m)
    hw_ch = s.chamber_half_width_m
    H = s.standoff_over_d * d
    t_p = s.plate_thickness_over_d * d
    L_ch = max(s.chamber_length_m, H + t_p + 6.0 * d)

    xs = [0.0, H, H + t_p, L_ch]
    ys = [-hw_ch, -hw_gox_out, -hw_plate, -hw_jet, hw_jet, hw_plate, hw_gox_out, hw_ch]
    zs = list(ys)

    nx_v, ny_v, nz_v = len(xs), len(ys), len(zs)
    verts: list[str] = []
    def vid(ix: int, iy: int, iz: int) -> int:
        return (iz * ny_v + iy) * nx_v + ix
    for iz in range(nz_v):
        for iy in range(ny_v):
            for ix in range(nx_v):
                verts.append(f"({xs[ix]:.9e} {ys[iy]:.9e} {zs[iz]:.9e})")

    # Solid splash plate occupies ix=1, iy in {2,3,4}, iz in {2,3,4}
    plate_blocks = {(1, iy, iz) for iy in (2, 3, 4) for iz in (2, 3, 4)}
    active = {(ix, iy, iz) for ix in range(nx_v - 1) for iy in range(ny_v - 1) for iz in range(nz_v - 1) if (ix, iy, iz) not in plate_blocks}

    # 4 discrete GOX ports on x=0 face at (+/-y, 0) and (0, +/-z)
    gox_port_cells = {(0, 1, 3), (0, 5, 3), (0, 3, 1), (0, 3, 5)}
    diesel_cell = (0, 3, 3)

    blocks: list[str] = []
    diesel_faces: list[str] = []
    gox_faces: list[str] = []
    outlet_faces: list[str] = []
    plate_faces: list[str] = []
    wall_faces: list[str] = []

    ncx_map = {0: 6, 1: 3, 2: 12}
    ncy_map = {0: 3, 1: 4, 2: 4, 3: 4, 4: 4, 5: 4, 6: 3}

    for ix, iy, iz in sorted(active):
        v0 = vid(ix, iy, iz)
        v1 = vid(ix + 1, iy, iz)
        v2 = vid(ix + 1, iy + 1, iz)
        v3 = vid(ix, iy + 1, iz)
        v4 = vid(ix, iy, iz + 1)
        v5 = vid(ix + 1, iy, iz + 1)
        v6 = vid(ix + 1, iy + 1, iz + 1)
        v7 = vid(ix, iy + 1, iz + 1)
        blocks.append(f"    hex ({v0} {v1} {v2} {v3} {v4} {v5} {v6} {v7}) ({ncx_map[ix]} {ncy_map[iy]} {ncy_map[iz]}) simpleGrading (1 1 1)")

        if (ix - 1, iy, iz) not in active:
            f_xm = f"({v0} {v4} {v7} {v3})"
            if (ix, iy, iz) == diesel_cell:
                diesel_faces.append(f_xm)
            elif (ix, iy, iz) in gox_port_cells:
                gox_faces.append(f_xm)
            elif (ix - 1, iy, iz) in plate_blocks:
                plate_faces.append(f_xm)
            else:
                wall_faces.append(f_xm)
        if (ix + 1, iy, iz) not in active:
            f_xp = f"({v1} {v2} {v6} {v5})"
            if ix == nx_v - 2:
                outlet_faces.append(f_xp)
            elif (ix + 1, iy, iz) in plate_blocks:
                plate_faces.append(f_xp)
            else:
                wall_faces.append(f_xp)
        if (ix, iy - 1, iz) not in active:
            f_ym = f"({v0} {v1} {v5} {v4})"
            (plate_faces if (ix, iy - 1, iz) in plate_blocks else wall_faces).append(f_ym)
        if (ix, iy + 1, iz) not in active:
            f_yp = f"({v3} {v7} {v6} {v2})"
            (plate_faces if (ix, iy + 1, iz) in plate_blocks else wall_faces).append(f_yp)
        if (ix, iy, iz - 1) not in active:
            f_zm = f"({v0} {v3} {v2} {v1})"
            (plate_faces if (ix, iy, iz - 1) in plate_blocks else wall_faces).append(f_zm)
        if (ix, iy, iz + 1) not in active:
            f_zp = f"({v4} {v5} {v6} {v7})"
            (plate_faces if (ix, iy, iz + 1) in plate_blocks else wall_faces).append(f_zp)

    s_d = " ".join(diesel_faces)
    s_g = " ".join(gox_faces)
    s_o = " ".join(outlet_faces)
    s_p = " ".join(plate_faces)
    s_w = " ".join(wall_faces)
    v_str = "\n".join(f"    {v} // {i}" for i, v in enumerate(verts))
    bm = (
        foam_header("dictionary", "blockMeshDict", "system")
        + "scale 1;\n\n"
        + f"vertices\n(\n{v_str}\n);\n\n"
        + "blocks\n(\n" + "\n".join(blocks) + "\n);\n\n"
        + "edges ();\n\n"
        + "boundary\n(\n"
        + f"    dieselInlet {{ type patch; faces ({s_d}); }}\n"
        + f"    goxInlet    {{ type patch; faces ({s_g}); }}\n"
        + f"    outlet      {{ type patch; faces ({s_o}); }}\n"
        + f"    splashPlate {{ type wall;  faces ({s_p}); }}\n"
        + f"    walls       {{ type wall;  faces ({s_w}); }}\n"
        + ");\n\nmergePatchPairs ();\n"
    )

    solver = "compressibleInterFoam" if compressible else "interFoam"
    a_diesel = d ** 2
    a_gox = 4.0 * (hw_gox_out - hw_plate) * d
    u_d = s.mdot_fuel_kg_s / (f.rho * a_diesel)
    u_g = s.mdot_ox_kg_s / (o.rho * a_gox)
    ux_g = u_g * math.cos(math.radians(s.gox_cant_deg))
    files: dict[str, str] = {"system/blockMeshDict": bm}
    files["0/U"] = (
        foam_header("volVectorField", "U", "0")
        + "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField {\n"
        + f"    dieselInlet {{ type fixedValue; value uniform ({u_d:.6e} 0 0); }}\n"
        + f"    goxInlet    {{ type fixedValue; value uniform ({ux_g:.6e} 0 0); }}\n"
        + "    outlet      { type pressureInletOutletVelocity; value uniform (0 0 0); }\n"
        + "    splashPlate { type noSlip; }\n    walls { type noSlip; }\n}\n"
    )
    files["0/p_rgh"] = (
        foam_header("volScalarField", "p_rgh", "0")
        + f"dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform {s.pc_pa:.6e};\nboundaryField {{\n"
        + "    dieselInlet { type fixedFluxPressure; value uniform 5e5; }\n"
        + "    goxInlet    { type fixedFluxPressure; value uniform 5e5; }\n"
        + f"    outlet      {{ type fixedValue; value uniform {s.pc_pa:.6e}; }}\n"
        + "    splashPlate { type fixedFluxPressure; value uniform 5e5; }\n"
        + "    walls       { type fixedFluxPressure; value uniform 5e5; }\n}\n"
    )
    files["0/alpha.diesel"] = (
        foam_header("volScalarField", "alpha.diesel", "0")
        + "dimensions [0 0 0 0 0 0 0];\ninternalField uniform 0;\nboundaryField {\n"
        + "    dieselInlet { type fixedValue; value uniform 1; }\n    goxInlet { type fixedValue; value uniform 0; }\n"
        + "    outlet      { type inletOutlet; inletValue uniform 0; value uniform 0; }\n"
        + "    splashPlate { type zeroGradient; }\n    walls { type zeroGradient; }\n}\n"
    )
    sigma = f.sigma if f.sigma is not None else 0.028
    files["constant/transportProperties"] = (
        foam_header("dictionary", "transportProperties", "constant")
        + "phases (diesel gox);\n"
        + f"diesel {{ transportModel Newtonian; nu {f.nu:.6e}; rho {f.rho:.6e}; }}\n"
        + f"gox    {{ transportModel Newtonian; nu {o.nu:.6e}; rho {o.rho:.6e}; }}\n"
        + f"sigma {sigma:.6e};\n"
    )
    files["system/controlDict"] = foam_header("dictionary", "controlDict", "system") + f"application {solver};\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 0.002;\ndeltaT 1e-6;\nwriteControl adjustableRunTime;\nwriteInterval 5e-4;\nadjustTimeStep yes;\nmaxCo 0.5;\nmaxAlphaCo 0.5;\nwriteFormat ascii;\n"
    files["system/fvSchemes"] = foam_header("dictionary", "fvSchemes", "system") + "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; div(rhoPhi,U) Gauss upwind; div(phi,alpha) Gauss vanLeer; }\nlaplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n"
    files["system/fvSolution"] = foam_header("dictionary", "fvSolution", "system") + "solvers { p_rgh { solver GAMG; tolerance 1e-6; relTol 0.01; } U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-6; relTol 0.1; } }\n"
    files["system/decomposeParDict"] = foam_header("dictionary", "decomposeParDict", "system") + f"numberOfSubdomains {n_procs};\nmethod scotch;\n"
    write_case_files(Path(case_dir), files, solver=solver, n_procs=n_procs)
    return {
        "case_dir": str(case_dir),
        "solver": solver,
        "status": "PREDICTED",
        "u_diesel_m_s": u_d,
        "u_gox_m_s": u_g,
        "gox_cant_deg": s.gox_cant_deg,
    }