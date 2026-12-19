"""Etched Platelet Injector CFD Geometry & Case Generator.

Tier 1: 2D planar steady RANS (simpleFoam, kOmegaSST) of a side-fed etched distribution
manifold header feeding N parallel micro-orifices (default N=3) with L/w = 4.
Captures header static pressure recovery (Bajura & Jones 1976 manifold maldistribution),
port-to-port mass-flow split (%), and overall platelet Cd.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any

from ..openfoam import foam_header, write_case_files
from ..schema import FluidProps


def build_platelet_case(
    case_dir: Path,
    n_ports: int = 3,
    orifice_width_m: float = 0.8e-3,
    orifice_length_m: float = 3.2e-3,
    pitch_m: float = 3.2e-3,
    header_height_m: float = 3.2e-3,
    channel_depth_m: float = 0.8e-3,
    mdot_total_kg_s: float = 0.015,
    fluid: FluidProps | None = None,
    max_iter: int = 1200,
) -> dict[str, Any]:
    """Generate a 2D planar side-fed etched platelet manifold + N micro-orifices case."""
    if fluid is None:
        from ..schema import mr02_diesel_props
        fluid = mr02_diesel_props()
    if n_ports < 2:
        raise ValueError("n_ports must be >= 2")
    if pitch_m <= orifice_width_m:
        raise ValueError("pitch_m must exceed orifice_width_m")

    # Build x-stations along the distribution header:
    # [0, lead_in, lead_in+w, lead_in+P, lead_in+P+w, ..., L_man]
    lead_in = pitch_m
    tail = pitch_m - orifice_width_m
    xs = [0.0]
    port_seg_indices: list[int] = []
    for k in range(n_ports):
        x_left = lead_in + k * pitch_m
        xs.append(x_left)
        port_seg_indices.append(len(xs) - 1)  # segment from xs[-1] to xs[-1]+w
        xs.append(x_left + orifice_width_m)
    xs.append(xs[-1] + tail)

    # Vertices:
    # Row y=0 (header bottom / orifice top): z=0 and z=depth
    # Row y=H (header top): z=0 and z=depth
    # Row y=-L (orifice exit, only at port vertices): z=0 and z=depth
    verts: list[tuple[float, float, float]] = []
    vid: dict[tuple[int, str, int], int] = {}

    def add_v(ix: int, ytag: str, iz: int, x: float, y: float, z: float) -> int:
        key = (ix, ytag, iz)
        if key not in vid:
            vid[key] = len(verts)
            verts.append((x, y, z))
        return vid[key]

    z0, z1 = 0.0, channel_depth_m
    for ix, x in enumerate(xs):
        add_v(ix, "bot", 0, x, 0.0, z0)
        add_v(ix, "bot", 1, x, 0.0, z1)
        add_v(ix, "top", 0, x, header_height_m, z0)
        add_v(ix, "top", 1, x, header_height_m, z1)
    for seg in port_seg_indices:
        for ix in (seg, seg + 1):
            add_v(ix, "exit", 0, xs[ix], -orifice_length_m, z0)
            add_v(ix, "exit", 1, xs[ix], -orifice_length_m, z1)

    blocks: list[str] = []
    front_faces: list[tuple[int, int, int, int]] = []
    back_faces: list[tuple[int, int, int, int]] = []
    wall_faces: list[tuple[int, int, int, int]] = []
    outlet_patches: list[tuple[str, tuple[int, int, int, int]]] = []

    n_y_hdr = 20
    n_y_orf = 28

    for seg in range(len(xs) - 1):
        dx = xs[seg + 1] - xs[seg]
        nx = max(12, int(round(dx / (orifice_width_m / 12.0))))
        v0 = vid[(seg, "bot", 0)]
        v1 = vid[(seg + 1, "bot", 0)]
        v2 = vid[(seg + 1, "top", 0)]
        v3 = vid[(seg, "top", 0)]
        v4 = vid[(seg, "bot", 1)]
        v5 = vid[(seg + 1, "bot", 1)]
        v6 = vid[(seg + 1, "top", 1)]
        v7 = vid[(seg, "top", 1)]
        blocks.append(f"    hex ({v0} {v1} {v2} {v3} {v4} {v5} {v6} {v7}) ({nx} {n_y_hdr} 1) simpleGrading (1 1 1)")
        back_faces.append((v0, v3, v2, v1))
        front_faces.append((v4, v5, v6, v7))
        wall_faces.append((v3, v7, v6, v2))  # header top wall
        if seg not in port_seg_indices:
            wall_faces.append((v0, v1, v5, v4))  # header bottom solid wall

    # Header dead-end right wall
    last = len(xs) - 1
    wall_faces.append((vid[(last, "bot", 0)], vid[(last, "top", 0)], vid[(last, "top", 1)], vid[(last, "bot", 1)]))

    # Orifice passage blocks
    for k, seg in enumerate(port_seg_indices):
        nx = 12
        e0 = vid[(seg, "exit", 0)]
        e1 = vid[(seg + 1, "exit", 0)]
        b1 = vid[(seg + 1, "bot", 0)]
        b0 = vid[(seg, "bot", 0)]
        e4 = vid[(seg, "exit", 1)]
        e5 = vid[(seg + 1, "exit", 1)]
        b5 = vid[(seg + 1, "bot", 1)]
        b4 = vid[(seg, "bot", 1)]
        blocks.append(f"    hex ({e0} {e1} {b1} {b0} {e4} {e5} {b5} {b4}) ({nx} {n_y_orf} 1) simpleGrading (1 1 1)")
        back_faces.append((e0, b0, b1, e1))
        front_faces.append((e4, e5, b5, b4))
        wall_faces.append((e0, b0, b4, e4))  # left orifice wall
        wall_faces.append((e1, e5, b5, b1))  # right orifice wall
        outlet_patches.append((f"outlet_{k}", (e0, e1, e5, e4)))

    inlet_face = (vid[(0, "bot", 0)], vid[(0, "bot", 1)], vid[(0, "top", 1)], vid[(0, "top", 0)])

    def fmt_faces(flist: list[tuple[int, int, int, int]]) -> str:
        return "\n".join(f"            ({a} {b} {c} {d})" for a, b, c, d in flist)

    v_str = "\n".join(f"    ({x:.9e} {y:.9e} {z:.9e}) // {i}" for i, (x, y, z) in enumerate(verts))
    out_bnd_str = "".join(
        f"    {name}\n    {{\n        type patch;\n        faces ( ({f[0]} {f[1]} {f[2]} {f[3]}) );\n    }}\n"
        for name, f in outlet_patches
    )

    bm = (
        foam_header("dictionary", "blockMeshDict", "system")
        + "scale 1;\n\n"
        + f"vertices\n(\n{v_str}\n);\n\n"
        + "blocks\n(\n" + "\n".join(blocks) + "\n);\n\n"
        + "edges ();\n\n"
        + "boundary\n(\n"
        + f"    inlet\n    {{\n        type patch;\n        faces ( ({inlet_face[0]} {inlet_face[1]} {inlet_face[2]} {inlet_face[3]}) );\n    }}\n"
        + out_bnd_str
        + f"    walls\n    {{\n        type wall;\n        faces\n        (\n{fmt_faces(wall_faces)}\n        );\n    }}\n"
        + f"    frontAndBack\n    {{\n        type empty;\n        faces\n        (\n{fmt_faces(front_faces + back_faces)}\n        );\n    }}\n"
        + ");\n\nmergePatchPairs ();\n"
    )

    area_in = header_height_m * channel_depth_m
    area_orf_total = n_ports * orifice_width_m * channel_depth_m
    u_in = mdot_total_kg_s / (fluid.rho * area_in)
    u_orf_nom = mdot_total_kg_s / (fluid.rho * area_orf_total)
    d_hyd_orf = 2.0 * orifice_width_m * channel_depth_m / (orifice_width_m + channel_depth_m)
    re_orf = u_orf_nom * d_hyd_orf / fluid.nu

    k_in = 1.5 * (0.05 * u_in) ** 2
    omega_in = math.sqrt(k_in) / (0.09 ** 0.25 * 0.07 * header_height_m)
    nut_in = k_in / max(omega_in, 1e-6)

    out_u_bcs = "".join(f"    outlet_{k} {{ type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }}\n" for k in range(n_ports))
    out_p_bcs = "".join(f"    outlet_{k} {{ type fixedValue; value uniform 0; }}\n" for k in range(n_ports))
    out_k_bcs = "".join(f"    outlet_{k} {{ type inletOutlet; inletValue uniform {k_in:.6e}; value uniform {k_in:.6e}; }}\n" for k in range(n_ports))
    out_w_bcs = "".join(f"    outlet_{k} {{ type inletOutlet; inletValue uniform {omega_in:.6e}; value uniform {omega_in:.6e}; }}\n" for k in range(n_ports))
    out_n_bcs = "".join(f"    outlet_{k} {{ type calculated; value uniform {nut_in:.6e}; }}\n" for k in range(n_ports))

    files: dict[str, str] = {"system/blockMeshDict": bm}
    files["0/U"] = (
        foam_header("volVectorField", "U", "0")
        + f"dimensions [0 1 -1 0 0 0 0];\ninternalField uniform ({u_in:.6e} 0 0);\n"
        + "boundaryField {\n"
        + f"    inlet {{ type fixedValue; value uniform ({u_in:.6e} 0 0); }}\n"
        + out_u_bcs
        + "    walls { type noSlip; }\n    frontAndBack { type empty; }\n}\n"
    )
    files["0/p"] = (
        foam_header("volScalarField", "p", "0")
        + "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\n"
        + "boundaryField {\n    inlet { type zeroGradient; }\n"
        + out_p_bcs
        + "    walls { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n"
    )
    files["0/k"] = (
        foam_header("volScalarField", "k", "0")
        + f"dimensions [0 2 -2 0 0 0 0];\ninternalField uniform {k_in:.6e};\n"
        + f"boundaryField {{\n    inlet {{ type fixedValue; value uniform {k_in:.6e}; }}\n"
        + out_k_bcs
        + f"    walls {{ type kqRWallFunction; value uniform {k_in:.6e}; }}\n    frontAndBack {{ type empty; }}\n}}\n"
    )
    files["0/omega"] = (
        foam_header("volScalarField", "omega", "0")
        + f"dimensions [0 0 -1 0 0 0 0];\ninternalField uniform {omega_in:.6e};\n"
        + f"boundaryField {{\n    inlet {{ type fixedValue; value uniform {omega_in:.6e}; }}\n"
        + out_w_bcs
        + f"    walls {{ type omegaWallFunction; value uniform {omega_in:.6e}; }}\n    frontAndBack {{ type empty; }}\n}}\n"
    )
    files["0/nut"] = (
        foam_header("volScalarField", "nut", "0")
        + f"dimensions [0 2 -1 0 0 0 0];\ninternalField uniform {nut_in:.6e};\n"
        + f"boundaryField {{\n    inlet {{ type calculated; value uniform {nut_in:.6e}; }}\n"
        + out_n_bcs
        + "    walls { type nutkWallFunction; value uniform 0; }\n    frontAndBack { type empty; }\n}\n"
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
        "n_ports": n_ports,
        "orifice_width_m": orifice_width_m,
        "orifice_length_m": orifice_length_m,
        "pitch_m": pitch_m,
        "header_height_m": header_height_m,
        "channel_depth_m": channel_depth_m,
        "area_orf_total_m2": area_orf_total,
        "mdot_total_kg_s": mdot_total_kg_s,
        "u_in": u_in,
        "u_orf_nom": u_orf_nom,
        "re_orf": re_orf,
        "rho": fluid.rho,
    }
