"""3D Multi-Layer Etched Platelet Shim-Stack OpenFOAM Case Generator.

Models a 3-shim photo-etched platelet stack using vertex-aligned 3D blockMesh:
  1. Inlet header shim (thickness t_header)
  2. Metering orifice shim with N etched rectangular slots (thickness t_meter)
  3. Exit slot / chamber plenum shim (thickness t_exit)

Supports simpleFoam / rhoSimpleFoam (kOmegaSST) and writes portable WSL Allrun/Allclean.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..openfoam import foam_header, write_case_files
from ..schema import FluidProps, IN_TO_M, mr02_diesel_props


@dataclass(frozen=True)
class Platelet3DSpec:
    """3D photo-etched platelet shim-stack parameters."""
    name: str = "mr02_platelet_3d_default"
    n_slots: int = 3
    slot_width_m: float = 0.020 * IN_TO_M       # 0.020 in (0.508 mm)
    slot_length_m: float = 0.060 * IN_TO_M      # 0.060 in (1.524 mm)
    slot_pitch_m: float = 0.080 * IN_TO_M       # 0.080 in (2.032 mm)
    t_header_m: float = 0.020 * IN_TO_M         # 0.020 in (0.508 mm)
    t_meter_m: float = 0.015 * IN_TO_M          # 0.015 in (0.381 mm)
    t_exit_m: float = 0.040 * IN_TO_M           # 0.040 in (1.016 mm)
    mdot_total_kg_s: float = 0.015
    cd_assumed: float = 0.68


def platelet_3d_metrics(spec: Platelet3DSpec, fluid: FluidProps | None = None) -> dict[str, Any]:
    """Compute hydraulic diameter, Re, and predicted dP for the 3D platelet stack."""
    f = fluid or mr02_diesel_props()
    w, l = spec.slot_width_m, spec.slot_length_m
    dh = 2.0 * w * l / (w + l)
    a_total = spec.n_slots * w * l
    u_slot = spec.mdot_total_kg_s / (f.rho * a_total)
    re_dh = u_slot * dh / f.nu
    dp_pa = 0.5 * f.rho * (u_slot / spec.cd_assumed) ** 2
    return {
        "status": "PREDICTED",
        "n_slots": spec.n_slots,
        "hydraulic_diameter_mm": dh * 1e3,
        "u_slot_m_s": u_slot,
        "Re_dh": re_dh,
        "expected_dP_bar": dp_pa * 1e-5,
        "etch_aspect_ratio": spec.t_meter_m / w,
    }


def build_platelet_3d_case(
    case_dir: Path | str,
    spec: Platelet3DSpec | None = None,
    *,
    compressible: bool = False,
    fluid: FluidProps | None = None,
    n_procs: int = 1,
) -> dict[str, Any]:
    """Generate a 3D multi-layer etched platelet shim-stack OpenFOAM case."""
    s = spec or Platelet3DSpec()
    if s.n_slots < 1 or s.slot_pitch_m <= s.slot_width_m:
        raise ValueError("n_slots must be >= 1 and slot_pitch_m > slot_width_m.")
    f = fluid or mr02_diesel_props()
    metrics = platelet_3d_metrics(s, f)

    # Structured 3D grid along x (slots + webs), y (slot length + margins), z (3 shims)
    margin_x = 0.5 * (s.slot_pitch_m - s.slot_width_m)
    xs: list[float] = [0.0]
    slot_x_indices: list[int] = []
    x_cur = 0.0
    for i in range(s.n_slots):
        x_cur += margin_x
        slot_x_indices.append(len(xs))
        xs.append(x_cur)
        x_cur += s.slot_width_m
        xs.append(x_cur)
        x_cur += margin_x
        xs.append(x_cur)
    margin_y = 0.5 * s.slot_width_m
    ys = [0.0, margin_y, margin_y + s.slot_length_m, 2.0 * margin_y + s.slot_length_m]
    zs = [0.0, s.t_header_m, s.t_header_m + s.t_meter_m, s.t_header_m + s.t_meter_m + s.t_exit_m]

    nx_v, ny_v, nz_v = len(xs), len(ys), len(zs)
    verts: list[str] = []
    def vid(ix: int, iy: int, iz: int) -> int:
        return (iz * ny_v + iy) * nx_v + ix
    for iz in range(nz_v):
        for iy in range(ny_v):
            for ix in range(nx_v):
                verts.append(f"({xs[ix]:.9e} {ys[iy]:.9e} {zs[iz]:.9e})")

    # Active fluid cells: iz=0 (full header), iz=1 (only metering slots), iz=2 (full exit plenum)
    active: set[tuple[int, int, int]] = set()
    for ix in range(nx_v - 1):
        for iy in range(ny_v - 1):
            active.add((ix, iy, 0))
            active.add((ix, iy, 2))
    for ix_s in slot_x_indices:
        active.add((ix_s, 1, 1))

    blocks: list[str] = []
    inlet_faces: list[str] = []
    outlet_faces: list[str] = []
    wall_faces: list[str] = []

    for ix, iy, iz in sorted(active):
        v0 = vid(ix, iy, iz)
        v1 = vid(ix + 1, iy, iz)
        v2 = vid(ix + 1, iy + 1, iz)
        v3 = vid(ix, iy + 1, iz)
        v4 = vid(ix, iy, iz + 1)
        v5 = vid(ix + 1, iy, iz + 1)
        v6 = vid(ix + 1, iy + 1, iz + 1)
        v7 = vid(ix, iy + 1, iz + 1)
        ncx = 6 if ix in slot_x_indices else 4
        ncy = 8 if iy == 1 else 3
        ncz = 6 if iz == 1 else 5
        blocks.append(f"    hex ({v0} {v1} {v2} {v3} {v4} {v5} {v6} {v7}) ({ncx} {ncy} {ncz}) simpleGrading (1 1 1)")

        # Expose boundary faces where neighbor is not active
        if (ix - 1, iy, iz) not in active:
            f_xm = f"({v0} {v4} {v7} {v3})"
            if ix == 0 and iz == 0:
                inlet_faces.append(f_xm)
            else:
                wall_faces.append(f_xm)
        if (ix + 1, iy, iz) not in active:
            wall_faces.append(f"({v1} {v2} {v6} {v5})")
        if (ix, iy - 1, iz) not in active:
            wall_faces.append(f"({v0} {v1} {v5} {v4})")
        if (ix, iy + 1, iz) not in active:
            wall_faces.append(f"({v3} {v7} {v6} {v2})")
        if (ix, iy, iz - 1) not in active:
            wall_faces.append(f"({v0} {v3} {v2} {v1})")
        if (ix, iy, iz + 1) not in active:
            f_zp = f"({v4} {v5} {v6} {v7})"
            if iz == 2:
                outlet_faces.append(f_zp)
            else:
                wall_faces.append(f_zp)

    s_in = " ".join(inlet_faces)
    s_out = " ".join(outlet_faces)
    s_wall = " ".join(wall_faces)
    v_str = "\n".join(f"    {v} // {i}" for i, v in enumerate(verts))
    bm = (
        foam_header("dictionary", "blockMeshDict", "system")
        + "scale 1;\n\n"
        + f"vertices\n(\n{v_str}\n);\n\n"
        + "blocks\n(\n" + "\n".join(blocks) + "\n);\n\n"
        + "edges ();\n\n"
        + "boundary\n(\n"
        + f"    inlet  {{ type patch; faces ({s_in}); }}\n"
        + f"    outlet {{ type patch; faces ({s_out}); }}\n"
        + f"    walls  {{ type wall;  faces ({s_wall}); }}\n"
        + ");\n\nmergePatchPairs ();\n"
    )

    solver = "rhoSimpleFoam" if compressible else "simpleFoam"
    a_inlet = ys[-1] * s.t_header_m
    u_in = s.mdot_total_kg_s / (f.rho * a_inlet)
    files: dict[str, str] = {"system/blockMeshDict": bm}
    files["0/U"] = (
        foam_header("volVectorField", "U", "0")
        + "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField {\n"
        + f"    inlet  {{ type fixedValue; value uniform ({u_in:.6e} 0 0); }}\n"
        + "    outlet { type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }\n"
        + "    walls  { type noSlip; }\n}\n"
    )
    files["0/p"] = (
        foam_header("volScalarField", "p", "0")
        + ("dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 5e5;\n" if compressible else "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\n")
        + "boundaryField {\n    inlet { type zeroGradient; }\n"
        + ("    outlet { type fixedValue; value uniform 5e5; }\n" if compressible else "    outlet { type fixedValue; value uniform 0; }\n")
        + "    walls { type zeroGradient; }\n}\n"
    )
    files["constant/turbulenceProperties"] = foam_header("dictionary", "turbulenceProperties", "constant") + "simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }\n"
    files["constant/transportProperties"] = foam_header("dictionary", "transportProperties", "constant") + f"transportModel Newtonian;\nnu [0 2 -1 0 0 0 0] {f.nu:.6e};\n"
    files["system/controlDict"] = foam_header("dictionary", "controlDict", "system") + f"application {solver};\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 800;\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval 400;\nwriteFormat ascii;\n"
    files["system/fvSchemes"] = foam_header("dictionary", "fvSchemes", "system") + "ddtSchemes { default steadyState; }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; div(phi,U) bounded Gauss upwind; }\nlaplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n"
    files["system/fvSolution"] = foam_header("dictionary", "fvSolution", "system") + "solvers { p { solver GAMG; tolerance 1e-6; relTol 0.01; } U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-6; relTol 0.1; } }\n"
    write_case_files(Path(case_dir), files, solver=solver, n_procs=n_procs)
    return {"case_dir": str(case_dir), "solver": solver, "metrics": metrics}