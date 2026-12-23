"""Coaxial Shear Injector CFD Geometry & Case Generator (Tier 1 & Tier 2).

Generates parameterized axisymmetric 5-deg wedge OpenFOAM cases for a coaxial shear
element (inner diesel post, outer annular GOX gap, optional post recess) with
portable WSL Allrun/Allclean scripts.

Prior-art metrics (labeled PREDICTED):
- Momentum flux ratio J = (rho_g * u_g^2) / (rho_l * u_l^2)
- Velocity ratio VR = u_g / u_l
- Aerodynamic Weber number We_g = rho_g * (u_g - u_l)^2 * d_i / sigma
- Ohnesorge number Oh = mu_l / sqrt(rho_l * sigma * d_i)
- Lasheras & Hopfinger (2000), Annu. Rev. Fluid Mech. 32:275-308:
  intact liquid core length L_b / d_i = 6 / sqrt(J).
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
class CoaxShearSpec:
    """Parameterized coaxial shear element geometry and flow."""
    name: str = "mr02_coax_shear_default"
    d_post_id_m: float = (1.0 / 16.0) * IN_TO_M
    lip_thickness_m: float = (1.0 / 64.0) * IN_TO_M
    gox_annulus_gap_m: float = (1.0 / 16.0) * IN_TO_M
    post_length_over_di: float = 4.0
    recess_over_di: float = 0.0
    chamber_radius_over_di: float = 6.0
    chamber_length_over_di: float = 12.0
    mdot_fuel_kg_s: float = 0.0390
    mdot_ox_kg_s: float = 0.0220
    pc_pa: float = 5.0e5


def coax_shear_metrics(
    spec: CoaxShearSpec,
    fuel: FluidProps | None = None,
    ox: FluidProps | None = None,
) -> dict[str, Any]:
    """Compute dimensionless coaxial-shear atomization metrics (PREDICTED)."""
    f = fuel or mr02_diesel_props()
    o = ox or mr02_gox_props(spec.pc_pa)
    r_i = 0.5 * spec.d_post_id_m
    r_od = r_i + spec.lip_thickness_m
    r_ox = r_od + spec.gox_annulus_gap_m
    a_fuel = math.pi * r_i ** 2
    a_ox = math.pi * (r_ox ** 2 - r_od ** 2)
    u_l = spec.mdot_fuel_kg_s / (f.rho * a_fuel)
    u_g = spec.mdot_ox_kg_s / (o.rho * a_ox)
    j_ratio = (o.rho * u_g ** 2) / (f.rho * u_l ** 2)
    vr = u_g / u_l
    sigma = f.sigma if f.sigma is not None else 0.028
    we_g = o.rho * (u_g - u_l) ** 2 * spec.d_post_id_m / sigma
    oh = f.mu / math.sqrt(f.rho * sigma * spec.d_post_id_m)
    lb_over_di = 6.0 / math.sqrt(j_ratio)
    recess_note = "flush" if spec.recess_over_di <= 0.0 else f"recessed L_rec/d_i={spec.recess_over_di:.2f}"
    return {
        "status": "PREDICTED",
        "d_post_id_callout": f"{spec.d_post_id_m / IN_TO_M:.4f} in ({spec.d_post_id_m * 1e3:.3f} mm)",
        "lip_callout": f"{spec.lip_thickness_m / IN_TO_M:.4f} in ({spec.lip_thickness_m * 1e3:.3f} mm)",
        "gox_gap_callout": f"{spec.gox_annulus_gap_m / IN_TO_M:.4f} in ({spec.gox_annulus_gap_m * 1e3:.3f} mm)",
        "u_fuel_m_s": u_l,
        "u_ox_m_s": u_g,
        "J": j_ratio,
        "VR": vr,
        "We_g": we_g,
        "Oh": oh,
        "lasheras_hopfinger_Lb_over_di": lb_over_di,
        "lasheras_hopfinger_Lb_mm": lb_over_di * spec.d_post_id_m * 1e3,
        "recess_note": recess_note,
        "citation": "Lasheras & Hopfinger (2000), Annu. Rev. Fluid Mech. 32:275-308",
    }


def build_coax_shear_case(
    case_dir: Path | str,
    spec: CoaxShearSpec | None = None,
    *,
    tier: int = 1,
    compressible: bool = False,
    fuel: FluidProps | None = None,
    ox: FluidProps | None = None,
    n_procs: int = 1,
) -> dict[str, Any]:
    """Generate an axisymmetric 5-deg wedge OpenFOAM case for a coaxial shear element."""
    s = spec or CoaxShearSpec()
    f = fuel or mr02_diesel_props()
    o = ox or mr02_gox_props(s.pc_pa)
    metrics = coax_shear_metrics(s, f, o)

    d_i = s.d_post_id_m
    r_i = 0.5 * d_i
    r_od = r_i + s.lip_thickness_m
    r_ox = r_od + s.gox_annulus_gap_m
    r_ch = max(s.chamber_radius_over_di * d_i, r_ox + 2.0 * d_i)
    L_post = s.post_length_over_di * d_i
    L_rec = max(0.0, s.recess_over_di * d_i)
    if L_rec >= 0.8 * L_post:
        raise ValueError("recess_over_di must be < 0.8 * post_length_over_di.")
    L_ch = s.chamber_length_over_di * d_i

    half_rad = math.radians(0.5 * WEDGE_ANGLE_DEG)
    cos_a, sin_a = math.cos(half_rad), math.sin(half_rad)

    x_in = -L_post
    x_exit = -L_rec if L_rec > 0.0 else 0.0
    xs = [x_in, x_exit, 0.0, L_ch] if L_rec > 0.0 else [x_in, 0.0, L_ch]
    rs = [0.0, r_i, r_od, r_ox, r_ch]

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

    def face_in(ix: int, ir0: int, ir1: int) -> str:
        if ir0 == 0:
            return f"({idx_a[ix]} {idx_n[(ix, ir1)]} {idx_p[(ix, ir1)]} {idx_a[ix]})"
        return f"({idx_n[(ix, ir0)]} {idx_n[(ix, ir1)]} {idx_p[(ix, ir1)]} {idx_p[(ix, ir0)]})"

    def face_out(ix: int, ir0: int, ir1: int) -> str:
        if ir0 == 0:
            return f"({idx_a[ix]} {idx_p[(ix, ir1)]} {idx_n[(ix, ir1)]} {idx_a[ix]})"
        return f"({idx_n[(ix, ir0)]} {idx_p[(ix, ir0)]} {idx_p[(ix, ir1)]} {idx_n[(ix, ir1)]})"

    def face_wall_r(ix0: int, ix1: int, ir: int, inward: bool = False) -> str:
        if inward:
            return f"({idx_n[(ix0, ir)]} {idx_p[(ix0, ir)]} {idx_p[(ix1, ir)]} {idx_n[(ix1, ir)]})"
        return f"({idx_n[(ix0, ir)]} {idx_n[(ix1, ir)]} {idx_p[(ix1, ir)]} {idx_p[(ix0, ir)]})"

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

    add_blk(0, 1, 0, 1, 16, 10)
    add_blk(0, 1, 2, 3, 16, 10)
    wall_faces.extend([
        face_wall_r(0, 1, 1, inward=False),
        face_wall_r(0, 1, 2, inward=True),
        face_wall_r(0, 1, 3, inward=False),
    ])

    if L_rec > 0.0:
        add_blk(1, 2, 0, 1, 8, 10)
        add_blk(1, 2, 1, 2, 8, 4)
        add_blk(1, 2, 2, 3, 8, 10)
        wall_faces.append(face_in(1, 1, 2))
        wall_faces.append(face_wall_r(1, 2, 3, inward=False))
        ix_ch0, ix_ch1 = 2, 3
    else:
        wall_faces.append(face_in(1, 1, 2))
        ix_ch0, ix_ch1 = 1, 2

    add_blk(ix_ch0, ix_ch1, 0, 1, 32, 10)
    add_blk(ix_ch0, ix_ch1, 1, 2, 32, 4)
    add_blk(ix_ch0, ix_ch1, 2, 3, 32, 10)
    add_blk(ix_ch0, ix_ch1, 3, 4, 32, 14)
    wall_faces.append(face_in(ix_ch0, 3, 4))
    wall_faces.append(face_wall_r(ix_ch0, ix_ch1, 4, inward=False))

    s_fuel = " ".join([face_in(0, 0, 1)])
    s_ox = " ".join([face_in(0, 2, 3)])
    s_out = " ".join([face_out(ix_ch1, ir, ir + 1) for ir in range(4)])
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
    u_l, u_g = metrics["u_fuel_m_s"], metrics["u_ox_m_s"]
    files: dict[str, str] = {"system/blockMeshDict": bm}
    files["0/U"] = (
        foam_header("volVectorField", "U", "0")
        + "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField {\n"
        + f"    fuelInlet {{ type fixedValue; value uniform ({u_l:.6e} 0 0); }}\n"
        + f"    oxInlet   {{ type fixedValue; value uniform ({u_g:.6e} 0 0); }}\n"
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
    files["system/fvSchemes"] = foam_header("dictionary", "fvSchemes", "system") + "ddtSchemes { default " + ("Euler;" if tier == 2 else "steadyState;") + " }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; div(phi,U) Gauss upwind; div(phi,alpha) Gauss vanLeer; }\nlaplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n"
    files["system/fvSolution"] = foam_header("dictionary", "fvSolution", "system") + "solvers { p { solver GAMG; tolerance 1e-6; relTol 0.01; } p_rgh { solver GAMG; tolerance 1e-6; relTol 0.01; } U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-6; relTol 0.1; } }\n"
    write_case_files(Path(case_dir), files, solver=solver, n_procs=n_procs)
    return {"case_dir": str(case_dir), "solver": solver, "tier": tier, "metrics": metrics}