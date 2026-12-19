"""MR-02 Validation 2 (Like-Doublet VOF) & Tier 2 (Doublet + Aimed GOX 3D VOF).

Uses pure structured Cartesian hex meshes (blockMesh) + topoSet (cylinderToFace
intersected with injectorFace) + createPatch to carve exact inclined elliptical
orifice inlets on z = 0 with zero mesh non-orthogonality.
Supports parallel execution via decomposePar (hierarchical) + mpirun -np 8 interFoam,
plus a portable compressible_toggle for WSL computadora compressibleInterFoam runs.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np

from ..openfoam import foam_header, write_case_files
from ..schema import FluidProps, IN_TO_M, mr02_diesel_props, mr02_gox_props

PANEL_KEY_MAP: dict[str, str] = {
    "a": "b40e1d7",
    "c": "A yaw only (recommended)",
    "d": "B yaw + 5 deg lean",
    "e": "C L/d 5",
    "f": "D max spacing, base screen only",
}

DEFAULT_ANGLED_ROWS_PATH = Path("/workspace/mr02/work/sizing/injector/angled_rows.json")


def _unit(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    if n <= 0:
        raise ValueError("Zero vector")
    return v / n


def load_angled_panel(
    panel_id: str,
    angled_rows_path: str | Path = DEFAULT_ANGLED_ROWS_PATH,
) -> dict[str, Any]:
    """Load exact panel geometry (H1, H2, G, I, C in meters + sheet basis) from angled_rows.json."""
    rows = json.loads(Path(angled_rows_path).read_text())
    key = PANEL_KEY_MAP.get(panel_id, panel_id)
    if key not in rows:
        raise KeyError(f"Panel '{panel_id}' (key '{key}') not found in {angled_rows_path}")
    r = rows[key]
    H1 = np.array(r["H1"], dtype=float) * IN_TO_M
    H2 = np.array(r["H2"], dtype=float) * IN_TO_M
    G = np.array(r["G"], dtype=float) * IN_TO_M
    I = np.array(r["I"], dtype=float) * IN_TO_M
    C = np.array(r["C"], dtype=float) * IN_TO_M

    d1 = _unit(I - H1)
    d2 = _unit(I - H2)
    d_ox = _unit(C - G)

    b = _unit(d1 + d2)  # doublet bisector (sheet centerline)
    n = _unit(d1 - d2)  # normal to sheet plane
    f = _unit(np.cross(n, b))  # lateral sheet spread axis

    theta_half_deg = math.degrees(math.acos(min(1.0, float(np.dot(d1, b)))))
    graze_deg = math.degrees(math.asin(min(1.0, abs(float(np.dot(d_ox, n))))))
    s_b_m = float(np.dot(C - I, b))

    return {
        "panel_id": panel_id,
        "row_key": key,
        "H1": H1,
        "H2": H2,
        "G": G,
        "I": I,
        "C": C,
        "d1": d1,
        "d2": d2,
        "d_ox": d_ox,
        "b": b,
        "f": f,
        "n": n,
        "theta_half_deg": theta_half_deg,
        "graze_deg": graze_deg,
        "s_b_m": s_b_m,
        "web_min_m": float(r["web_min"]) * IN_TO_M,
        "gap_m": float(r["gap"]) * IN_TO_M,
        "raw": r,
    }


def _vof_fv_schemes() -> str:
    return (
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


def _vof_fv_solution() -> str:
    return (
        foam_header("dictionary", "fvSolution", "system")
        + "solvers {\n"
        + '    "alpha.diesel.*" { nAlphaCorr 2; nAlphaSubCycles 2; cAlpha 1; MULESCorr yes; nLimiterIter 5; solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }\n'
        + "    pcorr { solver PCG; preconditioner DIC; tolerance 1e-6; relTol 0; }\n"
        + "    pcorrFinal { $pcorr; relTol 0; }\n"
        + "    p_rgh { solver GAMG; smoother DICGaussSeidel; tolerance 1e-7; relTol 0.05; }\n"
        + "    p_rghFinal { $p_rgh; relTol 0; }\n"
        + "    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-6; relTol 0.1; }\n"
        + "    UFinal { $U; relTol 0; }\n"
        + "}\nPIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }\n"
    )


def _decompose_par_dict(n_procs: int, n_xyz: tuple[int, int, int] = (2, 2, 2)) -> str:
    return (
        foam_header("dictionary", "decomposeParDict", "system")
        + f"numberOfSubdomains {n_procs};\n"
        + "method hierarchical;\n"
        + f"hierarchicalCoeffs {{ n ({n_xyz[0]} {n_xyz[1]} {n_xyz[2]}); delta 0.001; order xyz; }}\n"
    )


def _cylinder_patch_topo_block(
    set_name: str,
    origin: np.ndarray,
    direction: np.ndarray,
    radius_m: float,
    host_patch: str = "injectorFace",
) -> str:
    """Return topoSet actions selecting faces on host_patch inside the inclined jet cylinder."""
    p1 = origin - 0.005 * direction
    p2 = origin + 0.005 * direction
    return (
        "    {\n"
        f"        name {set_name};\n"
        "        type faceSet;\n"
        "        action new;\n"
        "        source cylinderToFace;\n"
        "        sourceInfo {\n"
        f"            p1 ({p1[0]:.8e} {p1[1]:.8e} {p1[2]:.8e});\n"
        f"            p2 ({p2[0]:.8e} {p2[1]:.8e} {p2[2]:.8e});\n"
        f"            radius {radius_m:.8e};\n"
        "        }\n"
        "    }\n"
        "    {\n"
        f"        name {set_name};\n"
        "        type faceSet;\n"
        "        action subset;\n"
        "        source patchToFace;\n"
        f"        sourceInfo {{ name {host_patch}; }}\n"
        "    }\n"
    )


def build_doublet_validation_vof_case(
    case_dir: Path,
    jet_diameter_m: float = (1.0 / 16.0) * IN_TO_M,
    u_jet_m_s: float = 15.76,
    half_angle_deg: float = 30.0,
    z_imp_m: float = 5.20e-3,
    liquid: FluidProps | None = None,
    gas: FluidProps | None = None,
    end_time_s: float = 3.0e-3,
    write_interval_s: float = 0.5e-3,
    n_procs: int = 8,
    nx: int = 32,
    ny: int = 52,
    nz: int = 72,
) -> dict[str, Any]:
    """Build Validation 2: quarter-domain 3D interFoam VOF like-doublet sheet benchmark.

    Symmetry planes:
      x = 0: sheet center plane (symmetryPlane)
      y = 0: jet plane containing both diesel jets (symmetryPlane)
    Single inclined diesel jet enters on z = 0 at (z_imp * tan(theta), 0, 0) aimed at (0, 0, z_imp).
    """
    liquid = liquid or mr02_diesel_props()
    gas = gas or mr02_gox_props(pc_pa=5.0e5)
    th = math.radians(half_angle_deg)
    x_h = z_imp_m * math.tan(th)
    H1 = np.array([x_h, 0.0, 0.0])
    d1 = np.array([-math.sin(th), 0.0, math.cos(th)])
    u_vec = u_jet_m_s * d1

    x_max, y_max, z_max = 8.0e-3, 14.0e-3, 22.0e-3

    files: dict[str, str] = {}
    files["system/blockMeshDict"] = (
        foam_header("dictionary", "blockMeshDict", "system")
        + "scale 1;\n"
        + "vertices (\n"
        + f"    (0 0 0) ({x_max:.6e} 0 0) ({x_max:.6e} {y_max:.6e} 0) (0 {y_max:.6e} 0)\n"
        + f"    (0 0 {z_max:.6e}) ({x_max:.6e} 0 {z_max:.6e}) ({x_max:.6e} {y_max:.6e} {z_max:.6e}) (0 {y_max:.6e} {z_max:.6e})\n"
        + ");\n"
        + f"blocks ( hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (4.0 2.0 1.5) );\n"
        + "edges ();\n"
        + "boundary (\n"
        + "    injectorFace { type wall; faces ((0 3 2 1)); }\n"
        + "    symSheet { type symmetryPlane; faces ((0 4 7 3)); }\n"
        + "    symJet { type symmetryPlane; faces ((0 1 5 4)); }\n"
        + "    outlet { type patch; faces ((4 5 6 7) (1 2 6 5) (3 7 6 2)); }\n"
        + ");\nmergePatchPairs ();\n"
    )
    files["system/topoSetDict"] = (
        foam_header("dictionary", "topoSetDict", "system")
        + "actions (\n"
        + _cylinder_patch_topo_block("dieselInletFaces", H1, d1, 0.5 * jet_diameter_m)
        + ");\n"
    )
    files["system/createPatchDict"] = (
        foam_header("dictionary", "createPatchDict", "system")
        + "pointSync false;\npatches (\n"
        + "    { name dieselInlet; patchInfo { type patch; } constructFrom set; set dieselInletFaces; }\n"
        + ");\n"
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
        + "    dieselInlet { type fixedValue; value uniform 1; }\n"
        + "    injectorFace { type zeroGradient; }\n"
        + "    symSheet { type symmetryPlane; }\n"
        + "    symJet { type symmetryPlane; }\n"
        + "    outlet { type inletOutlet; inletValue uniform 0; value uniform 0; }\n"
        + "}\n"
    )
    files["0/U"] = (
        foam_header("volVectorField", "U", "0")
        + "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\n"
        + "boundaryField {\n"
        + f"    dieselInlet {{ type fixedValue; value uniform ({u_vec[0]:.6f} {u_vec[1]:.6f} {u_vec[2]:.6f}); }}\n"
        + "    injectorFace { type noSlip; }\n"
        + "    symSheet { type symmetryPlane; }\n"
        + "    symJet { type symmetryPlane; }\n"
        + "    outlet { type pressureInletOutletVelocity; value uniform (0 0 0); }\n"
        + "}\n"
    )
    files["0/p_rgh"] = (
        foam_header("volScalarField", "p_rgh", "0")
        + "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 0;\n"
        + "boundaryField {\n"
        + "    dieselInlet { type fixedFluxPressure; value uniform 0; }\n"
        + "    injectorFace { type fixedFluxPressure; value uniform 0; }\n"
        + "    symSheet { type symmetryPlane; }\n"
        + "    symJet { type symmetryPlane; }\n"
        + "    outlet { type totalPressure; p0 uniform 0; }\n"
        + "}\n"
    )
    files["system/controlDict"] = (
        foam_header("dictionary", "controlDict", "system")
        + "application interFoam;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\n"
        + f"endTime {end_time_s:.6e};\ndeltaT 1e-6;\n"
        + f"writeControl adjustableRunTime;\nwriteInterval {write_interval_s:.6e};\npurgeWrite 0;\n"
        + "writeFormat ascii;\nwritePrecision 7;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 6;\n"
        + "adjustTimeStep yes;\nmaxCo 0.5;\nmaxAlphaCo 0.5;\nmaxDeltaT 2e-5;\n"
    )
    files["system/fvSchemes"] = _vof_fv_schemes()
    files["system/fvSolution"] = _vof_fv_solution()
    if n_procs > 1:
        files["system/decomposeParDict"] = _decompose_par_dict(n_procs, (2, 2, 2) if n_procs == 8 else (n_procs, 1, 1))

    write_case_files(case_dir, files, solver="interFoam", use_topo_set=True, n_procs=n_procs)
    re_d = u_jet_m_s * jet_diameter_m / liquid.nu
    we_d = liquid.rho * (u_jet_m_s ** 2) * jet_diameter_m / (liquid.sigma or 0.0279)
    return {
        "case_dir": str(case_dir),
        "jet_diameter_m": jet_diameter_m,
        "u_jet_m_s": u_jet_m_s,
        "half_angle_deg": half_angle_deg,
        "z_imp_m": z_imp_m,
        "x_h_m": x_h,
        "re_d": re_d,
        "we_d": we_d,
        "domain_m": [x_max, y_max, z_max],
        "cells_target": nx * ny * nz,
    }


def build_mr02_tier2_vof_case(
    case_dir: Path,
    panel_id: str,
    angled_rows_path: str | Path = DEFAULT_ANGLED_ROWS_PATH,
    d_diesel_m: float = (1.0 / 16.0) * IN_TO_M,
    d_gox_m: float = (5.0 / 32.0) * IN_TO_M,
    u_diesel_m_s: float = 15.76,
    u_gox_m_s: float = 180.5,
    pc_bar: float = 5.0,
    liquid: FluidProps | None = None,
    gas: FluidProps | None = None,
    end_time_s: float = 1.8e-3,
    write_interval_s: float = 0.2e-3,
    n_procs: int = 8,
    dx_target_m: float = 0.40e-3,
    compressible_toggle: bool = False,
) -> dict[str, Any]:
    """Build MR-02 Tier 2 full-3D single-element VOF case (2 diesel jets + 1 aimed GOX jet).

    Loads exact hole coordinates and vectors from angled_rows.json for panel 'a', 'c', or 'e'.
    Matches exact 5-bar GOX density so momentum flux ratio J = (rho_g * v_g^2)/(rho_l * v_l^2)
    is preserved. If compressible_toggle=True, writes portable compressibleInterFoam dictionaries
    for WSL computadora runs.
    """
    geom = load_angled_panel(panel_id, angled_rows_path)
    liquid = liquid or mr02_diesel_props()
    gas = gas or mr02_gox_props(pc_pa=pc_bar * 1e5)

    # Uniform Cartesian box enclosing all 3 jets, I, C, and chamber wall radius 15.875 mm
    x_min, x_max = -5.0e-3, 16.5e-3
    y_min = -11.5e-3 if panel_id == "e" else -11.0e-3
    y_max = 12.0e-3 if panel_id == "e" else 11.0e-3
    z_min, z_max = 0.0, 20.0e-3

    nx = max(16, int(round((x_max - x_min) / dx_target_m)))
    ny = max(16, int(round((y_max - y_min) / dx_target_m)))
    nz = max(16, int(round((z_max - z_min) / dx_target_m)))

    u1 = u_diesel_m_s * geom["d1"]
    u2 = u_diesel_m_s * geom["d2"]
    ug = u_gox_m_s * geom["d_ox"]
    j_ratio = (gas.rho * u_gox_m_s ** 2) / (liquid.rho * u_diesel_m_s ** 2)

    solver = "compressibleInterFoam" if compressible_toggle else "interFoam"

    files: dict[str, str] = {}
    files["system/blockMeshDict"] = (
        foam_header("dictionary", "blockMeshDict", "system")
        + "scale 1;\n"
        + "vertices (\n"
        + f"    ({x_min:.6e} {y_min:.6e} {z_min:.6e}) ({x_max:.6e} {y_min:.6e} {z_min:.6e}) ({x_max:.6e} {y_max:.6e} {z_min:.6e}) ({x_min:.6e} {y_max:.6e} {z_min:.6e})\n"
        + f"    ({x_min:.6e} {y_min:.6e} {z_max:.6e}) ({x_max:.6e} {y_min:.6e} {z_max:.6e}) ({x_max:.6e} {y_max:.6e} {z_max:.6e}) ({x_min:.6e} {y_max:.6e} {z_max:.6e})\n"
        + ");\n"
        + f"blocks ( hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1) );\n"
        + "edges ();\n"
        + "boundary (\n"
        + "    injectorFace { type wall; faces ((0 3 2 1)); }\n"
        + "    outlet { type patch; faces ((4 5 6 7) (0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }\n"
        + ");\nmergePatchPairs ();\n"
    )
    files["system/topoSetDict"] = (
        foam_header("dictionary", "topoSetDict", "system")
        + "actions (\n"
        + _cylinder_patch_topo_block("diesel1Faces", geom["H1"], geom["d1"], 0.5 * d_diesel_m)
        + _cylinder_patch_topo_block("diesel2Faces", geom["H2"], geom["d2"], 0.5 * d_diesel_m)
        + _cylinder_patch_topo_block("goxFaces", geom["G"], geom["d_ox"], 0.5 * d_gox_m)
        + ");\n"
    )
    files["system/createPatchDict"] = (
        foam_header("dictionary", "createPatchDict", "system")
        + "pointSync false;\npatches (\n"
        + "    { name diesel1; patchInfo { type patch; } constructFrom set; set diesel1Faces; }\n"
        + "    { name diesel2; patchInfo { type patch; } constructFrom set; set diesel2Faces; }\n"
        + "    { name gox; patchInfo { type patch; } constructFrom set; set goxFaces; }\n"
        + ");\n"
    )
    files["constant/g"] = (
        foam_header("uniformDimensionedVectorField", "g", "constant")
        + "dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n"
    )
    files["constant/turbulenceProperties"] = (
        foam_header("dictionary", "turbulenceProperties", "constant")
        + "simulationType laminar;\n"
    )
    files["0/alpha.diesel"] = (
        foam_header("volScalarField", "alpha.diesel", "0")
        + "dimensions [0 0 0 0 0 0 0];\ninternalField uniform 0;\n"
        + "boundaryField {\n"
        + "    diesel1 { type fixedValue; value uniform 1; }\n"
        + "    diesel2 { type fixedValue; value uniform 1; }\n"
        + "    gox { type fixedValue; value uniform 0; }\n"
        + "    injectorFace { type zeroGradient; }\n"
        + "    outlet { type inletOutlet; inletValue uniform 0; value uniform 0; }\n"
        + "}\n"
    )
    files["0/U"] = (
        foam_header("volVectorField", "U", "0")
        + "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\n"
        + "boundaryField {\n"
        + f"    diesel1 {{ type fixedValue; value uniform ({u1[0]:.6f} {u1[1]:.6f} {u1[2]:.6f}); }}\n"
        + f"    diesel2 {{ type fixedValue; value uniform ({u2[0]:.6f} {u2[1]:.6f} {u2[2]:.6f}); }}\n"
        + f"    gox {{ type fixedValue; value uniform ({ug[0]:.6f} {ug[1]:.6f} {ug[2]:.6f}); }}\n"
        + "    injectorFace { type noSlip; }\n"
        + "    outlet { type pressureInletOutletVelocity; value uniform (0 0 0); }\n"
        + "}\n"
    )

    if not compressible_toggle:
        files["constant/transportProperties"] = (
            foam_header("dictionary", "transportProperties", "constant")
            + "phases (diesel gas);\n"
            + f"diesel {{ transportModel Newtonian; nu [0 2 -1 0 0 0 0] {liquid.nu:.6e}; rho [1 -3 0 0 0 0 0] {liquid.rho:.4f}; }}\n"
            + f"gas {{ transportModel Newtonian; nu [0 2 -1 0 0 0 0] {gas.nu:.6e}; rho [1 -3 0 0 0 0 0] {gas.rho:.4f}; }}\n"
            + f"sigma [1 0 -2 0 0 0 0] {(liquid.sigma or 0.0279):.6f};\n"
        )
        files["0/p_rgh"] = (
            foam_header("volScalarField", "p_rgh", "0")
            + "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 0;\n"
            + "boundaryField {\n"
            + "    diesel1 { type fixedFluxPressure; value uniform 0; }\n"
            + "    diesel2 { type fixedFluxPressure; value uniform 0; }\n"
            + "    gox { type fixedFluxPressure; value uniform 0; }\n"
            + "    injectorFace { type fixedFluxPressure; value uniform 0; }\n"
            + "    outlet { type totalPressure; p0 uniform 0; }\n"
            + "}\n"
        )
        files["system/fvSchemes"] = _vof_fv_schemes()
        files["system/fvSolution"] = _vof_fv_solution()
    else:
        pc_pa = pc_bar * 1e5
        files["constant/thermophysicalProperties"] = (
            foam_header("dictionary", "thermophysicalProperties", "constant")
            + "phases (diesel gas);\n"
            + f"pMin 1e4;\nsigma [1 0 -2 0 0 0 0] {(liquid.sigma or 0.0279):.6f};\n"
        )
        files["constant/thermophysicalProperties.diesel"] = (
            foam_header("dictionary", "thermophysicalProperties.diesel", "constant")
            + "thermoType { type heRhoThermo; mixture pureMixture; transport const; thermo hConst; equationOfState rhoConst; specie specie; energy sensibleInternalEnergy; }\n"
            + f"mixture {{ specie {{ molWeight 170.34; }} equationOfState {{ rho {liquid.rho:.4f}; }} thermodynamics {{ Cp 2050; Hf 0; }} transport {{ mu {liquid.mu:.6e}; Pr 25.0; }} }}\n"
        )
        files["constant/thermophysicalProperties.gas"] = (
            foam_header("dictionary", "thermophysicalProperties.gas", "constant")
            + "thermoType { type heRhoThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectGas; specie specie; energy sensibleInternalEnergy; }\n"
            + f"mixture {{ specie {{ molWeight {(gas.mol_weight or 31.9988):.4f}; }} thermodynamics {{ Cp {(gas.cp or 917.66):.4f}; Hf 0; }} transport {{ mu {gas.mu:.6e}; Pr {gas.Pr:.3f}; }} }}\n"
        )
        files["0/p_rgh"] = (
            foam_header("volScalarField", "p_rgh", "0")
            + f"dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform {pc_pa:.2f};\n"
            + "boundaryField {\n"
            + f"    diesel1 {{ type fixedFluxPressure; value uniform {pc_pa:.2f}; }}\n"
            + f"    diesel2 {{ type fixedFluxPressure; value uniform {pc_pa:.2f}; }}\n"
            + f"    gox {{ type fixedFluxPressure; value uniform {pc_pa:.2f}; }}\n"
            + f"    injectorFace {{ type fixedFluxPressure; value uniform {pc_pa:.2f}; }}\n"
            + f"    outlet {{ type totalPressure; p0 uniform {pc_pa:.2f}; value uniform {pc_pa:.2f}; }}\n"
            + "}\n"
        )
        files["0/T"] = (
            foam_header("volScalarField", "T", "0")
            + f"dimensions [0 0 0 1 0 0 0];\ninternalField uniform {gas.T_ref:.3f};\n"
            + "boundaryField {\n"
            + f"    diesel1 {{ type fixedValue; value uniform {liquid.T_ref:.3f}; }}\n"
            + f"    diesel2 {{ type fixedValue; value uniform {liquid.T_ref:.3f}; }}\n"
            + f"    gox {{ type fixedValue; value uniform {gas.T_ref:.3f}; }}\n"
            + "    injectorFace { type zeroGradient; }\n"
            + f"    outlet {{ type inletOutlet; inletValue uniform {gas.T_ref:.3f}; value uniform {gas.T_ref:.3f}; }}\n"
            + "}\n"
        )
        files["system/fvSchemes"] = _vof_fv_schemes().replace(
            "    div(rhoPhi,U) Gauss linearUpwind grad(U);\n",
            "    div(rhoPhi,U) Gauss linearUpwind grad(U);\n    div(rhoPhi,T) Gauss upwind;\n    div(rhoPhi,K) Gauss upwind;\n    div(phi,p) Gauss upwind;\n",
        )
        files["system/fvSolution"] = _vof_fv_solution().replace(
            "    UFinal { $U; relTol 0; }\n",
            "    UFinal { $U; relTol 0; }\n    T { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-6; relTol 0.1; }\n    TFinal { $T; relTol 0; }\n",
        )

    files["system/controlDict"] = (
        foam_header("dictionary", "controlDict", "system")
        + f"application {solver};\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\n"
        + f"endTime {end_time_s:.6e};\ndeltaT 5e-7;\n"
        + f"writeControl adjustableRunTime;\nwriteInterval {write_interval_s:.6e};\npurgeWrite 0;\n"
        + "writeFormat ascii;\nwritePrecision 7;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 6;\n"
        + "adjustTimeStep yes;\nmaxCo 0.5;\nmaxAlphaCo 0.5;\nmaxDeltaT 1e-5;\n"
    )
    if n_procs > 1:
        files["system/decomposeParDict"] = _decompose_par_dict(n_procs, (2, 2, 2) if n_procs == 8 else (n_procs, 1, 1))

    write_case_files(case_dir, files, solver=solver, use_topo_set=True, n_procs=n_procs)
    return {
        "case_dir": str(case_dir),
        "panel_id": panel_id,
        "row_key": geom["row_key"],
        "solver": solver,
        "compressible_toggle": compressible_toggle,
        "d_diesel_m": d_diesel_m,
        "d_gox_m": d_gox_m,
        "u_diesel_m_s": u_diesel_m_s,
        "u_gox_m_s": u_gox_m_s,
        "rho_diesel": liquid.rho,
        "rho_gox": gas.rho,
        "momentum_flux_ratio_J": j_ratio,
        "theta_half_deg": geom["theta_half_deg"],
        "graze_deg": geom["graze_deg"],
        "s_b_m": geom["s_b_m"],
        "domain_bounds_m": [x_min, x_max, y_min, y_max, z_min, z_max],
        "grid_dims": [nx, ny, nz],
        "dx_m": (x_max - x_min) / nx,
        "dy_m": (y_max - y_min) / ny,
        "dz_m": (z_max - z_min) / nz,
    }
