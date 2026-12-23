"""2.5 deg lean-screen VOF candidate and Avulapati (ICLASS 2012) gas-on-sheet benchmark.

Lean-25 hole coordinates are solved with the injector ``gen3d`` model (same builder
that wrote ``angled_rows.json``): lam = 2.5 deg, chi = 35 deg, td = -15 deg,
r_I = 0.165 in, L/d = 4, s_b = 5.84 mm, Zf = 1.0 in, Pc = 5 bar.

The Tier-2 interFoam case uses the same domain, 0.40 mm Cartesian hex grid, 1.8 ms
end time, fluids, and post-process definitions as ``build_mr02_tier2_vof_case`` /
``postprocess_mr02_panel`` so panels a, c, e and lean25 stay comparable.

Avulapati, Anand & Ravikrishna (ICLASS 2012, paper 1215) measured air-assisted
impinging jets: liquid orifices 0.76 mm, gas orifice 1.1 mm, included angles 60/90/120
deg, liquid speed 1.8-7.3 m/s. The abstract quotes one gas flow, 10 L/min, for the
90 deg SMD survey. The free-jet length is not stated; L/d = 4 is used so the standoff
matches the MR-02 diesel jets. The liquid is not named; 20 C water is used. Both
speeds share that hardware and the same air jet. Gravity is omitted, as in the MR-02
VOF cases (free-fall over 1.5 ms is ~0.01 mm).
"""
from __future__ import annotations

import json
import math
import os
import re
import shutil
import signal
import subprocess
import threading
import time
from pathlib import Path
from typing import Any

import numpy as np

from ..openfoam import (
    detect_openfoam,
    foam_header,
    list_time_dirs,
    parse_check_mesh,
    parse_vof_log,
    read_cell_centers,
    read_internal_scalar,
    read_internal_vector,
    read_patch_area,
    run_foam_cmd,
    write_case_files,
)
from ..postprocess_m2 import R_CHAMBER_M, _basis_perp, _build_3d_interpolator
from ..schema import IN_TO_M, mr02_diesel_props, mr02_gox_props
from .mr02_vof import (
    _cylinder_patch_topo_block,
    _decompose_par_dict,
    _vof_fv_schemes,
    _vof_fv_solution,
    build_mr02_tier2_vof_case,
    load_angled_panel,
)

INJECTOR_DIR = Path("/workspace/mr02/work/sizing/injector")
CFD_ROOT = Path("/workspace/mr02/work/sizing/cfd")

# Design point fixed by the angled-element screen (gen3d_sweep.ZF, Pc = 5 bar).
LEAN25_ID = "lean25"
LEAN25_R_I_IN = 0.165
LEAN25_TD_DEG = -15.0
LEAN25_LAM_DEG = 2.5
LEAN25_CHI_DEG = 35.0
LEAN25_LMAX = 4.0
LEAN25_S_MM = 5.84
LEAN25_ZF_IN = 1.0
LEAN25_PC_PA = 5.0e5

TIER2_END_S = 1.8e-3
TIER2_DX_M = 0.40e-3
TIER2_WRITE_S = 0.3e-3  # snapshots at 1.2, 1.5, 1.8 ms after purgeWrite 3
TIER2_U_DIESEL = 15.76
TIER2_U_GOX = 180.5
N_PROCS = 4

# Avulapati, Anand & Ravikrishna, ICLASS 2012, Contribution 1215.
AVU_D_LIQUID_M = 0.76e-3
AVU_D_GAS_M = 1.1e-3
AVU_INCLUDED_DEG = 90.0
AVU_HALF_DEG = 45.0
AVU_L_OVER_D = 4.0
AVU_GAS_LPM = 10.0
AVU_U_LOW = 5.0
AVU_U_MR02 = 15.76
AVU_END_S = 1.5e-3
AVU_DX_M = 0.30e-3
AVU_NX, AVU_NY, AVU_NZ = 18, 28, 32
AVU_STATION_M = 1.5e-3

# 20 C, 1 atm water. The abstract does not name the liquid.
WATER_RHO = 998.2
WATER_MU = 1.0016e-3
WATER_SIGMA = 0.07275
AIR_T_K = 293.15
AIR_P_PA = 101325.0
AIR_R = 287.058


def tier2_domain_m(panel_id: str) -> tuple[float, float, float, float, float, float]:
    """Domain box used by ``build_mr02_tier2_vof_case`` (meters)."""
    x_min, x_max = -5.0e-3, 16.5e-3
    if panel_id == "e":
        y_min, y_max = -11.5e-3, 12.0e-3
    else:
        y_min, y_max = -11.0e-3, 11.0e-3
    z_min, z_max = 0.0, 20.0e-3
    return x_min, x_max, y_min, y_max, z_min, z_max


def tier2_grid(panel_id: str, dx_m: float) -> tuple[int, int, int]:
    """Cell counts from the same rounding rule as ``build_mr02_tier2_vof_case``."""
    x_min, x_max, y_min, y_max, z_min, z_max = tier2_domain_m(panel_id)
    nx = max(16, int(round((x_max - x_min) / dx_m)))
    ny = max(16, int(round((y_max - y_min) / dx_m)))
    nz = max(16, int(round((z_max - z_min) / dx_m)))
    return nx, ny, nz


def _import_gen3d():
    if str(INJECTOR_DIR) not in sys_path_insert():
        pass
    import gen3d as G
    import gen3d_pick as P

    return G, P


def sys_path_insert() -> list[str]:
    import sys

    if str(INJECTOR_DIR) not in sys.path:
        sys.path.insert(0, str(INJECTOR_DIR))
    return sys.path


def compute_lean25_evaluation() -> dict[str, Any]:
    """Solve the GOX hole (rho, psi) and return the gen3d evaluation dict (inches)."""
    G, _P = _import_gen3d()
    pd, pox, ls = G.loads(LEAN25_PC_PA)
    s_b = LEAN25_S_MM / 25.4
    dd = G.doublet(LEAN25_R_I_IN, LEAN25_TD_DEG, LEAN25_LAM_DEG, LEAN25_CHI_DEG, LEAN25_LMAX)
    solved = G.solve_sb(dd, s_b, LEAN25_ZF_IN, pd, pox, (0.45, 0.55 * LEAN25_LAM_DEG))
    if solved is None:
        raise RuntimeError("gen3d.solve_sb failed for the 2.5 deg lean candidate")
    rho, psi = solved
    ev = G.evaluate(
        LEAN25_R_I_IN,
        LEAN25_TD_DEG,
        LEAN25_LAM_DEG,
        LEAN25_CHI_DEG,
        LEAN25_LMAX,
        psi,
        LEAN25_ZF_IN,
        pd,
        pox,
        ls,
        sol=(s_b, rho),
    )
    if ev is None:
        raise RuntimeError("gen3d.evaluate failed for the 2.5 deg lean candidate")
    return ev


def lean25_angled_row(ev: dict[str, Any] | None = None) -> dict[str, Any]:
    """angled_rows.json record (inches) for ``load_angled_panel``."""
    ev = ev or compute_lean25_evaluation()
    return {
        "r_i": LEAN25_R_I_IN,
        "td": LEAN25_TD_DEG,
        "lam": LEAN25_LAM_DEG,
        "chi": LEAN25_CHI_DEG,
        "lmax": LEAN25_LMAX,
        "psi": ev["psi"],
        "s_b": ev["s_b"],
        "rho": ev["rho"],
        "web_min": ev["web_min"],
        "gap": ev["gap"],
        "H1": ev["H1"],
        "H2": ev["H2"],
        "G": ev["G"],
        "C": ev["C"],
        "I": ev["I"],
    }


def write_lean25_rows(path: Path, ev: dict[str, Any] | None = None) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    row = lean25_angled_row(ev)
    path.write_text(json.dumps({LEAN25_ID: row}, indent=1) + "\n")
    return path


def lean25_frame(rows_path: Path | None = None, ev: dict[str, Any] | None = None) -> dict[str, Any]:
    """Sheet frame in meters, identical construction to ``load_angled_panel``."""
    if rows_path is None:
        rows_path = Path("/tmp/lean25_angled_row.json")
        write_lean25_rows(rows_path, ev)
    elif not Path(rows_path).exists():
        write_lean25_rows(rows_path, ev)
    return load_angled_panel(LEAN25_ID, rows_path)


def lean25_screen(ev: dict[str, Any] | None = None) -> dict[str, Any]:
    """Geometric screen from gen3d / gen3d_pick (not a CFD result)."""
    G, P = _import_gen3d()
    ev = ev or compute_lean25_evaluation()
    feasible = bool(G.feasible(ev))
    packed = dict(ev)
    packed["feasible"] = feasible
    return {
        "feasible": feasible,
        "strict": bool(P.strict_ok(packed)),
        "spacing_score": float(P.score(ev)),
        "web_min_mm": float(ev["web_min"] * 25.4),
        "gap_mm": float(ev["gap"] * 25.4),
        "gap_other_mm": float(ev["gap_other"] * 25.4),
        "graze_deg": float(ev["graze"]),
        "on30": float(ev["on30"]),
        "on20": float(ev["on20"]),
        "hit30": float(ev["hit30"]),
        "cov30": float(ev["cov30"]),
        "clear30_mm": float(ev["clear30"] * 25.4),
        "L1_over_d": float(ev["L1_d"]),
        "L2_over_d": float(ev["L2_d"]),
        "psi_deg": float(ev["psi"]),
        "rho_in": float(ev["rho"]),
        "s_over_ls": float(ev["s_over_ls"]),
    }


def momentum_flux_ratio_j(u_diesel: float = TIER2_U_DIESEL, u_gox: float = TIER2_U_GOX, pc_bar: float = 5.0) -> float:
    liquid = mr02_diesel_props()
    gas = mr02_gox_props(pc_pa=pc_bar * 1e5)
    return (gas.rho * u_gox ** 2) / (liquid.rho * u_diesel ** 2)


def build_lean25_vof_case(case_dir: Path, rows_path: Path, n_procs: int = N_PROCS) -> dict[str, Any]:
    """0.40 mm, 1.8 ms interFoam case. purgeWrite keeps the 1.2/1.5/1.8 ms window."""
    meta = build_mr02_tier2_vof_case(
        case_dir,
        panel_id=LEAN25_ID,
        angled_rows_path=rows_path,
        end_time_s=TIER2_END_S,
        write_interval_s=TIER2_WRITE_S,
        n_procs=n_procs,
        dx_target_m=TIER2_DX_M,
        u_diesel_m_s=TIER2_U_DIESEL,
        u_gox_m_s=TIER2_U_GOX,
        compressible_toggle=False,
    )
    control = case_dir / "system/controlDict"
    control.write_text(control.read_text().replace("purgeWrite 0;", "purgeWrite 3;"))
    # (2 2 1) keeps four subdomains and splits the two long directions.
    (case_dir / "system/decomposeParDict").write_text(_decompose_par_dict(n_procs, (2, 2, 1)))
    return meta


def air_props() -> dict[str, float]:
    """Dry air at 20 C, 1 atm. Viscosity from Sutherland's law (mu_ref at 273.15 K)."""
    rho = AIR_P_PA / (AIR_R * AIR_T_K)
    mu = 1.716e-5 * (AIR_T_K / 273.15) ** 1.5 * (273.15 + 110.4) / (AIR_T_K + 110.4)
    return {"rho": rho, "mu": mu, "nu": mu / rho, "T_K": AIR_T_K, "P_Pa": AIR_P_PA}


def avulapati_point(u_liquid_m_s: float) -> dict[str, Any]:
    """Shared gas-on-sheet hardware at one liquid speed. Gas speed is 10 L/min over the 1.1 mm area."""
    half = math.radians(AVU_HALF_DEG)
    length = AVU_L_OVER_D * AVU_D_LIQUID_M
    z_imp = length * math.cos(half)
    x_h = length * math.sin(half)
    q_m3_s = AVU_GAS_LPM * 1e-3 / 60.0
    area_g = 0.25 * math.pi * AVU_D_GAS_M ** 2
    u_gas = q_m3_s / area_g
    air = air_props()
    rho_l, mu_l, sigma = WATER_RHO, WATER_MU, WATER_SIGMA
    j_ratio = (air["rho"] * u_gas ** 2) / (rho_l * u_liquid_m_s ** 2)
    we = rho_l * u_liquid_m_s ** 2 * AVU_D_LIQUID_M / sigma
    re = rho_l * u_liquid_m_s * AVU_D_LIQUID_M / mu_l
    d_l = np.array([-math.sin(half), 0.0, math.cos(half)])
    return {
        "u_liquid_m_s": u_liquid_m_s,
        "u_gas_m_s": u_gas,
        "d_liquid_m": AVU_D_LIQUID_M,
        "d_gas_m": AVU_D_GAS_M,
        "included_angle_deg": AVU_INCLUDED_DEG,
        "half_angle_deg": AVU_HALF_DEG,
        "l_over_d": AVU_L_OVER_D,
        "free_jet_length_m": length,
        "gas_flow_lpm": AVU_GAS_LPM,
        "gas_flow_m3_s": q_m3_s,
        "gas_area_m2": area_g,
        "z_imp_m": z_imp,
        "x_h_m": x_h,
        "d_liquid": d_l,
        "dx_m": AVU_DX_M,
        "grid": [AVU_NX, AVU_NY, AVU_NZ],
        "x_max_m": AVU_NX * AVU_DX_M,
        "y_max_m": AVU_NY * AVU_DX_M,
        "z_max_m": AVU_NZ * AVU_DX_M,
        "end_time_s": AVU_END_S,
        "station_m": AVU_STATION_M,
        "rho_liquid": rho_l,
        "mu_liquid": mu_l,
        "sigma_liquid": sigma,
        "nu_liquid": mu_l / rho_l,
        "rho_gas": air["rho"],
        "mu_gas": air["mu"],
        "nu_gas": air["nu"],
        "momentum_flux_ratio_J": j_ratio,
        "we_liquid": we,
        "re_liquid": re,
        "liquid": "water_20C_1atm",
        "gas": "air_20C_1atm",
        "kinematic_sheet_reach_mm": (u_liquid_m_s * AVU_END_S - length) * 1e3,
    }


def taylor_hasson_centerline_h(d_m: float, r_m: float, half_angle_deg: float) -> float:
    """Centerline thickness, Taylor (1960) / Hasson & Peck (1964).

    h(psi=0) * r / d^2 = sin(theta)^3 / (4 * (1 - cos(theta))^2),
    with theta the jet half-angle from the sheet plane. Same kernel as
    ``correlations.taylor_hasson_sheet_mass_fraction``.
    """
    th = math.radians(half_angle_deg)
    return (d_m ** 2 / r_m) * (math.sin(th) ** 3) / (4.0 * (1.0 - math.cos(th)) ** 2)


def build_avulapati_case(case_dir: Path, u_liquid_m_s: float, n_procs: int = N_PROCS) -> dict[str, Any]:
    """Quarter-domain gas-on-impinging-sheet. Symmetry on the sheet plane (x=0) and the jet plane (y=0)."""
    spec = avulapati_point(u_liquid_m_s)
    x_max = spec["x_max_m"]
    y_max = spec["y_max_m"]
    z_max = spec["z_max_m"]
    nx, ny, nz = spec["grid"]
    h = np.array([spec["x_h_m"], 0.0, 0.0])
    d_l = spec["d_liquid"]
    d_g = np.array([0.0, 0.0, 1.0])
    u_l = u_liquid_m_s * d_l
    u_g = spec["u_gas_m_s"] * d_g

    files: dict[str, str] = {}
    files["system/blockMeshDict"] = (
        foam_header("dictionary", "blockMeshDict", "system")
        + "scale 1;\n"
        + "vertices (\n"
        + f"    (0 0 0) ({x_max:.6e} 0 0) ({x_max:.6e} {y_max:.6e} 0) (0 {y_max:.6e} 0)\n"
        + f"    (0 0 {z_max:.6e}) ({x_max:.6e} 0 {z_max:.6e}) ({x_max:.6e} {y_max:.6e} {z_max:.6e}) (0 {y_max:.6e} {z_max:.6e})\n"
        + ");\n"
        + f"blocks ( hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1) );\n"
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
        + _cylinder_patch_topo_block("liquidFaces", h, d_l, 0.5 * AVU_D_LIQUID_M)
        + _cylinder_patch_topo_block("gasFaces", np.zeros(3), d_g, 0.5 * AVU_D_GAS_M)
        + ");\n"
    )
    files["system/createPatchDict"] = (
        foam_header("dictionary", "createPatchDict", "system")
        + "pointSync false;\npatches (\n"
        + "    { name liquidInlet; patchInfo { type patch; } constructFrom set; set liquidFaces; }\n"
        + "    { name gasInlet; patchInfo { type patch; } constructFrom set; set gasFaces; }\n"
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
    files["constant/transportProperties"] = (
        foam_header("dictionary", "transportProperties", "constant")
        + "phases (liquid gas);\n"
        + f"liquid {{ transportModel Newtonian; nu [0 2 -1 0 0 0 0] {spec['nu_liquid']:.6e}; rho [1 -3 0 0 0 0 0] {spec['rho_liquid']:.4f}; }}\n"
        + f"gas {{ transportModel Newtonian; nu [0 2 -1 0 0 0 0] {spec['nu_gas']:.6e}; rho [1 -3 0 0 0 0 0] {spec['rho_gas']:.6f}; }}\n"
        + f"sigma [1 0 -2 0 0 0 0] {spec['sigma_liquid']:.6f};\n"
    )
    files["0/alpha.liquid"] = (
        foam_header("volScalarField", "alpha.liquid", "0")
        + "dimensions [0 0 0 0 0 0 0];\ninternalField uniform 0;\n"
        + "boundaryField {\n"
        + "    liquidInlet { type fixedValue; value uniform 1; }\n"
        + "    gasInlet { type fixedValue; value uniform 0; }\n"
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
        + f"    liquidInlet {{ type fixedValue; value uniform ({u_l[0]:.6f} {u_l[1]:.6f} {u_l[2]:.6f}); }}\n"
        + f"    gasInlet {{ type fixedValue; value uniform ({u_g[0]:.6f} {u_g[1]:.6f} {u_g[2]:.6f}); }}\n"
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
        + "    liquidInlet { type fixedFluxPressure; value uniform 0; }\n"
        + "    gasInlet { type fixedFluxPressure; value uniform 0; }\n"
        + "    injectorFace { type fixedFluxPressure; value uniform 0; }\n"
        + "    symSheet { type symmetryPlane; }\n"
        + "    symJet { type symmetryPlane; }\n"
        + "    outlet { type totalPressure; p0 uniform 0; }\n"
        + "}\n"
    )
    files["system/fvSchemes"] = _vof_fv_schemes()
    files["system/fvSolution"] = _vof_fv_solution().replace("alpha.diesel", "alpha.liquid")
    files["system/controlDict"] = (
        foam_header("dictionary", "controlDict", "system")
        + "application interFoam;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\n"
        + f"endTime {AVU_END_S:.6e};\ndeltaT 5e-7;\n"
        + f"writeControl adjustableRunTime;\nwriteInterval {AVU_END_S:.6e};\npurgeWrite 0;\n"
        + "writeFormat ascii;\nwritePrecision 7;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 6;\n"
        + "adjustTimeStep yes;\nmaxCo 0.5;\nmaxAlphaCo 0.5;\nmaxDeltaT 2e-6;\n"
    )
    files["system/decomposeParDict"] = _decompose_par_dict(n_procs, (2, 2, 1))
    write_case_files(case_dir, files, solver="interFoam", use_topo_set=True, n_procs=n_procs)
    stored = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in spec.items()}
    (case_dir / "case_meta.json").write_text(json.dumps(stored, indent=1) + "\n")
    return stored


def _foam_env_dict(of_env) -> dict[str, str]:
    env = os.environ.copy()
    env.update(of_env.env_vars)
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    return env


def prepare_mesh(case_dir: Path, of_env=None, timeout_s: int = 300) -> dict[str, Any]:
    """blockMesh, topoSet, createPatch, checkMesh."""
    of_env = of_env or detect_openfoam()
    steps = [
        (["blockMesh"], "log.blockMesh"),
        (["topoSet"], "log.topoSet"),
        (["createPatch", "-overwrite"], "log.createPatch"),
    ]
    for cmd, log_name in steps:
        rc, log = run_foam_cmd(case_dir, cmd, log_name, of_env, timeout_s=timeout_s)
        if rc != 0:
            raise RuntimeError(f"{cmd[0]} failed in {case_dir}:\n{log[-2000:]}")
    rc, log = run_foam_cmd(case_dir, ["checkMesh"], "log.checkMesh", of_env, timeout_s=timeout_s)
    info = parse_check_mesh(log)
    if rc != 0 or not info["ok"]:
        raise RuntimeError(f"checkMesh failed in {case_dir}: {info}\n{log[-2000:]}")
    return info


def _heartbeat(log_path: Path, proc: subprocess.Popen, label: str) -> None:
    while proc.poll() is None:
        time.sleep(20.0)
        if proc.poll() is not None:
            break
        if not log_path.exists():
            print(f"[{label}] waiting for log", flush=True)
            continue
        text = log_path.read_text(errors="replace")
        times = re.findall(r"^Time = ([0-9.eE+-]+)", text, re.M)
        clocks = re.findall(r"ClockTime = ([0-9.eE+-]+) s", text)
        print(
            f"[{label}] t={times[-1] if times else '?'} s  clock={clocks[-1] if clocks else '?'} s  log={log_path.stat().st_size} B",
            flush=True,
        )


def solve_interfoam(case_dir: Path, n_procs: int = N_PROCS, of_env=None, timeout_s: int = 1500) -> dict[str, Any]:
    """decomposePar, mpirun interFoam -noFunctionObjects, reconstructPar. Solver log is streamed."""
    of_env = of_env or detect_openfoam()
    rc, log = run_foam_cmd(case_dir, ["decomposePar", "-force"], "log.decomposePar", of_env, timeout_s=300)
    if rc != 0:
        raise RuntimeError(f"decomposePar failed in {case_dir}:\n{log[-2000:]}")
    cmd = ["mpirun", "-np", str(n_procs), "stdbuf", "-oL", "-eL", "interFoam", "-parallel", "-noFunctionObjects"]
    log_path = case_dir / "log.interFoam"
    env = _foam_env_dict(of_env)
    t0 = time.monotonic()
    with log_path.open("w") as handle:
        proc = subprocess.Popen(
            cmd,
            cwd=str(case_dir),
            env=env,
            stdout=handle,
            stderr=subprocess.STDOUT,
            start_new_session=True,
        )
        beat = threading.Thread(target=_heartbeat, args=(log_path, proc, case_dir.name), daemon=True)
        beat.start()
        try:
            rc = proc.wait(timeout=timeout_s)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            raise RuntimeError(f"interFoam timed out after {timeout_s}s in {case_dir}") from None
    text = log_path.read_text(errors="replace")
    if rc != 0 or not parse_vof_log(text)["completed"]:
        raise RuntimeError(f"interFoam failed in {case_dir} (rc={rc}):\n{text[-2500:]}")
    rc, rlog = run_foam_cmd(case_dir, ["reconstructPar"], "log.reconstructPar", of_env, timeout_s=400)
    if rc != 0:
        raise RuntimeError(f"reconstructPar failed in {case_dir}:\n{rlog[-2000:]}")
    for proc_dir in case_dir.glob("processor*"):
        if proc_dir.is_dir():
            shutil.rmtree(proc_dir)
    stats = parse_vof_log(text)
    stats["wall_time_s"] = time.monotonic() - t0
    return stats


def case_status(case_dir: Path, end_time_s: float) -> str:
    """Return skip, reconstruct, or full."""
    case_dir = Path(case_dir)
    log_path = case_dir / "log.interFoam"
    if not case_dir.is_dir() or not log_path.exists():
        return "full"
    stats = parse_vof_log(log_path.read_text(errors="replace"))
    if not (stats["completed"] and abs(stats["end_time_s"] - end_time_s) < 1e-5):
        return "full"
    try:
        times = list_time_dirs(case_dir)
    except FileNotFoundError:
        return "reconstruct"
    if any(abs(t - end_time_s) < 1e-5 for t, _ in times):
        return "skip"
    return "reconstruct"


def reconstruct_only(case_dir: Path, of_env=None) -> dict[str, Any]:
    of_env = of_env or detect_openfoam()
    rc, log = run_foam_cmd(case_dir, ["reconstructPar"], "log.reconstructPar", of_env, timeout_s=400)
    if rc != 0:
        raise RuntimeError(f"reconstructPar failed in {case_dir}:\n{log[-2000:]}")
    return parse_vof_log((case_dir / "log.interFoam").read_text(errors="replace"))


def postprocess_lean25(case_dir: Path, geom: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    """Same metric definitions as ``postprocess_mr02_panel``."""
    case_dir = Path(case_dir)
    mesh = parse_check_mesh((case_dir / "log.checkMesh").read_text())
    vof = parse_vof_log((case_dir / "log.interFoam").read_text())
    cc = read_cell_centers(case_dir)
    tdirs = [(t, p) for t, p in list_time_dirs(case_dir) if t >= 1.2e-3 - 1e-5]
    if not tdirs:
        raise RuntimeError(f"No t>=1.2 ms fields in {case_dir}")
    alpha = np.mean([read_internal_scalar(p / "alpha.diesel") for _, p in tdirs], axis=0)
    U = np.mean([read_internal_vector(p / "U") for _, p in tdirs], axis=0)

    interp_a = _build_3d_interpolator(cc, alpha)
    interp_U = _build_3d_interpolator(cc, U)

    rel = cc - geom["I"]
    s_b = rel @ geom["b"]
    s_f = rel @ geom["f"]
    s_n = rel @ geom["n"]

    m_pre = (np.abs(s_b - 3.5e-3) < 0.6e-3) & (np.abs(s_n) < 1.2e-3)
    pre_ok_05 = m_pre & (alpha >= 0.5)
    pre_ok_01 = m_pre & (alpha >= 0.1)
    f_pre_05 = float(np.max(np.abs(s_f[pre_ok_05]))) if np.any(pre_ok_05) else 0.0
    f_pre_01 = float(np.max(np.abs(s_f[pre_ok_01]))) if np.any(pre_ok_01) else 0.0
    phi_pre_05 = math.degrees(math.atan2(f_pre_05, 3.5e-3))
    phi_pre_01 = math.degrees(math.atan2(f_pre_01, 3.5e-3))

    m_post = (s_b > geom["s_b_m"] + 2.0e-3) & (s_b < geom["s_b_m"] + 6.0e-3) & (alpha >= 0.05)
    if not np.any(m_post):
        raise RuntimeError("No post-GOX liquid in the sampling window")
    w_post = alpha[m_post]
    centroid = np.sum(cc[m_post] * w_post[:, None], axis=0) / w_post.sum()
    v_spray = centroid - geom["C"]
    v_spray = v_spray / np.linalg.norm(v_spray)
    deflect_deg = math.degrees(math.acos(min(1.0, float(np.dot(v_spray, geom["b"])))))
    n_shift_mm = float(np.dot(centroid - geom["I"], geom["n"]) * 1e3)

    m_p4 = (np.abs(s_b - (geom["s_b_m"] + 4.0e-3)) < 0.8e-3) & (alpha >= 0.1)
    if np.any(m_p4):
        f_p4 = float(np.percentile(np.abs(s_f[m_p4]), 95))
        phi_post_01 = math.degrees(math.atan2(f_p4, geom["s_b_m"] + 4.0e-3))
    else:
        phi_post_01 = 0.0

    r_ox = 0.5 * (5.0 / 32.0) * IN_TO_M
    u_perp, v_perp = _basis_perp(geom["d_ox"])
    n_grid = 31
    xs_d = np.linspace(-r_ox, r_ox, n_grid)
    Xg, Yg = np.meshgrid(xs_d, xs_d)
    disk = Xg ** 2 + Yg ** 2 <= r_ox ** 2
    origins = geom["G"] + Xg[disk][:, None] * u_perp + Yg[disk][:, None] * v_perp
    L_gc = float(np.linalg.norm(geom["C"] - geom["G"]))
    ts = np.linspace(0.5 * L_gc, L_gc + 6.0e-3, 80)
    pts = origins[:, None, :] + ts[None, :, None] * geom["d_ox"][None, None, :]
    a_rays = interp_a(pts.reshape(-1, 3)).reshape(len(origins), len(ts))
    max_a_per_ray = a_rays.max(axis=1)
    gox_bypass_005_pct = float(np.mean(max_a_per_ray < 0.05) * 100.0)
    gox_bypass_010_pct = float(np.mean(max_a_per_ray < 0.10) * 100.0)

    d_c = (cc - geom["C"]) @ geom["d_ox"]
    u_dox = U @ geom["d_ox"]
    m_down = (np.abs(d_c - 3.0e-3) < 0.6e-3) & (u_dox > 30.0)
    if np.any(m_down):
        mom_all = (1.0 - alpha[m_down]) * (u_dox[m_down] ** 2)
        mom_bypass = mom_all[(alpha[m_down] < 0.05) & (u_dox[m_down] > 90.0)].sum()
        euler_fast_bypass_pct = float(mom_bypass / max(mom_all.sum(), 1e-12) * 100.0)
    else:
        euler_fast_bypass_pct = 0.0

    r_cyl = np.hypot(cc[:, 0], cc[:, 1])
    m_d = (cc[:, 2] >= 4.0e-3) & (cc[:, 2] <= 19.0e-3) & (alpha >= 0.05)
    r_max_d_mm = float(r_cyl[m_d].max() * 1e3) if np.any(m_d) else 0.0
    m_g = (cc[:, 2] >= 4.0e-3) & (cc[:, 2] <= 19.0e-3) & (alpha < 0.05) & (np.linalg.norm(U, axis=1) > 30.0)
    r_max_g_mm = float(r_cyl[m_g].max() * 1e3) if np.any(m_g) else 0.0

    summary = {
        "panel_id": LEAN25_ID,
        "row_key": geom["row_key"],
        "mesh": mesh,
        "vof": vof,
        "snapshots_ms": [round(t * 1e3, 3) for t, _ in tdirs],
        "patch_areas_mm2": {
            p: round(read_patch_area(case_dir, p) * 1e6, 3) for p in ("diesel1", "diesel2", "gox")
        },
        "s_b_mm": round(geom["s_b_m"] * 1e3, 2),
        "graze_deg": round(geom["graze_deg"], 1),
        "phi_pre_alpha05_deg": round(phi_pre_05, 1),
        "phi_pre_alpha01_deg": round(phi_pre_01, 1),
        "phi_post_alpha01_deg": round(phi_post_01, 1),
        "gox_bypass_vof_a005_pct": round(gox_bypass_005_pct, 2),
        "gox_bypass_vof_a010_pct": round(gox_bypass_010_pct, 2),
        "gox_fast_momentum_past_sheet_pct": round(euler_fast_bypass_pct, 1),
        "spray_deflection_deg": round(deflect_deg, 1),
        "sheet_normal_shift_mm": round(n_shift_mm, 2),
        "max_diesel_r_mm": round(r_max_d_mm, 2),
        "diesel_wall_clearance_mm": round(R_CHAMBER_M * 1e3 - r_max_d_mm, 2),
        "max_gox_r_mm": round(r_max_g_mm, 2),
        "gox_wall_clearance_mm": round(R_CHAMBER_M * 1e3 - r_max_g_mm, 2),
        "wall_hit_diesel": bool(r_max_d_mm >= R_CHAMBER_M * 1e3 - 0.5),
        "alpha_min": float(alpha.min()),
        "alpha_max": float(alpha.max()),
    }

    sb_g = np.linspace(-1.5e-3, 13.5e-3, 90)
    sf_g = np.linspace(-8.5e-3, 8.5e-3, 90)
    SB, SF = np.meshgrid(sb_g, sf_g, indexing="ij")
    a_slice = np.zeros_like(SB)
    for sn_v in np.linspace(-3.0e-3, 1.0e-3, 9):
        pts_sl = geom["I"] + SB[..., None] * geom["b"] + SF[..., None] * geom["f"] + sn_v * geom["n"]
        a_sl = interp_a(pts_sl.reshape(-1, 3)).reshape(SB.shape)
        a_slice = np.maximum(a_slice, a_sl)
    plot = {
        "sb_mm": sb_g * 1e3,
        "sf_mm": sf_g * 1e3,
        "alpha": a_slice,
        "s_b_C_mm": geom["s_b_m"] * 1e3,
    }
    return summary, plot


def _max_project(a: np.ndarray, b: np.ndarray, val: np.ndarray, a_edges: np.ndarray, b_edges: np.ndarray) -> np.ndarray:
    grid = np.zeros((len(a_edges) - 1, len(b_edges) - 1))
    if a.size == 0:
        return grid
    ai = np.clip(np.digitize(a, a_edges) - 1, 0, len(a_edges) - 2)
    bi = np.clip(np.digitize(b, b_edges) - 1, 0, len(b_edges) - 2)
    np.maximum.at(grid, (ai, bi), val)
    return grid


def postprocess_avulapati(case_dir: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    """Sheet thickness, plane spreads, normal deflection, and centerline breakup at one snapshot."""
    case_dir = Path(case_dir)
    spec = json.loads((case_dir / "case_meta.json").read_text())
    mesh = parse_check_mesh((case_dir / "log.checkMesh").read_text())
    vof = parse_vof_log((case_dir / "log.interFoam").read_text())
    cc = read_cell_centers(case_dir)
    tdir = [p for t, p in list_time_dirs(case_dir) if abs(t - spec["end_time_s"]) < 1e-5]
    if not tdir:
        tdir = [list_time_dirs(case_dir)[-1][1]]
    time_dir = tdir[-1]
    alpha = read_internal_scalar(time_dir / "alpha.liquid")
    U = read_internal_vector(time_dir / "U")
    x, y, z = cc[:, 0], cc[:, 1], cc[:, 2]
    z_imp = float(spec["z_imp_m"])
    s = z - z_imp
    dx = float(spec["dx_m"])
    station = float(spec["station_m"])
    y_max = float(spec["y_max_m"])
    x_max = float(spec["x_max_m"])

    m_th = (np.abs(s - station) < 0.75 * dx) & (y <= 1.5 * dx)
    h_half = 0.0
    if np.count_nonzero(m_th) >= 3:
        xs = x[m_th]
        als = alpha[m_th]
        # Average alpha on each x-column, then integrate. Quarter domain => full thickness is 2x.
        x_round = np.round(xs / dx) * dx
        cols = []
        for xv in np.unique(x_round):
            cols.append((float(xv), float(als[np.abs(x_round - xv) < 1e-12].mean())))
        cols.sort()
        h_half = float(np.trapezoid([c[1] for c in cols], [c[0] for c in cols]))
    h_cfd = 2.0 * h_half
    h_taylor = taylor_hasson_centerline_h(float(spec["d_liquid_m"]), station, float(spec["half_angle_deg"]))

    m_sp = (np.abs(s - station) < 0.75 * dx) & (alpha >= 0.1)
    m_y = m_sp & (x <= 1.0e-3)
    m_x = m_sp & (y <= 1.0e-3)
    y_half = float(y[m_y].max()) if np.any(m_y) else 0.0
    x_half = float(x[m_x].max()) if np.any(m_x) else 0.0
    phi_sheet = math.degrees(math.atan2(y_half, station))
    phi_jet = math.degrees(math.atan2(x_half, station))

    m_l = (alpha > 0.05) & (s > 0.4e-3)
    if np.any(m_l):
        w = alpha[m_l]
        ux = np.abs(U[m_l, 0])
        uz = U[m_l, 2]
        deflect = math.degrees(math.atan2(float(np.sum(w * ux)), float(np.sum(w * np.maximum(uz, 0.0)))))
        uz_mean = float(np.sum(w * uz) / np.sum(w))
        speed_mean = float(np.sum(w * np.linalg.norm(U[m_l], axis=1)) / np.sum(w))
    else:
        deflect = 0.0
        uz_mean = 0.0
        speed_mean = 0.0

    s_end = float(spec["z_max_m"]) - z_imp - 0.4e-3
    s_bins = np.arange(0.4e-3, max(s_end, 0.5e-3), dx)
    cl = []
    for s0 in s_bins:
        m = (np.abs(s - s0) < 0.55 * dx) & (x <= 0.9e-3) & (y <= 0.9e-3)
        cl.append(float(alpha[m].max()) if np.any(m) else 0.0)
    cl_arr = np.array(cl) if len(cl) else np.zeros(0)
    wet = np.where(cl_arr >= 0.2)[0]
    drop = np.where(cl_arr < 0.1)[0]
    breakup_m = None
    if wet.size and drop.size:
        after = drop[drop > wet[0]]
        if after.size:
            breakup_m = float(s_bins[after[0]])
    liquid_max_s = float(s[alpha > 0.05].max()) if np.any(alpha > 0.05) else 0.0
    window_end = float(s_bins[wet[-1]]) if wet.size else 0.0
    intact = breakup_m is None and wet.size > 0 and window_end >= station

    summary = {
        "mesh": mesh,
        "vof": vof,
        "time_s": float(time_dir.name),
        "u_liquid_m_s": spec["u_liquid_m_s"],
        "u_gas_m_s": spec["u_gas_m_s"],
        "momentum_flux_ratio_J": spec["momentum_flux_ratio_J"],
        "we_liquid": spec["we_liquid"],
        "re_liquid": spec["re_liquid"],
        "station_mm": station * 1e3,
        "h_cfd_mm": h_cfd * 1e3,
        "h_taylor_mm": h_taylor * 1e3,
        "h_cfd_over_taylor": (h_cfd / h_taylor) if h_taylor > 0 else None,
        "phi_sheet_plane_deg": phi_sheet,
        "phi_jet_plane_deg": phi_jet,
        "y_half_mm": y_half * 1e3,
        "x_half_mm": x_half * 1e3,
        "spread_clipped": bool(y_half >= 0.95 * y_max or x_half >= 0.95 * x_max),
        "normal_deflection_deg": deflect,
        "sheet_uz_m_s": uz_mean,
        "liquid_speed_m_s": speed_mean,
        "centerline_breakup_s_mm": None if breakup_m is None else breakup_m * 1e3,
        "centerline_intact_through_window": bool(intact),
        "liquid_max_s_mm": liquid_max_s * 1e3,
        "alpha_min": float(alpha.min()),
        "alpha_max": float(alpha.max()),
        "patch_areas_mm2": {
            "liquidInlet": read_patch_area(case_dir, "liquidInlet") * 1e6,
            "gasInlet": read_patch_area(case_dir, "gasInlet") * 1e6,
        },
        "kinematic_sheet_reach_mm": spec["kinematic_sheet_reach_mm"],
        "dx_mm": dx * 1e3,
        "grid": spec["grid"],
    }

    y_edges = np.linspace(0.0, y_max, 56)
    x_edges = np.linspace(0.0, x_max, 40)
    z_edges = np.linspace(0.0, float(spec["z_max_m"]), 64)
    sheet = _max_project(y[x <= 1.2e-3], z[x <= 1.2e-3], alpha[x <= 1.2e-3], y_edges, z_edges)
    jet = _max_project(x[y <= 1.2e-3], z[y <= 1.2e-3], alpha[y <= 1.2e-3], x_edges, z_edges)
    plot = {
        "y_mm": 0.5 * (y_edges[:-1] + y_edges[1:]) * 1e3,
        "x_mm": 0.5 * (x_edges[:-1] + x_edges[1:]) * 1e3,
        "z_mm": 0.5 * (z_edges[:-1] + z_edges[1:]) * 1e3,
        "alpha_sheet": sheet,
        "alpha_jet": jet,
        "z_imp_mm": z_imp * 1e3,
    }
    return summary, plot


def _round_metrics(raw: dict[str, Any]) -> dict[str, Any]:
    """Round extracted Avulapati metrics for the summary file. Mesh and log stats stay full precision."""
    out = dict(raw)
    for key, nd in (
        ("h_cfd_mm", 4),
        ("h_taylor_mm", 4),
        ("h_cfd_over_taylor", 3),
        ("phi_sheet_plane_deg", 2),
        ("phi_jet_plane_deg", 2),
        ("y_half_mm", 3),
        ("x_half_mm", 3),
        ("normal_deflection_deg", 2),
        ("sheet_uz_m_s", 3),
        ("liquid_speed_m_s", 3),
        ("centerline_breakup_s_mm", 3),
        ("liquid_max_s_mm", 3),
        ("u_gas_m_s", 3),
        ("momentum_flux_ratio_J", 4),
        ("we_liquid", 2),
        ("re_liquid", 1),
        ("kinematic_sheet_reach_mm", 3),
    ):
        if out.get(key) is None:
            continue
        out[key] = round(float(out[key]), nd)
    areas = out.get("patch_areas_mm2") or {}
    out["patch_areas_mm2"] = {k: round(float(v), 4) for k, v in areas.items()}
    return out


COMPARE_KEYS = (
    "phi_pre_alpha05_deg",
    "phi_pre_alpha01_deg",
    "phi_post_alpha01_deg",
    "gox_bypass_vof_a005_pct",
    "gox_bypass_vof_a010_pct",
    "spray_deflection_deg",
    "diesel_wall_clearance_mm",
    "gox_wall_clearance_mm",
    "sheet_normal_shift_mm",
    "wall_hit_diesel",
)


def comparison_block(lean: dict[str, Any], milestone2: dict[str, Any]) -> dict[str, Any]:
    panels_in = milestone2["mr02_tier2_panels"]
    panels: dict[str, Any] = {}
    for pid in ("a", "c", "e"):
        panels[pid] = {k: panels_in[pid][k] for k in COMPARE_KEYS}
    panels["lean25"] = {k: lean[k] for k in COMPARE_KEYS}
    deltas = {}
    for pid in ("a", "c", "e"):
        deltas[pid] = {}
        for key in COMPARE_KEYS:
            lv, bv = panels["lean25"][key], panels[pid][key]
            if isinstance(lv, bool) or isinstance(bv, bool):
                continue
            deltas[pid][key] = round(float(lv) - float(bv), 2)
    order = sorted(("a", "c", "e", "lean25"), key=lambda p: panels[p]["gox_bypass_vof_a005_pct"])
    return {
        "source": "results/milestone2_summary.json",
        "panels": panels,
        "lean25_minus_panel": deltas,
        "bypass_a005_ascending": order,
    }


def vec_list(v: np.ndarray) -> list[float]:
    return [float(x) for x in np.asarray(v, dtype=float)]


def geometry_block(frame: dict[str, Any], ev: dict[str, Any], screen: dict[str, Any]) -> dict[str, Any]:
    return {
        "spec": {
            "lam_deg": LEAN25_LAM_DEG,
            "chi_deg": LEAN25_CHI_DEG,
            "td_deg": LEAN25_TD_DEG,
            "r_I_in": LEAN25_R_I_IN,
            "l_over_d": LEAN25_LMAX,
            "s_mm": LEAN25_S_MM,
            "zf_in": LEAN25_ZF_IN,
            "pc_bar": 5.0,
            "psi_deg": screen["psi_deg"],
            "rho_gox_in": screen["rho_in"],
        },
        "screen": screen,
        "theta_half_deg": frame["theta_half_deg"],
        "graze_deg": frame["graze_deg"],
        "s_b_m": frame["s_b_m"],
        "points_m": {k: vec_list(frame[k]) for k in ("H1", "H2", "G", "C", "I")},
        "unit_vectors": {k: vec_list(frame[k]) for k in ("d1", "d2", "d_ox", "b", "f", "n")},
        "row_key": frame["row_key"],
    }
