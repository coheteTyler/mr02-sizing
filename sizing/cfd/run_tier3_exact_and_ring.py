"""MSE-13: exact-area Tier 3 inlet fix (panels a, c, e) and 3D CFD of the 15/16 in ring.

Part 1. The Tier 3 staircased inlet patches do not have the geometric hole
areas, so with the design jet speed each patch carried mdot * A_patch/A_geom.
Here every inlet velocity is rescaled by A_geom/A_patch so that the patch
volume flow U_n * A_patch equals the design model volume flow, The marker
inlet value s is unchanged, so the marker mass flux s * U_n * A_patch equals
the design stream mass flow. Runs land in
runs/tier3_exact_{a,c,e}.

Part 2. gmsh tet meshes of a 140 mm chamber, panel c inlets (exact-area
corrected), bare and with the 15/16 in (23.812 mm) x 3/16 in (4.762 mm)
central-orifice ring at 1.5 in (38.1 mm) and 2.0 in (50.8 mm).

All CFD numbers are PREDICTED. OpenFOAM v1912 always gets -noFunctionObjects.
"""
from __future__ import annotations

import json
import math
import re
import shutil
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
SIZING = HERE.parent
if str(SIZING) not in sys.path:
    sys.path.insert(0, str(SIZING))

from cfd.geometries import mr02_chamber_mixing as m3  # noqa: E402
from cfd.openfoam import (  # noqa: E402
    detect_openfoam,
    latest_time_dir,
    read_boundary_info,
    read_internal_scalar,
    read_internal_vector,
    read_owner,
    read_patch_area,
    run_foam_cmd,
)

RUNS = HERE / "runs"
MAX_RANKS = 3
OF_DESIGN = 0.022 / 0.078


def ranks(n: int) -> int:
    return max(1, min(int(n), MAX_RANKS))


# ----------------------------------------------------------------- inlet fix
def exact_area_scales(case_dir: Path, panel_id: str, op: dict[str, Any]) -> list[dict[str, Any]]:
    """Velocity scale per inlet so marker mass flow equals the hole design flow.

    The inlet patch is the hole's footprint on the z = 0 face, an ellipse of
    area A_geom / d_z for a hole axis with axial cosine d_z. The face-normal
    speed is U_z = speed * d_z, so the design volume flow through the patch is
    U_z * A_ellipse = speed * A_geom. The staircased patch area A_patch differs
    from A_ellipse, so the scale is A_ellipse / A_patch =
    mdot_design / mdot_imposed, not A_geom / A_patch.
    """
    inlets = m3.element_inlets(panel_id, op)
    rows = []
    for inlet in inlets:
        a_patch = float(read_patch_area(case_dir, inlet["name"]))
        a_geom = float(inlet["area_geom_m2"])
        dz = float(inlet["direction"][2])
        a_ellipse = a_geom / dz
        uz = float(inlet["velocity_m_s"][2])
        marker = float(inlet["s_fuel"] + inlet["s_ox"])
        mdot_imposed = marker * uz * a_patch
        mdot_design = float(inlet["mdot_design_kg_s"])
        scale = mdot_design / mdot_imposed
        rows.append(
            {
                "name": inlet["name"],
                "stream": inlet["stream"],
                "direction_z": dz,
                "area_patch_m2": a_patch,
                "area_geom_m2": a_geom,
                "area_ellipse_m2": a_ellipse,
                "area_ratio_patch_over_ellipse": a_patch / a_ellipse,
                "velocity_scale": scale,
                "speed_original_m_s": float(inlet["speed_m_s"]),
                "speed_corrected_m_s": float(inlet["speed_m_s"]) * scale,
                "marker_kg_m3": marker,
                "mdot_imposed_original_kg_s": mdot_imposed,
                "mdot_design_kg_s": mdot_design,
                "momentum_flux_ratio_corrected_over_design": scale ** 2,
                "jet_momentum_force_ratio_corrected_over_design": scale ** 2,
            }
        )
    return rows


def _scale_uniform_vector(path: Path, name: str, scale: float) -> None:
    txt = path.read_text()
    pat = re.compile(r"(\n\s*" + re.escape(name) + r"\s*\{\s*type fixedValue;\s*value uniform \()([^)]+)(\)\s*;)")
    m = pat.search(txt)
    if not m:
        raise RuntimeError(f"inlet {name} fixedValue not found in {path}")
    vec = [float(v) * scale for v in m.group(2).split()]
    txt = txt[: m.start()] + m.group(1) + " ".join(f"{v:.8e}" for v in vec) + m.group(3) + txt[m.end():]
    path.write_text(txt)


def _scale_uniform_scalar(path: Path, name: str, scale: float) -> None:
    txt = path.read_text()
    pat = re.compile(r"(\n\s*" + re.escape(name) + r"\s*\{\s*type fixedValue;\s*value uniform )([0-9.eE+-]+)(\s*;)")
    m = pat.search(txt)
    if not m:
        raise RuntimeError(f"inlet {name} fixedValue not found in {path}")
    val = float(m.group(2)) * scale
    txt = txt[: m.start()] + m.group(1) + f"{val:.8e}" + m.group(3) + txt[m.end():]
    path.write_text(txt)


def apply_exact_area_fix(case_dir: Path, scales: list[dict[str, Any]]) -> None:
    for row in scales:
        _scale_uniform_vector(case_dir / "0" / "U", row["name"], row["velocity_scale"])
    (case_dir / "exact_area_scales.json").write_text(json.dumps(scales, indent=2) + "\n")


def write_marker_field(case_dir: Path, time_name: str, internal: float, inlets, key: str, scales) -> None:
    """Write marker inlets. Velocity already carries the exact-area correction."""
    txt = m3._scalar_field("T", internal, inlets, key)
    txt = txt.replace('location    "0";\n', f'location    "{time_name}";\n')
    path = case_dir / time_name / "T"
    path.write_text(txt)
    if "ring" in read_boundary_info(case_dir):
        _add_ring_bc(path, "type zeroGradient;")

def imposed_mass_flows(case_dir: Path, panel_id: str, op, scales) -> dict[str, Any]:
    """Marker mass flow s_corr * U_z,corr * A_patch from the written 0/ fields."""
    inlets = m3.element_inlets(panel_id, op)
    utxt = (case_dir / "0" / "U").read_text()
    rows = []
    for inlet in inlets:
        m = re.search(r"\n\s*" + inlet["name"] + r"\s*\{\s*type fixedValue;\s*value uniform \(([^)]+)\)", utxt)
        uz = float(m.group(1).split()[2])
        a = float(read_patch_area(case_dir, inlet["name"]))
        sc = [r for r in scales if r["name"] == inlet["name"]][0]
        q = uz * a
        rows.append(
            {
                "name": inlet["name"],
                "stream": inlet["stream"],
                "Uz_m_s": uz,
                "area_patch_m2": a,
                "Q_m3_s": q,
                "mdot_marker_kg_s": sc["marker_kg_m3"] * q,
                "mdot_design_kg_s": float(inlet["mdot_design_kg_s"]),
            }
        )
    md = sum(r["mdot_marker_kg_s"] for r in rows if r["stream"] == "diesel")
    mg = sum(r["mdot_marker_kg_s"] for r in rows if r["stream"] == "gox")
    return {"inlets": rows, "diesel_kg_s": md, "gox_kg_s": mg, "OF": mg / md}


# ------------------------------------------------------------- exact panels
def build_exact_case(case_dir: Path, panel_id: str, op, of_env, length_m: float, n_procs: int) -> dict[str, Any]:
    if case_dir.exists():
        shutil.rmtree(case_dir)
    meta = m3.build_chamber_mixing_case(case_dir, panel_id, op=op, length_m=length_m, n_procs=ranks(n_procs))
    mesh = m3.prepare_mesh(case_dir, of_env)
    scales = exact_area_scales(case_dir, panel_id, op)
    apply_exact_area_fix(case_dir, scales)
    imposed = imposed_mass_flows(case_dir, panel_id, op, scales)
    return {"meta": meta, "mesh": mesh, "scales": scales, "imposed": imposed}


def check_imposed(imposed: dict[str, Any], op) -> None:
    for stream, key in (("diesel", "mdot_fuel_kg_s"), ("gox", "mdot_ox_kg_s")):
        err = abs(imposed[f"{stream}_kg_s"] - float(op[key])) / float(op[key])
        if err > 0.005:
            raise RuntimeError(f"{stream} imposed mass flow off by {100*err:.3f}%")
    if abs(imposed["OF"] - OF_DESIGN) > 0.002:
        raise RuntimeError(f"imposed O/F {imposed['OF']:.4f} off design")


def solve_markers(case_dir: Path, panel_id: str, op, of_env, flow_time_name: str, scales, scalar_iters: int = 120):
    geo_nut = read_internal_scalar(case_dir / flow_time_name / "nut")
    inlets = m3.element_inlets(panel_id, op)
    start = int(round(float(flow_time_name)))
    out = {}
    fields = {}
    for key, internal, label in (
        ("s_fuel", float(op["sf_equilibrium"]), "fuel_marker"),
        ("s_ox", float(op["so_equilibrium"]), "ox_marker"),
    ):
        end = start + scalar_iters
        end_dir = case_dir / m3._time_name(float(end))
        if end_dir.exists():
            shutil.rmtree(end_dir)
        write_marker_field(case_dir, m3._time_name(float(start)), internal, inlets, key, scales)
        m3._write_scalar_controls(case_dir, start, scalar_iters)
        sol = case_dir / "system/fvSolution"
        sol.write_text(sol.read_text().replace(
            "T { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }",
            "T { solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.01; }"
        ))
        rc, log = run_foam_cmd(case_dir, ["scalarTransportFoam", "-noFunctionObjects"], f"log.scalarTransportFoam.{label}", of_env, timeout_s=900)
        if rc != 0:
            raise RuntimeError(f"scalarTransportFoam failed:\n{log[-2000:]}")
        parsed = m3.parse_solver_log(log)
        f = read_internal_scalar(end_dir / "T")
        fields[key] = f
        shutil.copy2(end_dir / "T", end_dir / key)
        out[label] = {
            "iterations": parsed["iterations"],
            "final_residual_T": parsed["final_residuals"].get("T"),
            "time_dir": end_dir.name,
            "min": float(np.min(f)),
            "max": float(np.max(f)),
        }
        start = end
    return fields["s_fuel"], fields["s_ox"], out, geo_nut


def solved_inlet_flows(case_dir: Path, flow_time: Path, panel_id: str, op, scales) -> dict[str, Any]:
    inlets = m3.element_inlets(panel_id, op)
    smap = {r["name"]: r for r in scales}
    rows = []
    for inlet in inlets:
        q = m3.phi_inflow(case_dir, flow_time, inlet["name"])
        marker = float(inlet["s_fuel"] + inlet["s_ox"])
        rows.append({"name": inlet["name"], "stream": inlet["stream"], "Q_solved_m3_s": q, "mdot_solved_kg_s": marker * q})
    md = sum(r["mdot_solved_kg_s"] for r in rows if r["stream"] == "diesel")
    mg = sum(r["mdot_solved_kg_s"] for r in rows if r["stream"] == "gox")
    return {"inlets": rows, "diesel_kg_s": md, "gox_kg_s": mg, "OF": mg / md}


def run_exact_panel(panel_id: str, n_procs: int = 1, flow_iters: int = 2000, length_m: float = m3.DEFAULT_LENGTH_M) -> dict[str, Any]:
    of_env = detect_openfoam()
    op = m3.mixing_operating_point(5.0)
    case_dir = RUNS / f"tier3_exact_{panel_id}"
    t0 = time.monotonic()
    built = build_exact_case(case_dir, panel_id, op, of_env, length_m, n_procs)
    check_imposed(built["imposed"], op)
    print(f"[exact {panel_id}] imposed OF={built['imposed']['OF']:.5f} diesel={built['imposed']['diesel_kg_s']:.6f} gox={built['imposed']['gox_kg_s']:.6f}", flush=True)
    flow = m3.solve_flow(case_dir, of_env, ranks(n_procs), flow_iters)
    flow["solver"] = "simpleFoam"
    print(f"[exact {panel_id}] simpleFoam done: {flow['final_residuals']} converged={flow['converged']}", flush=True)
    return {"built": built, "flow": flow, "case_dir": str(case_dir), "wall_s": time.monotonic() - t0}


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("stage")
    ap.add_argument("--panel", default="c")
    ap.add_argument("--np", type=int, default=1)
    ap.add_argument("--iters", type=int, default=2000)
    args = ap.parse_args()
    if args.stage == "exact_flow":
        res = run_exact_panel(args.panel, args.np, args.iters)
        (Path(res["case_dir"]) / "flow_stage.json").write_text(json.dumps(res, indent=2, default=str) + "\n")


# ------------------------------------------------------------- ring cases
sys.path.insert(0, str(HERE / "mse13"))
from ring_mesh import R_CHAMBER, R_HOLE, T_RING, make_mesh  # noqa: E402

RING_LENGTH_M = 0.140
RING_CASES = {
    "bare": None,
    "ring_1p5in": 1.5 * 0.0254,
    "ring_2p0in": 2.0 * 0.0254,
}


def _add_ring_bc(path: Path, entry: str) -> None:
    txt = path.read_text()
    marker = "    chamberWall"
    i = txt.index(marker)
    txt = txt[:i] + f"    ring {{ {entry} }}\n" + txt[i:]
    path.write_text(txt)


def build_ring_case(tag: str, n_procs: int = 3, panel_id: str = "c") -> dict[str, Any]:
    of_env = detect_openfoam()
    op = m3.mixing_operating_point(5.0)
    case_dir = RUNS / f"tier3_{tag}_c" if tag != "bare" else RUNS / "tier3_bare_long_c"
    if case_dir.exists():
        shutil.rmtree(case_dir)
    case_dir.mkdir(parents=True)
    z0 = RING_CASES[tag]
    info = make_mesh(case_dir / "chamber.msh", RING_LENGTH_M, z0)
    # Template dictionaries and 0/ fields from the hex builder (length-limited to 80 mm),
    # then swap in the tet mesh and the panel c inlet patches.
    template = RUNS / f"_tmpl_{tag}"
    if template.exists():
        shutil.rmtree(template)
    m3.build_chamber_mixing_case(template, panel_id, op=op, n_procs=ranks(n_procs))
    for sub in ("system", "constant", "0"):
        shutil.copytree(template / sub, case_dir / sub)
    shutil.rmtree(template)
    shutil.rmtree(case_dir / "constant" / "polyMesh", ignore_errors=True)
    rc, log = run_foam_cmd(case_dir, ["gmshToFoam", "chamber.msh"], "log.gmshToFoam", of_env, timeout_s=600)
    if rc != 0:
        raise RuntimeError(log[-2000:])
    for cmd, lg in ((["topoSet"], "log.topoSet"), (["createPatch", "-overwrite"], "log.createPatch")):
        rc, log = run_foam_cmd(case_dir, cmd, lg, of_env, timeout_s=600)
        if rc != 0:
            raise RuntimeError(f"{cmd} failed\n{log[-2000:]}")
    rc, log = run_foam_cmd(case_dir, ["checkMesh"], "log.checkMesh", of_env, timeout_s=600)
    mesh = m3.parse_check_mesh(log) if hasattr(m3, "parse_check_mesh") else {}
    from cfd.openfoam import parse_check_mesh

    mesh = parse_check_mesh(log)
    boundary = case_dir / "constant" / "polyMesh" / "boundary"
    boundary.write_text(re.sub(
        r"(\b(?:ring|chamberWall|injectorFace)\s*\{\s*)type\s+patch;\s*physicalType\s+patch;",
        lambda m: m.group(1) + "type wall; physicalType wall; inGroups 1(wall);",
        boundary.read_text(),
    ))
    if z0 is not None:
        _add_ring_bc(case_dir / "0" / "U", "type noSlip;")
        _add_ring_bc(case_dir / "0" / "p", "type zeroGradient;")
        _add_ring_bc(case_dir / "0" / "k", "type kqRWallFunction; value uniform 1;")
        _add_ring_bc(case_dir / "0" / "omega", "type omegaWallFunction; value uniform 1;")
        _add_ring_bc(case_dir / "0" / "nut", "type nutkWallFunction; value uniform 0;")
        _add_ring_bc(case_dir / "0" / "T", "type zeroGradient;")
    (case_dir / "system" / "decomposeParDict").write_text(m3._decompose(ranks(n_procs)))
    scales = exact_area_scales(case_dir, panel_id, op)
    apply_exact_area_fix(case_dir, scales)
    imposed = imposed_mass_flows(case_dir, panel_id, op, scales)
    check_imposed(imposed, op)
    out = {"case_dir": str(case_dir), "tag": tag, "ring_z0_m": z0, "mesh": mesh, "mesh_log_ok": "Mesh OK" in log,
           "scales": scales, "imposed": imposed, "gmsh": info}
    (case_dir / "build.json").write_text(json.dumps(out, indent=2, default=str) + "\n")
    return out


def finish_exact_panel(panel_id: str, flow_time_name: str | None = None, scalar_iters: int = 120) -> dict[str, Any]:
    of_env = detect_openfoam()
    op = m3.mixing_operating_point(5.0)
    case_dir = RUNS / f"tier3_exact_{panel_id}"
    scales = json.loads((case_dir / "exact_area_scales.json").read_text())
    stage = json.loads((case_dir / "flow_stage.json").read_text())
    flow_time_name = flow_time_name or stage["flow"]["time_dir"]
    geo = m3.read_mesh_fields(case_dir)
    sf, so, sinfo, nut = solve_markers(case_dir, panel_id, op, of_env, flow_time_name, scales, scalar_iters)
    nut_mean = float(np.sum(np.maximum(nut, 0.0) * geo["volumes"]) / np.sum(geo["volumes"]))
    m3._set_dt(case_dir, float(op["nu_m2_s"]), max(nut_mean, float(op["nu_m2_s"])) / float(op["Sc_t"]))
    yf, raw = m3.combine_yf(sf, so)
    scalar_time = latest_time_dir(case_dir)
    m3.write_vol_scalar(scalar_time / "Yf", "Yf", yf, case_dir)
    profiles = m3.extract_profiles(
        geo["centers"], geo["volumes"], yf, m3.wall_cell_ids(case_dir, geo["owner"]),
        stations=m3.Z_STATIONS_M, eps=float(op["of_eps"]),
    )
    solved = solved_inlet_flows(case_dir, case_dir / flow_time_name, panel_id, op, scales)
    out = {
        "panel_id": panel_id,
        "case_dir": str(case_dir),
        "flow": stage["flow"],
        "scales": scales,
        "imposed": stage["built"]["imposed"],
        "solved": solved,
        "mesh": stage["built"]["mesh"],
        "scalar": {**sinfo, "nut_mean_m2_s": nut_mean, "DT_m2_s": max(nut_mean, float(op["nu_m2_s"])) / float(op["Sc_t"]), **raw},
        "axial": profiles["axial"],
        "wall_of": profiles["wall_of"],
        "Yf_min": profiles["Yf_min"],
        "Yf_max": profiles["Yf_max"],
    }
    (case_dir / "exact_result.json").write_text(json.dumps(out, indent=2) + "\n")
    return out


def run_pimple(case_dir: Path, of_env, n_procs: int, end_time: float, start_from: str = "latestTime",
              write_interval: float = 0.00025, max_co: float = 0.8, log_name: str = "log.pimpleFoam") -> dict[str, Any]:
    """Transient URANS continuation (Euler, adjustable dt, maxCo)."""
    case_dir = Path(case_dir)
    n_procs = ranks(n_procs)
    (case_dir / "system" / "controlDict").write_text(
        "FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }\n"
        "application pimpleFoam;\n"
        f"startFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime {end_time};\n"
        "deltaT 1e-6;\nadjustTimeStep yes;\n"
        f"maxCo {max_co};\nwriteControl runTime;\nwriteInterval {write_interval};\n"
        "purgeWrite 0;\nwriteFormat ascii;\nwritePrecision 8;\nwriteCompression off;\n"
        "timeFormat general;\ntimePrecision 8;\nrunTimeModifiable no;\n"
    )
    fs = (case_dir / "system" / "fvSchemes").read_text()
    fs = re.sub(r"ddtSchemes\s*\{[^}]*\}", "ddtSchemes { default Euler; }", fs)
    if "ddtSchemes" not in fs:
        fs = fs.replace("gradSchemes", "ddtSchemes { default Euler; }\ngradSchemes", 1)
    (case_dir / "system" / "fvSchemes").write_text(fs)
    fv = (case_dir / "system" / "fvSolution").read_text()
    if "UFinal" not in fv:
        fv = fv.replace(
            "solvers\n{\n",
            "solvers\n{\n    pFinal { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0; }\n    UFinal { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }\n"
            "    kFinal { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }\n    omegaFinal { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }\n",
            1,
        )
    if "PIMPLE" not in fv:
        fv += "\nPIMPLE\n{\n    nOuterCorrectors 1;\n    nCorrectors 2;\n    nNonOrthogonalCorrectors 1;\n}\n"
    (case_dir / "system" / "fvSolution").write_text(fv)
    (case_dir / "system" / "decomposeParDict").write_text(m3._decompose(n_procs))
    # Steady iteration counters are written as time directories (e.g. 2000). Move the
    # converged steady field to time 0 so the transient clock starts at 0 s.
    positives = [p for p in case_dir.iterdir() if p.is_dir() and re.match(r"^[0-9]+(\.[0-9]+)?$", p.name) and float(p.name) > 0]
    latest = max(positives, key=lambda p: float(p.name)) if positives else None
    if latest is not None and float(latest.name) >= 1.0:
        for p in case_dir.iterdir():
            if p.is_dir() and re.match(r"^[0-9]+(\.[0-9]+)?$", p.name) and p.name != "0":
                if p.name == latest.name:
                    shutil.rmtree(case_dir / "0")
                    shutil.copytree(p, case_dir / "0")
                shutil.rmtree(p)
        for f in (case_dir / "0").iterdir():
            if f.is_file():
                f.write_text(f.read_text().replace(f'location    "{latest.name}";', 'location    "0";'))
        shutil.rmtree(case_dir / "0" / "uniform", ignore_errors=True)
    for p in case_dir.glob("processor*"):
        shutil.rmtree(p)
    t0 = time.monotonic()
    if n_procs > 1:
        rc, log = run_foam_cmd(case_dir, ["decomposePar", "-force"], "log.decomposePar.tr", of_env, timeout_s=600)
        if rc != 0:
            raise RuntimeError(log[-2000:])
        rc, log = run_foam_cmd(case_dir, ["mpirun", "-np", str(n_procs), "pimpleFoam", "-parallel", "-noFunctionObjects"], log_name, of_env, timeout_s=20000)
        if rc != 0:
            raise RuntimeError(log[-3000:])
        rc, log_r = run_foam_cmd(case_dir, ["reconstructPar", "-newTimes"], "log.reconstructPar.tr", of_env, timeout_s=3000)
        if rc != 0:
            raise RuntimeError(log_r[-2000:])
        for p in case_dir.glob("processor*"):
            shutil.rmtree(p)
    else:
        rc, log = run_foam_cmd(case_dir, ["pimpleFoam", "-noFunctionObjects"], log_name, of_env, timeout_s=20000)
        if rc != 0:
            raise RuntimeError(log[-3000:])
    return {"wall_s": time.monotonic() - t0, "n_procs": n_procs, "end_time": end_time}


def solve_steady_parallel(case_dir: Path, of_env, n_procs: int, flow_iters: int, log_name: str = "log.simpleFoam") -> dict[str, Any]:
    case_dir = Path(case_dir)
    n_procs = ranks(n_procs)
    (case_dir / "system" / "controlDict").write_text(m3._control("simpleFoam", flow_iters, flow_iters))
    (case_dir / "system" / "decomposeParDict").write_text(m3._decompose(n_procs))
    for p in case_dir.glob("processor*"):
        shutil.rmtree(p)
    t0 = time.monotonic()
    rc, log = run_foam_cmd(case_dir, ["decomposePar", "-force"], "log.decomposePar", of_env, timeout_s=900)
    if rc != 0:
        raise RuntimeError(log[-2000:])
    rc, log = run_foam_cmd(case_dir, ["mpirun", "-np", str(n_procs), "simpleFoam", "-parallel", "-noFunctionObjects"], log_name, of_env, timeout_s=30000)
    if rc != 0:
        raise RuntimeError(log[-3000:])
    rc, lr = run_foam_cmd(case_dir, ["reconstructPar", "-latestTime"], "log.reconstructPar", of_env, timeout_s=3000)
    if rc != 0:
        raise RuntimeError(lr[-2000:])
    for p in case_dir.glob("processor*"):
        shutil.rmtree(p)
    parsed = m3.parse_solver_log(log)
    final = parsed["final_residuals"]
    limits = {"p": 2.5e-3, "Ux": 1.0e-3, "Uy": 1.0e-3, "Uz": 1.0e-3, "k": 1.0e-3, "omega": 1.0e-3}
    return {
        "solver": "simpleFoam",
        "iterations": parsed["iterations"],
        "final_residuals": final,
        "continuity_sum_local": parsed["continuity_sum_local"],
        "continuity_global": parsed["continuity_global"],
        "converged": bool(final) and all(final.get(k, 1.0) <= lim for k, lim in limits.items()),
        "time_dir": latest_time_dir(case_dir).name,
        "wall_s": time.monotonic() - t0,
        "n_procs": n_procs,
    }
