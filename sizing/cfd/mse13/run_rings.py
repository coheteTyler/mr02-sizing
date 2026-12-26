"""Sequential 3-rank RANS and parallel marker transport for the ring study."""
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

CFD = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CFD.parent))
sys.path.insert(0, str(CFD / "mse13"))
from cfd import run_tier3_exact_and_ring as r
from cfd.openfoam import read_patch_flux

CASES = {
    "ring_1p5in": (r.RUNS / "tier3_ring_1p5in_c", 1.5 * 0.0254),
    "ring_2p0in": (r.RUNS / "tier3_ring_2p0in_c", 2.0 * 0.0254),
    "bare": (r.RUNS / "tier3_bare_long_c", None),
}
LIMITS = {"p": 2.5e-3, "Ux": 1e-3, "Uy": 1e-3, "Uz": 1e-3, "k": 1e-3, "omega": 1e-3}
ENV = r.detect_openfoam()


def run(c, cmd, log, timeout=3600):
    if any(x.endswith("Foam") for x in cmd) and "-noFunctionObjects" not in cmd:
        raise RuntimeError(f"missing -noFunctionObjects: {cmd}")
    env = os.environ.copy()
    env.update(ENV.env_vars)
    with open(c / log, "w") as f:
        if ENV.env_vars:
            p = subprocess.run(cmd, cwd=c, env=env, stdout=f, stderr=subprocess.STDOUT, timeout=timeout)
        else:
            p = subprocess.run(["bash", "-c", f"source {ENV.bashrc} && " + " ".join(cmd)],
                               cwd=c, env=env, stdout=f, stderr=subprocess.STDOUT, timeout=timeout)
    text = (c / log).read_text(errors="replace")
    if p.returncode:
        raise RuntimeError(f"{cmd} failed in {c}:\n{text[-3000:]}")
    return text


def mpi(solver):
    return ["mpirun", "-np", "3", solver, "-parallel", "-noFunctionObjects"]


def clean_processors(c):
    for p in c.glob("processor*"):
        shutil.rmtree(p)


def add_convergence(path, limits):
    s = path.read_text()
    s = re.sub(r"\s*residualControl\s*\{[^}]*\}", "", s)
    body = " ".join(f"{k} {v:g};" for k, v in limits.items())
    s = s.replace("SIMPLE\n{", "SIMPLE\n{\n    residualControl { " + body + " }")
    path.write_text(s)


def flow(tag, max_iters=1200, restart=False):
    c, z0 = CASES[tag]
    clean_processors(c)
    start = 0
    previous = None
    if restart:
        previous = json.loads((c / "flow_stage.json").read_text())
        start = int(previous["time_dir"])
        for d in list(c.iterdir()):
            if d.is_dir() and re.fullmatch(r"\d+", d.name) and int(d.name) > start:
                shutil.rmtree(d)
        (c / str(start) / "T").unlink(missing_ok=True)
        shutil.copy2(c / "system/fvSolution", c / "system/fvSolution.scalar")
        shutil.copy2(c / "system/fvSolution.flow", c / "system/fvSolution")
        shutil.copy2(c / "log.simpleFoam", c / f"log.simpleFoam.0to{start}")
    (c / "system/controlDict").write_text(
        r.m3._control("simpleFoam", max_iters, 100, start_time=start, purge_write=2))
    (c / "system/decomposeParDict").write_text(r.m3._decompose(3))
    add_convergence(c / "system/fvSolution", {**LIMITS, "U": 1e-3})
    shutil.copy2(c / "system/fvSolution", c / "system/fvSolution.flow")
    t0 = time.time()
    dec = ["decomposePar", "-force"]
    if restart:
        dec += ["-time", str(start)]
    run(c, dec, "log.decomposePar")
    log = run(c, mpi("simpleFoam"), "log.simpleFoam")
    run(c, ["reconstructPar", "-latestTime"], "log.reconstructPar")
    clean_processors(c)
    parsed = r.m3.parse_solver_log(log)
    final = parsed["final_residuals"]
    out = {
        "solver": "simpleFoam",
        "iterations": start + parsed["iterations"],
        "final_residuals": final,
        "continuity_sum_local": parsed["continuity_sum_local"],
        "continuity_global": parsed["continuity_global"],
        "converged": all(final.get(k, 1.0) <= v for k, v in LIMITS.items()),
        "time_dir": r.latest_time_dir(c).name,
        "wall_s": time.time() - t0 + (previous["wall_s"] if previous else 0),
        "n_procs": 3,
    }
    (c / "flow_stage.json").write_text(json.dumps(out, indent=2) + "\n")
    print(tag, "flow", json.dumps(out), flush=True)
    return out


def patch_values(path, patch):
    txt = Path(path).read_text()
    m = re.search(rf"\b{patch}\s*\{{([^}}]*)\}}", txt, re.S)
    if not m:
        raise ValueError(f"{patch} not in {path}")
    b = m.group(1)
    nu = re.search(r"(?<!inletValue)\bvalue\s+nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)", b, re.S)
    if nu:
        return np.fromstring(nu.group(2), sep=" ")
    u = re.search(r"(?<!inletValue)\bvalue\s+uniform\s+([0-9.eE+-]+)\s*;", b)
    if u:
        return np.array([float(u.group(1))])
    raise ValueError(f"no value for {patch} in {path}")


def expand(a, n):
    return np.full(n, a[0]) if a.size == 1 else a


def marker_balance(c, flow_time, marker_file):
    op = r.m3.mixing_operating_point(5.0)
    inlets = r.m3.element_inlets("c", op)
    b = r.read_boundary_info(c)
    phi = c / str(flow_time) / "phi"
    out = {"diesel": 0.0, "gox": 0.0}
    for inlet in inlets:
        n = b[inlet["name"]][0]
        q = expand(read_patch_flux(phi, inlet["name"]), n)
        s = expand(patch_values(marker_file, inlet["name"]), n)
        out[inlet["stream"]] -= float(np.sum(q * s))
    n = b["outlet"][0]
    q = expand(read_patch_flux(phi, "outlet"), n)
    s = expand(patch_values(marker_file, "outlet"), n)
    out["outlet"] = float(np.sum(q * s))
    return out


def scalars(tag, n_iter=300):
    from mesh_geom import cell_geometry
    c, z0 = CASES[tag]
    op = r.m3.mixing_operating_point(5.0)
    flow_info = json.loads((c / "flow_stage.json").read_text())
    ft = flow_info["time_dir"]
    start = int(float(ft))
    scales = json.loads((c / "exact_area_scales.json").read_text())
    inlets = r.m3.element_inlets("c", op)
    g = cell_geometry(c)
    nut = r.read_internal_scalar(c / ft / "nut")
    nut_mean = float(np.sum(np.maximum(nut, 0) * g["volumes"]) / np.sum(g["volumes"]))
    del g
    dt = max(nut_mean, float(op["nu_m2_s"])) / float(op["Sc_t"])
    r.m3._set_dt(c, float(op["nu_m2_s"]), dt)
    fields, info = {}, {}
    for key, internal, label in (
        ("s_fuel", float(op["sf_equilibrium"]), "fuel_marker"),
        ("s_ox", float(op["so_equilibrium"]), "ox_marker"),
    ):
        end = start + n_iter
        if (c / str(end)).exists():
            shutil.rmtree(c / str(end))
        r.write_marker_field(c, str(start), internal, inlets, key, scales)
        r.m3._write_scalar_controls(c, start, n_iter)
        (c / "system/controlDict").write_text(
            r.m3._control("scalarTransportFoam", end, n_iter, start_time=start, purge_write=1))
        add_convergence(c / "system/fvSolution", {"T": 1e-6})
        sol = c / "system/fvSolution"
        sol.write_text(sol.read_text().replace(
            "T { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }",
            "T { solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.01; }"))
        clean_processors(c)
        run(c, ["decomposePar", "-force", "-time", str(start)], f"log.decomposePar.{label}")
        log = run(c, mpi("scalarTransportFoam"), f"log.scalarTransportFoam.{label}")
        run(c, ["reconstructPar", "-latestTime"], f"log.reconstructPar.{label}")
        clean_processors(c)
        final = r.latest_time_dir(c)
        fields[key] = r.read_internal_scalar(final / "T")
        shutil.copy2(final / "T", final / key)
        parsed = r.m3.parse_solver_log(log)
        info[label] = {
            "time_dir": final.name,
            "iterations": parsed["iterations"],
            "final_residual_T": parsed["final_residuals"].get("T"),
            "min": float(fields[key].min()),
            "max": float(fields[key].max()),
            "balance_kg_s": marker_balance(c, ft, final / key),
        }
        print(tag, label, json.dumps(info[label]), flush=True)
        start = int(float(final.name))
    yf, raw = r.m3.combine_yf(fields["s_fuel"], fields["s_ox"])
    final = r.latest_time_dir(c)
    r.m3.write_vol_scalar(final / "Yf", "Yf", yf, c)
    out = {"flow_time": ft, "scalar_time": final.name, "nut_mean_m2_s": nut_mean,
           "DT_m2_s": dt, "markers": info, **raw}
    (c / "scalar_stage.json").write_text(json.dumps(out, indent=2) + "\n")
    return out


if __name__ == "__main__":
    action = sys.argv[1]
    for tag in sys.argv[2:] or list(CASES):
        if action in ("flow", "all"):
            flow(tag)
        if action == "restart":
            flow(tag, restart=True)
            scalars(tag)
        if action in ("scalar", "all"):
            scalars(tag)
