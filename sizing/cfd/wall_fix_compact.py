"""Compact 3D VOF study of a wall-safe panel c variant. All CFD results PREDICTED."""
from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

CFD_ROOT = Path(__file__).resolve().parent
SIZING_ROOT = CFD_ROOT.parent
sys.path.insert(0, str(SIZING_ROOT))
sys.path.insert(0, str(SIZING_ROOT / "injector"))

from cfd.geometries.mr02_vof import build_mr02_tier2_vof_case, load_angled_panel
from cfd.openfoam import (
    detect_openfoam, foam_header, list_time_dirs, parse_check_mesh,
    read_cell_centers, read_internal_scalar, read_patch_area,
)
from cfd.postprocess_m2 import _basis_perp
from cfd.schema import IN_TO_M, mr02_diesel_props, mr02_gox_props

ROWS_PATH = CFD_ROOT / "wall_fix" / "panel_c_wall_fix_rows.json"
RUNS_DIR = CFD_ROOT / "runs"
SUMMARY_PATH = CFD_ROOT / "wall_fix" / "panel_c_wall_fix_summary.json"
PLOT_PATH = CFD_ROOT / "wall_fix" / "panel_c_wall_fix.png"
R_MM = 15.875
FIXED = "D_narrow_inward"
FIXED_SPEC = dict(r_i=9 / 64, td=-5, lam=0, chi=40, lmax=4.0, s_b=0.28, half_angle=15.0)
N_PROCS = 4
END_TIME = 1.8e-3

# Local coordinates: first axis normal to the projected fan, second along the projected fan.
# Each segment is (start mm, end mm, coarse cell count). The central fan and inlet
# region is resolved more finely than the outer margins.
SEGMENTS = (
    ((-8.4, -4.8, 3), (-4.8, 8.4, 21), (8.4, 11.4, 4)),
    ((-16.2, -10.8, 5), (-10.8, 10.8, 34), (10.8, 16.2, 5)),
    ((0.0, 19.8, 30),),
)
BOX_MM = tuple(v for axis in SEGMENTS for v in (axis[0][0], axis[-1][1]))
SCALES = {"coarse": 1.0, "medium": 4.0 / 3.0, "fine": 16.0 / 9.0}


def segment_counts(grid):
    return [[int(round(n * SCALES[grid])) for _, _, n in axis] for axis in SEGMENTS]


GRIDS = {g: tuple(sum(c) for c in segment_counts(g)) for g in SCALES}
MAX_CO = 1.0
MAX_ALPHA_CO = 1.0


def add_fixed_geometry():
    import gen3d as G
    import gen3d_pick as P

    rows = json.loads(ROWS_PATH.read_text())
    sp = FIXED_SPEC
    Pd, Pox, ls = G.loads(5e5)
    Pd *= math.cos(math.radians(sp["half_angle"])) / math.cos(math.radians(30.0))
    previous_half = G.HALF
    G.HALF = math.radians(sp["half_angle"])
    try:
        return _add_fixed_geometry(G, P, rows, sp, Pd, Pox, ls)
    finally:
        G.HALF = previous_half


def _add_fixed_geometry(G, P, rows, sp, Pd, Pox, ls):
    dd = G.doublet(sp["r_i"], sp["td"], sp["lam"], sp["chi"], sp["lmax"])
    rho, psi = json.loads(ROWS_PATH.read_text())[FIXED]["rho"], json.loads(ROWS_PATH.read_text())[FIXED]["psi"]
    res = G.resultant(dd, *G.gox(dd, sp["s_b"], rho, psi)[1:], Pd, Pox)
    e = G.evaluate(sp["r_i"], sp["td"], sp["lam"], sp["chi"], sp["lmax"], psi,
                   res["z_axis"], Pd, Pox, ls, sol=(sp["s_b"], rho))
    Gp, C, d = G.gox(dd, sp["s_b"], rho, psi)
    e["feasible"] = bool(G.feasible(e))
    if not e["feasible"]:
        raise RuntimeError("Fixed geometry violates injector feasibility rules")
    rows[FIXED] = dict(
        **sp, psi=float(psi), rho=float(rho), web_min=float(e["web_min"]), gap=float(e["gap"]),
        H1=dd["H1"].tolist(), H2=dd["H2"].tolist(), G=Gp.tolist(), C=C.tolist(), I=dd["I"].tolist(),
    )
    ROWS_PATH.write_text(json.dumps(rows, indent=2))
    return rows


def rotation(geom):
    f = np.array([geom["f"][0], geom["f"][1], 0.0])
    f /= np.linalg.norm(f)
    q = np.array([f[1], -f[0], 0.0])
    # Put the GOX inlet on the positive normal side, independent of the sign of f.
    if q @ (geom["G"] - geom["I"]) < 0:
        q, f = -q, -f
    return np.array([q, f, [0.0, 0.0, 1.0]])


def case_path(grid):
    return RUNS_DIR / f"wallfix_D_recheck_{grid}"


def run(case, cmd, logname, timeout=1800):
    envinfo = detect_openfoam()
    env = os.environ.copy()
    env.update(envinfo.env_vars)
    env["OMP_NUM_THREADS"] = "1"
    with (case / logname).open("w") as fh:
        if envinfo.env_vars:
            p = subprocess.run(cmd, cwd=case, env=env, stdout=fh, stderr=subprocess.STDOUT, timeout=timeout)
        else:
            import shlex
            s = f"source {envinfo.bashrc} && " + " ".join(shlex.quote(c) for c in cmd)
            p = subprocess.run(["bash", "-c", s], cwd=case, env=env, stdout=fh, stderr=subprocess.STDOUT, timeout=timeout)
    if p.returncode:
        raise RuntimeError(f"{cmd} failed ({p.returncode}); see {case / logname}")


def solve(grid, end_time=END_TIME):
    case = case_path(grid)
    if case.exists():
        raise RuntimeError(f"{case} already exists; refusing to overwrite")
    geom = load_angled_panel(FIXED, ROWS_PATH)
    T = rotation(geom)
    dims = GRIDS[grid]
    h = (np.prod([(BOX_MM[2*i+1]-BOX_MM[2*i]) for i in range(3)]) / np.prod(dims)) ** (1/3)
    build_mr02_tier2_vof_case(
        case, panel_id=FIXED, angled_rows_path=ROWS_PATH,
        u_diesel_m_s=15.76, u_gox_m_s=180.5, pc_bar=5.0,
        liquid=mr02_diesel_props(), gas=mr02_gox_props(5e5),
        end_time_s=end_time, write_interval_s=0.15e-3, n_procs=N_PROCS, dx_target_m=h*1e-3,
    )
    coords = [[axis[0][0]] + [seg[1] for seg in axis] for axis in SEGMENTS]
    counts = segment_counts(grid)
    ids = {}
    vertices = []
    for k, z in enumerate(coords[2]):
        for j, y in enumerate(coords[1]):
            for i, x in enumerate(coords[0]):
                ids[i, j, k] = len(vertices)
                vertices.append(T.T @ (np.array([x, y, z]) * 1e-3))
    blocks, face, outlet = [], [], []
    for k in range(len(counts[2])):
        for j in range(len(counts[1])):
            for i in range(len(counts[0])):
                v = [ids[i,j,k], ids[i+1,j,k], ids[i+1,j+1,k], ids[i,j+1,k],
                     ids[i,j,k+1], ids[i+1,j,k+1], ids[i+1,j+1,k+1], ids[i,j+1,k+1]]
                blocks.append(f"hex ({' '.join(map(str,v))}) ({counts[0][i]} {counts[1][j]} {counts[2][k]}) simpleGrading (1 1 1)")
                def add(dst, ix):
                    dst.append("(" + " ".join(str(v[n]) for n in ix) + ")")
                if k == 0: add(face, (0,3,2,1))
                if k == len(counts[2])-1: add(outlet, (4,5,6,7))
                if i == 0: add(outlet, (0,4,7,3))
                if i == len(counts[0])-1: add(outlet, (1,2,6,5))
                if j == 0: add(outlet, (0,1,5,4))
                if j == len(counts[1])-1: add(outlet, (3,7,6,2))
    verts = "\n".join("    (%.9e %.9e %.9e)" % tuple(v) for v in vertices)
    nl = "\n"
    (case / "system/blockMeshDict").write_text(
        foam_header("dictionary", "blockMeshDict", "system")
        + f"scale 1;{nl}vertices ({nl}{verts}{nl});{nl}"
        + "blocks (" + nl + nl.join(blocks) + nl + ");" + nl + "edges ();" + nl
        + "boundary (" + nl
        + " injectorFace { type wall; faces (" + " ".join(face) + "); }" + nl
        + " outlet { type patch; faces (" + " ".join(outlet) + "); }" + nl
        + ");" + nl + "mergePatchPairs ();" + nl
    )
    ctrl = case / "system/controlDict"
    import re
    txt = ctrl.read_text()
    txt = re.sub(r"(?m)^maxCo .*;", f"maxCo {MAX_CO};", txt)
    txt = re.sub(r"(?m)^maxAlphaCo .*;", f"maxAlphaCo {MAX_ALPHA_CO};", txt)
    ctrl.write_text(txt)
    (case / "system/decomposeParDict").write_text(
        foam_header("dictionary", "decomposeParDict", "system")
        + "numberOfSubdomains 4;\nmethod simple;\nsimpleCoeffs { n (1 2 2); delta 0.001; }\n"
    )
    (case / "case_meta.json").write_text(json.dumps(dict(
        status="PREDICTED", geometry=FIXED, grid=grid, dims=list(dims),
        local_box_mm=list(BOX_MM), rotation=T.tolist(), h_mm=float(h),
        end_time_s=end_time, mpi_ranks=N_PROCS,
    ), indent=2))
    for cmd in [
        ["blockMesh", "-noFunctionObjects"],
        ["topoSet", "-noFunctionObjects"],
        ["createPatch", "-overwrite", "-noFunctionObjects"],
        ["checkMesh", "-noFunctionObjects"],
        ["decomposePar", "-force", "-noFunctionObjects"],
    ]:
        run(case, cmd, f"log.{cmd[0]}", 600)
    areas = {p: read_patch_area(case, p) for p in ("diesel1", "diesel2", "gox")}
    for name, area in areas.items():
        direction = {"diesel1": "d1", "diesel2": "d2", "gox": "d_ox"}[name]
        diameter = (5 / 32 if name == "gox" else 1 / 16) * IN_TO_M
        expected = math.pi * diameter**2 / 4 / abs(float(geom[direction][2]))
        if not 0.5 <= area / expected <= 1.5:
            raise RuntimeError(f"{case.name}: invalid {name} inlet area {area:.6e}, expected {expected:.6e}")
    print(f"[mesh] {grid}: {dims}, {int(np.prod(dims))} cells, h={h:.4f} mm", flush=True)
    t0 = time.monotonic()
    run(case, ["mpirun", "--oversubscribe", "-np", "4", "interFoam", "-parallel", "-noFunctionObjects"], "log.interFoam")
    run(case, ["reconstructPar", "-noFunctionObjects"], "log.reconstructPar", 900)
    meta = json.loads((case / "case_meta.json").read_text())
    meta["wall_time_s"] = time.monotonic() - t0
    (case / "case_meta.json").write_text(json.dumps(meta, indent=2))
    for p in case.glob("processor*"):
        shutil.rmtree(p)
    print(f"[solved] {grid}: {meta['wall_time_s']:.1f} s", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("grids", nargs="+", choices=list(GRIDS))
    ap.add_argument("--end-ms", type=float, default=1.8)
    args = ap.parse_args()
    if FIXED not in json.loads(ROWS_PATH.read_text()):
        add_fixed_geometry()
    for g in args.grids:
        solve(g, args.end_ms * 1e-3)
