"""Build one MR-02 cold-flow VOF sweep case from checked-in repo files.

Two geometries, both rebuilt from scratch (no dependence on runs/):
  baseline_panel_c : original panel c, axis-aligned box, built by
                     cfd.geometries.mr02_vof.build_mr02_tier2_vof_case
                     (same generator as panel_c_gci_coarse / mr02_tier2_panel_c / panel_c_gci_fine).
  geometry_D       : Geometry D (D_narrow_inward), fan-aligned compact box, same
                     blockMesh construction as cfd/wall_fix_compact.py.

Pc off-design follows run_panel_c_gci_offdesign.py: constant mass flow, so the
diesel velocity is unchanged and u_gox = 180.5 * 5 / Pc; GOX density and
viscosity come from mr02_gox_props(Pc).

Every case carries the passive GOX tracer Y_gox (solver interFoamGox).

All paths are resolved from this file's location (repo-relative) or from the
MR02_REPO environment variable. All CFD results are PREDICTED.
"""
from __future__ import annotations

import json
import math
import os
import re
import sys
from pathlib import Path

import numpy as np

SWEEP_DIR = Path(__file__).resolve().parent
CFD_ROOT = SWEEP_DIR.parent
SIZING_ROOT = CFD_ROOT.parent
REPO_ROOT = Path(os.environ.get("MR02_REPO", SIZING_ROOT.parent)).resolve()

for p in (str(SIZING_ROOT), str(SIZING_ROOT / "injector")):
    if p not in sys.path:
        sys.path.insert(0, p)

from cfd.geometries.mr02_vof import build_mr02_tier2_vof_case, load_angled_panel  # noqa: E402
from cfd.openfoam import foam_header  # noqa: E402
from cfd.schema import IN_TO_M, mr02_diesel_props, mr02_gox_props  # noqa: E402

ANGLED_ROWS = SIZING_ROOT / "injector" / "angled_rows.json"
D_ROWS = CFD_ROOT / "wall_fix" / "panel_c_wall_fix_rows.json"

R_WALL_MM = 16.2305  # NPS 1-1/4 Sch 80S, ID 1.278 in (32.461 mm)
D_DIESEL_IN = 1.0 / 16.0
D_GOX_IN = 5.0 / 32.0
U_DIESEL_NOM = 15.76
U_GOX_NOM = 180.5
PC_NOM_BAR = 5.0

# Geometry D compact domain, copied from wall_fix_compact.py (local coordinates,
# first axis normal to the projected fan, second along the projected fan).
D_SEGMENTS = (
    ((-8.4, -4.8, 3), (-4.8, 8.4, 21), (8.4, 11.4, 4)),
    ((-16.2, -10.8, 5), (-10.8, 10.8, 34), (10.8, 16.2, 5)),
    ((0.0, 19.8, 30),),
)
D_BOX_MM = tuple(v for axis in D_SEGMENTS for v in (axis[0][0], axis[-1][1]))
D_SCALES = {"coarse": 1.0, "medium": 4.0 / 3.0, "fine": 16.0 / 9.0}
D_GEOMETRY = "D_narrow_inward"

# Baseline panel c grids: dx targets used for panel_c_gci_coarse (0.55 mm),
# mr02_tier2_panel_c (0.40 mm) and panel_c_gci_fine (0.30 mm).
BASE_DX_MM = {"coarse": 0.55, "medium": 0.40, "fine": 0.30}

GEOMETRIES = ("baseline_panel_c", "geometry_D")
GRIDS = ("coarse", "medium", "fine")


def d_segment_counts(grid: str):
    return [[int(round(n * D_SCALES[grid])) for _, _, n in axis] for axis in D_SEGMENTS]


def d_rotation(geom) -> np.ndarray:
    f = np.array([geom["f"][0], geom["f"][1], 0.0])
    f /= np.linalg.norm(f)
    q = np.array([f[1], -f[0], 0.0])
    if q @ (geom["G"] - geom["I"]) < 0:
        q, f = -q, -f
    return np.array([q, f, [0.0, 0.0, 1.0]])


def flow_point(pc_bar: float) -> dict:
    """Constant-mass-flow off-design point (run_panel_c_gci_offdesign.compute_offdesign_flow_point)."""
    if pc_bar <= 0:
        raise ValueError("pc_bar must be positive")
    f = mr02_diesel_props()
    o = mr02_gox_props(pc_bar * 1e5)
    u_g = U_GOX_NOM * (PC_NOM_BAR / pc_bar)
    return {
        "pc_bar": float(pc_bar),
        "u_diesel_m_s": U_DIESEL_NOM,
        "u_gox_m_s": float(u_g),
        "rho_diesel_kg_m3": float(f.rho),
        "rho_gox_kg_m3": float(o.rho),
        "J": float(o.rho * u_g ** 2 / (f.rho * U_DIESEL_NOM ** 2)),
    }


def simple_split(n: int) -> tuple[int, int, int]:
    """Factor n into nx*ny*nz with nx <= ny <= nz, as evenly as possible (simple decomposition)."""
    best = None
    for nx in range(1, n + 1):
        if n % nx:
            continue
        for ny in range(nx, n + 1):
            if (n // nx) % ny:
                continue
            nz = n // (nx * ny)
            if nz < ny:
                continue
            score = (nz - nx, ny - nx)
            if best is None or score < best[0]:
                best = (score, (nx, ny, nz))
    return best[1]


def decompose_dict(n_procs: int) -> str:
    n_procs = max(1, int(n_procs))
    nx, ny, nz = simple_split(n_procs)
    return (
        foam_header("dictionary", "decomposeParDict", "system")
        + f"numberOfSubdomains {n_procs};\nmethod simple;\n"
        + f"simpleCoeffs {{ n ({nx} {ny} {nz}); delta 0.001; }}\n"
    )


def _set_entry(text: str, key: str, value: str) -> str:
    new, n = re.subn(rf"(?m)^{key}\s+[^;]*;", f"{key} {value};", text)
    if n != 1:
        raise RuntimeError(f"controlDict entry {key} not found exactly once")
    return new


def _d_block_mesh(T: np.ndarray, grid: str) -> str:
    coords = [[axis[0][0]] + [seg[1] for seg in axis] for axis in D_SEGMENTS]
    counts = d_segment_counts(grid)
    ids, vertices = {}, []
    for k, z in enumerate(coords[2]):
        for j, y in enumerate(coords[1]):
            for i, x in enumerate(coords[0]):
                ids[i, j, k] = len(vertices)
                vertices.append(T.T @ (np.array([x, y, z]) * 1e-3))
    blocks, face, outlet = [], [], []
    for k in range(len(counts[2])):
        for j in range(len(counts[1])):
            for i in range(len(counts[0])):
                v = [ids[i, j, k], ids[i + 1, j, k], ids[i + 1, j + 1, k], ids[i, j + 1, k],
                     ids[i, j, k + 1], ids[i + 1, j, k + 1], ids[i + 1, j + 1, k + 1], ids[i, j + 1, k + 1]]
                blocks.append(f"hex ({' '.join(map(str, v))}) ({counts[0][i]} {counts[1][j]} {counts[2][k]}) simpleGrading (1 1 1)")

                def add(dst, ix):
                    dst.append("(" + " ".join(str(v[n]) for n in ix) + ")")
                if k == 0:
                    add(face, (0, 3, 2, 1))
                if k == len(counts[2]) - 1:
                    add(outlet, (4, 5, 6, 7))
                if i == 0:
                    add(outlet, (0, 4, 7, 3))
                if i == len(counts[0]) - 1:
                    add(outlet, (1, 2, 6, 5))
                if j == 0:
                    add(outlet, (0, 1, 5, 4))
                if j == len(counts[1]) - 1:
                    add(outlet, (3, 7, 6, 2))
    verts = "\n".join("    (%.9e %.9e %.9e)" % tuple(v) for v in vertices)
    nl = "\n"
    return (
        foam_header("dictionary", "blockMeshDict", "system")
        + f"scale 1;{nl}vertices ({nl}{verts}{nl});{nl}"
        + "blocks (" + nl + nl.join(blocks) + nl + ");" + nl + "edges ();" + nl
        + "boundary (" + nl
        + " injectorFace { type wall; faces (" + " ".join(face) + "); }" + nl
        + " outlet { type patch; faces (" + " ".join(outlet) + "); }" + nl
        + ");" + nl + "mergePatchPairs ();" + nl
    )


def add_gox_tracer(case_dir: Path) -> None:
    """Add the passive GOX tracer field Y_gox and its numerics for solver interFoamGox.

    Y_gox = 1 in gas that entered through the GOX inlet, 0 elsewhere.
    Boundary conditions: fixedValue 1 at the GOX inlet, fixedValue 0 at both diesel
    inlets (liquid, no gas), inletOutlet 0 at the outlet, zeroGradient on the
    injector face. D_gox = 0: pure advection by the gas flux (numerical diffusion
    of the limited scheme only).
    """
    case_dir = Path(case_dir)
    (case_dir / "0/Y_gox").write_text(
        foam_header("volScalarField", "Y_gox", "0")
        + "dimensions [0 0 0 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
        + "    diesel1 { type fixedValue; value uniform 0; }\n"
        + "    diesel2 { type fixedValue; value uniform 0; }\n"
        + "    gox { type fixedValue; value uniform 1; }\n"
        + "    injectorFace { type zeroGradient; }\n"
        + "    outlet { type inletOutlet; inletValue uniform 0; value uniform 0; }\n}\n"
    )
    sch = case_dir / "system/fvSchemes"
    t = sch.read_text()
    if "div(phiG,Ygox)" not in t:
        t = t.replace("    div(phirb,alpha) Gauss linear;\n",
                      "    div(phirb,alpha) Gauss linear;\n    div(phiG,Ygox) Gauss limitedLinear 1;\n", 1)
        sch.write_text(t)
    sol = case_dir / "system/fvSolution"
    t = sol.read_text()
    if "Y_gox" not in t:
        t = t.replace("    UFinal { $U; relTol 0; }\n",
                      "    UFinal { $U; relTol 0; }\n"
                      "    Y_gox { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }\n"
                      "    Y_goxFinal { $Y_gox; relTol 0; }\n", 1)
        sol.write_text(t)
    tp = case_dir / "constant/transportProperties"
    t = tp.read_text()
    if "D_gox" not in t:
        tp.write_text(t.rstrip("\n") + "\nD_gox 0;\n")
    cd = case_dir / "system/controlDict"
    cd.write_text(_set_entry(cd.read_text(), "application", "interFoamGox"))


def generate_case(
    case_dir: Path,
    geometry: str,
    grid: str,
    pc_bar: float,
    *,
    end_time_s: float = 1.8e-3,
    write_interval_s: float = 2e-5,
    n_procs: int = 6,
) -> dict:
    """Write a fresh case directory and return its metadata (also saved as case_meta.json)."""
    case_dir = Path(case_dir)
    if geometry not in GEOMETRIES:
        raise ValueError(f"unknown geometry {geometry!r}; choose from {GEOMETRIES}")
    if grid not in GRIDS:
        raise ValueError(f"unknown grid {grid!r}; choose from {GRIDS}")
    fp = flow_point(pc_bar)
    liquid = mr02_diesel_props()
    gas = mr02_gox_props(pc_bar * 1e5)

    if geometry == "baseline_panel_c":
        panel_id, rows = "c", ANGLED_ROWS
        dx_mm = BASE_DX_MM[grid]
        max_co = 0.5
    else:
        panel_id, rows = D_GEOMETRY, D_ROWS
        dims = tuple(sum(c) for c in d_segment_counts(grid))
        dx_mm = (np.prod([D_BOX_MM[2 * i + 1] - D_BOX_MM[2 * i] for i in range(3)]) / np.prod(dims)) ** (1 / 3)
        max_co = 1.0
    if not rows.exists():
        raise FileNotFoundError(f"geometry rows missing: {rows}")

    info = build_mr02_tier2_vof_case(
        case_dir, panel_id=panel_id, angled_rows_path=rows,
        d_diesel_m=D_DIESEL_IN * IN_TO_M, d_gox_m=D_GOX_IN * IN_TO_M,
        u_diesel_m_s=fp["u_diesel_m_s"], u_gox_m_s=fp["u_gox_m_s"], pc_bar=pc_bar,
        liquid=liquid, gas=gas,
        end_time_s=end_time_s, write_interval_s=write_interval_s,
        n_procs=max(2, n_procs), dx_target_m=dx_mm * 1e-3,
    )

    meta = {
        "status": "PREDICTED",
        "geometry": geometry,
        "panel_id": panel_id,
        "grid": grid,
        "pc_bar": float(pc_bar),
        "flow": fp,
        "d_diesel_in": D_DIESEL_IN,
        "d_gox_in": D_GOX_IN,
        "bore_in": 1.278,
        "r_wall_mm": R_WALL_MM,
        "pipe_spec": "NPS 1-1/4 Sch 80S",
        "end_time_s": end_time_s,
        "write_interval_s": write_interval_s,
        "maxCo": max_co,
    }
    if geometry == "geometry_D":
        geom = load_angled_panel(panel_id, rows)
        T = d_rotation(geom)
        (case_dir / "system/blockMeshDict").write_text(_d_block_mesh(T, grid))
        meta.update(
            dims=list(dims), local_box_mm=list(D_BOX_MM), rotation=T.tolist(), h_mm=float(dx_mm),
            cells_nominal=int(np.prod(dims)),
        )
    else:
        meta.update(grid_dims=info["grid_dims"], dx_target_mm=dx_mm, cells_nominal=int(np.prod(info["grid_dims"])))

    ctrl_path = case_dir / "system/controlDict"
    ctrl = ctrl_path.read_text()
    ctrl = _set_entry(ctrl, "maxCo", f"{max_co}")
    ctrl = _set_entry(ctrl, "maxAlphaCo", f"{max_co}")
    ctrl = _set_entry(ctrl, "writeInterval", f"{write_interval_s:.6e}")
    ctrl = _set_entry(ctrl, "endTime", f"{end_time_s:.6e}")
    ctrl_path.write_text(ctrl)
    (case_dir / "system/decomposeParDict").write_text(decompose_dict(n_procs))
    add_gox_tracer(case_dir)
    (case_dir / "case_meta.json").write_text(json.dumps(meta, indent=2))
    return meta


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("case_dir")
    ap.add_argument("--geometry", choices=GEOMETRIES, required=True)
    ap.add_argument("--grid", choices=GRIDS, required=True)
    ap.add_argument("--pc", type=float, default=5.0)
    ap.add_argument("--np", type=int, default=6)
    a = ap.parse_args()
    print(json.dumps(generate_case(Path(a.case_dir), a.geometry, a.grid, a.pc, n_procs=a.np), indent=2))
