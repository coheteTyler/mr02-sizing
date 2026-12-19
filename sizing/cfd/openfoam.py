"""OpenFOAM environment wrapper, case writer, runner, and direct ASCII field/mesh parser.

Auto-detects Debian openfoam (/usr/share/openfoam), ESI (/usr/lib/openfoam/openfoam*),
and Foundation (/opt/openfoam*) installations, and writes portable Allrun/Allclean
scripts so every generated case also runs on WSL computadora.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np


@dataclass(frozen=True)
class OpenFOAMEnv:
    """Detected OpenFOAM installation metadata."""
    flavor: str  # "esi" or "foundation"
    version: str
    env_vars: dict[str, str]
    bashrc: str | None = None

    def solver_cmd(self, solver: str) -> list[str]:
        """Map logical solver name to executable for ESI vs Foundation."""
        if self.flavor == "foundation" and shutil.which("foamRun"):
            mapping = {
                "simpleFoam": ["foamRun", "-solver", "incompressibleFluid"],
                "rhoSimpleFoam": ["foamRun", "-solver", "fluid"],
                "rhoPimpleFoam": ["foamRun", "-solver", "fluid"],
                "interFoam": ["foamRun", "-solver", "incompressibleVoF"],
                "compressibleInterFoam": ["foamRun", "-solver", "compressibleVoF"],
            }
            if solver in mapping:
                return mapping[solver] + ["-noFunctionObjects"]
        return [solver, "-noFunctionObjects"]


def detect_openfoam() -> OpenFOAMEnv:
    """Detect installed OpenFOAM environment on this machine."""
    if Path("/usr/share/openfoam/etc/controlDict").exists() and shutil.which("simpleFoam"):
        version = "v1912"
        bashrc = Path("/usr/share/openfoam/etc/bashrc")
        if bashrc.exists():
            m = re.search(r"WM_PROJECT_VERSION=([^\s\"']+)", bashrc.read_text())
            if m:
                version = m.group(1)
        return OpenFOAMEnv(
            flavor="esi",
            version=version,
            env_vars={
                "WM_PROJECT_DIR": "/usr/share/openfoam",
                "FOAM_ETC": "/usr/share/openfoam/etc",
                "WM_PROJECT_VERSION": version,
            },
            bashrc="/usr/share/openfoam/etc/bashrc",
        )

    for base in sorted(Path("/usr/lib/openfoam").glob("openfoam*"), reverse=True):
        rc = base / "etc/bashrc"
        if rc.exists():
            return OpenFOAMEnv(flavor="esi", version=base.name, env_vars={}, bashrc=str(rc))

    for base in sorted(Path("/opt").glob("openfoam*"), reverse=True):
        rc = base / "etc/bashrc"
        if rc.exists():
            return OpenFOAMEnv(flavor="foundation", version=base.name, env_vars={}, bashrc=str(rc))

    raise RuntimeError("No OpenFOAM installation found on this machine.")


def foam_header(foam_class: str, obj: str, location: str | None = None) -> str:
    loc_line = f'    location    "{location}";\n' if location else ""
    return (
        "FoamFile\n"
        "{\n"
        "    version     2.0;\n"
        "    format      ascii;\n"
        f"    class       {foam_class};\n"
        f"{loc_line}"
        f"    object      {obj};\n"
        "}\n"
        "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n"
    )


def write_case_files(case_dir: Path, files: dict[str, str], solver: str = "simpleFoam") -> Path:
    """Write dictionary files under case_dir plus portable Allrun and Allclean scripts."""
    case_dir = Path(case_dir)
    if case_dir.exists():
        shutil.rmtree(case_dir)
    case_dir.mkdir(parents=True, exist_ok=True)
    for rel_path, content in files.items():
        full = case_dir / rel_path
        full.parent.mkdir(parents=True, exist_ok=True)
        full.write_text(content)

    allrun = (
        "#!/bin/bash\n"
        "set -e\n"
        'cd "$(dirname "$0")" || exit 1\n'
        "if [ -f /usr/share/openfoam/etc/controlDict ]; then\n"
        "    export WM_PROJECT_DIR=/usr/share/openfoam\n"
        "    export FOAM_ETC=/usr/share/openfoam/etc\n"
        "else\n"
        "    for rc in /usr/lib/openfoam/openfoam*/etc/bashrc /opt/openfoam*/etc/bashrc; do\n"
        '        if [ -f "$rc" ]; then source "$rc"; break; fi\n'
        "    done\n"
        "fi\n"
        "blockMesh > log.blockMesh 2>&1\n"
        "checkMesh > log.checkMesh 2>&1\n"
        f"{solver} -noFunctionObjects > log.{solver} 2>&1\n"
    )
    allclean = (
        "#!/bin/bash\n"
        "set -e\n"
        'cd "$(dirname "$0")" || exit 1\n'
        "rm -rf [1-9]* 0.[0-9]* constant/polyMesh postProcessing log.* processor*\n"
    )
    for name, body in [("Allrun", allrun), ("Allclean", allclean)]:
        p = case_dir / name
        p.write_text(body)
        p.chmod(0o755)
    return case_dir


def run_foam_cmd(
    case_dir: Path,
    cmd: list[str],
    log_name: str,
    of_env: OpenFOAMEnv | None = None,
    timeout_s: int = 360,
) -> tuple[int, str]:
    """Run a single OpenFOAM utility/solver in case_dir, saving stdout+stderr to log_name."""
    of_env = of_env or detect_openfoam()
    env = os.environ.copy()
    env.update(of_env.env_vars)
    log_path = Path(case_dir) / log_name
    if of_env.env_vars:
        proc = subprocess.run(
            cmd,
            cwd=str(case_dir),
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=timeout_s,
        )
    else:
        cmd_str = " ".join(cmd)
        proc = subprocess.run(
            ["bash", "-c", f"source {of_env.bashrc} && {cmd_str}"],
            cwd=str(case_dir),
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=timeout_s,
        )
    log_path.write_text(proc.stdout)
    return proc.returncode, proc.stdout


def parse_check_mesh(log_text: str) -> dict[str, Any]:
    """Parse OpenFOAM checkMesh output for mesh quality and pass/fail status."""
    cells_m = re.search(r"cells:\s+(\d+)", log_text)
    max_non_ortho = re.search(r"Mesh non-orthogonality Max:\s+([0-9.eE+-]+)", log_text)
    max_skew = re.search(r"Max skewness\s*=\s*([0-9.eE+-]+)", log_text)
    max_aspect = re.search(r"Max aspect ratio\s*=\s*([0-9.eE+-]+)", log_text)
    ok = "Mesh OK." in log_text
    return {
        "ok": ok,
        "cells": int(cells_m.group(1)) if cells_m else 0,
        "max_non_orthogonality": float(max_non_ortho.group(1)) if max_non_ortho else 0.0,
        "max_skewness": float(max_skew.group(1)) if max_skew else 0.0,
        "max_aspect_ratio": float(max_aspect.group(1)) if max_aspect else 0.0,
    }


def parse_residuals(log_text: str) -> dict[str, list[float]]:
    """Extract initial residuals per field per iteration from an OpenFOAM solver log."""
    res: dict[str, list[float]] = {}
    pat = re.compile(r"Solving for (\w+), Initial residual = ([0-9.eE+-]+)")
    for m in pat.finditer(log_text):
        field, val = m.group(1), float(m.group(2))
        res.setdefault(field, []).append(val)
    return res


def latest_time_dir(case_dir: Path) -> Path:
    """Return the latest positive numeric time directory in case_dir."""
    cands: list[tuple[float, Path]] = []
    for p in Path(case_dir).iterdir():
        if p.is_dir() and re.match(r"^[0-9]+(\.[0-9]+)?([eE][+-]?[0-9]+)?$", p.name):
            val = float(p.name)
            if val > 0:
                cands.append((val, p))
    if not cands:
        raise FileNotFoundError(f"No positive time directories in {case_dir}")
    cands.sort(key=lambda t: t[0])
    return cands[-1][1]


def read_boundary_info(case_dir: Path) -> dict[str, tuple[int, int]]:
    """Return {patch_name: (nFaces, startFace)} from constant/polyMesh/boundary."""
    txt = (Path(case_dir) / "constant/polyMesh/boundary").read_text()
    out: dict[str, tuple[int, int]] = {}
    for m in re.finditer(r"(\w+)\s*\{\s*[^}]*nFaces\s+(\d+)\s*;\s*startFace\s+(\d+)\s*;", txt, re.S):
        out[m.group(1)] = (int(m.group(2)), int(m.group(3)))
    return out


def read_owner(case_dir: Path) -> np.ndarray:
    """Return owner cell index array from constant/polyMesh/owner."""
    txt = (Path(case_dir) / "constant/polyMesh/owner").read_text()
    m = re.search(r"\n(\d+)\s*\n\((.*?)\)", txt, re.S)
    if not m:
        raise ValueError(f"Could not parse owner in {case_dir}")
    return np.fromstring(m.group(2), dtype=int, sep=" ")


def read_cell_centers(case_dir: Path) -> np.ndarray:
    """Compute approximate cell centers (N_cells, 3) from polyMesh points, faces, owner, neighbour."""
    poly = Path(case_dir) / "constant/polyMesh"
    pt_txt = (poly / "points").read_text()
    pm = re.search(r"\n(\d+)\s*\n\((.*?)\n\)", pt_txt, re.S)
    n_pts = int(pm.group(1))
    pts = np.fromstring(pm.group(2).replace("(", " ").replace(")", " "), sep=" ").reshape(n_pts, 3)

    f_txt = (poly / "faces").read_text()
    fm = re.search(r"\n(\d+)\s*\n\((.*?)\n\)", f_txt, re.S)
    face_lines = [ln.strip() for ln in fm.group(2).splitlines() if "(" in ln]
    n_faces = len(face_lines)
    face_centers = np.zeros((n_faces, 3))
    for i, ln in enumerate(face_lines):
        idx_str = ln[ln.find("(") + 1 : ln.find(")")]
        idx = np.fromstring(idx_str, dtype=int, sep=" ")
        face_centers[i] = pts[idx].mean(axis=0)

    owner = read_owner(case_dir)
    n_txt = (poly / "neighbour").read_text()
    nm = re.search(r"\n(\d+)\s*\n\((.*?)\)", n_txt, re.S)
    neighbour = np.fromstring(nm.group(2), dtype=int, sep=" ")

    n_cells = int(max(owner.max(), neighbour.max() if neighbour.size else 0)) + 1
    sums = np.zeros((n_cells, 3))
    counts = np.zeros(n_cells)
    np.add.at(sums, owner, face_centers)
    np.add.at(counts, owner, 1.0)
    np.add.at(sums, neighbour, face_centers[: len(neighbour)])
    np.add.at(counts, neighbour, 1.0)
    return sums / np.maximum(counts[:, None], 1.0)


def read_internal_scalar(field_path: Path) -> np.ndarray:
    """Read internalField scalar array from an ASCII OpenFOAM volScalarField."""
    txt = Path(field_path).read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)", txt, re.S)
    if m:
        return np.fromstring(m.group(2), sep=" ")
    u = re.search(r"internalField\s+uniform\s+([0-9.eE+-]+)\s*;", txt)
    if u:
        return np.array([float(u.group(1))])
    raise ValueError(f"Cannot parse internalField scalar in {field_path}")


def read_internal_vector(field_path: Path) -> np.ndarray:
    """Read internalField vector array (N, 3) from an ASCII OpenFOAM volVectorField."""
    txt = Path(field_path).read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    if m:
        n = int(m.group(1))
        arr = np.fromstring(m.group(2).replace("(", " ").replace(")", " "), sep=" ")
        return arr.reshape(n, 3)
    u = re.search(r"internalField\s+uniform\s+\(([^)]+)\)\s*;", txt)
    if u:
        return np.fromstring(u.group(1), sep=" ").reshape(1, 3)
    raise ValueError(f"Cannot parse internalField vector in {field_path}")


def read_patch_flux(phi_path: Path, patch_name: str) -> np.ndarray:
    """Read face flux values on a boundary patch from an ASCII OpenFOAM surfaceScalarField (phi)."""
    txt = Path(phi_path).read_text()
    m = re.search(rf"\b{patch_name}\s*\{{([^}}]*)\}}", txt, re.S)
    if not m:
        raise ValueError(f"Patch {patch_name} not found in {phi_path}")
    block = m.group(1)
    nu = re.search(r"value\s+nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)", block, re.S)
    if nu:
        return np.fromstring(nu.group(2), sep=" ")
    u = re.search(r"value\s+uniform\s+([0-9.eE+-]+)\s*;", block)
    if u:
        return np.array([float(u.group(1))])
    raise ValueError(f"Cannot parse patch {patch_name} flux in {phi_path}")


def patch_owner_scalar_average(case_dir: Path, time_dir: Path, field_name: str, patch_name: str) -> float:
    """Flux-weighted (or unweighted if zero flux) average of a scalar field on patch owner cells."""
    binfo = read_boundary_info(case_dir)
    owner = read_owner(case_dir)
    n_f, s_f = binfo[patch_name]
    cells = owner[s_f : s_f + n_f]
    vals = read_internal_scalar(time_dir / field_name)[cells]
    phi_path = time_dir / "phi"
    if phi_path.exists():
        w = np.abs(read_patch_flux(phi_path, patch_name))
        if w.size == vals.size and w.sum() > 0:
            return float(np.sum(vals * w) / np.sum(w))
    return float(vals.mean())


def run_case(
    case_dir: Path,
    solver: str,
    of_env: OpenFOAMEnv | None = None,
    timeout_s: int = 360,
) -> dict[str, Any]:
    """Execute blockMesh -> checkMesh -> solver and return convergence & mesh summary."""
    of_env = of_env or detect_openfoam()
    rc_bm, log_bm = run_foam_cmd(case_dir, ["blockMesh"], "log.blockMesh", of_env, timeout_s=120)
    if rc_bm != 0:
        raise RuntimeError(f"blockMesh failed in {case_dir}:\n{log_bm[-1500:]}")

    rc_cm, log_cm = run_foam_cmd(case_dir, ["checkMesh"], "log.checkMesh", of_env, timeout_s=120)
    mesh_info = parse_check_mesh(log_cm)
    if rc_cm != 0 or not mesh_info["ok"]:
        raise RuntimeError(f"checkMesh failed in {case_dir}: {mesh_info}\n{log_cm[-1500:]}")

    cmd = of_env.solver_cmd(solver)
    rc_s, log_s = run_foam_cmd(case_dir, cmd, f"log.{solver}", of_env, timeout_s=timeout_s)
    if rc_s != 0:
        raise RuntimeError(f"{solver} failed in {case_dir}:\n{log_s[-1500:]}")

    residuals = parse_residuals(log_s)
    final_res = {k: v[-1] for k, v in residuals.items() if v}
    # Ignore tangential Uz roundoff residual in 2D/axisymmetric meshes
    main_res = {k: v for k, v in final_res.items() if k != "Uz"}
    converged = "SIMPLE solution converged" in log_s or (
        bool(main_res) and all(v < 5e-4 for v in main_res.values())
    )

    return {
        "case_dir": str(case_dir),
        "solver": solver,
        "mesh": mesh_info,
        "final_residuals": final_res,
        "iterations": max((len(v) for v in residuals.values()), default=0),
        "converged": converged,
    }
