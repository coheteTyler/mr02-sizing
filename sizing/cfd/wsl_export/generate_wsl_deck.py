"""Write 0.20 mm compressibleInterFoam decks for panels a, c, e, and lean25.

The decks are meant for computadora WSL (8 or 16 MPI ranks). This machine's
Debian OpenFOAM v1912 crashes in OSHA1stream if a solver loads runtime
function objects, so every Allrun calls the solver with -noFunctionObjects.

Usage (from anywhere):

    python generate_wsl_deck.py
    python generate_wsl_deck.py --validate lean25
    NP=16 ./Allrun          # inside a generated deck on WSL
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

import yaml

SIZING = Path(__file__).resolve().parents[2]
if str(SIZING) not in sys.path:
    sys.path.insert(0, str(SIZING))

from cfd.geometries.lean25_and_avulapati import (  # noqa: E402
    LEAN25_ID,
    prepare_mesh,
    tier2_grid,
    write_lean25_rows,
)
from cfd.geometries.mr02_vof import _decompose_par_dict, build_mr02_tier2_vof_case  # noqa: E402
from cfd.openfoam import detect_openfoam, parse_check_mesh  # noqa: E402

WSL_DIR = Path(__file__).resolve().parent
DEFAULT_CONFIG = WSL_DIR / "deck_config.yaml"

CORE_SPLIT = {
    8: (2, 2, 2),
    16: (4, 2, 2),
}


def load_config(path: Path | None = None) -> dict:
    path = Path(path or DEFAULT_CONFIG)
    data = yaml.safe_load(path.read_text())
    if not isinstance(data, dict):
        raise ValueError(f"Config {path} must be a mapping")
    return data


def _allrun_text() -> str:
    return """#!/bin/bash
set -e
cd "$(dirname "$0")" || exit 1
if [ -f /usr/share/openfoam/etc/controlDict ]; then
    export WM_PROJECT_DIR=/usr/share/openfoam
    export FOAM_ETC=/usr/share/openfoam/etc
else
    for rc in /usr/lib/openfoam/openfoam*/etc/bashrc /opt/openfoam*/etc/bashrc "$HOME"/OpenFOAM/OpenFOAM-*/etc/bashrc; do
        if [ -f "$rc" ]; then
            source "$rc"
            break
        fi
    done
fi
NP="${NP:-8}"
case "$NP" in
    8|16) cp "system/decomposeParDict.${NP}" system/decomposeParDict ;;
    *) echo "Set NP to 8 or 16 (got ${NP})" >&2; exit 1 ;;
esac
blockMesh > log.blockMesh 2>&1
topoSet > log.topoSet 2>&1
createPatch -overwrite > log.createPatch 2>&1
checkMesh > log.checkMesh 2>&1
decomposePar -force > log.decomposePar 2>&1
# Debian OpenFOAM v1912: OSHA1stream aborts if runtime functionObjects load.
mpirun -np "$NP" compressibleInterFoam -parallel -noFunctionObjects > log.compressibleInterFoam 2>&1
reconstructPar > log.reconstructPar 2>&1
"""


def _write_decomp(case_dir: Path, core_counts: list[int]) -> None:
    for n in core_counts:
        if n not in CORE_SPLIT:
            raise ValueError(f"No hierarchical split registered for {n} cores")
        text = _decompose_par_dict(n, CORE_SPLIT[n])
        (case_dir / "system" / f"decomposeParDict.{n}").write_text(text)
    default = int(core_counts[0])
    (case_dir / "system" / "decomposeParDict").write_text(
        (case_dir / "system" / f"decomposeParDict.{default}").read_text()
    )


def generate_one(panel_id: str, case_dir: Path, config: dict, rows_path: Path) -> dict:
    """Write one compressible deck. Returns the builder metadata."""
    meta = build_mr02_tier2_vof_case(
        case_dir,
        panel_id=panel_id,
        angled_rows_path=rows_path if panel_id == LEAN25_ID else "/workspace/mr02/work/sizing/injector/angled_rows.json",
        dx_target_m=float(config["dx_m"]),
        end_time_s=float(config["end_time_s"]),
        write_interval_s=float(config["write_interval_s"]),
        n_procs=int(config["core_counts"][0]),
        u_diesel_m_s=float(config["u_diesel_m_s"]),
        u_gox_m_s=float(config["u_gox_m_s"]),
        pc_bar=float(config["pc_bar"]),
        compressible_toggle=True,
    )
    control = case_dir / "system" / "controlDict"
    control.write_text(control.read_text().replace("purgeWrite 0;", "purgeWrite 3;"))
    _write_decomp(case_dir, [int(n) for n in config["core_counts"]])
    allrun = case_dir / "Allrun"
    allrun.write_text(_allrun_text())
    allrun.chmod(0o755)
    nx, ny, nz = tier2_grid(panel_id, float(config["dx_m"]))
    if meta["grid_dims"] != [nx, ny, nz]:
        raise RuntimeError(f"{panel_id} grid {meta['grid_dims']} != {[nx, ny, nz]}")
    return meta


def generate_decks(out_dir: Path, config: dict | None = None, panels: list[str] | None = None) -> list[Path]:
    config = config or load_config()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rows_path = out_dir / "lean25_row.json"
    write_lean25_rows(rows_path)
    if out_dir.resolve() == (WSL_DIR / "decks").resolve():
        write_lean25_rows(WSL_DIR / "lean25_row.json")
    written = []
    for panel_id in panels or list(config["panels"]):
        case_dir = out_dir / panel_id
        generate_one(panel_id, case_dir, config, rows_path)
        written.append(case_dir)
    return written


def validate_deck(case_dir: Path, timeout_s: int = 600) -> dict:
    """blockMesh + topoSet + createPatch + checkMesh. Removes the mesh afterwards."""
    info = prepare_mesh(case_dir, detect_openfoam(), timeout_s=timeout_s)
    mesh_dir = case_dir / "constant" / "polyMesh"
    if mesh_dir.exists():
        shutil.rmtree(mesh_dir)
    return info


def validated_mesh(case_dir: Path) -> dict | None:
    log = case_dir / "log.checkMesh"
    if not log.exists():
        return None
    info = parse_check_mesh(log.read_text(errors="replace"))
    if not info["ok"]:
        return None
    return info


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate 0.20 mm compressibleInterFoam WSL decks")
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--out", type=Path, default=WSL_DIR / "decks")
    parser.add_argument("--validate", default="", help="Panel id to blockMesh + checkMesh (for example lean25)")
    args = parser.parse_args()
    config = load_config(args.config)
    cases = generate_decks(args.out, config)
    for case in cases:
        nx, ny, nz = tier2_grid(case.name, float(config["dx_m"]))
        print(f"wrote {case}  grid {nx}x{ny}x{nz} = {nx * ny * nz} cells", flush=True)
    if args.validate:
        case_dir = args.out / args.validate
        print(f"validating {case_dir}", flush=True)
        info = validate_deck(case_dir)
        print(
            f"checkMesh ok={info['ok']} cells={info['cells']} "
            f"nonOrtho={info['max_non_orthogonality']} skew={info['max_skewness']}",
            flush=True,
        )


if __name__ == "__main__":
    main()
