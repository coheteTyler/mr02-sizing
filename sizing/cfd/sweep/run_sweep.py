#!/usr/bin/env python3
"""Fire-and-forget MR-02 cold-flow VOF sweep: generate, mesh, solve, reconstruct,
post-process, optionally render. Launch once; collect results when SWEEP_DONE exists.

  python3 run_sweep.py [--config sweep_config.json] [--out DIR] [--np N]
                       [--of-source CMD] [--no-function-objects | --function-objects]
                       [--render | --no-render] [--dry-run] [--smoke] [--force]

Each case runs in its own directory under OUT/cases/<case_id>/ and is independent:
a failure is logged and the sweep continues. A case with CASE_DONE is skipped on
relaunch (resume). Outputs: OUT/sweep.log, OUT/cases/<id>/status.json,
OUT/sweep_summary.json, OUT/SWEEP_DONE.

Needs Python 3.9+ and numpy. OpenFOAM must be sourceable (see --of-source).
All CFD results are PREDICTED.
"""
from __future__ import annotations

import argparse
import datetime as dt
import glob
import json
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
import time
import traceback
from pathlib import Path

SWEEP_DIR = Path(__file__).resolve().parent
if str(SWEEP_DIR) not in sys.path:
    sys.path.insert(0, str(SWEEP_DIR))

import generate_case as G  # noqa: E402
import make_video  # noqa: E402

DEFAULT_CONFIG = SWEEP_DIR / "sweep_config.json"
DEFAULT_OUT = G.CFD_ROOT / "runs" / "sweep"
SOLVER = "interFoamGox"
SOLVER_BIN = SWEEP_DIR / "solver" / "bin"


# ---------------------------------------------------------------- config
def load_config(path: Path) -> dict:
    cfg = json.loads(Path(path).read_text())
    for key in ("geometries", "grids", "pc_bar"):
        if key not in cfg or not isinstance(cfg[key], list) or not cfg[key]:
            raise ValueError(f"config needs a non-empty list '{key}'")
    for g in cfg["geometries"]:
        if g not in G.GEOMETRIES:
            raise ValueError(f"unknown geometry {g!r}; choose from {G.GEOMETRIES}")
    for g in cfg["grids"]:
        if g not in G.GRIDS:
            raise ValueError(f"unknown grid {g!r}; choose from {G.GRIDS}")
    for pc in cfg["pc_bar"]:
        if not isinstance(pc, (int, float)) or pc <= 0:
            raise ValueError(f"bad pc_bar value {pc!r}")
    cfg.setdefault("skip", [])
    cfg.setdefault("end_time_s", 1.8e-3)
    cfg.setdefault("write_interval_s", 2e-5)
    cfg.setdefault("np", 8)
    cfg.setdefault("render", True)
    cfg.setdefault("render_fps", 20)
    cfg.setdefault("case_timeout_h", 4.0)
    cfg.setdefault("keep_processor_dirs", False)
    return cfg


def pc_tag(pc: float) -> str:
    return ("%g" % pc).replace(".", "p")


def case_id(geometry: str, grid: str, pc: float) -> str:
    return f"{geometry}__{grid}__pc{pc_tag(pc)}"


def expand_cases(cfg: dict) -> list[dict]:
    skip = set(cfg.get("skip", []))
    cases = []
    for geo in cfg["geometries"]:
        for grid in cfg["grids"]:
            for pc in cfg["pc_bar"]:
                cid = case_id(geo, float(grid) if False else grid, float(pc))
                if cid in skip:
                    continue
                cases.append(dict(id=cid, geometry=geo, grid=grid, pc_bar=float(pc)))
    unknown = skip - {case_id(g, r, float(p)) for g in cfg["geometries"] for r in cfg["grids"] for p in cfg["pc_bar"]}
    if unknown:
        raise ValueError(f"skip lists unknown case ids: {sorted(unknown)}")
    return cases


# ---------------------------------------------------------------- OpenFOAM env
def find_of_source(explicit: str | None) -> str | None:
    """Return a shell command that puts OpenFOAM on PATH, or None if already on PATH."""
    if explicit:
        return explicit
    if os.environ.get("MR02_OF_SOURCE"):
        return os.environ["MR02_OF_SOURCE"]
    if shutil.which("interFoam") and os.environ.get("WM_PROJECT_DIR"):
        return None
    home = Path.home()
    candidates = []
    candidates += sorted(glob.glob("/usr/lib/openfoam/openfoam*/etc/bashrc"), reverse=True)
    candidates += sorted(glob.glob("/opt/openfoam*/etc/bashrc"), reverse=True)
    candidates += sorted(glob.glob(str(home / "OpenFOAM" / "*" / "etc" / "bashrc")), reverse=True)
    if Path("/usr/share/openfoam/etc/controlDict").exists() and shutil.which("interFoam"):
        return "export WM_PROJECT_DIR=/usr/share/openfoam FOAM_ETC=/usr/share/openfoam/etc; export WM_PROJECT_VERSION=$(sed -n 's/^export WM_PROJECT_VERSION=//p' /usr/share/openfoam/etc/bashrc | head -1)"
    for c in candidates:
        return f"source {shlex.quote(c)}"
    if shutil.which("interFoam"):
        return None
    raise RuntimeError("OpenFOAM not found. Pass --of-source 'source /path/to/openfoam/etc/bashrc'")


def probe_openfoam(of_source: str | None) -> dict:
    cmd = "interFoam -help 2>&1 | head -40; echo WM=$WM_PROJECT_VERSION"
    full = f"{of_source} >/dev/null 2>&1; {cmd}" if of_source else cmd
    p = subprocess.run(["bash", "-c", full], capture_output=True, text=True, timeout=120)
    out = p.stdout + p.stderr
    m = re.search(r"WM=(\S+)", out)
    version = m.group(1) if m and m.group(1) else ""
    if not version:
        m = re.search(r"(?:OpenFOAM|Version)[:\s]+v?(\d{4}|\d+\.\d+)", out)
        version = m.group(1) if m else "unknown"
    flavour = "foundation" if re.match(r"^\d+\.\d+$", version) else "esi"
    return {"version": version, "flavour": flavour, "found": "interFoam" in out or bool(version != "unknown")}


def detect_no_function_objects(info: dict, force_on: bool, force_off: bool) -> tuple[bool, str]:
    """Debian's OpenFOAM 1912 package crashes in function objects (OSHA1stream bug).
    Default is OFF everywhere else; --no-function-objects forces ON."""
    if force_on:
        return True, "forced by --no-function-objects"
    if force_off:
        return False, "forced by --function-objects"
    debian_pkg = Path("/usr/share/openfoam/etc/controlDict").exists()
    if debian_pkg and str(info.get("version", "")).lstrip("v").startswith("1912"):
        return True, "auto: Debian OpenFOAM 1912 package detected"
    return False, "auto: not the Debian 1912 package"


# ---------------------------------------------------------------- commands
def case_commands(n_procs: int, no_fo: bool, solver: str = SOLVER) -> list[tuple[str, list[str]]]:
    fo = ["-noFunctionObjects"] if no_fo else []
    cmds = [
        ("blockMesh", ["blockMesh"] + fo),
        ("topoSet", ["topoSet"] + fo),
        ("createPatch", ["createPatch", "-overwrite"] + fo),
        ("checkMesh", ["checkMesh"] + fo),
    ]
    if n_procs > 1:
        cmds.append(("decomposePar", ["decomposePar", "-force"] + fo))
        cmds.append((solver, ["mpirun", "--oversubscribe", "-np", str(n_procs), solver, "-parallel"] + fo))
        cmds.append(("reconstructPar", ["reconstructPar"] + fo))
    else:
        cmds.append((solver, [solver] + fo))
    return cmds


def shell_line(of_source: str | None, argv: list[str]) -> str:
    line = " ".join(shlex.quote(a) for a in argv)
    pre = f"export PATH={shlex.quote(str(SOLVER_BIN))}:$PATH; "
    return pre + (f"{of_source} >/dev/null 2>&1 && {line}" if of_source else line)


def ensure_solver(of_source: str | None, log=print) -> Path:
    """Build interFoamGox with build_solver.sh if solver/bin/interFoamGox is missing."""
    exe = SOLVER_BIN / SOLVER
    if exe.exists():
        return exe
    log(f"[build] {exe} missing; running build_solver.sh")
    cmd = f"{of_source} >/dev/null 2>&1; bash {shlex.quote(str(SWEEP_DIR / 'build_solver.sh'))}" if of_source \
        else f"bash {shlex.quote(str(SWEEP_DIR / 'build_solver.sh'))}"
    p = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True, timeout=1800)
    if p.returncode != 0 or not exe.exists():
        raise RuntimeError("building interFoamGox failed:\n" + (p.stdout + p.stderr)[-3000:])
    return exe


# ---------------------------------------------------------------- logging
class Log:
    def __init__(self, path: Path):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)

    def __call__(self, msg: str):
        line = f"{dt.datetime.now().astimezone().isoformat(timespec='seconds')} {msg}"
        with self.path.open("a") as fh:
            fh.write(line + "\n")
        print(line, flush=True)


def write_json(path: Path, obj):
    tmp = Path(str(path) + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, default=str))
    tmp.replace(path)


# ---------------------------------------------------------------- run one command
def run_cmd(case: Path, of_source, argv, logname, timeout_s) -> int:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    with (case / logname).open("w") as fh:
        try:
            p = subprocess.run(["bash", "-c", shell_line(of_source, argv)], cwd=case, env=env,
                               stdout=fh, stderr=subprocess.STDOUT, timeout=timeout_s)
            return p.returncode
        except subprocess.TimeoutExpired:
            fh.write(f"\nTIMEOUT after {timeout_s} s\n")
            return 124


def solver_finished(case: Path) -> bool:
    log = case / f"log.{SOLVER}"
    return log.exists() and re.search(r"(?m)^End\s*$", log.read_text(errors="replace")) is not None


# ---------------------------------------------------------------- rendering
def find_pvbatch(explicit: str | None) -> str | None:
    if explicit:
        return explicit if (shutil.which(explicit) or Path(explicit).exists()) else None
    for name in ("pvbatch", "pvbatch.exe"):
        p = shutil.which(name)
        if p:
            return p
    if platform.system() == "Windows":
        hits = sorted(glob.glob(r"C:\Program Files\ParaView*\bin\pvbatch.exe"), reverse=True)
        if hits:
            return hits[0]
    return None


def render_case(case: Path, meta: dict, fps: int, pvbatch: str | None, log: Log, timeout_s=7200) -> dict:
    if not pvbatch:
        return {"rendered": False, "reason": "pvbatch not found"}
    frames = case / "frames"
    if frames.exists():
        shutil.rmtree(frames)
    label_geo = "Geometry D" if meta["geometry"] == "geometry_D" else "baseline panel c"
    label = f"MR-02 {label_geo}, {meta['grid']} grid, cold-flow VOF, Pc = {meta['pc_bar']:g} bar, PREDICTED"
    argv = [pvbatch, "--force-offscreen-rendering", str(SWEEP_DIR / "render_spray.py"),
            "--case", str(case), "--out", str(frames), "--label", label]
    env = os.environ.copy()
    env["PYTHONNOUSERSITE"] = "1"
    with (case / "log.render").open("w") as fh:
        try:
            p = subprocess.run(argv, stdout=fh, stderr=subprocess.STDOUT, timeout=timeout_s, env=env)
        except subprocess.TimeoutExpired:
            return {"rendered": False, "reason": "pvbatch timeout"}
    n = len(list(frames.glob("frame_*.png"))) if frames.exists() else 0
    if p.returncode != 0 or n == 0:
        return {"rendered": False, "reason": f"pvbatch exit {p.returncode}, {n} frames; see log.render"}
    enc = make_video.encode(frames, case / f"{case.name}_spray.mp4", fps=fps)
    out = {"rendered": True, "frames": n, "video": enc}
    sframes = case / "frames_shear"
    if sframes.exists():
        shutil.rmtree(sframes)
    argv2 = [pvbatch, "--force-offscreen-rendering", str(SWEEP_DIR / "render_shear.py"),
             "--case", str(case), "--out", str(sframes), "--label", label.replace("cold-flow VOF", "cold-flow VOF + GOX tracer")]
    with (case / "log.render_shear").open("w") as fh:
        try:
            p2 = subprocess.run(argv2, stdout=fh, stderr=subprocess.STDOUT, timeout=timeout_s, env=env)
        except subprocess.TimeoutExpired:
            out["shear_render"] = {"rendered": False, "reason": "pvbatch timeout"}
            return out
    out["shear_render"] = {}
    for view in ("shear", "ishear"):
        nv = len(list(sframes.glob(f"{view}_*.png"))) if sframes.exists() else 0
        if p2.returncode != 0 or nv == 0:
            out["shear_render"][view] = {"rendered": False, "reason": f"pvbatch exit {p2.returncode}, {nv} frames; see log.render_shear"}
            continue
        out["shear_render"][view] = {"rendered": True, "frames": nv,
                                     "video": make_video.encode(sframes, case / f"{case.name}_{view}.mp4", fps=fps, pattern=f"{view}_%04d.png")}
    return out


# ---------------------------------------------------------------- one case
def run_case(c: dict, out: Path, cfg: dict, args, of_source, no_fo: bool, pvbatch, log: Log) -> dict:
    import metrics as M

    cdir = out / "cases" / c["id"]
    status_path = cdir / "status.json"
    done = cdir / "CASE_DONE"
    if done.exists() and not args.force:
        log(f"[skip] {c['id']} (CASE_DONE exists)")
        st = json.loads(status_path.read_text()) if status_path.exists() else {"id": c["id"]}
        st["skipped_resume"] = True
        return st
    if cdir.exists():
        shutil.rmtree(cdir)
    cdir.mkdir(parents=True)
    st = dict(id=c["id"], **{k: c[k] for k in ("geometry", "grid", "pc_bar")}, status="running",
              started=dt.datetime.now().astimezone().isoformat(timespec="seconds"), stages={})
    write_json(status_path, st)
    t0 = time.monotonic()
    np_ = args.np or cfg["np"]
    try:
        log(f"[start] {c['id']}")
        meta = G.generate_case(cdir, c["geometry"], c["grid"], c["pc_bar"],
                               end_time_s=args.end_time_s or cfg["end_time_s"],
                               write_interval_s=cfg["write_interval_s"], n_procs=np_)
        st["stages"]["generate"] = "ok"
        timeout = cfg["case_timeout_h"] * 3600
        for name, argv in case_commands(np_, no_fo):
            ts = time.monotonic()
            rc = run_cmd(cdir, of_source, argv, f"log.{name}", timeout if name == SOLVER else 1800)
            st["stages"][name] = {"rc": rc, "wall_s": round(time.monotonic() - ts, 1)}
            write_json(status_path, st)
            if rc != 0:
                raise RuntimeError(f"{name} failed (rc={rc}); see {cdir / ('log.' + name)}")
            if name == "checkMesh" and "Mesh OK" not in (cdir / "log.checkMesh").read_text(errors="replace"):
                raise RuntimeError("checkMesh did not report Mesh OK")
        if not solver_finished(cdir):
            raise RuntimeError(f"{SOLVER} log has no 'End'")
        if np_ > 1 and not cfg["keep_processor_dirs"]:
            pass  # removed after render decision below
        log(f"[solved] {c['id']} in {time.monotonic() - t0:.0f} s")

        rows = G.D_ROWS if c["geometry"] == "geometry_D" else G.ANGLED_ROWS
        rows_name = G.D_GEOMETRY if c["geometry"] == "geometry_D" else "c"
        res = M.analyse(cdir, rows_name, rows)
        res.pop("history", None)
        st["metrics"] = res
        st["stages"]["post"] = "ok"
        write_json(cdir / "metrics.json", res)
        log(f"[metrics] {c['id']}: clearance={res.get('clearance_mm')} bypass={res.get('bypass_pct')} fan={res.get('fan_half_angle_deg')}")

        import shear as SH
        sh = SH.clean(SH.analyse_shear(cdir, rows_name, rows))
        write_json(cdir / "shear.json", sh)
        st["shear"] = sh["late_average"]
        st["stages"]["shear"] = "ok"
        log(f"[shear] {c['id']}: tau_mean={sh['late_average'].get('tau_mean_Pa')} Pa tau_max={sh['late_average'].get('tau_max_Pa')} Pa "
            f"core={sh['late_average'].get('potential_core_mm')} mm We_mean={sh['late_average'].get('we_mean')}")

        want_render = cfg["render"] if args.render is None else args.render
        if want_render:
            st["render"] = render_case(cdir, meta, cfg["render_fps"], pvbatch, log)
            log(f"[render] {c['id']}: {st['render']}")
        if np_ > 1 and not cfg["keep_processor_dirs"]:
            for p in cdir.glob("processor*"):
                shutil.rmtree(p)
        st["status"] = "completed"
        done.write_text(dt.datetime.now().astimezone().isoformat(timespec="seconds") + "\n")
    except Exception as e:  # one case failing must not stop the sweep
        st["status"] = "failed"
        st["error"] = f"{type(e).__name__}: {e}"
        st["traceback"] = traceback.format_exc()
        log(f"[FAILED] {c['id']}: {st['error']}")
    st["wall_s"] = round(time.monotonic() - t0, 1)
    st["finished"] = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    write_json(status_path, st)
    return st


# ---------------------------------------------------------------- main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    ap.add_argument("--out", type=Path, default=None, help=f"output directory (default {DEFAULT_OUT})")
    ap.add_argument("--np", type=int, default=None, help="MPI ranks per case (overrides config)")
    ap.add_argument("--of-source", default=None, help="shell command that loads OpenFOAM, e.g. 'source /usr/lib/openfoam/openfoam2312/etc/bashrc'")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--no-function-objects", action="store_true", help="add -noFunctionObjects (Debian v1912 bug on the assistant box)")
    g.add_argument("--function-objects", action="store_true", help="never add -noFunctionObjects")
    r = ap.add_mutually_exclusive_group()
    r.add_argument("--render", dest="render", action="store_true", default=None)
    r.add_argument("--no-render", dest="render", action="store_false")
    ap.add_argument("--pvbatch", default=None, help="path to pvbatch if not on PATH")
    ap.add_argument("--dry-run", action="store_true", help="print the plan and commands, run nothing")
    ap.add_argument("--smoke", action="store_true", help="one coarse case to 0.04 ms, with rendering, in OUT/smoke")
    ap.add_argument("--force", action="store_true", help="rerun cases even if CASE_DONE exists")
    ap.add_argument("--only", default=None, help="comma-separated case ids to run")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    out = (args.out or DEFAULT_OUT).resolve()
    args.end_time_s = None
    if args.smoke:
        cfg = dict(cfg, geometries=["geometry_D"], grids=["coarse"], pc_bar=[5.0], skip=[], render=True)
        args.end_time_s = 4e-5
        cfg["write_interval_s"] = 2e-5
        if args.out is None:
            out = (DEFAULT_OUT / "smoke").resolve()
    cases = expand_cases(cfg)
    if args.only:
        want = set(args.only.split(","))
        cases = [c for c in cases if c["id"] in want]
    np_ = args.np or cfg["np"]

    of_source = None
    info = {"version": "unknown", "flavour": "unknown"}
    try:
        of_source = find_of_source(args.of_source)
        info = probe_openfoam(of_source)
    except Exception as e:
        if not args.dry_run:
            print(f"ERROR: {e}", file=sys.stderr)
            return 2
        info["error"] = str(e)
    no_fo, why = detect_no_function_objects(info, args.no_function_objects, args.function_objects)
    want_render = cfg["render"] if args.render is None else args.render
    pvbatch = find_pvbatch(args.pvbatch) if want_render else None

    if args.dry_run:
        print(f"config: {args.config}")
        print(f"output: {out}")
        print(f"OpenFOAM: version {info.get('version')} ({info.get('flavour')}), source: {of_source or 'already on PATH'}")
        print(f"-noFunctionObjects: {no_fo} ({why})")
        print(f"MPI ranks per case: {np_}")
        print(f"render: {want_render} (pvbatch: {pvbatch or 'not found'}, ffmpeg: {shutil.which('ffmpeg') or 'not found'})")
        print(f"endTime: {(args.end_time_s or cfg['end_time_s']) * 1e3:g} ms, writeInterval: {cfg['write_interval_s'] * 1e3:g} ms")
        print(f"cases: {len(cases)}")
        for c in cases:
            done = (out / "cases" / c["id"] / "CASE_DONE").exists()
            print(f"  {c['id']}{'  [done, will skip]' if done else ''}")
        print("commands per case:")
        for name, argv in case_commands(np_, no_fo):
            print("  " + shell_line(of_source, argv))
        return 0

    out.mkdir(parents=True, exist_ok=True)
    log = Log(out / "sweep.log")
    ensure_solver(of_source, log)
    done_marker = out / "SWEEP_DONE"
    if done_marker.exists():
        done_marker.unlink()
    t0 = time.monotonic()
    log(f"=== sweep start: {len(cases)} cases, np={np_}, OpenFOAM {info.get('version')} ({info.get('flavour')}), "
        f"-noFunctionObjects={no_fo} ({why}), render={want_render}, out={out}")
    results = []
    for i, c in enumerate(cases, 1):
        log(f"--- case {i}/{len(cases)}")
        try:
            results.append(run_case(c, out, cfg, args, of_source, no_fo, pvbatch, log))
        except Exception as e:
            log(f"[FAILED] {c['id']} outside case handler: {e}")
            results.append(dict(id=c["id"], status="failed", error=str(e)))
    summary = {
        "status": "PREDICTED",
        "config": str(args.config),
        "openfoam": info,
        "no_function_objects": no_fo,
        "np": np_,
        "n_cases": len(cases),
        "completed": sum(r.get("status") == "completed" for r in results),
        "failed": sum(r.get("status") == "failed" for r in results),
        "wall_s": round(time.monotonic() - t0, 1),
        "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
        "cases": [
            {k: r.get(k) for k in ("id", "geometry", "grid", "pc_bar", "status", "wall_s", "error", "skipped_resume", "render")}
            | {"metrics": {mk: (r.get("metrics") or {}).get(mk) for mk in (
                "clearance_mm", "late_min_snapshot_clearance_mm", "final_snapshot_clearance_mm",
                "bypass_pct", "fan_half_angle_deg", "original_cadence_average", "cells", "h_mm")}}
            for r in results
        ],
    }
    write_json(out / "sweep_summary.json", summary)
    done_marker.write_text(summary["finished"] + "\n")
    log(f"=== SWEEP_DONE: {summary['completed']} completed, {summary['failed']} failed, {summary['wall_s']} s")
    return 0 if summary["failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
