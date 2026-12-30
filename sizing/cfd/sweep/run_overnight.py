#!/usr/bin/env python3
"""Fire-and-forget overnight MR-02 CFD runner for computadora (ESI OpenFOAM v2412).

Runs all three configurations in order:
  1. Group A: Phase 1 open pipe (compressibleInterFoam + Y_gox tracer, Pc = 1.145 bar)
  2. Group C: Phase 2 subsonic stator (compressibleInterFoam + Y_gox tracer, matched Pc = 1.065 bar)
  3. Group B: Phase 2 choked stator (interFoamGox cold incompressible, Pc = 4/5/6 bar, 1.278 in bore)

All cases use the real Sch 80S pipe ID: 1.278 in (32.461 mm, R = 16.2305 mm).
Resumable via CASE_DONE. Each case is independent; a failure is logged and does not stop the run.
Writes SWEEP_DONE + sweep_summary.json and copies outputs to --export-dir if present.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path

SWEEP_DIR = Path(__file__).resolve().parent
CFD_ROOT = SWEEP_DIR.parent
DEFAULT_OUT = CFD_ROOT / "runs" / "overnight"
DEFAULT_EXPORT = Path("/mnt/c/Users/tyler/mr02_overnight/results")

if str(SWEEP_DIR) not in sys.path:
    sys.path.insert(0, str(SWEEP_DIR))

import flow_quality as FQ  # noqa: E402
import generate_case as G  # noqa: E402
import generate_compressible as GC  # noqa: E402
import make_video as MV  # noqa: E402
import metrics as M  # noqa: E402
import run_sweep as R  # noqa: E402
import shear as S  # noqa: E402


def build_overnight_plan(quick: bool = False) -> list[dict]:
    """Return the ordered list of cases: A -> C -> B."""
    if quick:
        return [
            dict(id="A_open__geometry_D__quick__pc1p145", group="A_phase1_open_pipe", compressible=True,
                 geometry="geometry_D", grid="quick", pc_bar=1.145, p_out_bar=1.130,
                 end_time_s=4e-5, write_interval_s=2e-5),
            dict(id="C_subsonic__geometry_D__quick__pc1p065", group="C_subsonic_stator", compressible=True,
                 geometry="geometry_D", grid="quick", pc_bar=1.065, p_out_bar=1.01325,
                 end_time_s=4e-5, write_interval_s=2e-5),
            dict(id="B_stator__geometry_D__coarse__pc5", group="B_phase2_stator", compressible=False,
                 geometry="geometry_D", grid="coarse", pc_bar=5.0,
                 end_time_s=4e-5, write_interval_s=2e-5),
        ]

    plan: list[dict] = []
    # 1. Group A: Phase 1 open pipe (compressible, Sch 80S 1.278 in bore, eta_c* 0.90)
    plan += [
        dict(id="A_open__geometry_D__coarse__pc1p145", group="A_phase1_open_pipe", compressible=True,
             geometry="geometry_D", grid="coarse", pc_bar=1.1451, p_out_bar=1.130,
             end_time_s=2.5e-3, write_interval_s=5e-5),
        dict(id="A_open__geometry_D__medium__pc1p145", group="A_phase1_open_pipe", compressible=True,
             geometry="geometry_D", grid="medium", pc_bar=1.1451, p_out_bar=1.130,
             end_time_s=2.5e-3, write_interval_s=5e-5),
        dict(id="A_open__baseline_panel_c__medium__pc1p145", group="A_phase1_open_pipe", compressible=True,
             geometry="baseline_panel_c", grid="medium", pc_bar=1.1451, p_out_bar=1.130,
             end_time_s=2.5e-3, write_interval_s=5e-5),
        dict(id="A_open__geometry_D__fullpipe__pc1p145", group="A_phase1_open_pipe", compressible=True,
             geometry="geometry_D", grid="fullpipe", pc_bar=1.1451, p_out_bar=1.01325,
             end_time_s=2.5e-3, write_interval_s=5e-5),
    ]
    # 2. Group C: Phase 2 subsonic stator (1 representative matched compressible case, U/c0 = 0.452)
    plan += [
        dict(id="C_subsonic__geometry_D__medium__pc1p065", group="C_subsonic_stator", compressible=True,
             geometry="geometry_D", grid="medium", pc_bar=1.065, p_out_bar=1.01325,
             end_time_s=2.5e-3, write_interval_s=5e-5),
    ]
    # 3. Group B: Phase 2 choked stator (all 18 interFoamGox cases regenerated on 1.278 in Sch 80S bore)
    for geo in ("geometry_D", "baseline_panel_c"):
        for grid in ("coarse", "medium", "fine"):
            for pc in (5.0, 4.0, 6.0):
                plan.append(dict(
                    id=f"B_stator__{R.case_id(geo, grid, pc)}",
                    group="B_phase2_stator",
                    compressible=False,
                    geometry=geo, grid=grid, pc_bar=pc,
                    end_time_s=1.8e-3, write_interval_s=2e-5,
                ))
    # 4. Stage 2 (Laser approved, t95u): full-pipe stator-condition cases, appended at the END.
    #    Same fullpipe mesh and 2.5 ms as A_open__geometry_D__fullpipe__pc1p145.
    plan += [
        dict(id="B_stator__geometry_D__fullpipe__pc5", group="B_phase2_stator", compressible=True,
             geometry="geometry_D", grid="fullpipe", pc_bar=5.0, p_out_bar=5.0, gox_inlet="unchoked",
             end_time_s=2.5e-3, write_interval_s=5e-5),
        dict(id="C_subsonic__geometry_D__fullpipe__pc1p065", group="C_subsonic_stator", compressible=True,
             geometry="geometry_D", grid="fullpipe", pc_bar=1.065, p_out_bar=1.01325,
             end_time_s=2.5e-3, write_interval_s=5e-5),
    ]
    return plan


def probe_function_objects(of_source: str | None, tmp_dir: Path, log) -> bool:
    """Return True if OpenFOAM functionObjects work (False if OSHA1stream/sha1 bug triggers)."""
    probe_dir = tmp_dir / "_fo_probe"
    if probe_dir.exists():
        shutil.rmtree(probe_dir)
    GC.generate_compressible_case(
        probe_dir, "geometry_D", "quick", 1.145, 1.130,
        end_time_s=1e-8, write_interval_s=1e-8, n_procs=1,
    )
    cmd = R.shell_line(of_source, ["blockMesh"]) + " && " + R.shell_line(of_source, ["topoSet"]) + " && " +           R.shell_line(of_source, ["createPatch", "-overwrite"]) + " && " +           R.shell_line(of_source, ["compressibleInterFoam"])
    p = subprocess.run(["bash", "-c", cmd], cwd=probe_dir, capture_output=True, text=True, timeout=120)
    shutil.rmtree(probe_dir, ignore_errors=True)
    if p.returncode == 0:
        log("[probe] OpenFOAM functionObjects OK -> Y_gox scalarTransport FO enabled for compressible cases")
        return True
    out = (p.stdout + p.stderr)[-600:]
    if "sha1" in out.lower() or "OSHA1" in out:
        log("[probe] OpenFOAM sha1/functionObject bug detected -> falling back to -noFunctionObjects (compressible Y_gox FO skipped)")
        return False
    log(f"[probe] compressibleInterFoam probe with FO exited {p.returncode}; falling back to -noFunctionObjects. Tail: {out[-200:]}")
    return False


def _run_step(cmd_str: str, cwd: Path, log_path: Path, timeout_s: float) -> tuple[int, float]:
    t0 = time.monotonic()
    with log_path.open("w") as fh:
        fh.write(f"# cmd: {cmd_str}\n")
        fh.flush()
        p = subprocess.run(["bash", "-c", cmd_str], cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, timeout=timeout_s)
    return p.returncode, time.monotonic() - t0


def run_one_case(
    c: dict, out_root: Path, n_procs: int, of_source: str | None,
    fo_ok: bool, pvbatch: str | None, timeout_h: float, force: bool, log,
) -> dict:
    cdir = out_root / "cases" / c["id"]
    done = cdir / "CASE_DONE"
    st_path = cdir / "status.json"
    if done.exists() and st_path.exists() and not force:
        prev = json.loads(st_path.read_text())
        prev["skipped_resume"] = True
        log(f"[skip] {c['id']} already has CASE_DONE")
        return prev

    if cdir.exists():
        shutil.rmtree(cdir)
    cdir.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()
    st = dict(c, status="running", started=dt.datetime.now().astimezone().isoformat(timespec="seconds"),
              steps=[], skipped_resume=False)
    try:
        if c["compressible"]:
            meta = GC.generate_compressible_case(
                cdir, c["geometry"], c["grid"], c["pc_bar"], c["p_out_bar"],
                config_group=c["group"], end_time_s=c["end_time_s"],
                write_interval_s=c["write_interval_s"], n_procs=n_procs,
                gox_inlet=c.get("gox_inlet", "choked"),
            )
            solver = "compressibleInterFoam"
            no_fo = not fo_ok
        else:
            meta = G.generate_case(
                cdir, c["geometry"], c["grid"], c["pc_bar"],
                end_time_s=c["end_time_s"], write_interval_s=c["write_interval_s"],
                n_procs=n_procs,
            )
            solver = R.SOLVER
            no_fo = not fo_ok
        st["cells_nominal"] = meta.get("cells_nominal")
        st["solver"] = solver
        st["no_function_objects"] = no_fo
        log(f"[start] {c['id']} ({c['group']}, {solver}, ~{st['cells_nominal']} cells, np={n_procs}, end={c['end_time_s']*1e3:g} ms)")

        deadline = t0 + timeout_h * 3600.0
        # Detect MPICH vs OpenMPI so parallel runs work on both Ubuntu WSL (OpenMPI) and conda box (MPICH)
        mpich_bin = None
        if of_source and "/.of2412/" in of_source and Path("/workspace/.of2412/bin/mpirun").exists():
            mpich_bin = "/workspace/.of2412/bin"
        cmds = R.case_commands(n_procs, no_fo, solver=solver)
        if mpich_bin:
            mpich_lib = "/workspace/.of2412/lib/mpich-3.3/libPstream.so"
            cmds = [(n, ([av[0], "-env", "LD_PRELOAD", mpich_lib] + [a for a in av[1:] if a != "--oversubscribe"]) if (av and av[0] == "mpirun" and n == "compressibleInterFoam") else [a for a in av if a != "--oversubscribe"]) for n, av in cmds]
        for name, argv in cmds:
            rem = max(60.0, deadline - time.monotonic())
            cmd_s = R.shell_line(of_source, argv)
            if mpich_bin:
                cmd_s = cmd_s.replace("&& ", f"&& PATH={mpich_bin}:$PATH ", 1)
            rc, dt_s = _run_step(cmd_s, cdir, cdir / f"log.{name}", rem)
            st["steps"].append({"step": name, "rc": rc, "wall_s": round(dt_s, 1)})
            log(f"  [{c['id']}] {name}: rc={rc} ({dt_s:.1f} s)")
            if rc != 0:
                raise RuntimeError(f"{name} exited with {rc}")

        # Clean processor* dirs after reconstructPar
        for pd in cdir.glob("processor*"):
            if pd.is_dir():
                shutil.rmtree(pd, ignore_errors=True)

        panel_id = "c" if c["geometry"] == "baseline_panel_c" else G.D_GEOMETRY
        rows_path = G.ANGLED_ROWS if c["geometry"] == "baseline_panel_c" else G.D_ROWS
        avg_from = min(1.2e-3, 0.5 * c["end_time_s"])
        # Post-process: metrics (clearance vs 16.2305 mm Sch 80S wall)
        try:
            st["metrics"] = M.analyse(cdir, panel_id, rows_path, avg_from=avg_from)
            (cdir / "metrics.json").write_text(json.dumps(st["metrics"], indent=2))
        except Exception as e:
            st["metrics_error"] = str(e)
            log(f"  [{c['id']}] metrics warning: {e}")

        # Post-process: flow_quality (peak speed audit + stator-inlet exit-plane quality)
        try:
            st["flow_quality"] = FQ.analyze_case(cdir)
        except Exception as e:
            st["flow_quality_error"] = str(e)
            log(f"  [{c['id']}] flow_quality warning: {e}")

        # Post-process: shear (requires Y_gox; skip cleanly if absent)
        times = M.list_time_dirs(cdir)
        if times and (times[-1][1] / "Y_gox").exists():
            try:
                st["shear"] = S.analyse_shear(cdir, panel_id, rows_path, write_fields=True)
                (cdir / "shear.json").write_text(json.dumps(st["shear"], indent=2))
            except Exception as e:
                st["shear_error"] = str(e)
                log(f"  [{c['id']}] shear warning: {e}")
        else:
            st["shear"] = {"skipped": "Y_gox not present"}

        # Renders (pvbatch) + video encoding (ffmpeg or imageio-ffmpeg or frames-only)
        st["renders"] = {}
        if pvbatch:
            if c["compressible"]:
                rc, dt_s = _run_step(f"{shlex.quote(pvbatch)} {shlex.quote(str(SWEEP_DIR / 'render_compressible.py'))} {shlex.quote(str(cdir))}",
                                     cdir, cdir / "log.render_comp", 1800)
                if rc == 0 and (cdir / "frames_comp").exists():
                    try:
                        st["renders"]["comp"] = MV.encode(cdir / "frames_comp", cdir / f"{c['id']}_comp.mp4", fps=20)
                    except Exception as e:
                        st["renders"]["comp"] = {"encoded": False, "reason": str(e)}
                else:
                    st["renders"]["comp"] = {"encoded": False, "reason": f"pvbatch rc={rc}"}
            else:
                for tag, script, fdir, mp4 in (
                    ("spray", "render_spray.py", "frames", f"{c['id']}_spray.mp4"),
                    ("shear", "render_shear.py", "frames_shear", f"{c['id']}_shear.mp4"),
                ):
                    rc, dt_s = _run_step(
                        f"{shlex.quote(pvbatch)} {shlex.quote(str(SWEEP_DIR / script))} --case {shlex.quote(str(cdir))}",
                        cdir, cdir / f"log.render_{tag}", 1800,
                    )
                    if rc == 0 and (cdir / fdir).exists():
                        try:
                            st["renders"][tag] = MV.encode(cdir / fdir, cdir / mp4, fps=20)
                        except Exception as e:
                            st["renders"][tag] = {"encoded": False, "reason": str(e)}
                    else:
                        st["renders"][tag] = {"encoded": False, "reason": f"pvbatch rc={rc}"}
        else:
            st["renders"] = {"skipped": "pvbatch not found"}

        st["status"] = "completed"
        st["wall_s"] = round(time.monotonic() - t0, 1)
        st_path.write_text(json.dumps(st, indent=2))
        done.write_text(f"completed {st['wall_s']} s\n")
        log(f"[done] {c['id']} in {st['wall_s']:.1f} s")
    except Exception as e:
        st["status"] = "failed"
        st["error"] = str(e)
        st["wall_s"] = round(time.monotonic() - t0, 1)
        st_path.write_text(json.dumps(st, indent=2))
        log(f"[FAIL] {c['id']} after {st['wall_s']:.1f} s: {e}")
    return st


def export_results(out_root: Path, export_dir: Path, log) -> None:
    """Copy summary, log, per-case JSONs, representative PNGs, and MP4s to export_dir."""
    export_dir.mkdir(parents=True, exist_ok=True)
    for name in ("sweep_summary.json", "SWEEP_DONE", "overnight.log"):
        src = out_root / name
        if src.exists():
            shutil.copy2(src, export_dir / name)
    cases_dst = export_dir / "cases"
    cases_dst.mkdir(exist_ok=True)
    for cdir in sorted((out_root / "cases").glob("*")):
        if not cdir.is_dir():
            continue
        dst = cases_dst / cdir.name
        dst.mkdir(exist_ok=True)
        for fn in ("status.json", "case_meta.json", "metrics.json", "shear.json", "flow_quality.json"):
            f = cdir / fn
            if f.exists():
                shutil.copy2(f, dst / fn)
        for mp4 in cdir.glob("*.mp4"):
            shutil.copy2(mp4, dst / mp4.name)
        # Copy first and last frame PNG from any frame dir so plots are always inspectable even without ffmpeg
        for fdir_name in ("frames_comp", "frames", "frames_shear"):
            fdir = cdir / fdir_name
            if fdir.is_dir():
                pngs = sorted(fdir.glob("*.png"))
                if pngs:
                    shutil.copy2(pngs[-1], dst / f"{fdir_name}_last.png")
    log(f"[export] copied results to {export_dir}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--np", type=int, default=14)
    ap.add_argument("--of-source", default=None)
    ap.add_argument("--export-dir", type=Path, default=None)
    ap.add_argument("--timeout-h", type=float, default=2.0)
    ap.add_argument("--quick", action="store_true", help="tiny meshes + 0.04 ms endTime for box verification")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--no-render", action="store_true")
    a = ap.parse_args(argv)

    a.out.mkdir(parents=True, exist_ok=True)
    log = R.Log(a.out / "overnight.log")
    of_source = R.find_of_source(a.of_source)
    of_info = R.probe_openfoam(of_source)
    log(f"[env] OpenFOAM {of_info['version']} ({of_info['flavour']}), source={of_source or 'PATH'}, np={a.np}, quick={a.quick}")

    R.ensure_solver(of_source, log=log)
    fo_ok = probe_function_objects(of_source, a.out, log)
    pvbatch = None if a.no_render else shutil.which("pvbatch")
    log(f"[env] pvbatch={pvbatch or 'not found'}, ffmpeg={MV.find_ffmpeg() or 'not found (frames only)'}")

    plan = build_overnight_plan(quick=a.quick)
    log(f"[plan] {len(plan)} cases in order A -> C -> B: {[c['id'] for c in plan]}")

    t_all = time.monotonic()
    results = []
    for c in plan:
        results.append(run_one_case(c, a.out, a.np, of_source, fo_ok, pvbatch, a.timeout_h, a.force, log))

    summary = {
        "status": "PREDICTED",
        "bore_in": 1.278,
        "pipe_spec": "NPS 1-1/4 Sch 80S (32.461 mm ID, R = 16.2305 mm)",
        "openfoam": of_info,
        "function_objects_enabled": fo_ok,
        "quick_mode": a.quick,
        "np": a.np,
        "finished": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
        "total_wall_s": round(time.monotonic() - t_all, 1),
        "n_total": len(results),
        "n_completed": sum(1 for r in results if r.get("status") == "completed"),
        "n_failed": sum(1 for r in results if r.get("status") == "failed"),
        "cases": results,
    }
    (a.out / "sweep_summary.json").write_text(json.dumps(summary, indent=2))
    (a.out / "SWEEP_DONE").write_text(f"done {summary['finished']} completed={summary['n_completed']}/{summary['n_total']}\n")
    log(f"[complete] {summary['n_completed']}/{summary['n_total']} completed, {summary['n_failed']} failed in {summary['total_wall_s']:.1f} s")

    exp = a.export_dir
    if exp is None and DEFAULT_EXPORT.parent.exists():
        exp = DEFAULT_EXPORT
    if exp is not None:
        export_results(a.out, exp, log)

    return 0 if summary["n_failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
