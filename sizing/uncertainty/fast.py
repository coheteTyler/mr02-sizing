"""Batch solver: compiles the C translation of the scalar model on first use."""
from __future__ import annotations

import ctypes
import functools
import hashlib
import os
import shutil
import subprocess
import tempfile
from dataclasses import fields
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

OUTPUT_KEYS = (
    "pc_bar", "of", "mdot_diesel", "mdot_gox", "mdot_total", "t0_k",
    "diesel_dp_bar", "diesel_stiffness", "diesel_manifold_bar", "gox_dp_bar",
    "gox_manifold_bar", "gox_mach_exit", "gox_choke_margin", "gox_choked", "J",
    "ring_dp_bar", "ring_dp_over_pc", "turbine_shaft_kw", "turbine_isentropic_kw",
    "gox_stiffness", "tau_res_ms", "lstar_m",
    "t_wall_30s_SS304_k", "t_wall_30s_SS316_k", "t_throat_30s_k", "throat_choked",
)


def constants() -> dict:
    from sizing.uncertainty import model as m
    fb = m.fb
    p = m.PIPE_SPECS["NPS_1.25_Sch80S"]
    from sizing.cooling.cooling import MATERIALS
    c = dict(
        INCH=m.IN, PATM=m.P_ATM, N_DIESEL=m.N_DIESEL, N_GOX=m.N_GOX,
        D_DIESEL_IN=m.D_DIESEL_IN, D_GOX_IN=m.D_GOX_IN, D_THROAT_IN=m.D_THROAT_IN,
        CHECK_CRACK_PA=m.CHECK_CRACK_PA, DRHO_DT=m.DRHO_DT, MU_DIESEL_NOM=m.MU_DIESEL_NOM,
        K_RING=m.K_RING, DC_RING=m.DC_RING, GAMMA_O=m.GAMMA_O, R_O=m.R_O, T_O=m.T_O,
        FT_TO_M=fb.FT_TO_M, MU_GOX=fb.MU_GOX,
        D_FUEL_LINE=fb.TUBES_M["3/8_OD_x_0.035"][1],
        D_GOX_LINE=fb.TUBES_M["1/2_OD_x_0.035"][1],
        K_FUEL_LINE=fb.K_BALL_VALVE + fb.K_CHECK_VALVE + fb.K_FILTER + 3 * fb.K_ELBOW_90 + fb.K_ENTRANCE + fb.K_EXIT,
        K_GOX_LINE=fb.K_BALL_VALVE + fb.K_CHECK_VALVE + 2 * fb.K_ELBOW_90 + fb.K_ENTRANCE + fb.K_EXIT,
        PIPE_ID=p.id_m, PIPE_WALL=p.wall_m, PIPE_AREA=p.area_m2, CHAMBER_LENGTH=m.CHAMBER_LENGTH,
        NIN=len(fields(m.Inputs)), NOUT=len(OUTPUT_KEYS) + 1,
    )
    for key, suffix in (("SS304", "304"), ("SS316", "316")):
        mat = MATERIALS[key]
        c["RHO" + suffix] = mat.rho_kg_m3
        c["CP" + suffix] = mat.cp_j_kgk
        c["K" + suffix] = mat.k_w_mk
    return c


@functools.lru_cache(maxsize=1)
def library():
    cc = shutil.which("cc") or shutil.which("gcc")
    if cc is None:
        raise RuntimeError("The batch solver requires a C compiler (cc or gcc).")
    src = (HERE / "fast_kernel.c").read_text()
    lines = ["#define _GNU_SOURCE"]
    for k, v in constants().items():
        value = str(v) if isinstance(v, int) else repr(float(v))
        lines.append("#define " + k + " " + value)
    header = chr(10).join(lines) + chr(10)
    digest = hashlib.sha256((src + header).encode()).hexdigest()[:16]
    build = Path(tempfile.gettempdir()) / f"mr02-uncertainty-{os.getuid()}-{digest}"
    build.mkdir(parents=True, exist_ok=True)
    libpath = build / "kernel.so"
    if not libpath.exists():
        with tempfile.TemporaryDirectory(dir=build) as tmp:
            tmp = Path(tmp)
            (tmp / "constants.h").write_text(header)
            (tmp / "fast_kernel.c").write_text(src)
            out = tmp / "kernel.so"
            cmd = [cc, "-O3", "-std=c99", "-shared", "-fPIC", "-fopenmp", "-D_GNU_SOURCE",
                   str(tmp / "fast_kernel.c"), "-lm", "-o", str(out)]
            proc = subprocess.run(cmd, capture_output=True, text=True)
            if proc.returncode:
                raise RuntimeError("C compilation failed: " + proc.stderr)
            os.replace(out, libpath)
    lib = ctypes.CDLL(str(libpath))
    ptr = ctypes.POINTER(ctypes.c_double)
    lib.solve_batch.argtypes = [ctypes.c_int, ptr, ptr, ptr, ptr, ptr,
                               ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int]
    lib.solve_batch.restype = None
    return lib


def evaluate_batch(xs, thermo, walls: bool = True, workers: int = 2) -> dict:
    from sizing.uncertainty import model as m
    if not 1 <= workers <= 2:
        raise ValueError("workers must be 1 or 2")
    names = [f.name for f in fields(m.Inputs)]
    x = np.ascontiguousarray([[getattr(s, k) for k in names] for s in xs], dtype=np.float64)
    if len(xs) == 0:
        raise ValueError("at least one sample is required")
    y = np.empty((len(xs), len(OUTPUT_KEYS) + 1), dtype=np.float64)
    of = np.ascontiguousarray(thermo.of, dtype=np.float64)
    pc = np.ascontiguousarray(thermo.pc, dtype=np.float64)
    tab = np.ascontiguousarray(np.stack([thermo.tab[k] for k in thermo.KEYS]), dtype=np.float64)
    ptr = ctypes.POINTER(ctypes.c_double)
    def p(a):
        return a.ctypes.data_as(ptr)
    library().solve_batch(len(xs), p(x), p(y), p(of), p(pc), p(tab), len(of), len(pc), int(walls), workers)
    out = {k: y[:, i].copy() for i, k in enumerate(OUTPUT_KEYS)}
    out["error_code"] = y[:, -1].astype(int)
    return out
