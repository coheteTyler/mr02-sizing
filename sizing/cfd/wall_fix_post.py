"""Post-processing for the compact panel c wall-fix study. CFD values are PREDICTED."""
from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
sys.path.insert(0, str(ROOT.parent / "injector"))

from cfd.wall_fix_compact import (
    BOX_MM, FIXED, GRIDS, R_MM, ROWS_PATH, RUNS_DIR, SUMMARY_PATH, PLOT_PATH, case_path,
)
from cfd.geometries.mr02_vof import load_angled_panel
from cfd.openfoam import (
    list_time_dirs, parse_check_mesh, parse_vof_log, read_cell_centers,
    read_internal_scalar, read_patch_area,
)
from cfd.postprocess_m2 import _basis_perp

BASELINE = {"coarse": "panel_c_gci_coarse", "medium": "mr02_tier2_panel_c", "fine": "panel_c_gci_fine"}
METRICS = {
    "clearance_mm": "Wall clearance (mm)",
    "fan_half_angle_deg": "Fan half-angle (deg)",
    "bypass_pct": "GOX bypass (%)",
}


def gci(phi, h):
    """Three-grid Richardson/Roache GCI. Input order is arbitrary."""
    order = np.argsort(h)
    p1, p2, p3 = [float(phi[i]) for i in order]
    h1, h2, h3 = [float(h[i]) for i in order]
    r21, r32 = h2 / h1, h3 / h2
    e21, e32 = p2 - p1, p3 - p2
    out = dict(phi_fine_medium_coarse=[p1, p2, p3], h_fine_medium_coarse_mm=[h1, h2, h3],
               r21=r21, r32=r32, fs=1.25)
    if abs(e21) < 1e-14 or abs(e32) < 1e-14:
        out.update(kind="equal successive values", p=None, extrapolated=None, gci_fine_pct=None,
                   uncertainty_abs=None)
        return out
    ratio = e32 / e21
    if ratio <= 0:
        kind = "oscillatory"
    elif abs(e21) < abs(e32):
        kind = "monotonic convergent"
    else:
        kind = "monotonic divergent"
    out["kind"] = kind

    def residual(p):
        return (r21**p - 1.0) / (r21**p * (r32**p - 1.0)) - e21 / e32

    # phi(h) = phi0 + C h^p
    # e21 = C h1^p (r21^p - 1)
    # e32 = C h2^p (r32^p - 1)
    p = None
    if ratio > 0:
        try:
            p = float(brentq(residual, 1e-4, 30.0))
        except ValueError:
            p = None
    if p is None:
        # No formal Richardson extrapolation. Report a conservative spread-based band separately.
        spread = max(p1, p2, p3) - min(p1, p2, p3)
        out.update(p=None, extrapolated=None, gci_fine_pct=None, uncertainty_abs=None,
                   fallback_spread_abs=spread, fallback_3x_spread_abs=3.0 * spread,
                   fallback_3x_spread_pct=300.0 * spread / abs(p1) if p1 else None)
        return out
    ext = p1 + (p1 - p2) / (r21**p - 1.0)
    unc = 1.25 * abs(p1 - p2) / (r21**p - 1.0)
    unc_med = 1.25 * abs(p2 - p3) / (r32**p - 1.0)
    out.update(p=p, extrapolated=float(ext), uncertainty_abs=float(unc),
               gci_fine_pct=float(100 * unc / abs(p1)) if p1 else None,
               gci_medium_pct=float(100 * unc_med / abs(p2)) if p2 else None,
               asymptotic_index=float(unc_med / (r21**p * unc)) if unc else None)
    return out


def frame(case):
    meta_path = Path(case) / "case_meta.json"
    if meta_path.exists():
        m = json.loads(meta_path.read_text())
        return np.array(m["rotation"], float), np.array(m["local_box_mm"], float), m
    cc = read_cell_centers(case)
    # Baseline cases share the original axis-aligned box.
    return np.eye(3), np.array([-5.0, 16.5, -11.0, 11.0, 0.0, 20.0]), {}


class Grid:
    def __init__(self, case):
        self.case = Path(case)
        self.T, self.box, self.meta = frame(case)
        self.cc = read_cell_centers(case)
        self.local = self.cc @ self.T.T
        self.axes = [np.unique(np.round(self.local[:, i], 8)) for i in range(3)]
        self.shape = tuple(len(a) for a in self.axes)
        if int(np.prod(self.shape)) != len(self.cc):
            raise ValueError(f"Non-Cartesian local grid in {case}: {self.shape}, {len(self.cc)}")
        self.idx = tuple(np.searchsorted(self.axes[i], np.round(self.local[:, i], 8)) for i in range(3))
        self.dx = np.array([(self.box[2*i+1] - self.box[2*i]) * 1e-3 / self.shape[i] for i in range(3)])
        self.h = float(np.prod(self.dx) ** (1/3))

    def interpolate(self, alpha, pts):
        arr = np.empty(self.shape)
        arr[self.idx] = alpha
        f = RegularGridInterpolator(tuple(self.axes), arr, bounds_error=False, fill_value=np.nan)
        return f(pts @ self.T.T)


def bypass_points(g):
    rad = 0.5 * (5 / 32) * 0.0254
    u, v = _basis_perp(g["d_ox"])
    xs = np.linspace(-rad, rad, 31)
    X, Y = np.meshgrid(xs, xs)
    disk = X**2 + Y**2 <= rad**2
    origins = g["G"] + X[disk, None] * u + Y[disk, None] * v
    L = float(np.linalg.norm(g["C"] - g["G"]))
    ts = np.linspace(0.5 * L, L + 6e-3, 80)
    return origins[:, None, :] + ts[None, :, None] * g["d_ox"]


def metrics(grid, g, alpha, pts=None):
    cc = grid.cc
    if pts is None:
        pts = bypass_points(g)
    r = np.hypot(cc[:, 0], cc[:, 1])
    zw = (cc[:, 2] >= 4e-3) & (cc[:, 2] <= 19e-3)
    m = zw & (alpha >= 0.05)
    if not m.any():
        return None
    i = int(np.argmax(np.where(m, r, -1)))
    rel = cc - g["I"]
    sb, sf, sn = rel @ g["b"], rel @ g["f"], rel @ g["n"]
    pre = (np.abs(sb - 3.5e-3) < 0.6e-3) & (np.abs(sn) < 1.2e-3) & (alpha >= 0.5)
    fan = math.degrees(math.atan2(float(np.max(np.abs(sf[pre]))), 3.5e-3)) if pre.any() else None
    ar = grid.interpolate(alpha, pts.reshape(-1, 3)).reshape(pts.shape[:2])
    missing = ~np.isfinite(ar)
    # Outside the sampled cell-center range, use nearest edge only within half a cell.
    if missing.any():
        loc = pts.reshape(-1, 3) @ grid.T.T
        clipped = loc.copy()
        for k in range(3):
            clipped[:, k] = np.clip(loc[:, k], grid.axes[k][0], grid.axes[k][-1])
        outside = np.any((loc < grid.box[[0, 2, 4]] * 1e-3 - 1e-10) |
                         (loc > grid.box[[1, 3, 5]] * 1e-3 + 1e-10), axis=1)
        if outside.any():
            raise ValueError(f"{grid.case.name}: {int(outside.sum())} bypass samples outside domain")
        fill = grid.interpolate(alpha, clipped @ grid.T).reshape(ar.shape)
        ar = np.where(missing, fill, ar)
    mx = ar.max(axis=1)
    thresholds = {}
    for thr in (0.5, 0.1, 0.05, 0.01):
        mm = zw & (alpha >= thr)
        thresholds[str(thr)] = float(R_MM - r[mm].max() * 1e3) if mm.any() else None
    allm = alpha >= 0.05
    return dict(
        clearance_mm=float(R_MM - r[i] * 1e3),
        max_radius_mm=float(r[i] * 1e3),
        max_radius_xyz_mm=(cc[i] * 1e3).tolist(),
        fan_half_angle_deg=fan,
        bypass_pct=float(100 * np.mean(mx < 0.05)),
        bypass_alpha010_pct=float(100 * np.mean(mx < 0.10)),
        clearance_by_alpha_mm=thresholds,
        clearance_all_z_mm=float(R_MM - r[allm].max() * 1e3),
        liquid_tip_z_mm=float(cc[allm, 2].max() * 1e3),
    )


def analyse(case, name, avg_from=1.2e-3):
    case = Path(case)
    grid = Grid(case)
    g = load_angled_panel(name, ROWS_PATH)
    pts = bypass_points(g)
    hist = []
    avg = []
    for t, p in list_time_dirs(case):
        if t <= 0 or not (p / "alpha.diesel").exists():
            continue
        a = read_internal_scalar(p / "alpha.diesel")
        d = metrics(grid, g, a, pts)
        if d is not None:
            hist.append(dict(t_ms=round(t * 1e3, 4), **d))
        if t >= avg_from - 1e-9:
            avg.append((t, a))
    if not avg:
        raise ValueError(f"No averaging snapshots in {case}")
    alpha = np.mean([a for _, a in avg], axis=0)
    out = metrics(grid, g, alpha, pts)
    cc = grid.cc
    r = np.hypot(cc[:, 0], cc[:, 1])
    side = np.zeros(len(cc), dtype=bool)
    for k in range(2):
        side |= (grid.idx[k] == 0) | (grid.idx[k] == grid.shape[k] - 1)
    mesh = parse_check_mesh((case / "log.checkMesh").read_text())
    log = parse_vof_log((case / "log.interFoam").read_text())
    volume = np.ones(len(cc))
    if grid.meta:
        bm = (case / "system/blockMeshDict").read_text()
        vt = re.search(r"vertices\s*\((.*?)\);", bm, re.S).group(1)
        vertices = np.array([[float(v) for v in q.split()] for q in re.findall(r"\(([^()]+)\)", vt)])
        local_vertices = vertices @ grid.T.T
        blocks = re.findall(r"hex\s*\(([^()]+)\)\s*\(([^()]+)\)", bm)
        volume[:] = 0
        for ids, counts in blocks:
            ids = [int(v) for v in ids.split()]
            counts = [int(v) for v in counts.split()]
            corners = local_vertices[ids]
            lo, hi = corners.min(axis=0), corners.max(axis=0)
            inside = np.all((grid.local >= lo - 1e-8) & (grid.local <= hi + 1e-8), axis=1)
            volume[inside] = float(np.prod((hi - lo) / counts)) * 1e9
        if np.any(volume <= 0):
            raise ValueError(f"{case.name}: missing cell volumes")
    else:
        volume *= float(np.prod(grid.dx * 1e3))
    late = [d for d in hist if d["t_ms"] >= avg_from * 1e3 - 1e-6]
    out.update(
        status="PREDICTED", case_name=case.name, geometry=name,
        cells=int(len(cc)), h_mm=grid.h * 1e3, spacing_mm=(grid.dx * 1e3).tolist(),
        mesh_ok=bool(mesh.get("ok")), solver=log,
        wall_time_s=grid.meta.get("wall_time_s"),
        averaging_times_ms=[round(t * 1e3, 4) for t, _ in avg],
        history=hist,
        side_boundary_liquid_cells=int(np.sum(side & (alpha >= 0.05))),
        side_boundary_max_alpha=float(alpha[side].max()),
        liquid_beyond_wall_pct=float(100 * (alpha * volume)[r > R_MM * 1e-3].sum() / (alpha * volume).sum()),
        late_min_snapshot_clearance_mm=float(min(d["clearance_mm"] for d in late)),
        patch_areas_mm2={p: float(read_patch_area(case, p) * 1e6) for p in ("diesel1", "diesel2", "gox")},
    )
    return out


def ray_wall(origin, direction, radius=R_MM):
    """First forward intersection of a straight ray with the cylindrical bore, in mm."""
    o = np.asarray(origin, float)
    d = np.asarray(direction, float)
    d = d / np.linalg.norm(d)
    A = float(d[0]**2 + d[1]**2)
    B = float(2 * (o[0]*d[0] + o[1]*d[1]))
    C = float(o[0]**2 + o[1]**2 - radius**2)
    if A < 1e-15:
        return None
    disc = B*B - 4*A*C
    if disc < 0:
        return None
    roots = [(-B + s*math.sqrt(disc))/(2*A) for s in (-1, 1)]
    roots = [s for s in roots if s >= 0]
    if not roots:
        return None
    s = min(roots)
    return dict(s_mm=float(s), xyz_mm=(o + s*d).tolist())


def corrected_loads(G, row):
    # Original diesel momentum uses a 30-degree doublet half-angle.
    Pd, Pox, ls = G.loads(5e5)
    half = math.radians(row.get("half_angle", 30.0))
    return Pd * math.cos(half) / math.cos(math.radians(30.0)), Pox, ls


def analytic(name, phi_deg, zmax=19.0):
    import gen3d as G
    row = json.loads(ROWS_PATH.read_text())[name]
    g = load_angled_panel(name, ROWS_PATH)
    Pd, Pox, ls = corrected_loads(G, row)
    I, C = g["I"] * 1e3, g["C"] * 1e3
    M = Pd * g["b"] + Pox * g["d_ox"]
    M /= np.linalg.norm(M)
    phi = math.radians(phi_deg)
    edges = []
    for sign in (-1, 1):
        v = math.cos(phi) * g["b"] + sign * math.sin(phi) * g["f"]
        hit = ray_wall(I, v)
        pC = I + row["s_b"] * 25.4 * v
        w = M + sign * math.tan(phi) * g["f"]
        w /= np.linalg.norm(w)
        hit2 = ray_wall(pC, w)
        if w[2] > 0:
            pend = pC + (zmax - pC[2]) / w[2] * w
        else:
            pend = pC
        edges.append(dict(sign=sign, straight_wall=hit, deflected_wall=hit2,
                          deflected_end_xyz_mm=pend.tolist()))
    # Dense evaluation of the piecewise fan envelope over the same axial window.
    max_straight = 0.0
    max_def = 0.0
    for a in np.linspace(-phi, phi, 101):
        v = math.cos(a)*g["b"] + math.sin(a)*g["f"]
        pC = I + row["s_b"]*25.4*v
        w = M + math.tan(a)*g["f"]
        for z in np.linspace(max(4.0, I[2]), zmax, 151):
            ps = I + (z-I[2])/v[2]*v if v[2] > 0 else I
            max_straight = max(max_straight, float(np.hypot(ps[0], ps[1])))
            pd = ps if z <= pC[2] else pC + (z-pC[2])/w[2]*w
            max_def = max(max_def, float(np.hypot(pd[0], pd[1])))
    return dict(status="PREDICTED", phi_deg=float(phi_deg), zmax_mm=zmax,
                resultant_direction=M.tolist(), edges=edges,
                straight_clearance_mm=R_MM-max_straight,
                deflected_clearance_mm=R_MM-max_def)


def geometry_report():
    import gen3d as G
    import gen3d_pick as P
    rows = json.loads(ROWS_PATH.read_text())
    out = {}
    for name, row in rows.items():
        Pd, Pox, ls = corrected_loads(G, row)
        previous_half = G.HALF
        G.HALF = math.radians(row.get("half_angle", 30.0))
        try:
            dd = G.doublet(row["r_i"], row["td"], row["lam"], row["chi"], row["lmax"])
            zf = 1.0
            if name == FIXED:
                _, cc_, dd_ = G.gox(dd, row["s_b"], row["rho"], row["psi"])
                zf = G.resultant(dd, cc_, dd_, Pd, Pox)["z_axis"]
            e = G.evaluate(row["r_i"], row["td"], row["lam"], row["chi"], row["lmax"],
                           row["psi"], zf, Pd, Pox, ls, sol=(row["s_b"], row["rho"]))
        finally:
            G.HALF = previous_half
        e["feasible"] = bool(G.feasible(e))
        g = load_angled_panel(name, ROWS_PATH)
        out[name] = dict(
            row=row,
            points_mm={k: (g[k]*1e3).tolist() for k in ("H1","H2","G","I","C")},
            directions={k: g[k].tolist() for k in ("d1","d2","d_ox","b","f","n")},
            web_min_mm=float(e["web_min"]*25.4),
            gap_mm=float(e["gap"]*25.4),
            gap_other_mm=float(e["gap_other"]*25.4),
            feasible=e["feasible"],
            hotspot_screen=bool(P.hotspot_ok(e)),
            strict_screen=bool(P.strict_ok(e)),
            resultant_miss_mm=float(e["miss"]*25.4),
            resultant_axis_z_mm=float(e["z_axis"]*25.4),
            gox_tilt_deg=float(e["tox"]),
            graze_deg=float(e["graze"]),
            max_hole_tilt_deg=float(e["tilt_max"]),
        )
    return out


def performance():
    out = {}
    cases = {"previous_wide": "wallfix_A_inward_ri_h040_wide", **{f"baseline_{k}": v for k,v in BASELINE.items()}}
    for k in GRIDS:
        if (case_path(k)/"log.interFoam").exists():
            cases[f"fixed_{k}"] = case_path(k).name
    for k, c in cases.items():
        p = RUNS_DIR/c
        s = (p/"log.interFoam").read_text()
        ctrl = (p/"system/controlDict").read_text()
        def val(key):
            m = re.search(r"^\s*" + key + r"\s+([^;]+);", ctrl, re.M)
            return float(m.group(1)) if m else None
        times = [float(x) for x in re.findall(r"^Time = ([0-9.eE+-]+)", s, re.M)]
        clocks = [float(x) for x in re.findall(r"ClockTime = ([0-9.eE+-]+) s", s)]
        execs = [float(x) for x in re.findall(r"ExecutionTime = ([0-9.eE+-]+) s", s)]
        dt = [float(x) for x in re.findall(r"^deltaT = ([0-9.eE+-]+)", s, re.M)]
        mesh = parse_check_mesh((p/"log.checkMesh").read_text())
        dec = (p/"system/decomposeParDict").read_text()
        np_ = int(re.search(r"numberOfSubdomains\s+(\d+)", dec).group(1))
        marks = {}
        for target in (0.3, 0.6, 0.9, 1.2, 1.5, 1.8):
            for j,t in enumerate(times):
                if t >= target*1e-3 - 1e-12:
                    if j < len(clocks):
                        marks[str(target)] = dict(clock_s=clocks[j], execution_s=execs[j], steps=j+1)
                    break
        out[k] = dict(case_name=c, cells=mesh.get("cells"), mpi_ranks=np_,
                      maxCo=val("maxCo"), maxAlphaCo=val("maxAlphaCo"), endTime_s=val("endTime"),
                      reached_time_s=times[-1], steps=len(times), clock_s=clocks[-1],
                      execution_s=execs[-1], deltaT_min_s=min(dt), deltaT_max_s=max(dt), marks=marks)
    return out
