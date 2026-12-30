"""Wall-fix spray metrics for sweep cases, same definitions as cfd/wall_fix_post.py.

Only numpy is required (wall_fix_post.py uses scipy's RegularGridInterpolator;
here the same multilinear interpolation is written out so the sweep runs with
python3-numpy alone). Definitions, copied from wall_fix_post.metrics:

  clearance_mm : R_wall (16.2305 mm, 1.278 in Sch 80S bore) minus the largest cell-centre radius
                 sqrt(x^2 + y^2) among cells with alpha.diesel >= 0.05 and
                 4 mm <= z <= 19 mm.
  bypass_pct   : percentage of sample rays across the GOX inlet disk on which the
                 interpolated alpha.diesel stays below 0.05 (GOX not met by liquid).
  fan_half_angle_deg : atan(max |fan coordinate| / 3.5 mm) of cells with
                 alpha >= 0.5 in a slab 3.5 +/- 0.6 mm along the sheet bisector.

The headline values are evaluated on the time average of alpha over written
snapshots with t >= 1.2 ms, as in wall_fix_post.analyse. With dense output that
average uses every 0.02 ms snapshot, so it differs from the published value that
averaged the 5 snapshots at 1.2, 1.35, ..., 1.8 ms. Both are reported.

All CFD results are PREDICTED.
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np

R_MM = 16.2305  # NPS 1-1/4 Sch 80S, ID 1.278 in (32.461 mm)
AVG_FROM_S = 1.2e-3
ORIGINAL_CADENCE_MS = (1.2, 1.35, 1.5, 1.65, 1.8)


def _list_block(path: Path):
    txt = Path(path).read_text()
    m = re.search(r"\n(\d+)\s*\n\((.*)\n\)", txt, re.S)
    if not m:
        raise ValueError(f"cannot parse list in {path}")
    return int(m.group(1)), m.group(2)


def read_cell_centers(case: Path) -> np.ndarray:
    poly = Path(case) / "constant/polyMesh"
    n_pts, body = _list_block(poly / "points")
    pts = np.fromstring(body.replace("(", " ").replace(")", " "), sep=" ").reshape(n_pts, 3)
    n_faces, body = _list_block(poly / "faces")
    raw = np.fromstring(body.replace("(", " ").replace(")", " "), dtype=int, sep=" ")
    if raw.size == n_faces * 5 and np.all(raw[::5] == 4):
        quads = raw.reshape(n_faces, 5)[:, 1:]
        fc = pts[quads].mean(axis=1)
    else:
        lines = [ln.strip() for ln in body.splitlines() if "(" in ln]
        fc = np.zeros((len(lines), 3))
        for i, ln in enumerate(lines):
            idx = np.fromstring(ln[ln.find("(") + 1: ln.find(")")], dtype=int, sep=" ")
            fc[i] = pts[idx].mean(axis=0)
    _, body = _list_block(poly / "owner")
    owner = np.fromstring(body, dtype=int, sep=" ")
    _, body = _list_block(poly / "neighbour")
    neigh = np.fromstring(body, dtype=int, sep=" ")
    n_cells = int(max(owner.max(), neigh.max() if neigh.size else 0)) + 1
    sums = np.zeros((n_cells, 3))
    counts = np.zeros(n_cells)
    np.add.at(sums, owner, fc[: len(owner)])
    np.add.at(counts, owner, 1)
    np.add.at(sums, neigh, fc[: len(neigh)])
    np.add.at(counts, neigh, 1)
    return sums / counts[:, None]


def read_internal_scalar(path: Path, n_cells: int | None = None) -> np.ndarray:
    txt = Path(path).read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)", txt, re.S)
    if m:
        return np.fromstring(m.group(2), sep=" ")
    u = re.search(r"internalField\s+uniform\s+([0-9.eE+-]+)\s*;", txt)
    if u and n_cells:
        return np.full(n_cells, float(u.group(1)))
    raise ValueError(f"cannot parse internalField in {path}")


def list_time_dirs(case: Path):
    out = []
    for p in Path(case).iterdir():
        if p.is_dir() and re.match(r"^[0-9]+(\.[0-9]+)?([eE][+-]?[0-9]+)?$", p.name):
            t = float(p.name)
            if t > 0 and (p / "alpha.diesel").exists():
                out.append((t, p))
    return sorted(out)


def _basis_perp(d):
    a = np.array([1.0, 0.0, 0.0]) if abs(d[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = a - np.dot(a, d) * d
    u = u / np.linalg.norm(u)
    return u, np.cross(d, u)


class Grid:
    def __init__(self, case: Path):
        self.case = Path(case)
        meta_path = self.case / "case_meta.json"
        meta = json.loads(meta_path.read_text()) if meta_path.exists() else {}
        if "rotation" in meta:
            self.T = np.array(meta["rotation"], float)
            self.box = np.array(meta["local_box_mm"], float)
        else:
            self.T = np.eye(3)
            self.box = np.array([-5.0, 16.5, -11.0, 11.0, 0.0, 20.0])
        self.meta = meta
        self.cc = read_cell_centers(self.case)
        self.local = self.cc @ self.T.T
        self.axes = [np.unique(np.round(self.local[:, i], 8)) for i in range(3)]
        self.shape = tuple(len(a) for a in self.axes)
        if int(np.prod(self.shape)) != len(self.cc):
            raise ValueError(f"non-Cartesian local grid in {case}: {self.shape}, {len(self.cc)}")
        self.idx = tuple(np.searchsorted(self.axes[i], np.round(self.local[:, i], 8)) for i in range(3))
        self.dx = np.array([(self.box[2 * i + 1] - self.box[2 * i]) * 1e-3 / self.shape[i] for i in range(3)])
        self.h = float(np.prod(self.dx) ** (1 / 3))

    def interpolate(self, alpha, pts):
        """Multilinear interpolation on the local structured grid; NaN outside the cell-centre range."""
        arr = np.empty(self.shape)
        arr[self.idx] = alpha
        loc = np.asarray(pts, float) @ self.T.T
        out = np.zeros(len(loc))
        wts = []
        ids = []
        bad = np.zeros(len(loc), dtype=bool)
        for k in range(3):
            ax = self.axes[k]
            x = loc[:, k]
            bad |= (x < ax[0] - 1e-12) | (x > ax[-1] + 1e-12)
            i = np.clip(np.searchsorted(ax, x, side="right") - 1, 0, len(ax) - 2)
            w = (x - ax[i]) / (ax[i + 1] - ax[i])
            ids.append(i)
            wts.append(np.clip(w, 0.0, 1.0))
        for cx in (0, 1):
            for cy in (0, 1):
                for cz in (0, 1):
                    w = ((wts[0] if cx else 1 - wts[0]) * (wts[1] if cy else 1 - wts[1])
                         * (wts[2] if cz else 1 - wts[2]))
                    out += w * arr[ids[0] + cx, ids[1] + cy, ids[2] + cz]
        out[bad] = np.nan
        return out


def bypass_points(g):
    rad = 0.5 * (5 / 32) * 0.0254
    u, v = _basis_perp(g["d_ox"])
    xs = np.linspace(-rad, rad, 31)
    X, Y = np.meshgrid(xs, xs)
    disk = X ** 2 + Y ** 2 <= rad ** 2
    origins = g["G"] + X[disk, None] * u + Y[disk, None] * v
    L = float(np.linalg.norm(g["C"] - g["G"]))
    ts = np.linspace(0.5 * L, L + 6e-3, 80)
    return origins[:, None, :] + ts[None, :, None] * g["d_ox"]


def metrics(grid: Grid, g, alpha, pts=None):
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
    if missing.any():
        loc = pts.reshape(-1, 3) @ grid.T.T
        clipped = loc.copy()
        for k in range(3):
            clipped[:, k] = np.clip(loc[:, k], grid.axes[k][0], grid.axes[k][-1])
        outside = np.any((loc < grid.box[[0, 2, 4]] * 1e-3 - 1e-10)
                         | (loc > grid.box[[1, 3, 5]] * 1e-3 + 1e-10), axis=1)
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


def analyse(case, geometry_rows_name: str, rows_path, avg_from=AVG_FROM_S) -> dict:
    from cfd.geometries.mr02_vof import load_angled_panel

    case = Path(case)
    grid = Grid(case)
    g = load_angled_panel(geometry_rows_name, rows_path)
    pts = bypass_points(g)
    times = list_time_dirs(case)
    if not times:
        raise ValueError(f"no written alpha.diesel snapshots in {case}")
    n = len(grid.cc)
    hist, late = [], []
    for t, p in times:
        a = read_internal_scalar(p / "alpha.diesel", n)
        d = metrics(grid, g, a, pts)
        if d is not None:
            hist.append(dict(t_ms=round(t * 1e3, 4), **d))
        if t >= avg_from - 1e-9:
            late.append((t, a))
    reached = times[-1][0]
    if late:
        alpha = np.mean([a for _, a in late], axis=0)
        avg_note = f"mean of {len(late)} snapshots with t >= {avg_from * 1e3:.2f} ms"
    else:
        alpha = read_internal_scalar(times[-1][1] / "alpha.diesel", n)
        avg_note = f"short run: last snapshot at {reached * 1e3:.3f} ms, no averaging"
    out = metrics(grid, g, alpha, pts) or {}
    late_hist = [d for d in hist if d["t_ms"] >= avg_from * 1e3 - 1e-6]
    cadence = []
    for t_ms in ORIGINAL_CADENCE_MS:
        cand = [(t, p) for t, p in times if abs(t * 1e3 - t_ms) <= 0.002]
        if cand:
            cadence.append(min(cand, key=lambda tp: abs(tp[0] * 1e3 - t_ms)))
    orig = None
    if len(cadence) == len(ORIGINAL_CADENCE_MS):
        orig = metrics(grid, g, np.mean([read_internal_scalar(p / "alpha.diesel", n) for _, p in cadence], axis=0), pts)
    out.update(
        status="PREDICTED",
        case_name=case.name,
        cells=n,
        h_mm=grid.h * 1e3,
        reached_time_s=reached,
        averaging=avg_note,
        averaging_times_ms=[round(t * 1e3, 4) for t, _ in late],
        late_min_snapshot_clearance_mm=(float(min(d["clearance_mm"] for d in late_hist)) if late_hist else None),
        final_snapshot_clearance_mm=(hist[-1]["clearance_mm"] if hist else None),
        original_cadence_average=(None if orig is None else dict(
            times_ms=[round(t * 1e3, 4) for t, _ in cadence],
            clearance_mm=orig["clearance_mm"], bypass_pct=orig["bypass_pct"],
            fan_half_angle_deg=orig["fan_half_angle_deg"])),
        history=hist,
    )
    return out
