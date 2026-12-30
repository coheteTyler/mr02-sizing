"""GOX jet shear diagnostics for MR-02 sweep cases (numpy only).

Everything here is a PREDICTED post-processing result of the cold-flow,
incompressible, isothermal, laminar VOF solution (interFoamGox).

Definitions
-----------
Velocity gradient. The mesh is a structured Cartesian grid in local coordinates
x_l = T x (T from case_meta.json; identity for baseline panel c). Cell values are
placed on that grid and differentiated with second-order central differences in
the interior and second-order one-sided differences at the grid edge:
    df/dx_i = (f_{i+1} - f_{i-1}) / (x_{i+1} - x_{i-1}).
The tensor in global components is G = G_local T (chain rule, T orthogonal),
G_ij = dU_i/dx_j.

Strain-rate magnitude:  |S| = sqrt(2 S_ij S_ij), S = (G + G^T)/2.  Units 1/s.
Vorticity magnitude:    |w| = |curl U|.

Gas-side interfacial shear stress on the alpha.diesel = 0.5 surface.
  Interface faces: internal faces whose owner and neighbour straddle alpha = 0.5.
  Gas-side cell: the one of the pair with the smaller alpha.diesel.
  Interface normal n = grad(alpha.diesel)/|grad(alpha.diesel)| at the gas cell.
  Newtonian deviatoric traction for incompressible flow: t = 2 mu_gas S n.
  Tangential part: t_t = t - (t.n) n.  tau = |t_t|.
  mu_gas = rho_gas * nu_gas from constant/transportProperties.
  Reported: area-weighted mean and maximum over interface faces, area = face area.
  The value is written as the cell field tauShearIf (Pa) on both cells of each
  interface face (max over the faces touching the cell), 0 elsewhere, so the
  alpha = 0.5 contour in ParaView picks it up from either side.

GOX shear layer along the jet axis (plane y = 0, which contains the GOX axis for
both geometries). Stations s measured from the GOX hole centre G along d_ox.
At each station a transverse line eta (perpendicular to d_ox in y = 0) is sampled
every 0.02 mm, and the streamwise speed u_s = U . d_ox is taken on the gas
(alpha.diesel < 0.5).
  Vorticity thickness on each side k in {+, -}:
      delta_w,k = |u_c - u_inf,k| / max |du_s/d eta|_k
  u_c = u_s at eta = 0; u_inf,k = u_s at the first gas sample, going outward,
  where |du_s/d eta| has fallen below 10 % of its side maximum (or the last gas
  sample). A side is undefined if fewer than 3 gas samples or no shear maximum.
  Potential core length: distance s from G at which the centreline u_s first
  drops below 0.95 u_gox (u_gox = inlet speed), by linear interpolation.

Local gas Weber number at the sheet:
  We_g = rho_g (U_g - U_l)^2 d / sigma
  U_g, U_l: velocity in the gas-side and liquid-side cells of each interface face,
  d = diesel orifice diameter 1/16 in = 1.5875 mm (stated choice), sigma from
  transportProperties. Area-weighted mean and maximum over interface faces.
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np

import metrics as M

D_DIESEL_M = (1.0 / 16.0) * 0.0254
CORE_FRACTION = 0.95


# ------------------------------------------------------------ readers
def read_internal_vector(path: Path, n_cells: int) -> np.ndarray:
    txt = Path(path).read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    if m:
        return np.fromstring(m.group(2).replace("(", " ").replace(")", " "), sep=" ").reshape(-1, 3)
    u = re.search(r"internalField\s+uniform\s+\(([^)]*)\)\s*;", txt)
    if u:
        return np.tile(np.fromstring(u.group(1), sep=" "), (n_cells, 1))
    raise ValueError(f"cannot parse vector field {path}")


def _read_list(path: Path, kind: str):
    txt = Path(path).read_text()
    m = re.search(r"\n(\d+)\s*\n\((.*)\n\)", txt, re.S)
    return int(m.group(1)), m.group(2)


def read_mesh_faces(case: Path):
    poly = Path(case) / "constant/polyMesh"
    n_pts, body = _read_list(poly / "points", "p")
    pts = np.fromstring(body.replace("(", " ").replace(")", " "), sep=" ").reshape(n_pts, 3)
    _, body = _read_list(poly / "faces", "f")
    faces = []
    for ln in body.splitlines():
        ln = ln.strip()
        if "(" not in ln:
            continue
        k = int(ln[: ln.find("(")])
        ids = np.fromstring(ln[ln.find("(") + 1: ln.rfind(")")], dtype=int, sep=" ")
        if len(ids) != k:
            raise ValueError("face parse error")
        faces.append(ids)
    _, body = _read_list(poly / "owner", "o")
    owner = np.fromstring(body, dtype=int, sep=" ")
    _, body = _read_list(poly / "neighbour", "n")
    neigh = np.fromstring(body, dtype=int, sep=" ")
    return pts, faces, owner, neigh


def polygon_area_vector(p: np.ndarray) -> np.ndarray:
    """Area vector of a planar polygon by fan triangulation from vertex 0."""
    a = np.zeros(3)
    for i in range(1, len(p) - 1):
        a += 0.5 * np.cross(p[i] - p[0], p[i + 1] - p[0])
    return a


def transport_props(case: Path) -> dict:
    case = Path(case)
    if not (case / "constant/transportProperties").exists():
        return thermophysical_props(case)
    txt = (case / "constant/transportProperties").read_text()
    out = {}
    for phase in ("diesel", "gas"):
        m = re.search(rf"{phase}\s*\{{(.*?)\}}", txt, re.S)
        blk = m.group(1)
        out[f"nu_{phase}"] = float(re.search(r"nu\s+\[[^\]]*\]\s+([0-9.eE+-]+)", blk).group(1))
        out[f"rho_{phase}"] = float(re.search(r"rho\s+\[[^\]]*\]\s+([0-9.eE+-]+)", blk).group(1))
    out["sigma"] = float(re.search(r"sigma\s+\[[^\]]*\]\s+([0-9.eE+-]+)", txt).group(1))
    out["mu_gas"] = out["rho_gas"] * out["nu_gas"]
    return out


def thermophysical_props(case: Path) -> dict:
    """Properties of a compressibleInterFoam case (constant/thermophysicalProperties.*).

    mu is constant per phase (transport const). Gas density varies in space and time, so
    rho_gas is a reference value: the GOX hole-exit density from case_meta.json, used for
    We_g and the velocity ratio only. Interface shear uses mu_gas directly.
    """
    c = Path(case) / "constant"
    gas = (c / "thermophysicalProperties.gas").read_text()
    liq = (c / "thermophysicalProperties.diesel").read_text()
    top = (c / "thermophysicalProperties").read_text()
    meta_p = Path(case) / "case_meta.json"
    meta = json.loads(meta_p.read_text()) if meta_p.exists() else {}
    flow = meta.get("flow", {})
    rho_d = float(re.search(r"rho\s+([0-9.eE+-]+)\s*;", liq).group(1))
    rho_g = float(flow.get("rho_gox_exit_kg_m3", flow.get("rho_gox_kg_m3", float("nan"))))
    mu_g = float(re.search(r"\bmu\s+([0-9.eE+-]+)\s*;", gas).group(1))
    mu_d = float(re.search(r"\bmu\s+([0-9.eE+-]+)\s*;", liq).group(1))
    return dict(
        nu_diesel=mu_d / rho_d, rho_diesel=rho_d, nu_gas=mu_g / rho_g, rho_gas=rho_g,
        sigma=float(re.search(r"sigma\s+([0-9.eE+-]+)\s*;", top).group(1)),
        mu_gas=mu_g, source="constant/thermophysicalProperties.* (compressible)",
    )



# ------------------------------------------------------------ grid ops
class Fields:
    """Cell fields on the local structured grid."""

    def __init__(self, grid: M.Grid):
        self.g = grid
        self.axes = grid.axes

    def to_grid(self, vals: np.ndarray) -> np.ndarray:
        arr = np.empty(self.g.shape + vals.shape[1:])
        arr[self.g.idx] = vals
        return arr

    def d_dlocal(self, arr: np.ndarray, k: int) -> np.ndarray:
        ax = self.axes[k]
        n = len(ax)
        out = np.empty_like(arr)
        sl = [slice(None)] * arr.ndim

        def take(i):
            s = list(sl)
            s[k] = i
            return arr[tuple(s)]

        def put(i, v):
            s = list(sl)
            s[k] = i
            out[tuple(s)] = v

        for i in range(1, n - 1):
            put(i, (take(i + 1) - take(i - 1)) / (ax[i + 1] - ax[i - 1]))
        # second-order one-sided at the two ends (uniform spacing assumed at edges; exact for linear fields)
        h0 = ax[1] - ax[0]
        put(0, (-3 * take(0) + 4 * take(1) - take(2)) / (2 * h0))
        h1 = ax[-1] - ax[-2]
        put(n - 1, (3 * take(n - 1) - 4 * take(n - 2) + take(n - 3)) / (2 * h1))
        return out

    def grad_scalar(self, vals: np.ndarray) -> np.ndarray:
        arr = self.to_grid(vals)
        gl = np.stack([self.d_dlocal(arr, k) for k in range(3)], axis=-1)  # local components
        gg = gl @ self.g.T  # grad_global = T^T grad_local -> row vector grad_local @ T
        out = np.empty((len(self.g.cc),) + gg.shape[3:])
        out[:] = gg[self.g.idx]
        return out

    def grad_vector(self, U: np.ndarray) -> np.ndarray:
        """Return G[cell, i, j] = dU_i/dx_j in global components."""
        arr = self.to_grid(U)  # (..., 3)
        gl = np.stack([self.d_dlocal(arr, k) for k in range(3)], axis=-1)  # [.., i, k_local]
        gg = gl @ self.g.T
        out = np.empty((len(self.g.cc),) + gg.shape[3:])
        out[:] = gg[self.g.idx]
        return out

    def interp(self, vals: np.ndarray, pts: np.ndarray) -> np.ndarray:
        if vals.ndim == 1:
            return self.g.interpolate(vals, pts)
        return np.stack([self.g.interpolate(vals[:, c], pts) for c in range(vals.shape[1])], axis=1)


def strain_vorticity(G: np.ndarray):
    S = 0.5 * (G + np.swapaxes(G, 1, 2))
    smag = np.sqrt(2.0 * np.einsum("cij,cij->c", S, S))
    wx = G[:, 2, 1] - G[:, 1, 2]
    wy = G[:, 0, 2] - G[:, 2, 0]
    wz = G[:, 1, 0] - G[:, 0, 1]
    return S, smag, np.sqrt(wx ** 2 + wy ** 2 + wz ** 2)


# ------------------------------------------------------------ interface shear
def interface_shear(case, grid, F, alpha, U, props, write_field: Path | None = None):
    pts, faces, owner, neigh = read_mesh_faces(case)
    ni = len(neigh)
    ao, an = alpha[owner[:ni]], alpha[neigh[:ni]]
    cross = (ao - 0.5) * (an - 0.5) < 0
    fi = np.nonzero(cross)[0]
    n_cells = len(alpha)
    tau_cell = np.zeros(n_cells)
    if len(fi) == 0:
        if write_field is not None:
            write_scalar_field(write_field, tau_cell, "tauShearIf")
        return dict(n_interface_faces=0, tau_mean_Pa=None, tau_max_Pa=None, we_mean=None, we_max=None,
                    interface_area_mm2=0.0)
    o, nb = owner[fi], neigh[fi]
    gas = np.where(alpha[o] < alpha[nb], o, nb)
    liq = np.where(alpha[o] < alpha[nb], nb, o)
    area = np.array([np.linalg.norm(polygon_area_vector(pts[faces[f]])) for f in fi])

    G = F.grad_vector(U)
    S, _, _ = strain_vorticity(G)
    ga = F.grad_scalar(alpha)
    n = ga[gas]
    nn = np.linalg.norm(n, axis=1)
    ok = nn > 0
    n = n[ok] / nn[ok, None]
    gas_ok, liq_ok, area_ok, faces_ok = gas[ok], liq[ok], area[ok], fi[ok]
    t = 2.0 * props["mu_gas"] * np.einsum("cij,cj->ci", S[gas_ok], n)
    tt = t - np.einsum("ci,ci->c", t, n)[:, None] * n
    tau = np.linalg.norm(tt, axis=1)
    du = np.linalg.norm(U[gas_ok] - U[liq_ok], axis=1)
    we = props["rho_gas"] * du ** 2 * D_DIESEL_M / props["sigma"]

    for c, v in zip(gas_ok, tau):
        tau_cell[c] = max(tau_cell[c], v)
    for c, v in zip(liq_ok, tau):
        tau_cell[c] = max(tau_cell[c], v)
    if write_field is not None:
        write_scalar_field(write_field, tau_cell, "tauShearIf")
    A = float(area_ok.sum())
    return dict(
        n_interface_faces=int(len(tau)),
        interface_area_mm2=A * 1e6,
        tau_mean_Pa=float(np.sum(tau * area_ok) / A),
        tau_max_Pa=float(tau.max()),
        tau_p95_Pa=float(np.percentile(tau, 95)),
        du_interface_mean_m_s=float(np.sum(du * area_ok) / A),
        we_mean=float(np.sum(we * area_ok) / A),
        we_max=float(we.max()),
    )


def write_scalar_field(path: Path, vals: np.ndarray, name: str, dims: str = "[1 -1 -2 0 0 0 0]"):
    body = "\n".join("%.6g" % v for v in vals)
    Path(path).write_text(
        "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class volScalarField;\n"
        f"    object {name};\n}}\n\ndimensions {dims};\n"
        f"internalField nonuniform List<scalar>\n{len(vals)}\n(\n{body}\n)\n;\n"
        "boundaryField\n{\n    \".*\" { type calculated; value uniform 0; }\n}\n"
    )


# ------------------------------------------------------------ jet shear layer
def jet_profile_metrics(F, g, alpha, U, u_gox, stations_mm):
    d = np.asarray(g["d_ox"], float)
    e = np.array([-d[2], 0.0, d[0]])
    e /= np.linalg.norm(e)
    G0 = np.asarray(g["G"], float)
    eta = np.arange(-4.0, 4.0 + 1e-9, 0.02) * 1e-3
    rows = []
    for s_mm in stations_mm:
        c = G0 + s_mm * 1e-3 * d
        pts = c[None, :] + eta[:, None] * e[None, :]
        a = F.interp(alpha, pts)
        u = F.interp(U, pts) @ d
        gas = np.isfinite(a) & (a < 0.5) & np.isfinite(u)
        i0 = len(eta) // 2
        row = dict(s_mm=float(s_mm), u_center_m_s=None, delta_w_plus_mm=None, delta_w_minus_mm=None,
                   delta_w_mean_mm=None)
        if not gas[i0]:
            row["note"] = "centreline not gas"
            rows.append(row)
            continue
        uc = float(u[i0])
        row["u_center_m_s"] = uc
        duds = np.gradient(u, eta)
        for side, step in (("plus", 1), ("minus", -1)):
            idx = []
            i = i0
            while 0 <= i < len(eta) and gas[i]:
                idx.append(i)
                i += step
            left_domain = 0 <= i < len(eta) and not np.isfinite(a[i])
            if len(idx) < 3:
                continue
            idx = np.array(idx)
            grad = np.abs(duds[idx])
            kmax = int(np.argmax(grad))
            if grad[kmax] <= 0:
                continue
            kinf = None
            for k in range(kmax, len(idx)):
                if grad[k] < 0.1 * grad[kmax]:
                    kinf = k
                    break
            if kinf is None:
                # shear never decayed: use the last gas sample unless the profile
                # was cut off by the domain boundary (then the side is undefined)
                if left_domain:
                    continue
                kinf = len(idx) - 1
            du = abs(uc - float(u[idx[kinf]]))
            row[f"delta_w_{side}_mm"] = float(du / grad[kmax] * 1e3)
        vals = [row[k] for k in ("delta_w_plus_mm", "delta_w_minus_mm") if row[k] is not None and np.isfinite(row[k])]
        row["delta_w_mean_mm"] = float(np.mean(vals)) if vals else None
        rows.append(row)
    # potential core
    core = None
    prev = None
    for row in rows:
        uc = row["u_center_m_s"]
        if uc is None:
            prev = None
            continue
        if uc < CORE_FRACTION * u_gox:
            if prev is None:
                core = row["s_mm"]
            else:
                s0, u0 = prev
                core = s0 + (u0 - CORE_FRACTION * u_gox) / (u0 - uc) * (row["s_mm"] - s0)
            break
        prev = (row["s_mm"], uc)
    return rows, core


def spreading(rows, key="delta_w_mean_mm", s_min=1.0, s_max=8.0):
    xs = [(r["s_mm"], r[key]) for r in rows if r[key] is not None and s_min <= r["s_mm"] <= s_max]
    if len(xs) < 3:
        return None
    x = np.array([p[0] for p in xs])
    y = np.array([p[1] for p in xs])
    slope, intercept = np.polyfit(x, y, 1)
    yhat = slope * x + intercept
    ss = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - float(np.sum((y - yhat) ** 2)) / ss if ss > 0 else None
    return dict(d_delta_ds=float(slope), intercept_mm=float(intercept), r2=r2, s_range_mm=[s_min, s_max], n=len(xs))


# ------------------------------------------------------------ driver
def analyse_shear(case, geometry_rows_name, rows_path, write_fields=True) -> dict:
    from cfd.geometries.mr02_vof import load_angled_panel

    case = Path(case)
    grid = M.Grid(case)
    F = Fields(grid)
    g = load_angled_panel(geometry_rows_name, rows_path)
    props = transport_props(case)
    meta = grid.meta
    u_gox = float(meta.get("flow", {}).get("u_gox_m_s", np.nan))
    J = meta.get("flow", {}).get("J")
    n = len(grid.cc)
    stations = [round(0.5 + 0.5 * k, 3) for k in range(0, 25)]  # 0.5 .. 12.5 mm
    series = []
    for t, p in M.list_time_dirs(case):
        if not (p / "U").exists():
            continue
        alpha = M.read_internal_scalar(p / "alpha.diesel", n)
        U = read_internal_vector(p / "U", n)
        ish = interface_shear(case, grid, F, alpha, U, props,
                              write_field=(p / "tauShearIf") if write_fields else None)
        if write_fields:
            _, smag, wmag = strain_vorticity(F.grad_vector(U))
            write_scalar_field(p / "strainRateMag", smag, "strainRateMag", dims="[0 0 -1 0 0 0 0]")
            write_scalar_field(p / "vorticityMag", wmag, "vorticityMag", dims="[0 0 -1 0 0 0 0]")
        rows, core = jet_profile_metrics(F, g, alpha, U, u_gox, stations)
        yg = None
        if (p / "Y_gox").exists():
            y = M.read_internal_scalar(p / "Y_gox", n)
            gasmask = alpha < 0.5
            yg = float(y[gasmask].mean()) if gasmask.any() else None
        series.append(dict(t_ms=round(t * 1e3, 4), interface=ish, potential_core_mm=core,
                           shear_layer=rows, spreading=spreading(rows), y_gox_gas_mean=yg))
    late = [s for s in series if s["t_ms"] >= M.AVG_FROM_S * 1e3 - 1e-6] or series[-1:]

    def avg(fn):
        vals = [fn(s) for s in late]
        vals = [v for v in vals if v is not None]
        return float(np.mean(vals)) if vals else None

    summary = dict(
        tau_mean_Pa=avg(lambda s: s["interface"]["tau_mean_Pa"]),
        tau_max_Pa=avg(lambda s: s["interface"]["tau_max_Pa"]),
        we_mean=avg(lambda s: s["interface"]["we_mean"]),
        we_max=avg(lambda s: s["interface"]["we_max"]),
        potential_core_mm=avg(lambda s: s["potential_core_mm"]),
        spreading_rate=avg(lambda s: (s["spreading"] or {}).get("d_delta_ds")),
        n_late_snapshots=len(late),
    )
    # late-average shear-layer profile
    prof = []
    for k, s_mm in enumerate(stations):
        vals = [s["shear_layer"][k]["delta_w_mean_mm"] for s in late if s["shear_layer"][k]["delta_w_mean_mm"] is not None]
        prof.append(dict(s_mm=s_mm, delta_w_mean_mm=(float(np.mean(vals)) if vals else None)))
    r_vel = (props["rho_gas"] / props["rho_diesel"]) ** 0.5 * u_gox / float(meta.get("flow", {}).get("u_diesel_m_s", 15.76))
    return dict(
        status="PREDICTED",
        case_name=case.name,
        props=props,
        J=J,
        u_gox_m_s=u_gox,
        h_mm=grid.h * 1e3,
        definitions=__doc__,
        late_average=summary,
        late_average_shear_layer=prof,
        late_spreading=spreading([dict(s_mm=r["s_mm"], delta_w_mean_mm=r["delta_w_mean_mm"]) for r in prof]),
        mixing_layer_reference=dict(
            velocity_ratio_r=(15.76 / u_gox) if u_gox else None,
            note="Planar turbulent mixing-layer vorticity-thickness growth (Brown & Roshko 1974): "
                 "d(delta_w)/dx = 0.18 (1 - r)/(1 + r) with r = U_slow/U_fast, equal density. "
                 "Here the slow stream is the diesel sheet (~15.76 m/s) only where the jet edge meets liquid; "
                 "elsewhere the GOX jet mixes with slow gas, r ~ 0. Reference is for turbulent flow; this run is laminar.",
            ref_r0=0.18,
            ref_with_diesel_r=0.18 * (1 - 15.76 / u_gox) / (1 + 15.76 / u_gox) if u_gox else None,
        ),
        series=series,
    )


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (float, np.floating)) and not np.isfinite(o):
        return None
    if isinstance(o, np.floating):
        return float(o)
    return o


if __name__ == "__main__":
    import argparse
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import generate_case as G

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("case")
    ap.add_argument("--geometry", choices=G.GEOMETRIES, required=True)
    a = ap.parse_args()
    rows = G.D_ROWS if a.geometry == "geometry_D" else G.ANGLED_ROWS
    name = G.D_GEOMETRY if a.geometry == "geometry_D" else "c"
    res = analyse_shear(a.case, name, rows)
    (Path(a.case) / "shear.json").write_text(json.dumps(clean(res), indent=1, allow_nan=False))
    print(json.dumps(res["late_average"], indent=1))
