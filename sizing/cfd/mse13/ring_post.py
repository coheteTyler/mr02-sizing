"""Post-process bare and ring chamber cases: mixing, wall O/F, ring-face O/F, dP0, reattachment."""
from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from mesh_geom import cell_geometry  # noqa: E402

sys.path.insert(0, str(HERE.parent.parent))
from cfd.openfoam import read_boundary_info, read_internal_scalar, read_internal_vector  # noqa: E402

R_CHAMBER = 0.015875
R_HOLE = 0.5 * 0.9375 * 0.0254
T_RING = 0.1875 * 0.0254
OF_EPS = 1e-4


def patch_owner_cells(case_dir: Path, owner: np.ndarray, patch: str) -> np.ndarray:
    n_f, s_f = read_boundary_info(case_dir)[patch]
    return owner[s_f : s_f + n_f]


def patch_face_slice(case_dir: Path, patch: str) -> tuple[int, int]:
    n_f, s_f = read_boundary_info(case_dir)[patch]
    return s_f, s_f + n_f


def of_from_yf(yf):
    return (1.0 - yf) / np.maximum(yf, OF_EPS)


def weighted(vals, w):
    return float(np.sum(vals * w) / np.sum(w))


def axial_profiles(g, yf, wall_cells, z_list, half=0.0025):
    z = g["centers"][:, 2]
    vol = g["volumes"]
    of = of_from_yf(yf)
    axial, wall = [], []
    for zs in z_list:
        slab = np.abs(z - zs) <= half
        if slab.sum() < 8:
            continue
        m = weighted(yf[slab], vol[slab])
        rms = math.sqrt(max(weighted((yf[slab] - m) ** 2, vol[slab]), 0.0))
        rms0 = math.sqrt(max(m * (1 - m), 0.0))
        mix = 1.0 - rms / rms0 if rms0 > 1e-12 else 1.0
        axial.append({"z_mm": zs * 1e3, "mixing_index": mix, "mean_Yf": m, "n_cells": int(slab.sum())})
        wsel = wall_cells[np.abs(z[wall_cells] - zs) <= max(half, 0.003)]
        if wsel.size:
            ow = of[wsel]
            wall.append({
                "z_mm": zs * 1e3,
                "mean_OF": weighted(ow, vol[wsel]),
                "max_OF": float(ow.max()),
                "p95_OF": float(np.percentile(ow, 95)),
                "n_cells": int(wsel.size),
            })
    return axial, wall


def analyse(case_dir: Path, flow_time: str, yf: np.ndarray, ring_z0: float | None, length_m: float = 0.140,
            rho_ref: float = 6.28650376597987) -> dict[str, Any]:
    case_dir = Path(case_dir)
    g = cell_geometry(case_dir)
    c = g["centers"]
    vol = g["volumes"]
    z = c[:, 2]
    rr = np.hypot(c[:, 0], c[:, 1])
    td = case_dir / flow_time
    U = read_internal_vector(td / "U")
    p = read_internal_scalar(td / "p")
    p0 = p + 0.5 * np.sum(U * U, axis=1)
    owner = g["owner"]
    wall_faces = patch_owner_cells(case_dir, owner, "chamberWall")
    wall_cells = np.unique(wall_faces)
    z_list = [x * 1e-3 for x in range(5, int(length_m * 1e3) - 4, 5)]
    axial, wall = axial_profiles(g, yf, wall_cells, z_list)
    of = of_from_yf(yf)
    out: dict[str, Any] = {"axial": axial, "wall_of": wall, "n_cells": int(g["n_cells"]), "volume_m3": float(vol.sum())}

    # Plane-averaged total pressure: area-weighted over cells in a thin slab, and
    # flux-weighted (mass-flow weighted) using the axial velocity.
    def plane(zs: float, half: float = 0.0015) -> dict[str, float]:
        s = np.abs(z - zs) <= half
        w = vol[s]
        uz = U[s, 2]
        wf = w * np.maximum(uz, 0.0)
        return {
            "z_mm": zs * 1e3,
            "p0_area_kin": weighted(p0[s], w),
            "p0_flux_kin": float(np.sum(p0[s] * wf) / np.sum(wf)) if wf.sum() > 0 else float("nan"),
            "p_area_kin": weighted(p[s], w),
            "uz_area_m_s": weighted(uz, w),
            "n_cells": int(s.sum()),
        }

    if ring_z0 is not None:
        z1 = ring_z0 + T_RING
        up = plane(ring_z0 - 0.006)
        # downstream recovered plane: well past reattachment, and a near plane
        dn_far = plane(min(z1 + 0.060, length_m - 0.010))
        dn_exit = plane(length_m - 0.010)
        out["planes"] = {"upstream": up, "downstream_far": dn_far, "near_exit": dn_exit}
        dp_area = (up["p0_area_kin"] - dn_far["p0_area_kin"]) * rho_ref
        dp_flux = (up["p0_flux_kin"] - dn_far["p0_flux_kin"]) * rho_ref
        dp_exit = (up["p0_area_kin"] - dn_exit["p0_area_kin"]) * rho_ref
        out["dp0"] = {
            "rho_ref_kg_m3": rho_ref,
            "dp0_area_weighted_Pa": dp_area,
            "dp0_flux_weighted_Pa": dp_flux,
            "dp0_area_to_exit_Pa": dp_exit,
            "static_dp_area_Pa": (up["p_area_kin"] - dn_far["p_area_kin"]) * rho_ref,
        }
        # Reattachment: downstream of the ring, near-wall cells (r > 0.9 R). The
        # separated corner flow has Uz < 0. Reattachment = last station where the
        # near-wall mean Uz is negative.
        nw = (rr > 0.90 * R_CHAMBER) & (z > z1)
        stations = np.arange(z1 + 0.0005, length_m - 0.002, 0.001)
        prof = []
        for zs in stations:
            s = nw & (np.abs(z - zs) <= 0.00075)
            if s.sum() < 3:
                continue
            prof.append((float(zs), weighted(U[s, 2], vol[s]), float(np.mean(U[s, 2] < 0))))
        neg = [s for s, uz, _ in prof if uz < 0]
        reattach = max(neg) if neg else None
        out["reattachment"] = {
            "near_wall_definition": "cells with r > 0.90 R, volume-weighted mean Uz, 1.5 mm slabs",
            "last_negative_mean_uz_z_m": reattach,
            "length_from_ring_exit_m": (reattach - z1) if reattach is not None else None,
            "length_from_ring_exit_over_D": ((reattach - z1) / (2 * R_CHAMBER)) if reattach is not None else None,
            "profile": [{"z_mm": s * 1e3, "mean_uz_m_s": uz, "frac_negative": fn} for s, uz, fn in prof],
        }
        # Ring surfaces
        s_f, e_f = patch_face_slice(case_dir, "ring")
        fc = g["cf"][s_f:e_f]
        oc = owner[s_f:e_f]
        fa = np.linalg.norm(g["sf"][s_f:e_f], axis=1)
        fr = np.hypot(fc[:, 0], fc[:, 1])
        groups = {
            "upstream_face": np.abs(fc[:, 2] - ring_z0) < 2e-4,
            "downstream_face": np.abs(fc[:, 2] - z1) < 2e-4,
            "bore": np.abs(fr - R_HOLE) < 3e-4,
        }
        ring_stats = {}
        for name, m in groups.items():
            if m.sum() == 0:
                continue
            cells = oc[m]
            vals = of[cells]
            ring_stats[name] = {
                "n_faces": int(m.sum()),
                "area_m2": float(fa[m].sum()),
                "mean_OF": float(np.sum(vals * fa[m]) / fa[m].sum()),
                "max_OF": float(vals.max()),
                "p95_OF": float(np.percentile(vals, 95)),
                "frac_area_OF_ge_1": float(fa[m][vals >= 1.0].sum() / fa[m].sum()),
            }
        allc = oc
        ring_stats["all_ring_surfaces"] = {
            "n_faces": int(allc.size),
            "mean_OF": float(np.sum(of[allc] * fa) / fa.sum()),
            "max_OF": float(of[allc].max()),
            "p95_OF": float(np.percentile(of[allc], 95)),
            "frac_area_OF_ge_1": float(fa[of[allc] >= 1.0].sum() / fa.sum()),
        }
        out["ring_face_of"] = ring_stats
        # chamber wall upstream / downstream of ring
        wz = z[wall_cells]
        for name, m in (("wall_upstream_of_ring", wz < ring_z0), ("wall_downstream_of_ring", wz > z1)):
            sel = wall_cells[m]
            out[name] = {
                "mean_OF": weighted(of[sel], vol[sel]),
                "max_OF": float(of[sel].max()),
                "p95_OF": float(np.percentile(of[sel], 95)),
                "n_cells": int(sel.size),
            }
    else:
        out["planes"] = {"upstream": plane(0.0381 - 0.006), "downstream_far": plane(0.0381 + T_RING + 0.060)}
        sel = wall_cells
        out["wall_all"] = {"mean_OF": weighted(of[sel], vol[sel]), "max_OF": float(of[sel].max())}
    return out
