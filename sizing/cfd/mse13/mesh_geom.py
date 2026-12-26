"""General polyMesh geometry (tets, hexes): cell volumes, centroids, face centres/areas."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np


def _list_body(txt: str) -> tuple[int, str]:
    m = re.search(r"\n(\d+)\s*\n\(\n?(.*)\n\)", txt, re.S)
    if not m:
        raise ValueError("cannot parse list")
    return int(m.group(1)), m.group(2)


def read_points(poly: Path) -> np.ndarray:
    n, body = _list_body((poly / "points").read_text())
    return np.fromstring(body.replace("(", " ").replace(")", " "), sep=" ").reshape(n, 3)


def read_faces(poly: Path) -> list[np.ndarray]:
    txt = (poly / "faces").read_text()
    n, body = _list_body(txt)
    faces = [np.fromstring(s, dtype=int, sep=" ") for s in re.findall(r"\d+\(([^()]*)\)", body)]
    if len(faces) != n:
        raise ValueError(f"face count mismatch {len(faces)} vs {n}")
    return faces


def read_labels(path: Path) -> np.ndarray:
    n, body = _list_body(path.read_text())
    arr = np.fromstring(body, dtype=int, sep=" ")
    if arr.size != n:
        raise ValueError(f"label count mismatch in {path}")
    return arr


def face_geometry(pts: np.ndarray, faces: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """Face area vectors Sf (outward for owner) and centroids, by fan triangulation."""
    sizes = np.array([len(f) for f in faces])
    sf = np.zeros((len(faces), 3))
    cf = np.zeros((len(faces), 3))
    if np.all(sizes == sizes[0]):
        idx = np.array(faces)
        p = pts[idx]  # (nf, k, 3)
        k = idx.shape[1]
        if k == 3:
            sf = 0.5 * np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
            cf = p.mean(axis=1)
            return sf, cf
        c0 = p.mean(axis=1)
        acc_a = np.zeros(len(faces))
        for j in range(k):
            a = p[:, j]
            b = p[:, (j + 1) % k]
            tri_n = 0.5 * np.cross(a - c0, b - c0)
            tri_a = np.linalg.norm(tri_n, axis=1)
            tri_c = (a + b + c0) / 3.0
            sf += tri_n
            cf += tri_a[:, None] * tri_c
            acc_a += tri_a
        cf /= np.maximum(acc_a[:, None], 1e-300)
        return sf, cf
    raise NotImplementedError("mixed face sizes")


def cell_geometry(case_dir: Path) -> dict[str, np.ndarray]:
    poly = Path(case_dir) / "constant" / "polyMesh"
    pts = read_points(poly)
    faces = read_faces(poly)
    owner = read_labels(poly / "owner")
    neigh = read_labels(poly / "neighbour")
    sf, cf = face_geometry(pts, faces)
    n_int = neigh.size
    n_cells = int(max(owner.max(), neigh.max())) + 1
    # Pyramid decomposition: V = sum_f (Cf . Sf) / 3 with outward orientation per cell.
    pyr = np.einsum("ij,ij->i", cf, sf) / 3.0
    vol = np.zeros(n_cells)
    np.add.at(vol, owner[:n_int], pyr[:n_int])
    np.add.at(vol, neigh, -pyr[:n_int])
    np.add.at(vol, owner[n_int:], pyr[n_int:])
    # Centroid: volume-weighted pyramid centroids, apex at origin.
    cen = np.zeros((n_cells, 3))
    pc = 0.75 * cf
    contrib = pyr[:, None] * pc
    np.add.at(cen, owner[:n_int], contrib[:n_int])
    np.add.at(cen, neigh, -contrib[:n_int])
    np.add.at(cen, owner[n_int:], contrib[n_int:])
    if np.any(vol <= 0):
        raise RuntimeError(f"{int((vol <= 0).sum())} non-positive cell volumes")
    cen /= vol[:, None]
    return {
        "points": pts,
        "faces": faces,
        "sf": sf,
        "cf": cf,
        "owner": owner,
        "neighbour": neigh,
        "n_internal": n_int,
        "volumes": vol,
        "centers": cen,
        "n_cells": n_cells,
    }
