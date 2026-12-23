"""Read the existing panel c Tier 3 fields (read-only) and compute per-station marker statistics.

No OpenFOAM is run: the ASCII polyMesh and volFields are parsed directly.
"""
import re, json, math
import numpy as np

CASE = "/workspace/mr02/work/sizing/cfd/runs/tier3_panel_c"


def _body(path):
    s = open(path).read()
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.S)
    s = re.sub(r"//.*", "", s)
    return s


def read_points(path):
    s = _body(path)
    return np.array([tuple(map(float, m)) for m in re.findall(r"\(([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\)", s)])


def read_faces(path):
    s = _body(path)
    faces = []
    for n, body in re.findall(r"(\d+)\(([^()]*)\)", s):
        idx = [int(x) for x in body.split()]
        if len(idx) == int(n):
            faces.append(idx)
    return faces


def read_labels(path):
    s = _body(path)
    m = re.search(r"\n\s*(\d+)\s*\n\(\s*([\d\s]+)\)", s)
    return np.array([int(x) for x in m.group(2).split()])


def read_scalar(path):
    s = _body(path)
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\s*(\d+)\s*\n\((.*?)\)", s, re.S)
    return np.array([float(x) for x in m.group(2).split()])


def read_vector(path):
    s = _body(path)
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s*\n\s*(\d+)\s*\n\((.*?)\n\)", s, re.S)
    return np.array([tuple(map(float, t.split())) for t in re.findall(r"\(([^()]*)\)", m.group(2))])


def cell_geometry():
    pm = CASE + "/constant/polyMesh/"
    pts = read_points(pm + "points")
    faces = read_faces(pm + "faces")
    owner = read_labels(pm + "owner")
    neigh = read_labels(pm + "neighbour")
    nc = owner.max() + 1
    # cell centroid ~ mean of unique vertices (adequate for near-uniform hex mesh)
    acc = [set() for _ in range(nc)]
    for fi, f in enumerate(faces):
        for v in f:
            acc[owner[fi]].add(v)
        if fi < len(neigh):
            for v in f:
                acc[neigh[fi]].add(v)
    cen = np.array([pts[list(a)].mean(axis=0) for a in acc])
    # cell volume via divergence theorem: sum over faces of (Cf . Sf)/3
    vol = np.zeros(nc)
    for fi, f in enumerate(faces):
        p = pts[f]
        # polygon area vector and centroid (fan triangulation)
        c0 = p.mean(axis=0)
        Sf = np.zeros(3); cf_acc = np.zeros(3); a_tot = 0.0
        for k in range(len(f)):
            a, b = p[k], p[(k + 1) % len(f)]
            tri_n = 0.5 * np.cross(a - c0, b - c0)
            tri_c = (a + b + c0) / 3.0
            Sf += tri_n
            cf_acc += np.linalg.norm(tri_n) * tri_c
            a_tot += np.linalg.norm(tri_n)
        Cf = cf_acc / a_tot
        vol[owner[fi]] += np.dot(Cf, Sf) / 3.0
        if fi < len(neigh):
            vol[neigh[fi]] -= np.dot(Cf, Sf) / 3.0
    return cen, vol


if __name__ == "__main__":
    cen, vol = cell_geometry()
    yf = read_scalar(CASE + "/2120/Yf")
    U = read_vector(CASE + "/2120/U")
    print("cells", len(cen), len(yf), len(U), "vol sum %.4e" % vol.sum(), "z range", cen[:, 2].min(), cen[:, 2].max(), "r max", np.hypot(cen[:, 0], cen[:, 1]).max())
    np.savez("tier3_panel_c_fields.npz", cen=cen, vol=vol, yf=yf, U=U)
