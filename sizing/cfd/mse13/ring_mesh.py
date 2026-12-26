"""gmsh tet mesh of the MR-02 chamber, bare or with the 15/16 in ring.

Units are metres. Ring: central orifice 15/16 in (23.8125 mm), thickness
3/16 in (4.7625 mm), blocked annulus r in [11.90625, 15.875] mm.
"""
from __future__ import annotations

from pathlib import Path

R_CHAMBER = 0.015875
R_HOLE = 0.5 * 0.9375 * 0.0254  # 11.90625 mm
T_RING = 0.1875 * 0.0254  # 4.7625 mm


def make_mesh(msh_path: Path, length_m: float, ring_z0_m: float | None, h_bulk: float = 0.0011,
             h_face: float = 0.00055, h_ring: float = 0.0006) -> dict:
    import gmsh

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    L = float(length_m)
    c = occ.addCylinder(0, 0, 0, 0, 0, L, R_CHAMBER)
    if ring_z0_m is not None:
        z0 = float(ring_z0_m)
        r1 = occ.addCylinder(0, 0, z0, 0, 0, T_RING, R_CHAMBER + 0.001)
        r2 = occ.addCylinder(0, 0, z0 - 0.001, 0, 0, T_RING + 0.002, R_HOLE)
        ring, _ = occ.cut([(3, r1)], [(3, r2)])
        occ.cut([(3, c)], ring)
    occ.synchronize()
    groups = {"injectorFace": [], "outlet": [], "chamberWall": [], "ring": []}
    eps = 1e-6
    for dim, tag in gmsh.model.getEntities(2):
        x0, y0, z0b, x1, y1, z1b = gmsh.model.getBoundingBox(dim, tag)
        if abs(z0b) < eps and abs(z1b) < eps:
            groups["injectorFace"].append(tag)
        elif abs(z0b - L) < eps and abs(z1b - L) < eps:
            groups["outlet"].append(tag)
        elif ring_z0_m is not None and z0b > ring_z0_m - eps and z1b < ring_z0_m + T_RING + eps:
            groups["ring"].append(tag)
        else:
            groups["chamberWall"].append(tag)
    for k, v in groups.items():
        if v:
            gmsh.model.addPhysicalGroup(2, v, name=k)
    gmsh.model.addPhysicalGroup(3, [t for d, t in gmsh.model.getEntities(3)], name="fluid")

    # Size field: fine near the injector face (small diesel holes), medium at the ring.
    fields = []
    fd = gmsh.model.mesh.field.add("Distance")
    surfs_face = groups["injectorFace"]
    gmsh.model.mesh.field.setNumbers(fd, "SurfacesList", surfs_face)
    ft = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(ft, "InField", fd)
    gmsh.model.mesh.field.setNumber(ft, "SizeMin", h_face)
    gmsh.model.mesh.field.setNumber(ft, "SizeMax", h_bulk)
    gmsh.model.mesh.field.setNumber(ft, "DistMin", 0.004)
    gmsh.model.mesh.field.setNumber(ft, "DistMax", 0.020)
    fields.append(ft)
    if ring_z0_m is not None and groups["ring"]:
        rd = gmsh.model.mesh.field.add("Distance")
        gmsh.model.mesh.field.setNumbers(rd, "SurfacesList", groups["ring"])
        rt = gmsh.model.mesh.field.add("Threshold")
        gmsh.model.mesh.field.setNumber(rt, "InField", rd)
        gmsh.model.mesh.field.setNumber(rt, "SizeMin", h_ring)
        gmsh.model.mesh.field.setNumber(rt, "SizeMax", h_bulk)
        gmsh.model.mesh.field.setNumber(rt, "DistMin", 0.003)
        gmsh.model.mesh.field.setNumber(rt, "DistMax", 0.015)
        fields.append(rt)
    mn = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(mn, "FieldsList", fields)
    gmsh.model.mesh.field.setAsBackgroundMesh(mn)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.model.mesh.generate(3)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    msh_path.parent.mkdir(parents=True, exist_ok=True)
    gmsh.write(str(msh_path))
    n_nodes = len(gmsh.model.mesh.getNodes()[0])
    gmsh.finalize()
    return {"groups": groups, "nodes": n_nodes}


if __name__ == "__main__":
    import sys, time
    t = time.time()
    out = Path(sys.argv[1])
    L = float(sys.argv[2])
    z = None if sys.argv[3] == "none" else float(sys.argv[3])
    print(make_mesh(out, L, z), time.time() - t)
