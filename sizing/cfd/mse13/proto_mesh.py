import gmsh, sys
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
R, L, rh, z0, t = 15.875, 140.0, 11.90625, 38.1, 4.7625
c = occ.addCylinder(0,0,0,0,0,L,R)
r1 = occ.addCylinder(0,0,z0,0,0,t,R+1)
r2 = occ.addCylinder(0,0,z0-1,0,0,t+2,rh)
ring, _ = occ.cut([(3,r1)], [(3,r2)])
fluid, _ = occ.cut([(3,c)], ring)
occ.synchronize()
groups = {"injectorFace": [], "outlet": [], "chamberWall": [], "ring": []}
for dim, tag in gmsh.model.getEntities(2):
    x0,y0,z0b,x1,y1,z1b = gmsh.model.getBoundingBox(dim, tag)
    if abs(z0b) < 1e-6 and abs(z1b) < 1e-6:
        groups["injectorFace"].append(tag)
    elif abs(z0b-L) < 1e-6 and abs(z1b-L) < 1e-6:
        groups["outlet"].append(tag)
    elif z0b > z0-1e-6 and z1b < z0+t+1e-6:
        groups["ring"].append(tag)
    else:
        groups["chamberWall"].append(tag)
        print("wall surf", tag, (x0,y0,z0b,x1,y1,z1b))
for k,v in groups.items():
    print(k, v)
    gmsh.model.addPhysicalGroup(2, v, name=k)
vol = [t_ for d_, t_ in gmsh.model.getEntities(3)]
gmsh.model.addPhysicalGroup(3, vol, name="fluid")
gmsh.option.setNumber("Mesh.MeshSizeMax", 1.2)
gmsh.option.setNumber("Mesh.MeshSizeMin", 0.5)
gmsh.model.mesh.generate(3)
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
gmsh.write("ring.msh")
print("nodes", len(gmsh.model.mesh.getNodes()[0]))
gmsh.finalize()
