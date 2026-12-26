from pathlib import Path
p = Path("/workspace/mr02/work/sizing/cfd/wall_fix_compact.py")
s = p.read_text()
a = s.index("# Local coordinates:")
b = s.index("def add_fixed_geometry")
s = s[:a] + '''# Local coordinates: first axis normal to the projected fan, second along the projected fan.
# Each segment is (start mm, end mm, coarse cell count). The central fan and inlet
# region is resolved more finely than the outer margins.
SEGMENTS = (
    ((-4.8, -3.0, 2), (-3.0, 6.6, 16), (6.6, 10.2, 5)),
    ((-16.2, -11.4, 5), (-11.4, 11.4, 36), (11.4, 16.2, 5)),
    ((0.0, 19.8, 30),),
)
BOX_MM = tuple(v for axis in SEGMENTS for v in (axis[0][0], axis[-1][1]))
SCALES = {"coarse": 1.0, "medium": 4.0 / 3.0, "fine": 16.0 / 9.0}


def segment_counts(grid):
    return [[int(round(n * SCALES[grid])) for _, _, n in axis] for axis in SEGMENTS]


GRIDS = {g: tuple(sum(c) for c in segment_counts(g)) for g in SCALES}
MAX_CO = 1.0
MAX_ALPHA_CO = 1.0


''' + s[b:]
a = s.index("    x0, x1, y0, y1, z0, z1 =")
b = s.index('    (case / "system/decomposeParDict")')
new = r'''    coords = [[axis[0][0]] + [seg[1] for seg in axis] for axis in SEGMENTS]
    counts = segment_counts(grid)
    ids = {}
    vertices = []
    for k, z in enumerate(coords[2]):
        for j, y in enumerate(coords[1]):
            for i, x in enumerate(coords[0]):
                ids[i, j, k] = len(vertices)
                vertices.append(T.T @ (np.array([x, y, z]) * 1e-3))
    blocks, face, outlet = [], [], []
    for k in range(len(counts[2])):
        for j in range(len(counts[1])):
            for i in range(len(counts[0])):
                v = [ids[i,j,k], ids[i+1,j,k], ids[i+1,j+1,k], ids[i,j+1,k],
                     ids[i,j,k+1], ids[i+1,j,k+1], ids[i+1,j+1,k+1], ids[i,j+1,k+1]]
                blocks.append(f"hex ({' '.join(map(str,v))}) ({counts[0][i]} {counts[1][j]} {counts[2][k]}) simpleGrading (1 1 1)")
                def add(dst, ix):
                    dst.append("(" + " ".join(str(v[n]) for n in ix) + ")")
                if k == 0: add(face, (0,3,2,1))
                if k == len(counts[2])-1: add(outlet, (4,5,6,7))
                if i == 0: add(outlet, (0,4,7,3))
                if i == len(counts[0])-1: add(outlet, (1,2,6,5))
                if j == 0: add(outlet, (0,1,5,4))
                if j == len(counts[1])-1: add(outlet, (3,7,6,2))
    verts = "\n".join("    (%.9e %.9e %.9e)" % tuple(v) for v in vertices)
    nl = "\n"
    (case / "system/blockMeshDict").write_text(
        foam_header("dictionary", "blockMeshDict", "system")
        + f"scale 1;{nl}vertices ({nl}{verts}{nl});{nl}"
        + "blocks (" + nl + nl.join(blocks) + nl + ");" + nl + "edges ();" + nl
        + "boundary (" + nl
        + " injectorFace { type wall; faces (" + " ".join(face) + "); }" + nl
        + " outlet { type patch; faces (" + " ".join(outlet) + "); }" + nl
        + ");" + nl + "mergePatchPairs ();" + nl
    )
    ctrl = case / "system/controlDict"
    import re
    txt = ctrl.read_text()
    txt = re.sub(r"(?m)^maxCo .*;", f"maxCo {MAX_CO};", txt)
    txt = re.sub(r"(?m)^maxAlphaCo .*;", f"maxAlphaCo {MAX_ALPHA_CO};", txt)
    ctrl.write_text(txt)
'''
new = new.replace("\\\\n", "\\n")
s = s[:a] + new + s[b:]
p.write_text(s)
