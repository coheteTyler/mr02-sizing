from pathlib import Path
root=Path("/workspace/mr02/work/sizing/cfd")
p=root/"wall_fix_post.py"
s=p.read_text()
def rep(a,b):
 global s
 assert a in s,a
 s=s.replace(a,b)

helper = """def corrected_loads(G, row):
    # Original diesel momentum uses a 30-degree doublet half-angle.
    Pd, Pox, ls = G.loads(5e5)
    half = math.radians(row.get("half_angle", 30.0))
    return Pd * math.cos(half) / math.cos(math.radians(30.0)), Pox, ls


"""
rep("def analytic(name, phi_deg, zmax=19.0):",helper+"def analytic(name, phi_deg, zmax=19.0):")
rep("    Pd, Pox, ls = G.loads(5e5)\n    I, C", "    Pd, Pox, ls = corrected_loads(G, row)\n    I, C")
rep("    Pd, Pox, ls = G.loads(5e5)\n    out = {}", "    out = {}")
rep("    for name, row in rows.items():\n        previous_half = G.HALF",
    "    for name, row in rows.items():\n        Pd, Pox, ls = corrected_loads(G, row)\n        previous_half = G.HALF")

vol = """    volume = np.ones(len(cc))
    if grid.meta:
        bm = (case / "system/blockMeshDict").read_text()
        vt = re.search(r"vertices\\s*\\((.*?)\\);", bm, re.S).group(1)
        vertices = np.array([[float(v) for v in q.split()] for q in re.findall(r"\\(([^()]+)\\)", vt)])
        local_vertices = vertices @ grid.T.T
        blocks = re.findall(r"hex\\s*\\(([^()]+)\\)\\s*\\(([^()]+)\\)", bm)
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
"""
rep('    late = [d for d in hist if d["t_ms"]',vol+'    late = [d for d in hist if d["t_ms"]')
rep('liquid_beyond_wall_pct=float(100 * alpha[r > R_MM * 1e-3].sum() / alpha.sum()),',
    'liquid_beyond_wall_pct=float(100 * (alpha * volume)[r > R_MM * 1e-3].sum() / (alpha * volume).sum()),')
p.write_text(s)
p=root/"wall_fix_compact.py"
s=p.read_text()
rep('    Pd, Pox, ls = G.loads(5e5)',
    '    Pd, Pox, ls = G.loads(5e5)\n    Pd *= math.cos(math.radians(sp["half_angle"])) / math.cos(math.radians(30.0))')
p.write_text(s)
