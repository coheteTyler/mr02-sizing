from pathlib import Path
p = Path("/workspace/mr02/work/sizing/cfd/wall_fix_compact.py")
s = p.read_text()
old = """    f /= np.linalg.norm(f)
    q = np.array([f[1], -f[0], 0.0])"""
new = """    f /= np.linalg.norm(f)
    q = np.array([f[1], -f[0], 0.0])
    # Put the GOX inlet on the positive normal side, independent of the sign of f.
    if q @ (geom["G"] - geom["I"]) < 0:
        q, f = -q, -f"""
assert old in s
s = s.replace(old, new)
old = """    print(f"[mesh] {grid}:"""
new = """    areas = {p: read_patch_area(case, p) for p in ("diesel1", "diesel2", "gox")}
    for name, area in areas.items():
        direction = {"diesel1": "d1", "diesel2": "d2", "gox": "d_ox"}[name]
        diameter = (5 / 32 if name == "gox" else 1 / 16) * IN_TO_M
        expected = math.pi * diameter**2 / 4 / abs(float(geom[direction][2]))
        if not 0.5 <= area / expected <= 1.5:
            raise RuntimeError(f"{case.name}: invalid {name} inlet area {area:.6e}, expected {expected:.6e}")
    print(f"[mesh] {grid}:"""
assert old in s
s = s.replace(old, new, 1)
p.write_text(s)
