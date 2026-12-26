from pathlib import Path
root=Path("/workspace/mr02/work/sizing/cfd")
p=root/"wall_fix_compact.py"
s=p.read_text()
s=s.replace('FIXED = "C_inward_axial"','FIXED = "D_narrow_inward"')
s=s.replace('FIXED_SPEC = dict(r_i=3 / 32, td=-5, lam=10, chi=60, lmax=4.0, s_b=0.32)',
            'FIXED_SPEC = dict(r_i=9 / 64, td=-5, lam=0, chi=40, lmax=4.0, s_b=0.28, half_angle=15.0)')
a=s.index("SEGMENTS = (")
b=s.index("BOX_MM = ")
s=s[:a]+'''SEGMENTS = (
    ((-4.2, 8.4, 21), (8.4, 10.8, 3)),
    ((-16.2, -10.8, 5), (-10.8, 10.8, 36), (10.8, 16.2, 5)),
    ((0.0, 20.4, 31),),
)
''' +s[b:]
s=s.replace('return RUNS_DIR / f"wallfix_C_compact_{grid}"','return RUNS_DIR / f"wallfix_D_compact_{grid}"')
old='''    Pd, Pox, ls = G.loads(5e5)
    dd = G.doublet('''
new='''    Pd, Pox, ls = G.loads(5e5)
    previous_half = G.HALF
    G.HALF = math.radians(sp["half_angle"])
    try:
        return _add_fixed_geometry(G, P, rows, sp, Pd, Pox, ls)
    finally:
        G.HALF = previous_half


def _add_fixed_geometry(G, P, rows, sp, Pd, Pox, ls):
    dd = G.doublet('''
assert old in s
s=s.replace(old,new,1)
p.write_text(s)

p=root/"wall_fix_post.py"
s=p.read_text()
old='''        dd = G.doublet(row["r_i"], row["td"], row["lam"], row["chi"], row["lmax"])
        e = G.evaluate'''
new='''        previous_half = G.HALF
        G.HALF = math.radians(row.get("half_angle", 30.0))
        try:
            dd = G.doublet(row["r_i"], row["td"], row["lam"], row["chi"], row["lmax"])
            e = G.evaluate(row["r_i"], row["td"], row["lam"], row["chi"], row["lmax"],
                           row["psi"], 1.0, Pd, Pox, ls, sol=(row["s_b"], row["rho"]))
        finally:
            G.HALF = previous_half
        unused = None or e or G.evaluate'''
# Keep the replacement simple below.
p.write_text(s)
