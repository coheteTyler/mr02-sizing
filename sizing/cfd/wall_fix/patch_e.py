from pathlib import Path
root=Path("/workspace/mr02/work/sizing/cfd")
p=root/"wall_fix_compact.py"
s=p.read_text()
s=s.replace('FIXED = "D_narrow_inward"','FIXED = "E_inward_early_gox"')
s=s.replace('FIXED_SPEC = dict(r_i=9 / 64, td=-5, lam=0, chi=40, lmax=4.0, s_b=0.28, half_angle=15.0)',
            'FIXED_SPEC = dict(r_i=1 / 8, td=0, lam=0, chi=40, lmax=4.0, s_b=0.24, half_angle=20.0)')
a=s.index("SEGMENTS = (")
b=s.index("BOX_MM = ")
s=s[:a]+'''SEGMENTS = (
    ((-8.4, -4.8, 3), (-4.8, 8.4, 21), (8.4, 11.4, 4)),
    ((-16.2, -10.8, 5), (-10.8, 10.8, 34), (10.8, 16.2, 5)),
    ((0.0, 19.8, 30),),
)
''' +s[b:]
s=s.replace('wallfix_D_compact_{grid}','wallfix_E_compact_{grid}')
old='''    rho, psi = G.solve_sb(dd, sp["s_b"], 1.0, Pd, Pox, (0.45, 0.0))
    e = G.evaluate(sp["r_i"], sp["td"], sp["lam"], sp["chi"], sp["lmax"], psi, 1.0, Pd, Pox, ls, sol=(sp["s_b"], rho))
    Gp, C, d = G.gox(dd, sp["s_b"], rho, psi)
    e["feasible"] = bool(G.feasible(e))
    if not e["feasible"]:
        raise RuntimeError("Fixed geometry violates injector feasibility rules")'''
new='''    rho, psi = 7.0 / 16.0, 0.0
    res = G.resultant(dd, *G.gox(dd, sp["s_b"], rho, psi)[1:], Pd, Pox)
    e = G.evaluate(sp["r_i"], sp["td"], sp["lam"], sp["chi"], sp["lmax"], psi,
                   res["z_axis"], Pd, Pox, ls, sol=(sp["s_b"], rho))
    Gp, C, d = G.gox(dd, sp["s_b"], rho, psi)
    e["feasible"] = bool(G.feasible(e))
    if not e["feasible"]:
        raise RuntimeError("Fixed geometry violates injector feasibility rules")'''
assert old in s
s=s.replace(old,new)
p.write_text(s)

p=root/"wall_fix_post.py"
s=p.read_text()
old='''            e = G.evaluate(row["r_i"], row["td"], row["lam"], row["chi"], row["lmax"],
                           row["psi"], 1.0, Pd, Pox, ls, sol=(row["s_b"], row["rho"]))'''
new='''            zf = 1.0
            if name == FIXED:
                _, cc_, dd_ = G.gox(dd, row["s_b"], row["rho"], row["psi"])
                zf = G.resultant(dd, cc_, dd_, Pd, Pox)["z_axis"]
            e = G.evaluate(row["r_i"], row["td"], row["lam"], row["chi"], row["lmax"],
                           row["psi"], zf, Pd, Pox, ls, sol=(row["s_b"], row["rho"]))'''
assert old in s
p.write_text(s.replace(old,new))
