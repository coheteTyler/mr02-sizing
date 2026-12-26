from pathlib import Path
p=Path("/workspace/mr02/work/sizing/cfd/wall_fix_post.py")
s=p.read_text()
old='''        dd = G.doublet(row["r_i"], row["td"], row["lam"], row["chi"], row["lmax"])
        e = G.evaluate(row["r_i"], row["td"], row["lam"], row["chi"], row["lmax"],
                       row["psi"], 1.0, Pd, Pox, ls, sol=(row["s_b"], row["rho"]))'''
new='''        previous_half = G.HALF
        G.HALF = math.radians(row.get("half_angle", 30.0))
        try:
            dd = G.doublet(row["r_i"], row["td"], row["lam"], row["chi"], row["lmax"])
            e = G.evaluate(row["r_i"], row["td"], row["lam"], row["chi"], row["lmax"],
                           row["psi"], 1.0, Pd, Pox, ls, sol=(row["s_b"], row["rho"]))
        finally:
            G.HALF = previous_half'''
assert old in s
p.write_text(s.replace(old,new,1))
