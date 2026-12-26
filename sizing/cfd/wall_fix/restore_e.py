from pathlib import Path
root=Path("/workspace/mr02/work/sizing/cfd")
p=root/"wall_fix_compact.py"
s=p.read_text()
s=s.replace('FIXED = "F_inward_tilt"','FIXED = "E_inward_early_gox"')
s=s.replace('FIXED_SPEC = dict(r_i=1 / 16, td=10, lam=0, chi=40, lmax=4.0, s_b=0.24, half_angle=20.0)',
            'FIXED_SPEC = dict(r_i=1 / 8, td=0, lam=0, chi=40, lmax=4.0, s_b=0.24, half_angle=20.0)')
a=s.index("SEGMENTS = (")
b=s.index("BOX_MM = ")
s=s[:a]+'''SEGMENTS = (
    ((-8.4, -4.8, 3), (-4.8, 8.4, 21), (8.4, 11.4, 4)),
    ((-16.2, -10.8, 5), (-10.8, 10.8, 34), (10.8, 16.2, 5)),
    ((0.0, 19.8, 30),),
)
''' +s[b:]
s=s.replace('wallfix_F_compact_{grid}','wallfix_E_compact_{grid}')
s=s.replace("rho, psi = 15.0 / 32.0, 0.0","rho, psi = 7.0 / 16.0, 0.0")
p.write_text(s)
