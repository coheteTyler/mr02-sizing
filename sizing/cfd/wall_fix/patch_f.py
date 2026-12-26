from pathlib import Path
root=Path("/workspace/mr02/work/sizing/cfd")
p=root/"wall_fix_compact.py"
s=p.read_text()
s=s.replace('FIXED = "E_inward_early_gox"','FIXED = "F_inward_tilt"')
s=s.replace('FIXED_SPEC = dict(r_i=1 / 8, td=0, lam=0, chi=40, lmax=4.0, s_b=0.24, half_angle=20.0)',
            'FIXED_SPEC = dict(r_i=1 / 16, td=10, lam=0, chi=40, lmax=4.0, s_b=0.24, half_angle=20.0)')
a=s.index("SEGMENTS = (")
b=s.index("BOX_MM = ")
s=s[:a]+'''SEGMENTS = (
    ((-12.0, -6.6, 4), (-6.6, 9.6, 24), (9.6, 12.0, 3)),
    ((-16.2, -10.8, 4), (-10.8, 10.8, 32), (10.8, 16.2, 4)),
    ((0.0, 19.8, 28),),
)
''' +s[b:]
s=s.replace('wallfix_E_compact_{grid}','wallfix_F_compact_{grid}')
assert "rho, psi = 7.0 / 16.0, 0.0" in s
s=s.replace("rho, psi = 7.0 / 16.0, 0.0","rho, psi = 15.0 / 32.0, 0.0")
p.write_text(s)
