from pathlib import Path
p=Path("/workspace/mr02/work/sizing/cfd/wall_fix_report.py")
s=p.read_text()
def rep(a,b):
 global s
 assert a in s,a
 s=s.replace(a,b)

rep('(b) Fixed geometry E, fine','(b) Candidate geometry E, fine')
rep('ax.legend(loc="lower left",fontsize=7,framealpha=.9)',
'''worst = min((h for h in d["history"] if h["t_ms"] >= 1.2 - 1e-6), key=lambda h: h["clearance_mm"])
        q = worst["max_radius_xyz_mm"]
        ax.plot(q[0], q[1], "+", color="magenta", ms=10, mew=2,
                label=f"Outermost late snapshot ({worst['clearance_mm']:+.2f} mm)")
        ax.legend(loc="upper left",fontsize=6.5,framealpha=.92)''')
s=s.replace("Fixed E","Candidate E")
rep('MR-02 panel c wall-contact fix — cold-flow 3D VOF','MR-02 panel c wall-contact study — cold-flow 3D VOF')
p.write_text(s)
