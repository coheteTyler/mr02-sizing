import sys,json,math
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
import numpy as np
from cfd import wall_fix_compact as W
from cfd import wall_fix_post as P

W.FIXED="D_narrow_inward"
W.case_path=lambda grid: W.RUNS_DIR/f"wallfix_D_recheck_{grid}"
g=W.load_angled_panel(W.FIXED,W.ROWS_PATH)
T=W.rotation(g)
pts=np.array([g[k] for k in ["H1","H2","G","I","C"]])*1000
print("local points",np.round(pts@T.T,3),flush=True)
bp=P.bypass_points(g).reshape(-1,3)@T.T*1000
print("bypass bounds",bp.min(axis=0),bp.max(axis=0),flush=True)
lo=np.array(W.BOX_MM[::2]);hi=np.array(W.BOX_MM[1::2])
assert np.all(bp>=lo) and np.all(bp<=hi)
for k in ["H1","H2","G"]:
 dia=3.96875 if k=="G" else 1.5875
 p=T@(g[k]*1000)
 print(k,p)
 assert np.all(p[:2]-dia/2>lo[:2]) and np.all(p[:2]+dia/2<hi[:2])
grid=sys.argv[1] if len(sys.argv)>1 else "medium"
W.solve(grid)
d=P.analyse(W.case_path(grid),W.FIXED)
(W.CFD_ROOT/f"wall_fix/trial_D_{grid}.json").write_text(json.dumps(d,indent=2))
print({k:d[k] for k in ["clearance_mm","late_min_snapshot_clearance_mm","clearance_all_z_mm","fan_half_angle_deg","bypass_pct","side_boundary_liquid_cells","side_boundary_max_alpha"]},flush=True)
