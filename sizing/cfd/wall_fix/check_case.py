import sys, json
sys.path.insert(0, "/workspace/mr02/work/sizing")
import numpy as np
from cfd import wall_fix_post as P
k = sys.argv[1]
d = P.analyse(P.case_path(k), P.FIXED)
(P.ROOT/"wall_fix"/f"check_{k}.json").write_text(json.dumps(d, indent=2))
print({q:v for q,v in d.items() if q != "history"})
for h in d["history"]:
 print(h["t_ms"], "clear",round(h["clearance_mm"],3),"fan",None if h["fan_half_angle_deg"] is None else round(h["fan_half_angle_deg"],2),"bypass",round(h["bypass_pct"],2),"tip",round(h["liquid_tip_z_mm"],2),"allz",round(h["clearance_all_z_mm"],3))
g=P.Grid(P.case_path(k))
for t,p in P.list_time_dirs(P.case_path(k)):
 a=P.read_internal_scalar(p/"alpha.diesel")
 m=a>=.01
 if m.any():
  print(round(t*1000,2),"local bounds alpha .01",np.round(g.local[m].min(0)*1000,2),np.round(g.local[m].max(0)*1000,2),"alpha",a.min(),a.max())
