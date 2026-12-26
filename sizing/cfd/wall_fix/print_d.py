import sys,json
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
from cfd import wall_fix_post as P
d=json.load(open(P.ROOT/"wall_fix/trial_D_medium.json"))
print({k:v for k,v in d.items() if k!="history"})
for h in d["history"]:
 print(h["t_ms"],round(h["clearance_mm"],3),[round(x,2) for x in h["max_radius_xyz_mm"]],round(h["clearance_all_z_mm"],3),round(h["bypass_pct"],2),h["clearance_by_alpha_mm"])
g=P.geometry_report()["D_narrow_inward"]
print(json.dumps(g,indent=1))
