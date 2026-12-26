import json
from pathlib import Path
p=Path(__file__).parent
for fn in ["check_coarse.json","check_medium.json"]:
 d=json.loads((p/fn).read_text())
 print("=== ",fn)
 print({k:v for k,v in d.items() if k!="history"})
 for h in d.get("history",[]):
  print(h["t_ms"],round(h["clearance_mm"],3),[round(x,2) for x in h["max_radius_xyz_mm"]],h["fan_half_angle_deg"],round(h["bypass_pct"],2),round(h["liquid_tip_z_mm"],2),h["clearance_by_alpha_mm"])
