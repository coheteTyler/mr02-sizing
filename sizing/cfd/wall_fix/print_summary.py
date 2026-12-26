import json
from pathlib import Path
s=json.loads(Path("/workspace/mr02/work/sizing/cfd/wall_fix/panel_c_wall_fix_summary.json").read_text())
for group in ["baseline","fixed"]:
 for k,d in s[group].items():
  print(group,k,{a:d.get(a) for a in ["cells","h_mm","clearance_mm","late_min_snapshot_clearance_mm","clearance_all_z_mm","fan_half_angle_deg","bypass_pct","side_boundary_liquid_cells","side_boundary_max_alpha","liquid_beyond_wall_pct","clearance_by_alpha_mm","max_radius_xyz_mm","wall_time_s"]})
  if group=="fixed":
   print(" history",[(h["t_ms"],round(h["clearance_mm"],3),round(h["bypass_pct"],2)) for h in d["history"]])
print("GCI",json.dumps(s["gci"],indent=1))
print("trials",s.get("rejected_trials"))
