import json, sys, time
sys.path.insert(0, "/workspace/mr02/work/sizing")
from cfd import wall_fix_post as P
t = time.time()
out = {}
for k, c in P.BASELINE.items():
    d = P.analyse(P.RUNS_DIR/c, "panel_c")
    out[k] = d
    print(k, "avg", {q: d[q] for q in ["clearance_mm", "fan_half_angle_deg", "bypass_pct", "side_boundary_liquid_cells"]})
    for h in d["history"]:
        print(h["t_ms"], round(h["clearance_mm"], 3), None if h["fan_half_angle_deg"] is None else round(h["fan_half_angle_deg"], 2), round(h["bypass_pct"], 2), round(h["liquid_tip_z_mm"], 2))
(P.ROOT/"wall_fix"/"baseline_history.json").write_text(json.dumps(out, indent=2))
print("elapsed", time.time()-t)
