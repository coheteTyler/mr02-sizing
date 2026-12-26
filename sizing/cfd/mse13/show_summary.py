import json
from pathlib import Path
d=json.loads((Path(__file__).resolve().parents[1]/"results/tier3_exact_and_ring_summary.json").read_text())
def r(x):
 if isinstance(x,float): return float(f"{x:.5g}")
 if isinstance(x,dict): return {k:r(v) for k,v in x.items() if k not in ("profile","upstream_profile")}
 if isinstance(x,list): return [r(v) for v in x]
 return x
print("reference",r(d["reference"]))
for p,a in d["panels"].items():
 print("\nPANEL",p)
 print("exit",r({k:a["exit_70mm"][k] for k in ["mixing_index","wall_mean_OF","wall_max_OF"]}))
 print("wall",r(a["wall_all"]))
 print("outlet",r(a["outlet"]))
 print("balance",r(a["balance"]))
 print("mixlen",r(a["mixing_length"]),"scale",r(a["velocity_scale_range"]))
 print("axial",[(x["z_mm"],round(x["mixing_index"],5)) for x in a["axial"]])
 print("old",a.get("superseded_double_corrected"))
for tag,a in d["rings"].items():
 print("\nRING",tag,"cells",a["n_cells"])
 print("flow",r(a["flow"]))
 print("DT",a["scalar"]["DT_m2_s"])
 print("balance",r(a["balance"]))
 print("outlet",r(a["outlet"]))
 print("mixlen",r(a["mixing_length"]),"down",r(a.get("downstream_mixing_length")))
 print("pressure",r(a.get("pressure_comparison",a["pressure_at_positions"])))
 print("walls",r(a["wall_regions"]))
 print("faces",r(a.get("ring_face_of")))
 print("rec",r(a.get("recirculation")))
 print("reattach",r(a.get("reattachment")))
 print("axial",[(x["z_mm"],round(x["mixing_index"],4)) for x in a["axial"]])
