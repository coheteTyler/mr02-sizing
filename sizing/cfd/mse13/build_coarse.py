import json, sys, time
from pathlib import Path
sys.path.insert(0, "/workspace/mr02/work/sizing")
from cfd import run_tier3_exact_and_ring as r

SIZES = dict(h_bulk=0.0020, h_face=0.0008, h_ring=0.0010)
original = r.make_mesh

def coarse(path, length, z0):
    return original(path, length, z0, **SIZES)

r.make_mesh = coarse
for tag in ("ring_1p5in", "ring_2p0in", "bare"):
    t = time.time()
    out = r.build_ring_case(tag, n_procs=3)
    c = Path(out["case_dir"])
    out["mesh_sizes_m"] = SIZES
    (c / "build.json").write_text(json.dumps(out, indent=2, default=str) + "\n")
    print(tag, out["mesh"], "ok", out["mesh_log_ok"], "OF", out["imposed"]["OF"],
          "scale range", min(s["velocity_scale"] for s in out["scales"]),
          max(s["velocity_scale"] for s in out["scales"]), "seconds", time.time()-t, flush=True)
