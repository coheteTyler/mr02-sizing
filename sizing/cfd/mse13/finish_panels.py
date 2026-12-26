"""Average panel e and rerun all three panel marker transports with consistent inlet markers."""
import json
import re
import shutil
import sys
import time
from pathlib import Path

import numpy as np

CFD = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CFD.parent))
sys.path.insert(0, str(CFD / "mse13"))
from cfd import run_tier3_exact_and_ring as r
from avg_fields import NUM, time_dirs

FIELDS = ["U", "p", "phi", "k", "omega", "nut"]


def parse(path):
    text = Path(path).read_text()
    head, body = text.split("\ninternalField", 1)
    body = "internalField" + body
    parts = []
    last = 0
    vals = []
    for m in NUM.finditer(body):
        parts.append(body[last:m.start()])
        parts.append("#")
        vals.append(float(m.group()))
        last = m.end()
    parts.append(body[last:])
    return head, "".join(parts), np.asarray(vals)


def average(case, times, out_name):
    out = case / out_name
    if out.exists():
        raise RuntimeError(f"{out} already exists")
    out.mkdir()
    t = np.array([float(x) for x in times])
    w = np.zeros(len(t))
    w[:-1] += np.diff(t) / 2
    w[1:] += np.diff(t) / 2
    w /= w.sum()
    for f in FIELDS:
        acc = None
        for i, tm in enumerate(times):
            h, sk, v = parse(case / tm / f)
            if i == 0:
                head, skel = h, sk
                acc = np.zeros_like(v)
            if sk != skel:
                raise RuntimeError(f"layout differs: {f} at {tm}")
            acc += w[i] * v
        it = iter(acc)
        body = re.sub("#", lambda m: f"{next(it):.10g}", skel)
        head = head.replace(f'location    "{times[0]}";', f'location    "{out_name}";')
        (out / f).write_text(head + "\n" + body)
    return out


def main():
    for p in "ac":
        c = r.RUNS / f"tier3_exact_{p}"
        old = c / "exact_result_double_corrected_markers.json"
        if not old.exists():
            shutil.copy2(c / "exact_result.json", old)
            for label in ("fuel_marker", "ox_marker"):
                shutil.copy2(c / f"log.scalarTransportFoam.{label}", c / f"log.scalarTransportFoam.{label}.double_corrected")
        res = r.finish_exact_panel(p, "2000", scalar_iters=600)
        print(p, "done", res["axial"][-1], flush=True)

    c = r.RUNS / "tier3_exact_e"
    times = time_dirs(c, 0.0099, 0.0301)
    times = [t for t in times if float(t) >= 0.00999]
    t0 = time.time()
    if not (c / "2000").exists():
        average(c, times, "2000")
    print("averaged", len(times), times[0], times[-1], time.time() - t0, flush=True)
    # Supply the iteration index expected by the steady scalar solver.
    shutil.copytree(r.RUNS / "tier3_exact_c/2000/uniform", c / "2000/uniform", dirs_exist_ok=True)
    fs = c / "system/fvSchemes"
    fs.write_text(re.sub(r"ddtSchemes\s*\{[^}]*\}", "ddtSchemes { default steadyState; }", fs.read_text()))
    res = r.finish_exact_panel("e", "2000", scalar_iters=600)
    res["flow"] = {
        "solver": "pimpleFoam",
        "time_dir": "2000",
        "converged": None,
        "initial_steady_flow": res["flow"],
        "averaging": {
            "method": "trapezoidal time integration",
            "start_s": float(times[0]),
            "end_s": float(times[-1]),
            "snapshots": len(times),
            "fields": FIELDS,
        },
    }
    (c / "exact_result.json").write_text(json.dumps(res, indent=2) + "\n")
    print("e done", res["axial"][-1], flush=True)


if __name__ == "__main__":
    main()
