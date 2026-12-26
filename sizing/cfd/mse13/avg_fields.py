"""Time-average ASCII OpenFOAM fields over a window (same mesh, same layout)."""
import re
import shutil
from pathlib import Path

import numpy as np

NUM = re.compile(r"(?<![-\w.])[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


def split(text):
    head, body = text.split("\ninternalField", 1)
    body = "internalField" + body
    vals = [float(m.group(0)) for m in NUM.finditer(body)]
    skel = NUM.sub("#", body)
    return head, skel, np.array(vals)


def time_dirs(case, t0, t1):
    case = Path(case)
    out = [p.name for p in case.iterdir() if re.match(r"^\d+(\.\d+)?$", p.name) and t0 - 1e-12 <= float(p.name) <= t1 + 1e-12]
    return sorted(out, key=float)


def average(case, times, out_name, fields):
    case = Path(case)
    out = case / out_name
    if out.exists():
        shutil.rmtree(out)
    out.mkdir()
    for f in fields:
        heads, skels, arrs = [], [], []
        for t in times:
            h, s, v = split((case / t / f).read_text())
            heads.append(h)
            skels.append(s)
            arrs.append(v)
        assert all(s == skels[0] for s in skels), f"layout differs for {f}"
        mean = np.mean(arrs, axis=0)
        it = iter(mean)
        body = re.sub("#", lambda m: f"{next(it):.8g}", skels[0])
        head = heads[0].replace(f'location    "{times[0]}";', f'location    "{out_name}";')
        (out / f).write_text(head + "\n" + body)
    return out
