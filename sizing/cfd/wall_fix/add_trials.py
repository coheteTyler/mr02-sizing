from pathlib import Path
root=Path("/workspace/mr02/work/sizing/cfd")
p=root/"wall_fix_report.py"
s=p.read_text()
old='''    P.SUMMARY_PATH.write_text(json.dumps(summary, indent=2))
    return summary'''
new='''    trials = {}
    for case, name in (
        ("wallfix_C_compact_coarse", "C_inward_axial"),
        ("wallfix_C_compact_medium", "C_inward_axial"),
        ("wallfix_D_compact_coarse", "D_narrow_inward"),
        ("wallfix_F_compact_coarse", "F_inward_tilt"),
    ):
        path = P.RUNS_DIR / case
        if path.exists():
            d = P.analyse(path, name)
            trials[case] = {k: d[k] for k in (
                "status", "geometry", "cells", "h_mm", "clearance_mm", "fan_half_angle_deg",
                "bypass_pct", "late_min_snapshot_clearance_mm", "side_boundary_liquid_cells",
                "side_boundary_max_alpha", "wall_time_s")}
    summary["rejected_trials"] = trials
    P.SUMMARY_PATH.write_text(json.dumps(summary, indent=2))
    return summary'''
assert old in s
p.write_text(s.replace(old,new))

p=root/"run_panel_c_wall_fix.py"
p.write_text('''"""Entry point for the compact panel c wall-fix study. CFD results are PREDICTED.

The superseded wide-domain driver is retained in wall_fix/previous/.
Usage:
  python -m cfd.run_panel_c_wall_fix --stage solve
  python -m cfd.run_panel_c_wall_fix --stage report
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cfd import wall_fix_compact as W


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage", choices=["solve", "report", "all"], default="all")
    args = ap.parse_args(argv)
    if args.stage in ("solve", "all"):
        if W.FIXED not in json.loads(W.ROWS_PATH.read_text()):
            W.add_fixed_geometry()
        for grid in W.GRIDS:
            case = W.case_path(grid)
            meta = case / "case_meta.json"
            if meta.exists() and "wall_time_s" in json.loads(meta.read_text()):
                print(f"[reuse] {case.name}", flush=True)
                continue
            W.solve(grid)
    if args.stage in ("report", "all"):
        from cfd import wall_fix_report as R
        summary = R.build()
        R.plot(summary)


if __name__ == "__main__":
    main()
''')
