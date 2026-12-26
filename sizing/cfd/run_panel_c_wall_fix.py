"""Entry point for the compact panel c wall-fix study. CFD results are PREDICTED.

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
