import json
from pathlib import Path
import sys
SWEEP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SWEEP))
import run_sweep as R


def test_groups_present_and_default_unchanged():
    cfg = R.load_config(SWEEP / "sweep_config.json")
    g = cfg["groups"]
    assert g["phase2_stator"]["enabled"] is True
    assert g["phase2_stator"]["pc_bar"] == [4.0, 5.0, 6.0]
    assert g["phase1_open_pipe"]["enabled"] is False
    assert g["phase2_subsonic_stator"]["enabled"] is False
    for opt in g["phase1_open_pipe"]["options_pending_laser"].values():
        assert opt["status"] == "PENDING Laser"
    assert len(R.expand_cases(cfg)) == 18
