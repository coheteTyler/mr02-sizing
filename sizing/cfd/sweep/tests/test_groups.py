from pathlib import Path
import sys
SWEEP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SWEEP))
import run_sweep as R


def test_groups_present_and_approved():
    cfg = R.load_config(SWEEP / "sweep_config.json")
    assert cfg["bore_in"] == 1.278
    g = cfg["groups"]
    assert g["phase2_stator"]["enabled"] is True
    assert g["phase2_stator"]["pc_bar"] == [4.0, 5.0, 6.0]
    assert g["phase1_open_pipe"]["enabled"] is True
    assert g["phase2_subsonic_stator"]["enabled"] is True
    assert g["phase2_subsonic_stator"]["pc_bar"] == [1.065]
    assert len(R.expand_cases(cfg)) == 18
