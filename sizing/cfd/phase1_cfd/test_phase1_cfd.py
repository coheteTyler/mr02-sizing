import json, math
from pathlib import Path
HERE = Path(__file__).resolve().parent


def test_A_matches_phase1_trade():
    d = json.loads((HERE / "operating_points.json").read_text())
    a = d["A_phase1_open_pipe"]["NPS 1-1/4 Sch 80S, ID 1.278 in (32.461 mm), eta_c* 0.90"]
    assert abs(a["face_static_bar"] - 1.145) < 0.002
    g = a["injector_cd075"]["gox"]
    assert g["choked"] and abs(g["p0_bar"] - 4.785) < 0.002
    assert abs(g["p_hole_exit_bar"] - 2.532) < 0.002
    assert abs(a["injector_cd075"]["J_hole_exit"] - 1.678) < 0.002
    assert abs(a["profile"][-1]["p_static_bar"] - 1.01325) < 0.001


def test_rotor_speed_and_B_power():
    c = json.loads((HERE / "config_c.json").read_text())
    assert abs(c["U_m_s"] - 95.59) < 0.01
    b = c["B_reference"][0]
    assert abs(b["turbine"]["shaft_kW"] - 14.56) < 0.05
    assert abs(b["turbine"]["c0_m_s"] - 1149.7) < 3


def test_C_matched_point_is_low_pressure_and_subsonic():
    c = json.loads((HERE / "config_c.json").read_text())
    for m in c["matched_points_exhaust_ambient"]:
        assert m["pc_bar"] < 1.2
        assert not m["exit"]["choked"]
        assert m["injector"]["gox_choked"]
        assert not m["above_ignition_2bar"]
        assert m["stator_geom_area_mm2"] > 827.6  # larger than the 1.278 in bore area


def test_C_choked_rows_insensitive_to_back_pressure():
    c = json.loads((HERE / "config_c.json").read_text())
    for r in c["curve"]:
        if r["stator_choked"]:
            assert abs(r["dPc_dpb"]) < 1e-3
        else:
            assert r["dPc_dpb"] > 0
