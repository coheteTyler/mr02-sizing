from pathlib import Path
root=Path("/workspace/mr02/work/sizing/cfd")
p=root/"tests/test_panel_c_wall_fix.py"
s=p.read_text()
s=s.replace('assert row["r_i"] == pytest.approx(9 / 64)','assert row["r_i"] == pytest.approx(1 / 8)')
s=s.replace('assert row["td"] == -5 and row["lam"] == 0 and row["chi"] == 40',
            'assert row["td"] == 0 and row["lam"] == 0 and row["chi"] == 40')
s=s.replace('assert g["theta_half_deg"] == pytest.approx(15.0)',
            'assert g["theta_half_deg"] == pytest.approx(20.0)')
p.write_text(s)
p=root/"wall_fix_report.py"
s=p.read_text()
s=s.replace("Fixed geometry D","Fixed geometry E").replace("Fixed D","Fixed E")
s=s.replace('''.replace("\\n","\n")''','')
p.write_text(s)
