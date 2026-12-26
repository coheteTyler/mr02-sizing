from pathlib import Path
root=Path("/workspace/mr02/work/sizing/cfd")
p=root/"tests/test_panel_c_wall_fix.py"
s=p.read_text()
s=s.replace('assert row["r_i"] == pytest.approx(3 / 32)','assert row["r_i"] == pytest.approx(9 / 64)')
s=s.replace('assert row["td"] == -5 and row["lam"] == 10 and row["chi"] == 60',
            'assert row["td"] == -5 and row["lam"] == 0 and row["chi"] == 40')
s=s.replace('assert g["theta_half_deg"] == pytest.approx(30.0)',
            'assert g["theta_half_deg"] == pytest.approx(15.0)')
p.write_text(s)
p=root/"wall_fix_report.py"
s=p.read_text()
s=s.replace("Fixed geometry C","Fixed geometry D").replace("Fixed C","Fixed D").replace("Fixed C","Fixed D")
s=s.replace('''(f) Fan-angle sensitivity''','''(f) Fan-angle sensitivity''')
p.write_text(s)
