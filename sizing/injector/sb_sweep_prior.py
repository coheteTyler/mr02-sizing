"""Move the GOX hit point along the sheet centreline (s_b) for each panel's diesel doublet. PREDICTED.
GOX hole (rho, psi) re-solved so the element resultant still meets the axis at Zf = 1.0 in."""
import math
import numpy as np
import gen3d as G
import angled_report as AR
import footprint_prior as F

MM = 25.4
ZF = 1.0

def row_at(spec, s_b, Pd, Pox, ls):
    dd = G.doublet(spec["r_i"], spec["td"], spec["lam"], spec["chi"], spec["lmax"])
    sol = G.solve_sb(dd, s_b, ZF, Pd, Pox, (0.45, 0.0 if spec["lam"] == 0 else 0.55 * spec["lam"]))
    if sol is None:
        return None
    rho, psi = sol
    e = G.evaluate(spec["r_i"], spec["td"], spec["lam"], spec["chi"], spec["lmax"], psi, ZF, Pd, Pox, ls, sol=(s_b, rho))
    if e is None:
        return None
    Gp, C, d = G.gox(dd, s_b, rho, psi)
    fp = F.footprint(dd, Gp, C, d, 30, n=161)
    e["out30"] = fp["outside"]
    e["psi_sol"] = psi
    e["rho_sol"] = rho
    return e

def main():
    Pd, Pox, ls = G.loads(5e5)
    print("ls in", round(ls, 4))
    cases = [
        ("a", AR.SPECS["b40e1d7"]),
        ("c", AR.SPECS["A yaw only (recommended)"]),
        ("d", AR.SPECS["B yaw + 5 deg lean"]),
        ("e", AR.SPECS["C L/d 5"]),
        ("f", AR.SPECS["D max spacing, base screen only"]),
    ]
    for lab, spec in cases:
        print(f"\n== {lab} doublet fixed, s_b varied ==")
        print("s_b_in  s_mm  s/ls  out30%  hit30%  web_mm  gap_mm  clr30_mm  graze  psi  rho  feas")
        for s_b in np.round(np.arange(0.12, 0.46, 0.02), 3):
            e = row_at(spec, float(s_b), Pd, Pox, ls)
            if e is None:
                print(f"{s_b:.3f}  no solution")
                continue
            print(f"{s_b:.3f}  {s_b*MM:5.2f}  {e['s_over_ls']:.3f}  {100*e['out30']:6.2f}  {100*e['hit30']:5.1f}  "
                  f"{e['web_min']*MM:5.2f}  {e['gap']*MM:5.2f}  {e['clear30']*MM:5.2f}  {e['graze']:5.1f}  "
                  f"{e['psi_sol']:6.1f}  {e['rho_sol']:.3f}  {G.feasible(e)}")

if __name__ == "__main__":
    main()
