"""Offset sweep with the diesel doublet fixed at the b40e1d7 row; GOX radius rho solved so the resultant meets the axis at Zf. PREDICTED."""
import math, json, sys
import numpy as np
import offset_sweep as Q

R_I = 0.22007692


def run(lmax, rule="A", psis=Q.PSIS, pc=Q.PC, r_i=R_I):
    Pd, Pox, ls = Q.setup(lmax, pc)
    out = []
    for psi in psis:
        roots = Q.solve_rho(psi, lmax, Pd, Pox, r_i, rule)
        for rho in roots:
            e = Q.evaluate(psi, lmax, rho, r_i, Pd, Pox, ls, rule, pc)
            e["feasible"] = Q.feasible(e)
            out.append(e)
    return out


def show(rows):
    for e in rows:
        print("psi %2d %s rho %.4f z %.3f hit %s | webs GO %.2f GW %.2f II %.2f | gap %.2f | clr30 %+.2f clr35 %+.2f clr40 %+.2f | cov30 %.1f | s/ls %.3f sb/ls %.3f | y %.3f | on30 %.2f | Lz %.4f miss %.4f | ax %.3f | %s" % (
            e["psi"], e["rule"], e["rho"], e["z_axis"], e["hits_axis"], e["webs"]["gox_to_outer"] * 25.4, e["webs"]["gox_to_wall"] * 25.4, e["webs"]["inner_to_opposite"] * 25.4,
            e["gap"] * 25.4, e["clear30"] * 25.4, e["clear35"] * 25.4, e["clear40"] * 25.4, 100 * e["cov30"], e["s_over_ls"], e["sb_over_ls"], e["y"], e["on30"], e["Lz"], e["miss"], e["axis_clear"], "OK" if e["feasible"] else "--"))


if __name__ == "__main__":
    lmax = float(sys.argv[1]); rule = sys.argv[2] if len(sys.argv) > 2 else "A"
    rows = run(lmax, rule)
    show(rows)
    json.dump(rows, open("offset_fixed_L%g_%s.json" % (lmax, rule), "w"), indent=1)
