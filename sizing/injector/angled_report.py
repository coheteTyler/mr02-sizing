"""ANGLED.md and angled_rows.json: sweep highlights and the comparison against b40e1d7 and the GOX-only 10 deg row. PREDICTED.
Needs gen3d_rows_L4/5.pkl and gen3d_refine_L4.pkl (run gen3d_sweep.py 4, 5 and gen3d_refine.py 4)."""
import json, math, pickle
import numpy as np
import gen3d as G
import gen3d_pick as P

MM = 25.4
ZF = 1.0
SPECS = {
    "b40e1d7": dict(r_i=0.22007692, td=-5, lam=0, chi=0, lmax=4.0, s_b=0.22597),
    "A yaw only (recommended)": dict(r_i=0.155, td=-13, lam=0, chi=40, lmax=4.0, s_b=0.24),
    "B yaw + 5 deg lean": dict(r_i=0.14, td=-14, lam=5, chi=50, lmax=4.0, s_b=0.245),
    "C L/d 5": dict(r_i=0.15, td=-5, lam=20, chi=90, lmax=5.0, s_b=0.25),
    "D max spacing, base screen only": dict(r_i=0.10, td=0, lam=15, chi=60, lmax=4.0, s_b=0.38),
}


def full(spec):
    Pd, Pox, ls = G.loads(5e5)
    dd = G.doublet(spec["r_i"], spec["td"], spec["lam"], spec["chi"], spec["lmax"])
    if spec["lam"] == 0 and spec["chi"] == 0:
        s_b, rho = G.solve(dd, 0.0, ZF, Pd, Pox, (spec["s_b"], 0.488))
        psi = 0.0
    else:
        s_b = spec["s_b"]
        rho, psi = G.solve_sb(dd, s_b, ZF, Pd, Pox, (0.45, 0.55 * spec["lam"]))
    e = G.evaluate(spec["r_i"], spec["td"], spec["lam"], spec["chi"], spec["lmax"], psi, ZF, Pd, Pox, ls, sol=(s_b, rho))
    C = np.array(e["C"])
    e["touch30"] = G.fan_touch(dd, C, e["z_axis"], 30)
    e["pc4"] = G.off_design(e, 4e5)
    e["score"] = P.score(e)
    e["strict"] = P.strict_ok(e | {"feasible": G.feasible(e)})
    Gp, Cc, d = G.gox(dd, s_b, rho, psi)
    e["drill"] = {}
    for k, H, a in (("diesel 1 (e1)", dd["H1"], dd["e1"]), ("diesel 2 (e2)", dd["H2"], dd["e2"]), ("GOX", Gp, d)):
        e["drill"][k] = dict(r=float(math.hypot(H[0], H[1])), az=math.degrees(math.atan2(H[1], H[0])),
                             tilt=math.degrees(math.acos(a[2])), tilt_az=math.degrees(math.atan2(a[1], a[0])))
    return e


def gox_only_10():
    r = [x for x in json.load(open("offset_fixed_L4_A.json")) if abs(x["psi"] - 10) < 1e-9][0]
    w = r["webs"]
    return dict(web_min=min(w["gox_to_outer"], w["gox_to_wall"], w["inner_to_opposite"]), gap=r["gap"],
                wo=w["gox_to_outer"], ww=w["gox_to_wall"], wi=w["inner_to_opposite"], clear30=r["clear30"], clear35=r["clear35"],
                clear40=r["clear40"], cov30=r["cov30"], s_over_ls=r["s_over_ls"], on30=r["on30"], on20=r["on20"], rho=r["rho"], psi=10.0)


def f(x, n=2):
    return ("%+." + str(n) + "f") % x if x < 0 else ("%." + str(n) + "f") % x


def comparison(rows, g10):
    keys = list(rows)
    hdr = "| item | " + " | ".join(keys[:1]) + " | GOX-only 10 deg (97f3d7a) | " + " | ".join(keys[1:]) + " |"
    lines = [hdr, "|" + "---|" * (len(keys) + 2)]

    def row(name, fn, g):
        vals = [fn(rows[k]) for k in keys]
        lines.append("| %s | %s | %s | %s |" % (name, vals[0], g, " | ".join(vals[1:])))
    row("free-jet L/d to impingement", lambda e: "%.0f" % e["lmax"], "4")
    row("diesel tilt th_d / lean lam / plane yaw chi (deg)", lambda e: "%g / %g / %g" % (e["td"], e["lam"], e["chi"]), "-5 / 0 / 0")
    row("GOX azimuth psi from impingement line (deg)", lambda e: "%.1f" % e["psi"], "10.0")
    row("r_I / rho_GOX (in)", lambda e: "%.3f / %.4f" % (e["r_i"], e["rho"]), "0.220 / %.4f" % g10["rho"])
    row("max hole tilt from axis (deg)", lambda e: "%.1f" % e["tilt_max"], "35.0")
    row("min web, any hole pair or wall (mm)", lambda e: "%.2f" % (e["web_min"] * MM), "%.2f" % (g10["web_min"] * MM))
    row("min hole-hole web (mm)", lambda e: "%.2f" % (e["web_pair_min"] * MM), "%.2f" % (min(g10["wo"], g10["wi"]) * MM))
    row("min hole-wall web (mm)", lambda e: "%.2f" % (e["web_wall_min"] * MM), "%.2f" % (g10["ww"] * MM))
    row("GOX edge to own diesel jet (mm)", lambda e: "%.2f" % (e["gap"] * MM), "%.2f" % (g10["gap"] * MM))
    row("GOX edge to other element's diesel jet (mm)", lambda e: "%.2f" % (e["gap_other"] * MM), "n/r")
    row("spacing score min(web/1mm, gap/0.5mm)", lambda e: "%.2f" % e["score"], "%.2f" % min(g10["web_min"] * MM, g10["gap"] * MM / 0.5))
    row("fan wall clearance 30 / 35 / 40 deg (mm)", lambda e: "%s / %s / %s" % (f(e["clear30"] * MM), f(e["clear35"] * MM), f(e["clear40"] * MM)),
        "%s / %s / %s" % (f(g10["clear30"] * MM), f(g10["clear35"] * MM), f(g10["clear40"] * MM)))
    row("coverage at Zf, 30 deg fan", lambda e: "%.1f%%" % (100 * e["cov30"]), "%.1f%%" % (100 * g10["cov30"]))
    row("s/l_s", lambda e: "%.3f" % e["s_over_ls"], "%.3f" % g10["s_over_ls"])
    row("GOX width on sheet, 30 / 20 deg fan", lambda e: "%.0f%% / %.0f%%" % (100 * e["on30"], 100 * e["on20"]), "%.0f%% / %.0f%%" % (100 * g10["on30"], 100 * g10["on20"]))
    row("sheet width hit by GOX, 30 deg fan", lambda e: "%.0f%%" % (100 * e["hit30"]), "61%")
    row("GOX hit offset from sheet centreline", lambda e: "0 (construction)", "0.33 half-widths")
    row("GOX grazing angle to sheet (deg)", lambda e: "%.1f" % e["graze"], "n/r")
    row("resultant miss from axis, Pc 5 (mm)", lambda e: "%.1e" % (e["miss"] * MM), "0")
    row("resultant miss / Zf at Pc 4 (mm / in)", lambda e: "%.3f / %.3f" % (e["pc4"]["miss"] * MM, e["pc4"]["z_axis"]), "0 / 0.971")
    row("swirl number at Pc 4", lambda e: "%.4f" % e["pc4"]["swirl"], "0")
    row("resultant angle from axis Pc 5 / Pc 4 (deg)", lambda e: "%.1f / %.1f" % (e["angle"], e["pc4"]["angle"]), "22.8 / 23.9")
    row("fans first touch at depth (in)", lambda e: "%.3f" % e["touch30"], "1.000")
    row("passes strict screen", lambda e: "yes" if e["strict"] else "no", "no (20 deg fan bypass)")
    return "\n".join(lines)


def sweep_table(rows, screen, label):
    best = {}
    for r in rows:
        if not screen(r):
            continue
        r["score"] = P.score(r)
        k = (r["lam"], r["chi"])
        if k not in best or (round(r["score"], 2), -r["tilt_max"]) > (round(best[k]["score"], 2), -best[k]["tilt_max"]):
            best[k] = r
    out = ["| lam | chi | th_d | r_I in | s_b in | psi | min web mm | GOX-jet gap mm | fan clr 30/35/40 mm | cov Zf | s/l_s | on sheet 30/20 | sheet hit 30 | graze | max tilt |",
           "|" + "---|" * 15]
    for k in sorted(best):
        r = best[k]
        out.append("| %g | %g | %g | %.3f | %.3f | %.1f | %.2f | %.2f | %s / %s / %s | %.1f%% | %.3f | %.0f%% / %.0f%% | %.0f%% | %.1f | %.1f |" % (
            r["lam"], r["chi"], r["td"], r["r_i"], r["s_b"], r["psi"], r["web_min"] * MM, r["gap"] * MM,
            f(r["clear30"] * MM), f(r["clear35"] * MM), f(r["clear40"] * MM), 100 * r["cov30"], r["s_over_ls"], 100 * r["on30"], 100 * r["on20"], 100 * r["hit30"], r["graze"], r["tilt_max"]))
    return "%s\n\n%s" % (label, "\n".join(out))


def drill_table(rows):
    out = ["| row | hole | r (in) | azimuth (deg) | tilt from axis (deg) | tilt direction azimuth (deg) |", "|---|---|---|---|---|---|"]
    for k, e in rows.items():
        for h, v in e["drill"].items():
            out.append("| %s | %s | %.4f | %.1f | %.1f | %.1f |" % (k, h, v["r"], v["az"], v["tilt"], v["tilt_az"]))
    return "\n".join(out)


if __name__ == "__main__":
    rows = {k: full(s) for k, s in SPECS.items()}
    g10 = gox_only_10()
    keep = ("r_i", "td", "lam", "chi", "lmax", "psi", "s_b", "rho", "web_min", "gap", "H1", "H2", "G", "C", "I")
    json.dump({k: {kk: e[kk] for kk in keep} for k, e in rows.items()}, open("angled_rows.json", "w"), indent=1, default=float)
    L4 = pickle.load(open("gen3d_rows_L4.pkl", "rb"))
    L5 = pickle.load(open("gen3d_rows_L5.pkl", "rb"))
    R4 = pickle.load(open("gen3d_refine_L4.pkl", "rb"))
    n = lambda rows, s: sum(1 for r in rows if s(r))
    md = open("ANGLED_head.md").read()
    md += "\n## Comparison (design Pc 5 bar unless noted)\n" + comparison(rows, g10) + "\n"
    md += "\n## Hole layout of the compared rows (element 1; element 2 = rotated 180 deg)\n" + drill_table(rows) + "\n"
    md += "\n## Sweep counts\n| set | solved rows | geometric floors met | base hotspot screen | strict screen |\n|---|---|---|---|---|\n"
    for name, rr in (("coarse L/d 4", L4), ("coarse L/d 5", L5)):
        md += "| %s | %d | %d | %d | %d |\n" % (name, len(rr), n(rr, lambda r: r["feasible"]), n(rr, P.hotspot_ok), n(rr, P.strict_ok))
    md += "| refined L/d 4, lam <= 10 (strict rows kept only) | - | - | - | %d |\n" % len(R4)
    md += "\n## Sweep highlights: best spacing per (lean, yaw), strict screen\n"
    md += sweep_table(L4, P.strict_ok, "Coarse, L/d 4:") + "\n\n"
    md += sweep_table(R4, P.strict_ok, "Refined, L/d 4, lam <= 10:") + "\n\n"
    md += sweep_table(L5, P.strict_ok, "Coarse, L/d 5:") + "\n\n"
    md += sweep_table(L4, P.hotspot_ok, "Coarse, L/d 4, base hotspot screen only (no grazing or sheet-hit limit):") + "\n"
    md += open("ANGLED_tail.md").read()
    open("ANGLED.md", "w").write(md)
    for k, e in rows.items():
        print(k, "score %.2f web %.2f gap %.2f strict %s pc4 miss %.3f mm swirl %.4f" % (e["score"], e["web_min"] * MM, e["gap"] * MM, e["strict"], e["pc4"]["miss"] * MM, e["pc4"]["swirl"]))
