"""Two-family layout (t31u): recommended row + alternates, all numbers PREDICTED. Run: python twofam_report.py"""
import math, json
import numpy as np
from scipy.optimize import brentq
import twofam as T, twofam_sweep as S, breakup as B, options as op, downsize as D, feed as fd, orifice as o

IN = 0.0254
PSI = 6894.757
SIGMA, RHO_D = B.SIGMA_D, B.RHO_D


def mm(x_in):
    return x_in * 25.4


def solve_ri(d_ox, td_deg, tox_deg, zf, r_ox, pc=4e5, lmax=5.0, half_deg=30.0):
    ds = S.diesel_state(); g0, Pox = S.gox_state(d_ox, pc)
    td, tox, half = math.radians(td_deg), math.radians(tox_deg), math.radians(half_deg)
    f = lambda ri: float(T.momenta_resultant(T.geometry(ri, r_ox, td, tox, d_ox, lmax=lmax, half=half), ds["Pd"], Pox)["z_axis"]) - zf
    return brentq(f, 0.02, 0.45) if f(0.02) * f(0.45) < 0 else None


def scan_ri(d_ox, td_deg, tox_deg, zf, r_ox, pc=4e5, lmax=5.0, half_deg=30.0):
    ds = S.diesel_state(); g0, Pox = S.gox_state(d_ox, pc)
    td, tox, half = math.radians(td_deg), math.radians(tox_deg), math.radians(half_deg)
    ri = np.linspace(0.02, 0.5, 2001)
    g = T.geometry(ri, r_ox, td, tox, d_ox, lmax=lmax, half=half)
    z = T.momenta_resultant(g, ds["Pd"], Pox)["z_axis"] - zf
    ok = np.isfinite(z[:-1]) & np.isfinite(z[1:]) & (z[:-1] * z[1:] < 0) & (g["lam"][:-1] > 0)
    out = []
    for i in np.where(ok)[0]:
        out.append(brentq(lambda x: float(T.momenta_resultant(T.geometry(x, r_ox, td, tox, d_ox, lmax=lmax, half=half), ds["Pd"], Pox)["z_axis"]) - zf, ri[i], ri[i + 1]))
    return out


def evaluate(spec, pc):
    """spec: dict(d_ox, td, tox, zf, r_ox, r_i, bore_in, lmax, half). Hardware fixed; pc varies the GOX momentum."""
    d_ox, td_d, tox_d = spec["d_ox"], spec["td"], spec["tox"]
    lmax, half = spec.get("lmax", 5.0), math.radians(spec.get("half", 30.0))
    R = spec["bore_in"] / 2
    ds = S.diesel_state(); g0, Pox = S.gox_state(d_ox, pc)
    td, tox = math.radians(td_d), math.radians(tox_d)
    g = T.geometry(spec["r_i"], spec["r_ox"], td, tox, d_ox, lmax=lmax, half=half)
    res = T.momenta_resultant(g, ds["Pd"], Pox)
    w = T.webs(g, spec["r_ox"], tox, d_ox, bore_r=R)
    gap = float(T.gox_edge_gap(g, d_ox))
    sb = B.sheet_breakup(ds["u"], T.D_DIESEL * IN)
    ls_in = sb["ls"] / IN
    out = dict(pc_bar=pc / 1e5, **{k: spec[k] for k in ("d_ox", "td", "tox", "zf", "r_ox", "r_i", "bore_in")})
    out.update(
        z_axis=float(res["z_axis"]), angle=float(res["angle"]), margin=float(res["margin"]),
        Pd=ds["Pd"], Pox=Pox, Pd_over_Pox=ds["Pd"] / Pox,
        r_in=float(g["r_in"]), r_out=float(g["r_out"]), z_i=float(g["z_i"]), a1=math.degrees(float(g["a1"])), a2=math.degrees(float(g["a2"])),
        L1_d=float(g["L1"]) / T.D_DIESEL, L2_d=float(g["L2"]) / T.D_DIESEL,
        s_in=float(g["s"]), s_over_ls=float(g["s"]) / ls_in, ls_mm=mm(ls_in), alpha=math.degrees(math.acos(abs(math.sin(tox - td)))),
        C=(float(g["C"][0]), float(g["C"][1])), gap_in=gap, webs={k: float(v) for k, v in w.items()},
        dP_d_bar=ds["dP"] / 1e5, u_d=ds["u"], dP_over_Pc=ds["dP"] / pc,
        P0_bar=g0["P0"] / 1e5, M=g0["M"], choked=bool(g0["choked"]), u_ox=g0["u"],
        sweeney=dict(We=sb["We"], We_tp=sb["We_tp"], mode=sb["mode"], ls_do=sb["ls"] / (T.D_DIESEL * IN), inside_We_2e4=bool(sb["inside"])),
    )
    for inl in ("2000", "200"):
        mp = D.manifold_pressure(S.MDOT, fd.Line("1 OD x 0.065", 6), inl)
        out["Pman_%s_bar" % inl] = mp["P_man"] / 1e5
        out["margin_%s_bar" % inl] = (mp["P_man"] - g0["P0"]) / 1e5
    res_d = dict(z_axis=out["z_axis"])
    out["edge"], out["slab_w_in"], out["slab_cov"], out["path_in"] = {}, {}, {}, {}
    for h in (15, 30, 45):
        e, pl, wf = T.fan_edge_distance(g_to_scalar(g), res_d, h)
        out["edge"][h] = e; out["slab_w_in"][h] = 2 * wf; out["slab_cov"][h] = 2 * wf / (2 * R); out["path_in"][h] = pl
    out["edge_clear_wall"] = {h: R - e for h, e in out["edge"].items()}
    out["miss"] = T.gox_miss(spec["r_ox"], tox, bore_r=R)
    # sheet width vs GOX jet width at the crossing (assumed half-angle 30)
    out["sheet_w_at_C_in"] = 2 * float(g["s"]) * math.tan(math.radians(30))
    # drop sizes
    out["D_sp8089_um"] = op.sp8089_like_doublet_D(ds["u"], T.D_DIESEL * IN, kprop=op.kprop_diesel())
    # Lefebvre 1990 eq (10), reconstructed (see CORRELATIONS.md): SMD = 3 / [1/t + 0.007 rho U^2 / (4 sigma (1 + 1/ALR))]
    m_e = S.MF / 2
    u_sheet = ds["u"] * math.cos(T.HALF)
    t_sheet = m_e / (RHO_D * u_sheet * out["sheet_w_at_C_in"] * IN)
    b_vec = np.array([-math.sin(td), math.cos(td)]) * u_sheet
    gox_vec = np.array([-math.sin(tox), math.cos(tox)]) * g0["u"]
    U_A = float(np.linalg.norm(gox_vec - b_vec))
    alr = S.MO / S.MF
    out["lefebvre"] = dict(t_um=t_sheet * 1e6, U_A=U_A, ALR=alr,
                           SMD_um=3.0 / (1.0 / t_sheet + 0.007 * RHO_D * U_A ** 2 / (4 * SIGMA * (1 + 1 / alr))) * 1e6)
    return out


def g_to_scalar(g):
    return {k: (np.asarray(v, float) if k in ("I", "C") else v) for k, v in g.items()}


RECOMMENDED = dict(name="REC", drill="9/64", d_ox=9 / 64, td=5, tox=30, zf=1.0, r_ox=0.5525, bore_in=1.375)
ALTS = [
    dict(name="B", drill="5/32", d_ox=5 / 32, td=5, tox=30, zf=1.0, r_ox=0.5450, bore_in=1.375),
    dict(name="D", drill="9/64", d_ox=9 / 64, td=5, tox=35, zf=0.75, r_ox=0.4975, bore_in=1.25, lmax=4.0),
    dict(name="E", drill="5/32", d_ox=5 / 32, td=5, tox=30, zf=0.875, r_ox=0.4800, bore_in=1.25, lmax=4.0),
]


def build(spec):
    s = dict(spec)
    s["r_i"] = solve_ri(s["d_ox"], s["td"], s["tox"], s["zf"], s["r_ox"], lmax=s.get("lmax", 5.0))
    return s


def table_md(rows):
    L = []
    hdr = ["", "REC (1.375 bore)", "B (1.375 bore)", "D (1.25 bore, L/d 4)", "E (1.25 bore, L/d 4)"]
    names = ["REC", "B", "D", "E"]
    def cell(n, pc, f):
        return f(rows[(n, pc)])
    def line(label, f, pcs=(4e5,)):
        return "| %s | " % label + " | ".join(" / ".join(f(rows[(n, pc)]) for pc in pcs) for n in names) + " |"
    L.append("| item | " + " | ".join(hdr[1:]) + " |")
    L.append("|---|" + "---|" * 4)
    specs = {n: [x for x in [RECOMMENDED] + ALTS if x["name"] == n][0] for n in names}
    L.append("| GOX drill (2 holes) | " + " | ".join("%s in (%.3f mm)" % (specs[n]["drill"], specs[n]["d_ox"] * 25.4) for n in names) + " |")
    L.append("| diesel drill (4 holes) | " + " | ".join("1/16 in (1.588 mm)" for n in names) + " |")
    L.append("| theta_d / theta_ox (deg, inward +) | " + " | ".join("%d / %d" % (specs[n]["td"], specs[n]["tox"]) for n in names) + " |")
    L.append("| Zf at Pc 4 / at Pc 5 (in) | " + " | ".join("%.3f / %.3f" % (rows[(n, 4e5)]["z_axis"], rows[(n, 5e5)]["z_axis"]) for n in names) + " |")
    L.append(line("r_in / r_I / r_out (in)", lambda r: "%.3f / %.3f / %.3f" % (r["r_in"], r["r_i"], r["r_out"])))
    L.append(line("r_in / r_I / r_out (mm)", lambda r: "%.2f / %.2f / %.2f" % (mm(r["r_in"]), mm(r["r_i"]), mm(r["r_out"]))))
    L.append(line("r_ox (in) (mm)", lambda r: "%.4f (%.2f)" % (r["r_ox"], mm(r["r_ox"]))))
    L.append(line("jet angles a1 / a2 (deg), L1/d, L2/d", lambda r: "%.0f / %.0f, %.2f, %.2f" % (r["a1"], r["a2"], r["L1_d"], r["L2_d"])))
    L.append(line("GOX crossing (r, z) in", lambda r: "(%.3f, %.3f)" % r["C"]))
    L.append(line("s from I (mm) ; s/ls ; ls (mm)", lambda r: "%.1f ; %.2f ; %.1f" % (mm(r["s_in"]), r["s_over_ls"], r["ls_mm"])))
    L.append(line("GOX incidence on sheet face (deg from face)", lambda r: "%.0f" % (90 - r["alpha"])))
    L.append(line("webs: GOX-outer / GOX-wall / inner-inner (mm)", lambda r: "%.2f / %.2f / %.2f" % (mm(r["webs"]["gox_to_outer"]), mm(r["webs"]["gox_to_wall"]), mm(r["webs"]["inner_to_opposite"]))))
    L.append(line("GOX edge to unmerged diesel jet (mm)", lambda r: "%.2f" % mm(r["gap_in"])))
    L.append(line("P_d / P_ox ; resultant angle from axis (deg)  [Pc 4 / Pc 5]", lambda r: "%.3f ; %.1f" % (r["Pd_over_Pox"], r["angle"]), (4e5, 5e5)))
    L.append(line("diesel dP (bar) ; u (m/s) ; dP/Pc [Pc 4 / Pc 5]", lambda r: "%.3f ; %.2f ; %.1f%%" % (r["dP_d_bar"], r["u_d"], 100 * r["dP_over_Pc"]), (4e5, 5e5)))
    L.append(line("GOX P0 (bar) ; Mach ; choked [Pc 4 / Pc 5]", lambda r: "%.2f ; %.2f ; %s" % (r["P0_bar"], r["M"], "yes" if r["choked"] else "no"), (4e5, 5e5)))
    L.append(line("manifold margin at 200 psig / full bottle (bar) [Pc 4 / Pc 5]", lambda r: "%.2f / %.2f" % (r["margin_200_bar"], r["margin_2000_bar"]), (4e5, 5e5)))
    L.append(line("fan edge from axis 15/30/45 deg (in), wall at R", lambda r: "%.2f / %.2f / %.2f, R %.3f" % (r["edge"][15], r["edge"][30], r["edge"][45], r["bore_in"] / 2)))
    L.append(line("slab width / bore at Zf, 15/30/45 deg", lambda r: "%.0f%% / %.0f%% / %.0f%%" % tuple(100 * r["slab_cov"][h] for h in (15, 30, 45))))
    L.append(line("GOX miss: axis crossing / far-wall depth (in)", lambda r: "%.2f / %.2f" % (r["miss"]["z_axis"], r["miss"]["z_far_wall"])))
    L.append(line("SP-8089 eq 4 D (um, indicative) ; Lefebvre SMD (um, EXTRAPOLATED)", lambda r: "%.0f ; %.1f" % (r["D_sp8089_um"], r["lefebvre"]["SMD_um"])))
    L.append(line("sheet width / GOX strip width at crossing", lambda r: "%.1f" % (r["sheet_w_at_C_in"] / r["d_ox"])))
    return "\n".join(L)


if __name__ == "__main__":
    allrows = {}
    for spec in [RECOMMENDED] + ALTS:
        s = build(spec)
        for pc in (4e5, 5e5):
            allrows[(s["name"], pc)] = evaluate(s, pc)
    md = table_md(allrows)
    open("twofam_table.md", "w").write(md + "\n")
    print(md)
    json.dump({k[0] + "_%d" % round(k[1] / 1e5): v for k, v in allrows.items()}, open("twofam_rows.json", "w"), default=str, indent=1)
