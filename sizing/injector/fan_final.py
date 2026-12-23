"""Final row for Laser's pick (1.25 in bore, L/d 4, 5/32 GOX, design Pc 5 bar) and the fan half-angle tradeoff. PREDICTED.
Run: python fan_final.py   (needs fan_rows_pc5.pkl from fan_cand2.py)"""
import math, pickle, json, os
import numpy as np
import twofam as T, twofam_report as TR
from fan_balance import path, R, BORE, D_OX

W = T.WEB
HALVES = list(range(10, 46, 5))
CHOSEN_PHI = 30
FINAL = dict(name="FINAL", drill="5/32", d_ox=D_OX, td=-5, tox=30, zf=1.0, r_ox=0.488, r_i=0.22007692, bore_in=BORE, lmax=4.0)
FAMILIES = [(-5, 30, 1.0), (0, 30, 0.9375), (5, 30, 0.875), (5, 35, 0.75)]


KEEP = ("td", "tox", "zf", "r_ox", "r_i", "d_ox", "s", "frac", "margin", "C", "gap", "web_gox_outer", "web_gox_wall", "web_outer_wall", "web_inner_opp", "res_z")


def save_candidates(pkl="fan_rows_pc5.pkl", js="fan_candidates.json"):
    """Copy the fields the tradeoff needs out of the sweep pickle, so the repo (which does not carry pickles) can rerun it."""
    rows = pickle.load(open(pkl, "rb"))
    out = []
    for r in rows:
        if not (r["s"] > 0 and r["margin"] > 0 and min(r["web_gox_outer"], r["web_gox_wall"], r["web_outer_wall"], r["web_inner_opp"]) >= W and r["gap"] >= T.GAP_MIN):
            continue
        d = {k: r[k] for k in KEEP}
        d = {k: ([round(float(x), 6) for x in v] if isinstance(v, tuple) else (round(v, 6) if isinstance(v, float) else v)) for k, v in d.items()}
        d["gk"] = {"I": [round(float(v), 6) for v in r["gk"]["I"]], "C": [round(float(v), 6) for v in r["gk"]["C"]]}
        d.pop("C")
        out.append(d)
    json.dump(out, open(js, "w"))


def candidates():
    rows = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fan_candidates.json")))
    for r in rows:
        r["C"] = tuple(r["gk"]["C"])
    out = []
    for r in rows:
        hw = D_OX / (2 * math.cos(math.radians(r["tox"])))
        if (r["s"] > 0 and r["frac"] <= 0.6 and r["margin"] > 0 and r["C"][0] >= hw
                and min(r["web_gox_outer"], r["web_gox_wall"], r["web_outer_wall"], r["web_inner_opp"]) >= W and r["gap"] >= T.GAP_MIN):
            out.append(r)
    return out


def fan(r, phi):
    """Straight-ray fan (ASSUMED half-angle). Returns coverage of the bore by the slab at Zf, wall clearance, sheet width at the GOX crossing."""
    pts, seg = path(r)
    w = seg * math.tan(math.radians(phi))
    edge = np.sqrt(pts[:, 0] ** 2 + w ** 2)
    return dict(clear=float(R - edge.max()), cov=float(2 * w[-1] / BORE), slab=float(2 * w[-1]), path=float(seg[-1]),
                sheet_C=float(2 * r["s"] * math.tan(math.radians(phi))))


def family_best(pool, phi):
    """Row in pool with the largest coverage whose fan edge stays >= 1 mm from the wall; None if none does."""
    best = None
    for r in pool:
        f = fan(r, phi)
        if f["clear"] >= W and (best is None or f["cov"] > best[1]["cov"]):
            best = (r, f)
    return best


def fam_key(r):
    return (r["td"], r["tox"], round(r["zf"], 4))


def interactions(r, phi):
    """Fan-fan, fan-GOX and fan-wall interaction numbers for one row and half-angle."""
    f = fan(r, phi)
    sheet = f["sheet_C"]
    return dict(
        phi=phi, cov=f["cov"], clear=f["clear"], slab=f["slab"],
        sep_C=2 * r["C"][0],                                  # distance between the two fans' centrelines where the GOX hits
        sheet_over_gox=sheet / D_OX,                           # sheet width at the crossing / GOX jet diameter
        gox_on_sheet=min(1.0, D_OX / sheet),                   # fraction of the sheet width the GOX jet spans at the crossing
        gox_past_sheet=max(0.0, 1.0 - sheet / D_OX),           # fraction of the GOX jet width that misses the sheet sideways
        cross_before_axis=r["C"][1] < r["zf"],
    )


def tradeoff_md():
    C = candidates()
    L = ["### A. Best hardware per half-angle (largest coverage, fan edge >= 1 mm from the wall)", "",
         "| half-angle | best family (td, tox, Zf in) | r_ox in | coverage at Zf | wall clearance | sheet/GOX width at crossing | GOX width on sheet | GOX width past sheet |",
         "|---|---|---|---|---|---|---|---|"]
    for phi in HALVES:
        b = family_best(C, phi)
        r, f = b
        it = interactions(r, phi)
        L.append("| %d deg | %+d, %d, %.4f | %.3f | %.1f%% | %+.2f mm | %.2f | %.0f%% | %.0f%% |" % (
            phi, r["td"], r["tox"], r["zf"], r["r_ox"], 100 * f["cov"], f["clear"] * 25.4, it["sheet_over_gox"], 100 * it["gox_on_sheet"], 100 * it["gox_past_sheet"]))
    L += ["", "### B. Each feasible family across half-angles: coverage % / wall clearance mm (best r_ox in the family)", "",
          "| family (td, tox, Zf in) | " + " | ".join("%d deg" % p for p in HALVES) + " |", "|---|" + "---|" * len(HALVES)]
    for fk in FAMILIES:
        pool = [r for r in C if fam_key(r) == fk]
        cells = []
        for phi in HALVES:
            b = family_best(pool, phi)
            if b is None:
                rr = max(pool, key=lambda r: fan(r, phi)["clear"])
                cells.append("wall margin fails (%+.2f), cov %.0f%%" % (fan(rr, phi)["clear"] * 25.4, 100 * max(fan(r, phi)["cov"] for r in pool)))
            else:
                cells.append("%.1f / %+.2f" % (100 * b[1]["cov"], b[1]["clear"] * 25.4))
        L.append("| %+d, %d, %.4f | " % fk + " | ".join(cells) + " |")
    return "\n".join(L) + "\n"


def final_rows():
    return {pc: TR.evaluate(FINAL, pc) for pc in (5e5, 4e5)}


if __name__ == "__main__":
    import os
    if os.path.exists("fan_rows_pc5.pkl"):
        save_candidates()
    md = tradeoff_md()
    open("fan_trade.md", "w").write(md)
    print(md)
    rows = final_rows()
    json.dump({"%d" % round(k / 1e5): v for k, v in rows.items()}, open("fan_final_rows.json", "w"), default=str, indent=1)
    for pc, e in rows.items():
        print(pc / 1e5, "z_axis %.4f angle %.2f Pd/Pox %.3f" % (e["z_axis"], e["angle"], e["Pd_over_Pox"]))
