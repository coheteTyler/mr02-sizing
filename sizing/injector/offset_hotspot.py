"""Hotspot-driver metrics for the azimuthally offset GOX ports (Laser pt35u + correction). PREDICTED.
Design Pc 5 bar, diesel doublet fixed at the b40e1d7 row, L/d 4 unless stated. Run: python offset_hotspot.py"""
import math, json
import numpy as np
import offset_sweep as Q, offset3d as O, offset_fixed as Fx, twofam as T

FAN = 30


def bypass_path(e, dd, H, d, c):
    """Centre of the part of the GOX jet that passes beside the sheet: continues along d. Where does it cross the axis plane / reach the wall?
    Returns depth where the GOX centreline passes the axis (closest approach) and the radial distance of closest approach."""
    # closest approach of the line H + lam d to the axis (r = 0): minimise horizontal distance
    dh = d[:2]; Hh = H[:2]
    lam = -float(Hh @ dh) / float(dh @ dh)
    P = H + lam * d
    return dict(z_closest=float(P[2]), r_closest=float(math.hypot(P[0], P[1])))


def metrics(e, phi=FAN):
    Pd, Pox = e["Pd"], e["Pox"]
    dd, H, d, c, r = Q.element(e["r_i"], e["rho"], e["psi"], e["beta"], e["lmax"], Pd, Pox)
    hw = Q.sheet_halfwidth_at_C(dd, c, phi)
    on = Q.gox_on_sheet(c, hw)
    # sheet span and GOX span in y
    sheet = (-hw, hw)
    gox = (c["y"] - O.D_OX / 2, c["y"] + O.D_OX / 2)
    # oxidiser-rich bypass: GOX width outside the sheet, both sides
    past = 1 - on
    # diesel sheet not hit by GOX: fraction of sheet width not covered by GOX span
    cov_sheet = max(0.0, min(sheet[1], gox[1]) - max(sheet[0], gox[0])) / (2 * hw)
    # asymmetry: GOX centre offset from sheet centre, in sheet half-widths
    asym = abs(c["y"]) / hw
    bp = bypass_path(e, dd, H, d, c)
    miss = T.gox_miss(e["rho"], math.radians(Q.TOX), bore_r=O.R_BORE)
    return dict(psi=e["psi"], on=on, past=past, sheet_cov=cov_sheet, asym=asym, hw=hw, y=c["y"], bp=bp, miss=miss,
                clear30=e["clear30"], clear35=e["clear35"], clear40=e["clear40"], cov30=e["cov30"])


def wall_zones(e, phi):
    """Where the fan edge would meet the wall if it spread that far: returns clearance (positive = clear)."""
    return e["clear%d" % phi]


if __name__ == "__main__":
    rows = [x for x in Fx.run(4.0, "A")]
    print("psi | GOX on sheet | GOX past sheet | sheet width hit by GOX | offset/halfwidth | fan clr 30/35/40 mm | cov30 | GOX miss axis z / closest r")
    out = []
    for e in rows:
        m = metrics(e)
        out.append(dict(e=e, m={k: v for k, v in m.items()}))
        print("%2d | %.2f | %.2f | %.2f | %.2f | %+.2f/%+.2f/%+.2f | %.1f%% | %.3f / %.3f" % (
            e["psi"], m["on"], m["past"], m["sheet_cov"], m["asym"], m["clear30"] * 25.4, m["clear35"] * 25.4, m["clear40"] * 25.4, 100 * m["cov30"], m["bp"]["z_closest"], m["bp"]["r_closest"]))
    json.dump(out, open("offset_hotspot.json", "w"), indent=1, default=float)
