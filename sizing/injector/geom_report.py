"""GOX aim geometry: current layout and choked-GOX option, plus plots. PREDICTED, geometric only."""
from __future__ import annotations
import math
import numpy as np
import geometry as g
import geom_solve as s

IN = g.IN
RC = g.ELEM_CIRCLE_D / 2


def inch(x_m, nd=3):
    return f"{x_m / IN:.{nd}f} in ({x_m * 1e3:.2f} mm)"

def inch_signed(x_m):
    return f"{x_m / IN:+.3f} in ({x_m * 1e3:+.2f} mm)"


def all_gox(orientation, rc, a, b, ds):
    H = []
    for k in range(3):
        H += [j.hole for j in g.solve_gox_holes(g.Doublet(k, orientation, rc=rc), a, b, ds)]
    return H


def cross_clear(H, dg):
    m = 1e9
    for i in range(len(H)):
        for j in range(i + 1, len(H)):
            m = min(m, g.clearance_between(H[i], dg, H[j], dg))
    return m


def best_solution(orientation, rc, dg, alpha, ds=g.TARGET_DOWNSTREAM, bore_r=g.BORE_R):
    feas, _ = s.scan(orientation, rc, dg, ds, alpha, bore_r, step=0.05e-3)
    best = None
    for a, b in feas:
        db = g.Doublet(0, orientation, rc=rc)
        js = g.solve_gox_holes(db, a, b, ds)
        mc = s.min_clearances(db, js, dg, orientation, rc, bore_r)
        cc = cross_clear(all_gox(orientation, rc, a, b, ds), dg)
        score = min(cc, mc["wall"], mc["diesel"])
        if best is None or score > best[0]:
            best = (score, a, b, cc, mc, js)
    return best


def feasible_alpha_range(orientation, rc, dg, ds=g.TARGET_DOWNSTREAM, bore_r=g.BORE_R):
    ks = []
    for alpha in np.arange(20.0, 89.0, 0.5):
        feas, _ = s.scan(orientation, rc, dg, ds, alpha, bore_r, step=0.1e-3)
        if feas:
            ks.append(alpha)
    return (min(ks), max(ks)) if ks else None


def describe(js, dg, orientation, rc, a, b, ds, bore_r=g.BORE_R):
    db = js[0].doublet
    mc = s.min_clearances(db, js, dg, orientation, rc, bore_r)
    cc = cross_clear(all_gox(orientation, rc, a, b, ds), dg)
    rows = []
    for j in js:
        h = j.hole
        r = math.hypot(h[0], h[1])
        az_pos = math.degrees(math.atan2(h[1], h[0])) % 360
        d = j.direction
        # drill compound angles: tilt from plate normal, and azimuth of the tilt direction
        tilt = j.tilt_from_axis
        az_dir = math.degrees(math.atan2(d[1], d[0])) % 360
        rows.append(dict(x=h[0], y=h[1], r=r, az_pos=az_pos, tilt=tilt, az_dir=az_dir,
                         alpha=j.angle_to_sheet_normal, length=j.length, wall_hit=j.wall_hit(bore_r)))
    return rows, mc, cc


def hardware_current():
    """Hardware layout_A GOX holes, evaluated against the as-drawn (chat-coordinate) doublets."""
    dbs = [g.Doublet(k, "chat") for k in range(3)]
    out = []
    for h, t in g.hardware_gox_jets(dbs):
        for db in dbs:
            p = g.plane_crossing(h, t, db)
            if p is None:
                continue
            lat = float((p - db.imp) @ db.sheet_tangent)
            if abs(lat) < 6e-3:
                j = g.GoxJet(h, p, db)
                out.append(dict(hole=h, cross=p, db=db.k, downstream=p[2] - db.imp[2], lateral=lat,
                                alpha=j.angle_to_sheet_normal, tilt=j.tilt_from_axis,
                                aim=t, length=float(np.linalg.norm(p - h))))
    return out
