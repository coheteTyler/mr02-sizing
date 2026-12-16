"""GOX aim solutions for the MR-02 like-doublet plate. Geometric only (straight jets). PREDICTED."""
from __future__ import annotations
import math
import numpy as np
import geometry as g
from scipy.optimize import brentq

IN = g.IN
WEB_MIN = 1.0e-3          # ASSUMED minimum edge-to-edge web between holes on the face
WALL_WEB_MIN = 1.0e-3     # ASSUMED minimum web from hole edge to bore
ALPHA_BAND = (40.0, 50.0)  # chat turn 36: GOX jet 40-50 deg to sheet normal


def element_circle_for_radial(bore_r=g.BORE_R, wall_web=WALL_WEB_MIN, d=g.D_DIESEL, L_over_d=g.L_OVER_D):
    """Largest element-circle radius that keeps the outer radial diesel hole's wall web >= wall_web."""
    s = 2 * L_over_d * d * math.sin(g.THETA)
    return bore_r - wall_web - d / 2 - s / 2


def diesel_holes(orientation, rc):
    hs = []
    for k in range(3):
        hs += g.Doublet(k, orientation, rc=rc).holes
    return hs


def pair_holes(db, a, b, downstream):
    return g.solve_gox_holes(db, a, b, downstream)


def violations(db, jets, d_gox, orientation, rc, bore_r):
    v = []
    dh = diesel_holes(orientation, rc)
    for j in jets:
        h = j.hole
        if g.clearance_hole_to_wall(h, d_gox, bore_r) < WALL_WEB_MIN:
            v.append("wall web")
        for d in dh:
            if g.clearance_between(h, d_gox, d, g.D_DIESEL) < WEB_MIN:
                v.append("diesel web")
        zw = j.wall_hit(bore_r)
        if zw is not None and zw < j.target[2] - 1e-9:
            v.append("jet hits wall before target")
    if g.clearance_between(jets[0].hole, d_gox, jets[1].hole, d_gox) < WEB_MIN:
        v.append("GOX pair web")
    return sorted(set(v))


def min_clearances(db, jets, d_gox, orientation, rc, bore_r):
    dh = diesel_holes(orientation, rc)
    wall = min(g.clearance_hole_to_wall(j.hole, d_gox, bore_r) for j in jets)
    dies = min(g.clearance_between(j.hole, d_gox, d, g.D_DIESEL) for j in jets for d in dh)
    pair = g.clearance_between(jets[0].hole, d_gox, jets[1].hole, d_gox)
    return dict(wall=wall, diesel=dies, pair=pair)


def b_for_alpha(db, a, alpha, sign, downstream):
    f = lambda b: pair_holes(db, a, sign * b, downstream)[0].angle_to_sheet_normal - alpha
    lo, hi = 0.01e-3, 40e-3
    if f(lo) * f(hi) > 0:
        return None
    return sign * brentq(f, lo, hi)


def scan(orientation, rc, d_gox, downstream=g.TARGET_DOWNSTREAM, alpha=45.0, bore_r=g.BORE_R,
         a_range=(0.5e-3, 15e-3), step=0.05e-3):
    """For each lateral offset a and each side (b>0 outward, b<0 inward), solve b for the target angle and
    record feasibility. Returns list of feasible (a, b) and the full record."""
    db = g.Doublet(0, orientation, rc=rc)
    feas, rec = [], []
    for a in np.arange(a_range[0], a_range[1], step):
        for sign in (+1, -1):
            b = b_for_alpha(db, a, alpha, sign, downstream)
            if b is None:
                continue
            jets = pair_holes(db, a, b, downstream)
            v = violations(db, jets, d_gox, orientation, rc, bore_r)
            rec.append((a, b, v))
            if not v:
                feas.append((a, b))
    return feas, rec


def best_range_alpha(orientation, rc, d_gox, downstream=g.TARGET_DOWNSTREAM, bore_r=g.BORE_R):
    """If 45 deg is infeasible, find the feasible angle closest to the 40-50 band (scan alpha 5..89)."""
    best = None
    for alpha in np.arange(5.0, 89.5, 0.5):
        feas, _ = scan(orientation, rc, d_gox, downstream, alpha, bore_r)
        if feas:
            dist = 0 if ALPHA_BAND[0] <= alpha <= ALPHA_BAND[1] else min(abs(alpha - ALPHA_BAND[0]), abs(alpha - ALPHA_BAND[1]))
            if best is None or dist < best[0]:
                best = (dist, alpha, feas)
    return best
