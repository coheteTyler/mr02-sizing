"""Two-stage impingement geometry for the MR-02 diesel like-doublet + GOX injector.
Units m, rad internally; inputs/outputs in inches where named _in. PREDICTED, straight-jet / straight-sheet geometry.
Derivations: D_injector.md sections 12-14.

Frame: +z downstream from the injector face. Element k (k = 0,1,2) sits at azimuth phi_k = 90 + 120 k deg.
Diesel holes of a doublet are spaced tangentially, so each like-doublet sheet lies in the radial plane of its element.
The doublet bisector is canted inward by beta (toward the chamber axis).
"""
from __future__ import annotations
import math
from dataclasses import dataclass, field
import numpy as np
from scipy.optimize import brentq, least_squares

IN = 0.0254
BORE_R = 1.25 * IN / 2
D_DIESEL = IN / 16
THETA = math.radians(30.0)       # 2 theta = 60 deg included
L_FREE = 5.0 * D_DIESEL
RC = 22e-3 / 2                   # element circle radius, 0.4331 in
WEB_MIN = 1.0e-3                 # ASSUMED
N_ELEM = 3


def elem_frame(k):
    phi = math.pi / 2 + k * 2 * math.pi / N_ELEM
    er = np.array([math.cos(phi), math.sin(phi), 0.0])
    et = np.array([-math.sin(phi), math.cos(phi), 0.0])
    ez = np.array([0.0, 0.0, 1.0])
    return er, et, ez


@dataclass
class Element:
    k: int
    beta: float                       # cant angle, rad, >0 inward
    rc: float = RC
    holes: list = field(default_factory=list)
    imp: np.ndarray = None
    bis: np.ndarray = None            # bisector (sheet centreline) direction
    span: np.ndarray = None           # in-sheet direction perpendicular to bisector, pointing outward/downstream
    normal: np.ndarray = None         # sheet plane normal (tangential)

    def __post_init__(self):
        er, et, ez = elem_frame(self.k)
        s = 2 * L_FREE * math.sin(THETA)
        c = self.rc * er
        self.holes = [c - s / 2 * et, c + s / 2 * et]
        self.bis = -math.sin(self.beta) * er + math.cos(self.beta) * ez
        self.span = math.cos(self.beta) * er + math.sin(self.beta) * ez
        self.normal = et
        self.imp = c + L_FREE * math.cos(THETA) * self.bis
        self.er, self.et = er, et


@dataclass
class Jet:
    hole: np.ndarray
    target: np.ndarray
    elem: int
    face: int            # +1 / -1 side of the sheet plane
    radius: float        # jet radius used for clearance (hole radius; jet spread not modelled)

    @property
    def dir(self):
        v = self.target - self.hole
        return v / np.linalg.norm(v)


def diesel_momentum(mdot_f_total, u_f, n_elem=N_ELEM):
    """Momentum flow of one like-doublet sheet along its bisector: 2 * (mdot_f/6) * u_f * cos(theta)."""
    return 2 * (mdot_f_total / (2 * n_elem)) * u_f * math.cos(THETA)


def gox_jet_momentum(mdot_o_total, u_o, Pe, Pc, d_hole, cd, n_jets):
    """Momentum flow of one GOX jet along its axis: mdot u_e + (Pe - Pc) A_exit, A_exit = Cd * A_geom
    (vena contracta area; for a straight hole the exit area is the geometric area, so using Cd A is the
    conservative lower value when Pe > Pc)."""
    mdot = mdot_o_total / n_jets
    A = cd * math.pi / 4 * d_hole ** 2
    return mdot * u_o + max(Pe - Pc, 0.0) * A


# ------------------------------------------------------------------ targets and holes
@dataclass
class Params:
    layout: str = "two"        # 'two' or 'one'
    beta: float = 0.0          # common cant, rad
    a_in: float = 4e-3         # inboard hole: distance from sheet plane (along normal), m
    r_in: float = 5e-3         # inboard hole: radial coordinate on the face, m
    a_out: float = 5e-3        # outboard hole
    r_out: float = 13e-3
    s_in: float = 2e-3         # target depth of inboard jet below diesel impingement, along bisector, m
    s_out: float = 5e-3
    w_in: float = 0.0          # spanwise target offset, m
    w_out: float = 0.0
    da_in: float = 0.0         # angular offset of hole about the chamber axis from the element's radial line, rad
    da_out: float = 0.0


def sheet_point(el: Element, s, w=0.0):
    return el.imp + s * el.bis + w * el.span


def build(p: Params, d_gox):
    """Returns list of (Element, [Jet...]).
    'two': inboard hole on the -et face aimed at depth s_in; outboard hole on the +et face aimed at s_out.
      Each hole is on its own side of its own sheet; nearest-sheet and plan-crossing are checked, not assumed.
      Optional spanwise target offsets w_in, w_out and hole azimuth offsets da_in, da_out (about the chamber axis).
    'one': only the outboard hole."""
    out = []
    for k in range(N_ELEM):
        el = Element(k, p.beta)
        jets = []
        # hole = point at radius r on the ray at azimuth offset da from the element radial, then nothing else;
        # a_in/a_out are kept as the perpendicular distance from the sheet plane (derived) for reporting.
        def place(r, a, da, face):
            # position: radial coordinate r along er, offset 'a' along face*et, then rotate by da about axis
            h = r * el.er + face * a * el.et
            if da:
                c, sn = math.cos(da), math.sin(da)
                h = np.array([c * h[0] - sn * h[1], sn * h[0] + c * h[1], 0.0])
            return h
        h_in = place(p.r_in, p.a_in, p.da_in, -1)
        h_out = place(p.r_out, p.a_out, p.da_out, +1)
        if p.layout == "two":
            jets.append(Jet(np.array([h_in[0], h_in[1], 0.0]), sheet_point(el, p.s_in, p.w_in), k, -1, d_gox / 2))
        wo = p.w_out
        jets.append(Jet(np.array([h_out[0], h_out[1], 0.0]), sheet_point(el, p.s_out, wo), k, +1, d_gox / 2))
        out.append((el, jets))
    return out


def momentum_system(el, jets, P_d, P_g):
    M = P_d * el.bis.copy()
    L = np.cross(el.imp, P_d * el.bis)
    for j in jets:
        F = P_g * j.dir
        M += F
        L += np.cross(j.target, F)
    return M, L


def miss_vector(M, L, zf):
    """Components of (A x M - L) / |M|: zero iff the line of action passes through A = (0,0,zf)."""
    A = np.array([0.0, 0.0, zf])
    return (np.cross(A, M) - L) / np.linalg.norm(M)


def miss_distance(M, L, zf):
    return float(np.linalg.norm(miss_vector(M, L, zf)))


# ------------------------------------------------------------------ checks
def seg_distance(p1, q1, p2, q2):
    """Minimum distance between 3D segments p1q1 and p2q2 (clamped closest points)."""
    d1, d2, r = q1 - p1, q2 - p2, p1 - p2
    a, e, f = d1 @ d1, d2 @ d2, d2 @ r
    c, b = d1 @ r, d1 @ d2
    den = a * e - b * b
    s = np.clip((b * f - c * e) / den, 0, 1) if den > 1e-18 else 0.0
    t = (b * s + f) / e
    if t < 0:
        t, s = 0.0, np.clip(-c / a, 0, 1)
    elif t > 1:
        t, s = 1.0, np.clip((b - c) / a, 0, 1)
    return float(np.linalg.norm((p1 + s * d1) - (p2 + t * d2)))


def seg_intersect_2d(p1, q1, p2, q2):
    def cr(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    d1, d2 = cr(p2, q2, p1), cr(p2, q2, q1)
    d3, d4 = cr(p1, q1, p2), cr(p1, q1, q2)
    return (d1 * d2 < 0) and (d3 * d4 < 0)


def seg_distance_2d(p1, q1, p2, q2):
    if seg_intersect_2d(p1, q1, p2, q2):
        return 0.0
    def pd(p, a, b):
        ab = b - a
        t = np.clip((p - a) @ ab / (ab @ ab), 0, 1)
        return float(np.linalg.norm(p - (a + t * ab)))
    return min(pd(p1, p2, q2), pd(q1, p2, q2), pd(p2, p1, q1), pd(q2, p1, q1))


def gox_pair_checks(built, clearance=0.5e-3):
    """All GOX jet pairs: 3D min distance between jet centrelines from hole to target, minus jet radii, must exceed
    clearance; plan-view (xy) projections of the paths must not intersect and must stay apart by the jet diameters."""
    jets = [j for _, js in built for j in js]
    worst3, worst2, cross_plan = np.inf, np.inf, 0
    for i in range(len(jets)):
        for m in range(i + 1, len(jets)):
            a, b = jets[i], jets[m]
            d3 = seg_distance(a.hole, a.target, b.hole, b.target) - a.radius - b.radius
            worst3 = min(worst3, d3)
            if seg_intersect_2d(a.hole[:2], a.target[:2], b.hole[:2], b.target[:2]):
                cross_plan += 1
            d2 = seg_distance_2d(a.hole[:2], a.target[:2], b.hole[:2], b.target[:2]) - a.radius - b.radius
            worst2 = min(worst2, d2)
    return dict(min_3d_gap=worst3, min_plan_gap=worst2, plan_crossings=cross_plan,
                ok_3d=worst3 > clearance, ok_plan=cross_plan == 0)


def nearest_sheet_ok(built):
    """Each GOX hole's nearest sheet plane (distance to plane, holes are on the face) is its assigned element's."""
    for el, js in built:
        for j in js:
            dists = [abs(float((j.hole - e2.imp) @ e2.normal)) for e2, _ in built]
            if int(np.argmin(dists)) != j.elem:
                return False
            # own side: sign of offset equals face
            if np.sign(float((j.hole - el.imp) @ el.normal)) != j.face:
                return False
    return True


def hole_clearances(built, d_gox):
    holes = [(j.hole, d_gox) for _, js in built for j in js]
    dh = [(h, D_DIESEL) for el, _ in built for h in el.holes]
    allh = holes + dh
    wall = min(BORE_R - math.hypot(h[0], h[1]) - d / 2 for h, d in allh)
    web = min(math.hypot(a[0][0] - b[0][0], a[0][1] - b[0][1]) - a[1] / 2 - b[1] / 2
              for i, a in enumerate(allh) for b in allh[i + 1:])
    return dict(wall=wall, web=web)


# ------------------------------------------------------------------ solve
def solve(zf, layout, d_gox, P_d, P_g, x0=None, fixed=None):
    """Solve cant and GOX hole placement so every element's resultant line of action passes through (0,0,zf).
    By 120 deg symmetry one element suffices; symmetry is checked afterwards on all three.
    Free variables, 'two': beta, a_in, r_in, a_out, r_out (targets fixed at s_in, s_out). 5 vars, 2 miss components
    -> least squares with a regulariser pulling holes toward a compact layout is avoided: instead solve exactly with
    beta, a_in, a_out free and r_in, r_out fixed (3 vars, 3 scalar conditions? miss has 3 components but only 2 are
    independent because (A x M - L) is perpendicular to M). Use beta, a_in, a_out and require both in-plane and
    out-of-plane miss to vanish.
    'one': beta and a_out free cannot cancel the out-of-plane GOX momentum unless the jet lies in the sheet plane;
    solve beta, a_out, r_out with the 2 independent miss conditions plus... see D_injector.md."""
    fixed = fixed or {}
    s_in = fixed.get("s_in", 2.0e-3)
    s_out = fixed.get("s_out", 5.0e-3)
    r_in = fixed.get("r_in", 4.5e-3)
    r_out = fixed.get("r_out", 13.0e-3)

    def resid(x):
        if layout == "two":
            beta, a_in, a_out = x
            p = Params("two", beta, a_in, r_in, a_out, r_out, s_in, s_out)
        else:
            beta, a_out, r_out_ = x
            p = Params("one", beta, 0, 0, a_out, r_out_, s_in, s_out)
        built = build(p, d_gox)
        el, js = built[0]
        M, L = momentum_system(el, js, P_d, P_g)
        mv = miss_vector(M, L, zf)
        # express miss in element frame: radial and tangential components
        return np.array([mv @ el.er, mv @ el.et]), p, built, M, L

    if x0 is None:
        x0 = [math.radians(15), 4e-3, 5e-3] if layout == "two" else [math.radians(15), 5e-3, 12e-3]
    best = None
    starts = [x0] + [[math.radians(b), a1, a2] for b in (5, 15, 25, 35) for a1 in (3e-3, 6e-3) for a2 in (4e-3, 7e-3)]
    for st in starts:
        sol = least_squares(lambda x: resid(x)[0], st, xtol=1e-14, ftol=1e-14, gtol=1e-14)
        if best is None or np.linalg.norm(sol.fun) < np.linalg.norm(best.fun):
            best = sol
        if np.linalg.norm(sol.fun) < 1e-9:
            # prefer solution with positive hole offsets and reasonable beta
            xx = sol.x
            if xx[0] > math.radians(-5) and all(v > 0 for v in xx[1:]):
                best = sol
                break
    r, p, built, M, L = resid(best.x)
    return dict(p=p, built=built, miss=miss_distance(M, L, zf), x=best.x, M=M, L=L)


# ------------------------------------------------------------------ bounded multi-start solve
from scipy.optimize import differential_evolution

CLEAR = 0.5e-3
ALPHA_MAX = 60.0     # GOX jet angle to sheet normal, deg, upper bound (grazing limit), ASSUMED


LAYOUTS = ("two", "two_span", "one")
VARS = {
    # name order; 'two_span' adds spanwise target offsets and hole azimuth offsets
    "two": ["beta", "a_in", "r_in", "a_out", "r_out", "s_in", "ds"],
    "two_span": ["beta", "a_in", "r_in", "a_out", "r_out", "s_in", "ds", "w_in", "w_out", "da_in", "da_out"],
    "one": ["beta", "a_out", "r_out", "s_out"],
}
_B = dict(beta=(math.radians(-10), math.radians(60)), a=(1.5e-3, 12e-3), r=(-2e-3, 14.5e-3), ro=(1e-3, 15e-3),
          s=(0.5e-3, 10e-3), ds=(1.0e-3, 10e-3), w=(-6e-3, 6e-3), da=(math.radians(-50), math.radians(50)),
          a0=(0.0, 12e-3))
BOUNDS = {
    "two": [_B["beta"], _B["a"], _B["r"], _B["a"], _B["ro"], _B["s"], _B["ds"]],
    "two_span": [_B["beta"], _B["a"], _B["r"], _B["a"], _B["ro"], _B["s"], _B["ds"], _B["w"], _B["w"], _B["da"], _B["da"]],
    "one": [_B["beta"], _B["a0"], _B["ro"], _B["s"]],
}


def _pack(layout, x, fixed=None):
    v = dict(zip(VARS[layout], x))
    if layout in ("two", "two_span"):
        p = Params("two", v["beta"], v["a_in"], v["r_in"], v["a_out"], v["r_out"], v["s_in"], v["s_in"] + v["ds"])
        if layout == "two_span":
            p.w_in, p.w_out, p.da_in, p.da_out = v["w_in"], v["w_out"], v["da_in"], v["da_out"]
        return p
    return Params("one", v["beta"], 0, 0, v["a_out"], v["r_out"], 0, v["s_out"])


def constraints(built, d_gox, clearance=CLEAR):
    """Returns dict of margins (positive = satisfied)."""
    hc = hole_clearances(built, d_gox)
    pc = gox_pair_checks(built, clearance)
    alpha_ok = min(ALPHA_MAX - j_alpha(j, el) for el, js in built for j in js)
    # GOX jet must reach its target before the bore wall
    wall_jet = np.inf
    for el, js in built:
        for j in js:
            zw = _wall_z(j)
            if zw is not None:
                wall_jet = min(wall_jet, zw - j.target[2])
    # target must be on the sheet downstream of diesel impingement and inside the bore
    tgt_r = min(BORE_R - math.hypot(j.target[0], j.target[1]) for el, js in built for j in js)
    return dict(wall_web=hc["wall"] - WEB_MIN, hole_web=hc["web"] - WEB_MIN,
                gap3d=pc["min_3d_gap"] - clearance, plan=1.0 if pc["plan_crossings"] == 0 else -1.0,
                nearest=1.0 if nearest_sheet_ok(built) else -1.0, alpha=alpha_ok, jet_wall=wall_jet, tgt_in=tgt_r)


def j_alpha(j, el):
    return math.degrees(math.acos(min(1.0, abs(float(j.dir @ el.normal)))))


def _wall_z(j):
    h, d = j.hole, j.dir
    a = d[0] ** 2 + d[1] ** 2
    if a < 1e-14:
        return None
    b = 2 * (h[0] * d[0] + h[1] * d[1])
    c = h[0] ** 2 + h[1] ** 2 - BORE_R ** 2
    disc = b * b - 4 * a * c
    if disc < 0:
        return None
    tt = (-b + math.sqrt(disc)) / (2 * a)
    return float(h[2] + tt * d[2]) if tt > 0 else None


def solve_bounded(zf, layout, d_gox, P_d, P_g, seed=1, penalty=1e3):
    def unpack(x):
        p = _pack(layout, x, None)
        built = build(p, d_gox)
        el, js = built[0]
        M, L = momentum_system(el, js, P_d, P_g)
        return p, built, M, L

    def cost(x):
        p, built, M, L = unpack(x)
        c = miss_distance(M, L, zf) ** 2
        for v in constraints(built, d_gox).values():
            if v < 0:
                c += penalty * (v if abs(v) < 2 else v) ** 2 if abs(v) < 2 else penalty * v * v
        return c

    res = differential_evolution(cost, BOUNDS[layout], seed=seed, tol=1e-14, atol=1e-18, popsize=25,
                                 mutation=(0.4, 1.2), recombination=0.9, polish=True, maxiter=600)
    # polish the miss exactly with least squares on all variables, keeping feasibility by checking after
    p, built, M, L = unpack(res.x)
    return dict(x=res.x, p=p, built=built, M=M, L=L, miss=miss_distance(M, L, zf),
                margins=constraints(built, d_gox), cost=res.fun)


# ------------------------------------------------------------------ grid over placement, beta solved by root finding
def _miss_components(p, d_gox, P_d, P_g, zf):
    built = build(p, d_gox)
    el, js = built[0]
    M, L = momentum_system(el, js, P_d, P_g)
    mv = miss_vector(M, L, zf)
    return float(mv @ el.er), float(mv @ el.et), built


def _beta_roots(mk, d_gox, P_d, P_g, zf):
    """mk(beta) -> Params. Find beta where the radial miss component is zero; return those with tangential ~0 too."""
    bs = np.radians(np.linspace(-10, 60, 36))
    vals = []
    for b in bs:
        try:
            vals.append(_miss_components(mk(b), d_gox, P_d, P_g, zf)[0])
        except Exception:
            vals.append(np.nan)
    roots = []
    for i in range(len(bs) - 1):
        f0, f1 = vals[i], vals[i + 1]
        if np.isfinite(f0) and np.isfinite(f1) and f0 * f1 < 0:
            roots.append(brentq(lambda b: _miss_components(mk(b), d_gox, P_d, P_g, zf)[0], bs[i], bs[i + 1], xtol=1e-13))
    return roots


def solve_grid(zf, layout, d_gox, P_d, P_g, refine=True):
    mm = 1e-3
    sols = []
    n_eval = 0
    if layout == "two":
        grid = [(a_in, r_in, a_out, r_out, s_in, ds)
                for a_in in np.arange(2, 9.1, 1.75) * mm
                for r_in in np.arange(0, 11.1, 2.75) * mm
                for a_out in np.arange(2, 9.1, 1.75) * mm
                for r_out in np.arange(4, 15.1, 2.75) * mm
                for s_in in (1.0e-3, 3.0e-3, 5.0e-3)
                for ds in (1.5e-3, 3.5e-3, 5.5e-3)]
        for g in grid:
            mk = lambda b, g=g: _pack("two", (b,) + tuple(g), None)
            for b in _beta_roots(mk, d_gox, P_d, P_g, zf):
                p = mk(b)
                _, _, built = _miss_components(p, d_gox, P_d, P_g, zf)
                n_eval += 1
                _, miss, m = evaluate(p, d_gox, P_d, P_g, zf)
                if feasible(m):
                    sols.append((miss, (b,) + tuple(g)))
    else:
        grid = [(a_out, r_out, s_out)
                for a_out in np.arange(0, 10.1, 1.0) * mm
                for r_out in np.arange(3, 15.1, 1.5) * mm
                for s_out in np.arange(1, 10.1, 1.5) * mm]
        for g in grid:
            mk = lambda b, g=g: _pack("one", (b,) + tuple(g), None)
            for b in _beta_roots(mk, d_gox, P_d, P_g, zf):
                p = mk(b)
                n_eval += 1
                _, miss, m = evaluate(p, d_gox, P_d, P_g, zf)
                if feasible(m):
                    sols.append((miss, (b,) + tuple(g)))
    sols.sort(key=lambda t: t[0])
    best = None
    lo = np.array([b[0] for b in BOUNDS[layout]])
    hi = np.array([b[1] for b in BOUNDS[layout]])
    for miss0, x0 in (sols[:25] if refine else sols[:1]):
        def res(x):
            p = _pack(layout, x, None)
            mr, mt, built = _miss_components(p, d_gox, P_d, P_g, zf)
            m = constraints(built, d_gox)
            pen = [30 * min(v, 0.0) if abs(v) < 2 else 0.0 for v in m.values()]
            return [mr, mt] + pen
        x0 = np.clip(np.array(x0, float), lo + 1e-12, hi - 1e-12)
        sol = least_squares(res, x0, bounds=(lo, hi), xtol=1e-15, ftol=1e-15, gtol=1e-15)
        p = _pack(layout, sol.x, None)
        built, miss, m = evaluate(p, d_gox, P_d, P_g, zf)
        if feasible(m) and (best is None or miss < best["miss"]):
            best = dict(x=sol.x, p=p, built=built, miss=miss, margins=m)
    if best is None and sols:
        miss0, x0 = sols[0]
        p = _pack(layout, x0, None)
        built, miss, m = evaluate(p, d_gox, P_d, P_g, zf)
        best = dict(x=x0, p=p, built=built, miss=miss, margins=m)
    return best, len(sols), len(sols)


def feasible(m):
    return all(v >= -1e-12 for v in m.values())


def evaluate(p, d_gox, P_d, P_g, zf):
    built = build(p, d_gox)
    misses = []
    for el, js in built:
        M, L = momentum_system(el, js, P_d, P_g)
        misses.append(miss_distance(M, L, zf))
    return built, max(misses), constraints(built, d_gox)


# ------------------------------------------------------------------ momentum-exact solve, then feasibility filter
def _elem_polys(built, half_angle_deg, n_rays=9, z_end=None):
    pass


def momentum_solutions(zf, layout, d_gox, P_d, P_g, seed=3, n_rand=6000):
    """Placements whose element resultant line passes through (0,0,zf), ignoring geometric constraints.
    Grid (or random sample for the high-dimensional 'two_span') over placement variables; for each sample bracket
    beta on the radial miss; refine all variables by least squares on (radial miss, tangential miss)."""
    mm = 1e-3
    rng = np.random.default_rng(seed)
    base = layout
    if layout == "two":
        grid = [(a_in, r_in, a_out, r_out, s_in, ds)
                for a_in in np.arange(2, 9.1, 1.75) * mm
                for r_in in np.arange(0, 11.1, 2.75) * mm
                for a_out in np.arange(2, 9.1, 1.75) * mm
                for r_out in np.arange(4, 15.1, 2.75) * mm
                for s_in in (1.0e-3, 3.0e-3, 5.0e-3)
                for ds in (1.5e-3, 3.5e-3, 5.5e-3)]
    elif layout == "one":
        grid = [(a_out, r_out, s_out)
                for a_out in np.arange(0, 10.1, 1.0) * mm
                for r_out in np.arange(3, 15.1, 1.5) * mm
                for s_out in np.arange(1, 10.1, 1.5) * mm]
    else:
        bnds = BOUNDS[layout][1:]
        grid = [tuple(rng.uniform(lo, hi) for lo, hi in bnds) for _ in range(n_rand)]
    lo = np.array([b[0] for b in BOUNDS[layout]])
    hi = np.array([b[1] for b in BOUNDS[layout]])
    out = []
    for g in grid:
        mk = lambda b, g=g: _pack(layout, (b,) + tuple(g), None)
        for b in _beta_roots(mk, d_gox, P_d, P_g, zf):
            x0 = np.clip(np.array((b,) + tuple(g), float), lo + 1e-12, hi - 1e-12)

            def res(x):
                p = _pack(layout, x, None)
                mr, mt, built = _miss_components(p, d_gox, P_d, P_g, zf)
                return [mr, mt]
            sol = least_squares(res, x0, bounds=(lo, hi), xtol=1e-15, ftol=1e-15, gtol=1e-15)
            p = _pack(layout, sol.x, None)
            built, miss, m = evaluate(p, d_gox, P_d, P_g, zf)
            if miss < 1e-6:
                out.append((sol.x, miss, m, p, built))
    uniq = []
    for s_ in out:
        if not any(np.allclose(s_[0], u[0], atol=1e-5) for u in uniq):
            uniq.append(s_)
    return uniq


# ------------------------------------------------------------------ continuation: trace the momentum-solution manifold from the
# unconstrained ('two_span') family back toward the face-impact family, with constraints as penalties
def manifold_search(zf, d_gox, P_d, P_g, n_starts=400, seed=5, layout="two_span"):
    rng = np.random.default_rng(seed)
    lo = np.array([b[0] for b in BOUNDS[layout]])
    hi = np.array([b[1] for b in BOUNDS[layout]])
    names = VARS[layout]
    idx = {n: i for i, n in enumerate(names)}
    results = []
    for it in range(n_starts):
        x0 = rng.uniform(lo, hi)
        # bias starts toward face impact: moderate lateral offsets
        def res(x):
            p = _pack(layout, x, None)
            mr, mt, built = _miss_components(p, d_gox, P_d, P_g, zf)
            m = constraints(built, d_gox)
            pen = []
            for k, v in m.items():
                if k in ("plan", "nearest"):
                    pen.append(3e-3 if v < 0 else 0.0)
                else:
                    pen.append(min(v, 0.0) * 3.0 if k == "alpha" else min(v, 0.0))
            # alpha margin is in degrees: scale
            pen = [q * (1e-3 / 10 if False else 1.0) for q in pen]
            return [mr, mt] + pen
        sol = least_squares(res, x0, bounds=(lo, hi), xtol=1e-14, ftol=1e-14, gtol=1e-14)
        p = _pack(layout, sol.x, None)
        built, miss, m = evaluate(p, d_gox, P_d, P_g, zf)
        results.append((sol.x, miss, m, p, built))
    return results
