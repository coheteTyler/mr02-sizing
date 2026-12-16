"""Two element families 180 deg apart (Laser t31u). Diesel like-doublet INBOARD (1/16 in holes stacked radially, fan spreads
tangentially, face normal in the radial-axial plane); GOX jet OUTBOARD, angled INWARD, shearing the fan face.
Planar geometry in one element's radial-axial plane; r outward, z downstream. Units: inches, N, m/s unless noted. PREDICTED.
Derivation: D_injector.md section 18.

Doublet on a flat face: both holes drilled from z = 0, included angle 60 deg, bisector tilt theta_d (positive inward).
Jet angles from the face normal: a1 = theta_d - 30 (inner hole), a2 = theta_d + 30 (outer hole). The jets meet at I = (r_I, z_I)
with z_I fixed by the longest free jet length L_max = Lmax_over_d * d_diesel: z_I = L_max cos(max|a|).
Hole exits: r_k = r_I + z_I tan(a_k)."""
from __future__ import annotations
import math
import numpy as np

IN_M = 0.0254
D_DIESEL = 0.0625          # in, 1/16 in drill (1.5875 mm)
HALF = math.radians(30.0)  # doublet half (included angle 60 deg)
BORE_R = 1.25 / 2          # in
WEB = 1.0 / 25.4           # 1 mm in inches (ASSUMED minimum web)
GAP_MIN = 0.5 / 25.4       # 0.5 mm GOX-edge to diesel-jet clearance (ASSUMED)
LMAX_OVER_D = 5.0          # longest free jet length / d (SP-8089 guideline 5 to 7)


def geometry(r_i, r_ox, td, tox, d_ox, d_d=D_DIESEL, lmax=LMAX_OVER_D, half=HALF):
    """Arrays broadcast. td, tox in radians (td positive inward, tox positive inward). Returns dict of arrays."""
    r_i, r_ox, td, tox = np.broadcast_arrays(*(np.asarray(x, float) for x in (r_i, r_ox, td, tox)))
    a1, a2 = td - half, td + half
    amax = np.maximum(np.abs(a1), np.abs(a2))
    z_i = lmax * d_d * np.cos(amax)
    r_in = r_i + z_i * np.tan(a1)
    r_out = r_i + z_i * np.tan(a2)
    b = np.stack([-np.sin(td), np.cos(td)], -1)
    n = np.stack([np.cos(td), np.sin(td)], -1)
    d = np.stack([-np.sin(tox), np.cos(tox)], -1)
    I = np.stack([r_i, z_i], -1)
    H = np.stack([r_ox, np.zeros_like(r_ox)], -1)
    dn = np.sum(d * n, -1)
    lam = np.sum((I - H) * n, -1) / np.where(np.abs(dn) < 1e-12, np.nan, dn)
    C = H + lam[..., None] * d
    s = np.sum((C - I) * b, -1)
    return dict(a1=a1, a2=a2, amax=amax, z_i=z_i, r_in=r_in, r_out=r_out, b=b, n=n, d=d, I=I, H=H, dn=dn, lam=lam, C=C, s=s,
                L1=z_i / np.cos(a1), L2=z_i / np.cos(a2))


def momenta_resultant(g, Pd, Pox):
    """Resultant M, moment L about origin (r Fz - z Fr), axis crossing z_axis, inward angle, inward margin."""
    Md = Pd * g["b"]
    Mo = Pox * g["d"]
    M = Md + Mo
    L = (g["I"][..., 0] * Md[..., 1] - g["I"][..., 1] * Md[..., 0]) + (g["C"][..., 0] * Mo[..., 1] - g["C"][..., 1] * Mo[..., 0])
    with np.errstate(divide="ignore", invalid="ignore"):
        z_axis = -L / M[..., 0]
    ang = np.degrees(np.arctan2(-M[..., 0], M[..., 1]))
    td = np.arctan2(g["n"][..., 1], g["n"][..., 0])
    tox = np.arcsin(-g["d"][..., 0])
    margin = Pd * np.sin(td) + Pox * np.sin(tox)
    return dict(M=M, L=L, z_axis=z_axis, angle=ang, margin=margin)


def net_radial_n(M_r, n=2):
    """Vector sum of the radial momentum of n identical elements spaced 360/n deg about the axis."""
    ang = 2 * math.pi * np.arange(n) / n
    return M_r * np.array([np.cos(ang).sum(), np.sin(ang).sum()])


def gox_edge_gap(g, d_ox, d_d=D_DIESEL):
    """Gap between the GOX strip (half-width d_ox/2 about its centreline) and each unmerged diesel jet (segment hole->I,
    half-width d_d/2). Negative: the GOX centreline crosses or touches the jet upstream of I."""
    H, d, I = g["H"], g["d"], g["I"]
    gaps = []
    for key in ("r_in", "r_out"):
        P = np.stack([g[key], np.zeros_like(g[key])], -1)
        sP = d[..., 0] * (P[..., 1] - H[..., 1]) - d[..., 1] * (P[..., 0] - H[..., 0])
        sI = d[..., 0] * (I[..., 1] - H[..., 1]) - d[..., 1] * (I[..., 0] - H[..., 0])
        dist = np.where(sP * sI <= 0, 0.0, np.minimum(np.abs(sP), np.abs(sI)))
        gaps.append(dist - d_ox / 2 - d_d / 2)
    return np.minimum(*gaps)


def webs(g, r_ox, tox, d_ox, d_d=D_DIESEL, bore_r=BORE_R):
    """Web widths (in) using exit-ellipse half-extents d/(2 cos angle). Negative = overlap."""
    hw = lambda a, d: d / (2 * np.maximum(np.cos(a), 0.05))
    out = dict(
        gox_to_outer=(r_ox - hw(tox, d_ox)) - (g["r_out"] + hw(g["a2"], d_d)),
        gox_to_wall=bore_r - (r_ox + hw(tox, d_ox)),
        outer_to_wall=bore_r - (g["r_out"] + hw(g["a2"], d_d)),
        inner_to_opposite=2 * (g["r_in"] - hw(g["a1"], d_d)),
        # inner hole may not cross the axis (its exit must stay on its own side)
        inner_over_axis=g["r_in"] - hw(g["a1"], d_d),
    )
    return out


def path_points(g, res, n_pts=200):
    """Spray path of one element: bisector from I to C, then resultant line from C to the axis point (0, z_axis)."""
    I, C = g["I"], g["C"]
    A = np.array([0.0, float(res["z_axis"])])
    p1 = np.linspace(I, C, n_pts // 2)
    p2 = np.linspace(C, A, n_pts // 2)
    pts = np.vstack([p1, p2])
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    return pts, seg


def fan_edge_distance(g, res, half_deg, n_pts=400):
    """Distance from the axis of the fan edge (straight-ray tangential spread, half-angle ASSUMED) along the spray path.
    Returns (max distance, path length at the axis point, tangential half-width at the axis point)."""
    I = np.asarray(g["I"], float)
    C = np.asarray(g["C"], float)
    A = np.array([0.0, float(res["z_axis"])])
    pts = np.vstack([np.linspace(I, C, n_pts // 2), np.linspace(C, A, n_pts // 2)])
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    w = seg * math.tan(math.radians(half_deg))
    dist = np.sqrt(pts[:, 0] ** 2 + w ** 2)
    return float(dist.max()), float(seg[-1]), float(w[-1])


def gox_miss(r_ox, tox, bore_r=BORE_R):
    """A GOX jet that misses the sheet keeps going inward: axis crossing depth, and depth at which it would reach the far wall."""
    t = math.tan(tox)
    return dict(z_axis=r_ox / t, z_far_wall=(r_ox + bore_r) / t)
