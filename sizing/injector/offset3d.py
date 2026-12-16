"""Azimuthally offset GOX ports (Laser pt35u). 3D geometry of one element. PREDICTED.
Units: inches, N. Frame: x along the diesel doublet's radial line (outward), y tangential, z downstream from the face.
Diesel doublet unchanged from the b40e1d7 row (twofam.geometry). GOX hole centre H at azimuth psi from the diesel line,
radius rho_ox. GOX direction: polar tilt th_ox from +z, azimuth beta of its horizontal projection measured from -x
(beta = 0: aimed straight inward in the diesel plane; beta = psi: aimed straight inward in its own meridional plane).
Derivations: D_injector.md section 19."""
import math
import numpy as np

import twofam as T

D_D = T.D_DIESEL
D_OX = 5 / 32
R_BORE = 0.625


def diesel(r_i, td_deg, lmax):
    """Diesel doublet geometry (planar, in y = 0)."""
    g = T.geometry(r_i, 0.5, math.radians(td_deg), math.radians(30), D_OX, lmax=lmax)
    td = math.radians(td_deg)
    return dict(r_in=float(g["r_in"]), r_out=float(g["r_out"]), I=np.array([float(g["I"][0]), 0.0, float(g["I"][1])]),
                a1=float(g["a1"]), a2=float(g["a2"]), z_i=float(g["z_i"]),
                b=np.array([-math.sin(td), 0.0, math.cos(td)]), n=np.array([math.cos(td), 0.0, math.sin(td)]),
                td=td, L1=float(g["L1"]), L2=float(g["L2"]))


def gox_dir(tox_deg, beta_deg):
    t, b = math.radians(tox_deg), math.radians(beta_deg)
    return np.array([-math.sin(t) * math.cos(b), -math.sin(t) * math.sin(b), math.cos(t)])


def gox_hole(rho, psi_deg):
    p = math.radians(psi_deg)
    return np.array([rho * math.cos(p), rho * math.sin(p), 0.0])


def axial_angular_momentum(H, d, Pox):
    """L_z = (H x P)_z = H_x P_y - H_y P_x."""
    P = Pox * d
    return H[0] * P[1] - H[1] * P[0]


def solve_beta_zero_swirl(rho, psi_deg, tox_deg, Pox):
    """beta that makes the GOX line's axial angular momentum zero: beta = psi (horizontal projection along the hole's own radius)."""
    return psi_deg


def cross(dd, H, d):
    """GOX centreline meets the diesel sheet plane (through I, normal n)."""
    den = float(d @ dd["n"])
    lam = float((dd["I"] - H) @ dd["n"]) / den
    C = H + lam * d
    rel = C - dd["I"]
    return dict(lam=lam, C=C, s_b=float(rel @ dd["b"]), y=float(rel[1]), s=float(math.hypot(rel @ dd["b"], rel[1])), dn=den)


def resultant(dd, H, d, C, Pd, Pox):
    """Total momentum, total moment about origin, axial angular momentum, and axis crossing of the resultant line."""
    Md = Pd * dd["b"]
    Mo = Pox * d
    M = Md + Mo
    L = np.cross(dd["I"], Md) + np.cross(C, Mo)
    out = dict(M=M, L=L, Lz=float(L[2]))
    # line meets axis: exists z with (0,0,z) x M = L
    if abs(L[2]) > 1e-9 * max(1.0, np.linalg.norm(L)):
        out["hits_axis"] = False
        out["miss_distance"] = miss_distance(M, L)
        out["z_axis"] = float("nan")
    else:
        out["hits_axis"] = True
        out["miss_distance"] = 0.0
        if abs(M[0]) > 1e-12:
            out["z_axis"] = float(L[1] / M[0])
        elif abs(M[1]) > 1e-12:
            out["z_axis"] = float(-L[0] / M[1])
        else:
            out["z_axis"] = float("nan")
    out["angle_in_plane"] = math.degrees(math.atan2(math.hypot(M[0], M[1]), M[2]))
    out["plane_azimuth"] = math.degrees(math.atan2(M[1], -M[0]))
    return out


def miss_distance(M, L):
    """Distance from the chamber axis to the resultant line of action (0 if it meets the axis)."""
    Mh = np.array([M[0], M[1]])
    if np.linalg.norm(Mh) < 1e-12:
        return float("nan")
    # closest distance between line (point r0 on line) and z axis: use |L_z| / |M_horizontal|
    return abs(L[2]) / float(np.linalg.norm(Mh))


def rotate_z(v, ang):
    c, s = math.cos(ang), math.sin(ang)
    return np.array([c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]])


# ---------------- exit ellipses, webs, clearances ----------------

def exit_extent(direction2d, tilt, elong_dir2d, dia):
    """Half-extent of a hole's exit ellipse along a face direction. Ellipse: semi-axis dia/2 across the elongation,
    dia/(2 cos tilt) along the elongation (projection of the drill axis on the face)."""
    u = np.asarray(direction2d, float)
    u = u / np.linalg.norm(u)
    e = np.asarray(elong_dir2d, float)
    e = e / np.linalg.norm(e)
    c = float(u @ e)
    s2 = max(0.0, 1.0 - c * c)
    a = dia / (2 * math.cos(tilt))
    b = dia / 2
    return math.sqrt((a * c) ** 2 + (b * b) * s2)


def webs3d(dd, rho, psi_deg, tox_deg, bore_r=R_BORE):
    """Face webs (in). GOX-to-outer-diesel and inner-to-opposite use the centre distance minus exit extents along the line of centres.
    GOX-to-wall uses the radial extent of the GOX exit ellipse."""
    p = math.radians(psi_deg)
    H = gox_hole(rho, psi_deg)[:2]
    out_d = np.array([dd["r_out"], 0.0])
    elong_ox = np.array([math.cos(p), math.sin(p)])
    tox = math.radians(tox_deg)
    v = H - out_d
    dist = float(np.linalg.norm(v))
    web_go = dist - exit_extent(v, tox, elong_ox, D_OX) - exit_extent(v, abs(dd["a2"]), np.array([1.0, 0.0]), D_D)
    web_wall = bore_r - rho - exit_extent(elong_ox, tox, elong_ox, D_OX)
    # inner diesel hole to the opposite element's inner diesel hole (centres 2 r_in apart along x)
    hw_in = D_D / (2 * math.cos(dd["a1"]))
    web_in = 2 * (dd["r_in"] - hw_in)
    # GOX hole to the opposite element's GOX hole
    web_oo = 2 * rho - 2 * exit_extent(elong_ox, tox, elong_ox, D_OX)
    return dict(gox_to_outer=web_go, gox_to_wall=web_wall, inner_to_opposite=web_in, gox_to_opposite_gox=web_oo, centre_dist_gox_outer=dist)


def _seg_seg_dist(p1, q1, p2, q2):
    """Minimum distance between segments p1q1 and p2q2 (3D)."""
    d1, d2, r = q1 - p1, q2 - p2, p1 - p2
    a, e, f = d1 @ d1, d2 @ d2, d2 @ r
    c, b = d1 @ r, d1 @ d2
    den = a * e - b * b
    s = 0.0 if den < 1e-15 else np.clip((b * f - c * e) / den, 0, 1)
    t = (b * s + f) / e
    if t < 0:
        t = 0.0
        s = np.clip(-c / a, 0, 1)
    elif t > 1:
        t = 1.0
        s = np.clip((b - c) / a, 0, 1)
    return float(np.linalg.norm((p1 + d1 * s) - (p2 + d2 * t)))


def jet_clearance(dd, H, d, C):
    """Gap between the GOX jet (cylinder radius D_OX/2 from H to C) and each unmerged diesel jet (radius D_D/2 from its hole to I)."""
    gaps = []
    for rk, a in ((dd["r_in"], dd["a1"]), (dd["r_out"], dd["a2"])):
        P = np.array([rk, 0.0, 0.0])
        gaps.append(_seg_seg_dist(P, dd["I"], H, C) - D_OX / 2 - D_D / 2)
    return min(gaps)


def gox_strip_axis_clearance(dd, H, d, C, tox_deg, beta_deg):
    """Horizontal distance from the axis to the GOX centreline at the crossing depth, minus the GOX strip half-width across its horizontal direction.
    Positive: the GOX jet at the sheet stays on its own side of the axis."""
    horiz = math.hypot(C[0], C[1])
    return horiz - D_OX / 2 / max(math.cos(math.radians(tox_deg)), 0.05) * 0 - D_OX / 2
