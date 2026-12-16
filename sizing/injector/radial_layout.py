"""Laser's chosen topology (t18u): radial-axial like-doublets (holes spaced radially, sheet spreads tangentially),
one inboard GOX jet per element tilted outward by theta_ox, diesel bisector tilted inward by theta_d.
Planar geometry in the element's radial-axial plane. Units m, rad internally. PREDICTED.
Derivation: D_injector.md section 16."""
from __future__ import annotations
import math
from dataclasses import dataclass
import numpy as np

IN = 0.0254
THETA_HALF = math.radians(30.0)     # 2 theta = 60 deg included doublet angle
L_OVER_D = 5.0
WEB_MIN = 1.0e-3                   # ASSUMED
CLEAR = 0.5e-3                     # ASSUMED jet clearance


@dataclass
class Design:
    d_diesel: float        # m
    d_gox: float           # m
    rc: float              # doublet centre radius on the face, m
    r_ox: float            # GOX hole radius, m
    bore_r: float = 1.25 * IN / 2


def diesel_geometry(dz: Design, theta_d):
    """Returns dict with inner/outer hole radii, impingement point (r, z), bisector direction, sheet normal."""
    L = L_OVER_D * dz.d_diesel
    s = 2 * L * math.sin(THETA_HALF)             # radial hole spacing
    r_in = dz.rc - s / 2
    r_out = dz.rc + s / 2
    b = np.array([-math.sin(theta_d), math.cos(theta_d)])        # (r, z), inward
    imp = np.array([dz.rc, 0.0]) + L * math.cos(THETA_HALF) * b
    # sheet plane normal in the radial plane, perpendicular to bisector, pointing outward/downstream
    n = np.array([math.cos(theta_d), math.sin(theta_d)])
    # jet directions of the two diesel holes: bisector +- 30 deg in the radial plane
    jets = []
    for sgn in (-1, +1):
        a = theta_d + sgn * THETA_HALF
        jets.append(np.array([-math.sin(a), math.cos(a)]))
    return dict(L=L, s=s, r_in=r_in, r_out=r_out, imp=imp, bis=b, n=n, jet_dirs=jets,
                holes=[np.array([r_in, 0.0]), np.array([r_out, 0.0])])


def gox_crossing(dz: Design, theta_d, theta_ox):
    """Intersection of the GOX jet line with the diesel sheet plane. GOX hole at (r_ox, 0), direction outward/downstream."""
    g = diesel_geometry(dz, theta_d)
    h = np.array([dz.r_ox, 0.0])
    d = np.array([math.sin(theta_ox), math.cos(theta_ox)])
    den = float(d @ g["n"])
    if abs(den) < 1e-12:
        return None
    lam = float((g["imp"] - h) @ g["n"]) / den
    if lam <= 0:
        return None
    return dict(point=h + lam * d, dist=lam, dir=d, hole=h)


def resultant(dz, theta_d, theta_ox, P_d, P_ox):
    """Momentum sum and line of action in the radial plane.
    Diesel sheet momentum acts along the bisector through the diesel impingement point.
    GOX momentum acts along the GOX direction through the GOX/sheet crossing.
    Returns dict with M (r,z), resultant angle from axis (positive = inward), axis crossing depth z_axis,
    and the inward radial momentum margin P_d sin(theta_d) - P_ox sin(theta_ox)."""
    g = diesel_geometry(dz, theta_d)
    c = gox_crossing(dz, theta_d, theta_ox)
    if c is None:
        return None
    Md = P_d * g["bis"]
    Mo = P_ox * c["dir"]
    M = Md + Mo
    # moment (out-of-plane scalar) L = r*Fz - z*Fr
    L = (g["imp"][0] * Md[1] - g["imp"][1] * Md[0]) + (c["point"][0] * Mo[1] - c["point"][1] * Mo[0])
    # line: X x M = L -> r M_z - z M_r = L. At r = 0: z_axis = -L / M_r if M_r != 0
    z_axis = -L / M[0] if abs(M[0]) > 1e-12 else None
    ang = math.degrees(math.atan2(-M[0], M[1]))     # positive inward
    return dict(M=M, L=L, angle_deg=ang, z_axis=z_axis, margin=P_d * math.sin(theta_d) - P_ox * math.sin(theta_ox),
                crossing=c, diesel=g)


def net_radial_3fold(M):
    """Vector sum of the radial momentum components of three elements 120 deg apart: cancels identically."""
    s = np.zeros(2)
    for k in range(3):
        a = k * 2 * math.pi / 3
        s += M[0] * np.array([math.cos(a), math.sin(a)])
    return s


def gox_wall_travel(dz: Design, theta_ox):
    """If the GOX jet misses the sheet, distance and depth at which it reaches the bore wall.
    Outward tilt: r(z) = r_ox + z tan(theta_ox)."""
    if theta_ox <= 0:
        return None
    z = (dz.bore_r - dz.r_ox) / math.tan(theta_ox)
    return dict(z_wall=z, path=z / math.cos(theta_ox))


def clearances(dz: Design, theta_d, theta_ox):
    g = diesel_geometry(dz, theta_d)
    web_diesel = g["s"] - dz.d_diesel
    web_gox_inner = (g["r_in"] - dz.r_ox) - dz.d_diesel / 2 - dz.d_gox / 2
    wall_web = dz.bore_r - g["r_out"] - dz.d_diesel / 2
    return dict(web_diesel=web_diesel, web_gox_inner=web_gox_inner, wall_web=wall_web)


def sheet_edge_wall(dz, theta_d, half_angle_deg, z_check):
    """Tangential spread: sheet edge at +-half_angle from the bisector, measured in the sheet plane (tangential).
    The edge leaves the impingement point going downstream along the bisector and sideways tangentially.
    Tangential offset at depth z: s_t = (z - z_imp) * tan(half) / cos? Straight ray: direction =
    cos(half)*bis + sin(half)*et. Radial coordinate stays that of the bisector ray; distance from axis =
    sqrt(r_bis(z)^2 + s_t^2). Returns distance from axis at z_check and the z where it reaches the wall (or None)."""
    g = diesel_geometry(dz, theta_d)
    b = g["bis"]
    half = math.radians(half_angle_deg)
    def dist(z):
        s = (z - g["imp"][1]) / b[1]
        if s < 0:
            return None
        r = g["imp"][0] + s * b[0]
        st = s * math.tan(half)
        return math.sqrt(r * r + st * st)
    d_at = dist(z_check)
    # wall hit
    zs = np.linspace(g["imp"][1] + 1e-6, g["imp"][1] + 0.5, 5000)
    z_wall = None
    for z in zs:
        if dist(z) >= dz.bore_r:
            z_wall = z
            break
    return dict(dist_at_check=d_at, z_wall=z_wall)
