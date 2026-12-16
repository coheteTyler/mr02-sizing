"""Like-doublet sheet breakup length and GOX-jet finite-width check for Laser's radial-axial topology (t19u). PREDICTED.
Derivation: D_injector.md section 17.

Correlation: Sweeney (2016), PhD dissertation, Univ. Alabama in Huntsville, eqs. 4.2-4.4 (water, atmospheric, lb/li >= 1.5):
  ruffled sheet:     ls/do = 3.47  We_j^0.22  (sin th)^-0.42
  fully developed:   ls/do = 51.28 We_j^-0.22 (sin th)^-1.52
  transition:        We_j,tp = 455 (sin th)^-2.5
  th = impingement HALF-angle; We_j = rho_l u_j^2 do / sigma.
"""
from __future__ import annotations
import math
import numpy as np
import radial_layout as R

IN = R.IN
RHO_D = 846.9          # kg/m3, pump diesel card (DIESEL_PROPERTIES.md)
SIGMA_D = 0.0279       # N/m at 20 C, NREL ULSD-A (DIESEL_PROPERTIES.md)
NU_D = (2.2e-6, 3.2e-6)  # m2/s at 40 C, measured No. 2-D range


def sheet_breakup(u_j, d_o, half_angle=math.radians(30.0), rho=RHO_D, sigma=SIGMA_D):
    we = rho * u_j ** 2 * d_o / sigma
    we_tp = 455.0 * math.sin(half_angle) ** -2.5
    rs = 3.47 * we ** 0.22 * math.sin(half_angle) ** -0.42
    fd = 51.28 * we ** -0.22 * math.sin(half_angle) ** -1.52
    mode = "fully developed" if we > we_tp else "ruffled sheet"
    ls_do = fd if we > we_tp else rs
    return dict(We=we, We_tp=we_tp, Re=[u_j * d_o / nu for nu in NU_D], mode=mode,
                ls_do_rs=rs, ls_do_fd=fd, ls=ls_do * d_o, inside=we <= 2.0e4)


def _seg_line_min_dist(a, b, p, d):
    """Min distance in 2D between segment a-b and the infinite line p + t d, and the segment parameter of the closest point.
    If the line crosses the segment, distance is 0."""
    n = np.array([-d[1], d[0]])
    sa, sb = float((a - p) @ n), float((b - p) @ n)
    if sa * sb <= 0:
        return 0.0, 0.5
    # closest is an endpoint
    if abs(sa) < abs(sb):
        return abs(sa), 0.0
    return abs(sb), 1.0


def gox_edge_clearance(dz: R.Design, theta_d, theta_ox, jet_radius_factor=1.0):
    """Finite width of the GOX jet against the two unmerged diesel jets, in the element's radial-axial plane.
    Diesel jet i: segment from its hole exit to the impingement point, half-width d_diesel/2.
    GOX jet: strip of half-width d_gox/2 about its centreline (jet_radius_factor scales it for spreading sensitivity).
    Returns, per diesel jet, the gap between the GOX strip edge and the diesel jet surface (negative = overlap), and
    the distance measured along the GOX centreline from the GOX hole to the nearest approach (compare with the
    centreline crossing distance to know whether contact would be upstream of the sheet)."""
    g = R.diesel_geometry(dz, theta_d)
    d = np.array([math.sin(theta_ox), math.cos(theta_ox)])
    h = np.array([dz.r_ox, 0.0])
    w_g = jet_radius_factor * dz.d_gox / 2
    w_d = dz.d_diesel / 2
    out = []
    for hole, jd in zip(g["holes"], g["jet_dirs"]):
        dist, t = _seg_line_min_dist(hole, g["imp"], h, d)
        # nearest point on the GOX line
        if dist == 0.0:
            pt = None
            for u in np.linspace(0, 1, 2001):
                q = hole + u * (g["imp"] - hole)
                if abs(float((q - h) @ np.array([-d[1], d[0]]))) < 1e-12:
                    pt = q
                    break
            if pt is None:
                pt = hole
        else:
            pt = hole if t == 0.0 else g["imp"]
        lam = float((pt - h) @ d)
        out.append(dict(gap=dist - w_g - w_d, lam=lam))
    return out
