"""3D straight-jet geometry for the MR-02 diesel like-doublet + aimed-GOX plate. Units: metres, radians internally.

Model (geometric only):
- Each diesel jet is a straight line from its hole to the impingement point.
- Like-doublet sheet: the sheet formed by two equal impinging jets lies in the plane PERPENDICULAR to the plane
  of the two jets and contains the bisector of the two jets (here the chamber axis, since both jets are at 30 deg
  to the axis). NASA SP-8089 describes the spray as a fan; the perpendicular orientation is the standard result
  for equal like impingement. No sheet-spread correlation is used: the sheet is treated as a plane of finite
  width only for the hit test (half-width = SHEET_HALF_WIDTH, an assumption stated in D_injector.md).
- GOX jets are straight lines. A hit is the intersection of the GOX line with the sheet plane, downstream of the
  diesel impingement point.
"""
from __future__ import annotations
import math
from dataclasses import dataclass, field
import numpy as np
from scipy.optimize import brentq

IN = 0.0254
BORE_D = 1.25 * IN                 # 1.25 in ID
BORE_R = BORE_D / 2
D_DIESEL = 1.0 / 16 * IN           # 1/16 in
THETA = math.radians(30.0)         # half of 2 theta = 60 deg
L_OVER_D = 5.0
N_ELEM = 3
ELEM_CIRCLE_D = 22e-3              # chat: doublets on a 22 mm circle
TARGET_DOWNSTREAM = 5e-3           # chat: 4-6 mm downstream of diesel impingement; midpoint used
SHEET_HALF_WIDTH = 3e-3            # ASSUMED hit-test half width of the sheet at the target station


def _rot(p, ang):
    c, s = math.cos(ang), math.sin(ang)
    return np.array([c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]])


@dataclass
class Doublet:
    """One like-doublet. orientation: 'chat' = holes spaced tangentially (hardware layout_A);
    'radial' = holes spaced radially (needed if the fan is to be circumferential/edge-on to the wall)."""
    k: int
    orientation: str
    rc: float = ELEM_CIRCLE_D / 2
    d: float = D_DIESEL
    holes: list = field(default_factory=list)
    imp: np.ndarray = None
    sheet_normal: np.ndarray = None
    sheet_tangent: np.ndarray = None    # in-plane direction across the sheet (perpendicular to axis)
    axis_dir: np.ndarray = field(default_factory=lambda: np.array([0.0, 0.0, 1.0]))

    def __post_init__(self):
        L = L_OVER_D * self.d
        s = 2 * L * math.sin(THETA)            # hole centre spacing
        z_imp = L * math.cos(THETA)
        phi = math.pi / 2 + self.k * 2 * math.pi / N_ELEM
        er = np.array([math.cos(phi), math.sin(phi), 0.0])
        et = np.array([-math.sin(phi), math.cos(phi), 0.0])
        c = self.rc * er
        if self.orientation == "chat":         # jet plane tangential -> sheet plane radial
            self.holes = [c - s / 2 * et, c + s / 2 * et]
            self.sheet_normal, self.sheet_tangent = et, er
        elif self.orientation == "radial":     # jet plane radial -> sheet plane tangential (circumferential fan)
            self.holes = [c - s / 2 * er, c + s / 2 * er]
            self.sheet_normal, self.sheet_tangent = er, et
        else:
            raise ValueError(self.orientation)
        self.imp = np.array([c[0], c[1], z_imp])
        self.spacing = s
        self.z_imp = z_imp

    def target(self, downstream=TARGET_DOWNSTREAM):
        return self.imp + np.array([0, 0, downstream])

    def jet_lines(self):
        return [(h, self.imp) for h in self.holes]


@dataclass
class GoxJet:
    hole: np.ndarray
    target: np.ndarray
    doublet: Doublet

    @property
    def direction(self):
        v = self.target - self.hole
        return v / np.linalg.norm(v)

    @property
    def length(self):
        return float(np.linalg.norm(self.target - self.hole))

    @property
    def tilt_from_axis(self):
        return math.degrees(math.acos(abs(self.direction[2])))

    @property
    def angle_to_sheet_normal(self):
        """Angle between the jet and the sheet normal (0 = head-on, 90 = grazing)."""
        return math.degrees(math.acos(min(1.0, abs(float(self.direction @ self.doublet.sheet_normal)))))

    @property
    def azimuth(self):
        return math.degrees(math.atan2(self.direction[1], self.direction[0]))

    def wall_hit(self, bore_r=BORE_R):
        """Where the jet line meets the bore cylinder, if it does so before... returns z or None."""
        h, d = self.hole, self.direction
        a = d[0] ** 2 + d[1] ** 2
        if a < 1e-14:
            return None
        b = 2 * (h[0] * d[0] + h[1] * d[1])
        c = h[0] ** 2 + h[1] ** 2 - bore_r ** 2
        disc = b * b - 4 * a * c
        if disc < 0:
            return None
        t = (-b + math.sqrt(disc)) / (2 * a)
        return float(h[2] + t * d[2]) if t > 0 else None


def gox_hole_from_hardware(x_mm, y_mm):
    return np.array([x_mm * 1e-3, y_mm * 1e-3, 0.0])


# hardware/calc/layout_A.out: GOX holes on r 7.60 mm, aimed at (0,9.0) / (+-7.8,-4.5), z = 11.9 mm
HARDWARE_GOX = [(4.03, 6.45, (0.0, 9.0)), (7.60, 0.27, (7.8, -4.5)), (-7.60, 0.27, (-7.8, -4.5)),
                (-4.03, 6.45, (0.0, 9.0)), (3.57, -6.71, (7.8, -4.5)), (-3.57, -6.71, (-7.8, -4.5))]
HARDWARE_AIM_Z = 11.9e-3


def hardware_gox_jets(doublets):
    """Build the hardware GOX jets: hole -> aim point. Then test where each jet crosses each sheet plane."""
    jets = []
    for x, y, (ax, ay) in HARDWARE_GOX:
        h = gox_hole_from_hardware(x, y)
        t = np.array([ax * 1e-3, ay * 1e-3, HARDWARE_AIM_Z])
        jets.append((h, t))
    return jets


def plane_crossing(h, t, db: Doublet):
    """Intersect line h->t (extended) with the sheet plane of db. Returns point or None if parallel."""
    n = db.sheet_normal
    d = t - h
    den = float(d @ n)
    if abs(den) < 1e-12:
        return None
    lam = float((db.imp - h) @ n) / den
    if lam <= 0:
        return None
    return h + lam * d


def solve_gox_holes(db: Doublet, a: float, b: float, downstream=TARGET_DOWNSTREAM):
    """Two GOX holes for one doublet, one on each face of the sheet.
    a = distance of each hole from the sheet plane, measured along the sheet normal (opposite sides).
    b = offset of the holes from the doublet centre, along the sheet tangent (in the sheet plane);
        b < 0 is toward the chamber centre for the radial sheet of the 'chat' orientation.
    Both jets are aimed at the target point on the sheet centreline, `downstream` below the diesel impingement."""
    tgt = db.target(downstream)
    base = db.imp * np.array([1.0, 1.0, 0.0]) + b * db.sheet_tangent
    out = []
    for sgn in (+1, -1):
        h = base + sgn * a * db.sheet_normal
        out.append(GoxJet(np.array([h[0], h[1], 0.0]), tgt, db))
    return out


def clearance_hole_to_wall(h, d_hole, bore_r=BORE_R):
    return bore_r - math.hypot(h[0], h[1]) - d_hole / 2

def clearance_between(h1, d1, h2, d2):
    return math.hypot(h1[0] - h2[0], h1[1] - h2[1]) - d1 / 2 - d2 / 2
