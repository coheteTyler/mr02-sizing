# MR-02 diesel-fan / GOX impingement geometry: computed tables

PREDICTED, geometric only: straight jets, sheet = plane through the diesel impingement point, perpendicular to the plane of the two diesel jets, containing the chamber-axis direction. No sheet-spread or sheet-thickness correlation is applied. Bore 1.25 in ID (R 0.625 in, 15.875 mm). Diesel holes 1/16 in (1.588 mm). 2 theta = 60 deg, free length 5d = 0.3125 in (7.94 mm), impingement 0.271 in (6.87 mm) below the face.

## 1. Diesel doublet orientation

| orientation | diesel hole spacing | hole radii | outer diesel wall web | sheet plane | sheet plane to centreline |
|---|---|---|---|---|---|
| as drawn (hardware layout_A): holes spaced tangentially | 0.312 in (7.94 mm) | 0.460 in (11.69 mm) | 0.133 in (3.39 mm) | radial plane (contains the centreline) | 0.000 in (0.00 mm) |
| circumferential fans as worded in chat turn 36: holes spaced radially | 0.312 in (7.94 mm) | 0.277 in (7.03 mm), 0.589 in (14.97 mm) | 0.004 in (0.11 mm) | tangential plane (parallel to wall) | 0.433 in (11.00 mm) |

Radial-pair orientation: to keep a 0.039 in (1.0 mm) wall web on the outer hole, the element circle must shrink from 0.866 in (22.0 mm) diameter to 0.796 in (20.23 mm) diameter.

## 2. Current layout as drawn by Hardware (layout_A): 6 x 3/16 in GOX on r 0.299 in (7.60 mm), aimed at (0, 0.354 in) / ..., z 0.469 in (11.9 mm)

| GOX hole x, y in (mm) | doublet | sheet crossing downstream of diesel impingement | lateral offset of crossing from sheet centreline | angle to sheet normal deg | drill tilt deg |
|---|---|---|---|---|---|
| +0.159, +0.254 (+4.03, +6.45) | 1 | 0.198 in (5.03 mm) | -0.079 in (-2.00 mm) | 71.7 | 21.8 |
| +0.299, +0.011 (+7.60, +0.27) | 3 | 0.198 in (5.03 mm) | -0.078 in (-1.99 mm) | 71.7 | 21.9 |
| -0.299, +0.011 (-7.60, +0.27) | 2 | 0.198 in (5.03 mm) | -0.078 in (-1.99 mm) | 71.7 | 21.9 |
| -0.159, +0.254 (-4.03, +6.45) | 1 | 0.198 in (5.03 mm) | -0.079 in (-2.00 mm) | 71.7 | 21.8 |
| +0.141, -0.264 (+3.57, -6.71) | 3 | 0.198 in (5.02 mm) | -0.079 in (-2.00 mm) | 71.7 | 21.9 |
| -0.141, -0.264 (-3.57, -6.71) | 2 | 0.198 in (5.02 mm) | -0.079 in (-2.00 mm) | 71.7 | 21.9 |

Chat turn 36 asks for 4-6 mm downstream and 40-50 deg to the sheet normal. The drawn aim meets the station but hits 0.079 in (2.0 mm) inboard of the sheet centreline, and the angle to the sheet normal is 71.7 deg, not 40-50 deg.

## 3. GOX aim solutions, as-drawn diesel orientation (radial sheets), 1.25 in bore

**3/16 in (4.762 mm), current GOX**: feasible angle-to-sheet-normal range with all clearance checks: 49.5 to 83.5 deg.

### 3/16 in (4.762 mm), current GOX, angle 50 deg, target 5 mm downstream

Doublet 0 (centred on +y): target on sheet centreline at z = 0.467 in (11.87 mm), 5 mm below the diesel impingement. Hole offsets in the doublet frame: a = 0.467 in (11.85 mm) each side of the sheet plane, b = -0.301 in (-7.64 mm) along the sheet tangent.

| GOX hole | x in (mm) | y in (mm) | r in (mm) | position azimuth deg | drill tilt from plate normal deg | tilt direction azimuth deg | angle to sheet normal deg | hole-to-target length in (mm) |
|---|---|---|---|---|---|---|---|---|
| 1 | -0.467 (-11.85) | +0.132 (+3.36) | 0.485 (12.32) | 164.2 | 49.9 | 32.8 | 50.0 | 0.726 (18.44) |
| 2 | +0.467 (+11.85) | +0.132 (+3.36) | 0.485 (12.32) | 15.8 | 49.9 | 147.2 | 50.0 | 0.726 (18.44) |

Clearances (edge to edge, face plane): wall web 0.046 in (1.18 mm); GOX-to-diesel 0.089 in (2.25 mm); GOX pair 0.746 in (18.94 mm); nearest GOX of another doublet 0.050 in (1.28 mm). Minimum acceptable web assumed 0.039 in (1.0 mm).

Target 4 mm downstream: feasible angle range 47.5 to 83.5 deg.

Target 6 mm downstream: feasible angle range 51.5 to 83.5 deg.

**1/8 in (3.175 mm), choked GOX option**: feasible angle-to-sheet-normal range with all clearance checks: 47.5 to 85.5 deg.

### 1/8 in (3.175 mm), choked GOX option, angle 50 deg, target 5 mm downstream

Doublet 0 (centred on +y): target on sheet centreline at z = 0.467 in (11.87 mm), 5 mm below the diesel impingement. Hole offsets in the doublet frame: a = 0.461 in (11.70 mm) each side of the sheet plane, b = -0.288 in (-7.31 mm) along the sheet tangent.

| GOX hole | x in (mm) | y in (mm) | r in (mm) | position azimuth deg | drill tilt from plate normal deg | tilt direction azimuth deg | angle to sheet normal deg | hole-to-target length in (mm) |
|---|---|---|---|---|---|---|---|---|
| 1 | -0.461 (-11.70) | +0.145 (+3.69) | 0.483 (12.27) | 162.5 | 49.3 | 32.0 | 50.0 | 0.717 (18.20) |
| 2 | +0.461 (+11.70) | +0.145 (+3.69) | 0.483 (12.27) | 17.5 | 49.3 | 148.0 | 50.0 | 0.717 (18.20) |

Clearances (edge to edge, face plane): wall web 0.079 in (2.02 mm); GOX-to-diesel 0.133 in (3.38 mm); GOX pair 0.796 in (20.23 mm); nearest GOX of another doublet 0.084 in (2.13 mm). Minimum acceptable web assumed 0.039 in (1.0 mm).

Target 4 mm downstream: feasible angle range 45.5 to 85.0 deg.

Target 6 mm downstream: feasible angle range 49.5 to 85.5 deg.

## 4. Circumferential-fan orientation (radial diesel pairs), 1.25 in bore

- GOX 3/16 in (4.762 mm), element circle 0.796 in (20.23 mm): feasible angle range none; no placement passes the clearance checks at any angle.
- GOX 1/8 in (3.175 mm), element circle 0.796 in (20.23 mm): feasible angle range 78.5 to 80.5 deg.

## 5. Larger bores (Hardware phase-1 candidates), as-drawn diesel orientation, element circle 22 mm

- NPS 1-1/2 Sch 40S, ID 1.610 in (40.90 mm), GOX 3/16 in: feasible angle range 39.5 to 84.5 deg.
- NPS 1-1/2 Sch 40S, ID 1.610 in (40.90 mm), GOX 1/8 in: feasible angle range 39.0 to 86.0 deg.
- NPS 2 Sch 40S, ID 2.067 in (52.51 mm), GOX 3/16 in: feasible angle range 39.0 to 85.0 deg.
- NPS 2 Sch 40S, ID 2.067 in (52.51 mm), GOX 1/8 in: feasible angle range 39.0 to 86.5 deg.

