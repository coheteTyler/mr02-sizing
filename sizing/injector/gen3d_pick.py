"""Screens and spacing score for the gen3d sweep. PREDICTED. Not-worse-than-b40e1d7 hotspot screen, then most spacing.
Spacing score = min(min web / 1 mm, GOX-edge-to-diesel-jet gap / 0.5 mm) (the two spacing floors used since 9b6e421)."""

MM = 25.4
COV_BASE = 0.780


def score(r):
    return min(r["web_min"] * MM / 1.0, r["gap"] * MM / 0.5)


def hotspot_ok(r):
    """b40e1d7 hotspot drivers, not worse: GOX fully on sheet at 30 and 20 deg fans (bypass), centred shear (by construction),
    fan wall clearance at 30 deg >= 1 mm (wall impingement), coverage at Zf >= b40e1d7 (coverage)."""
    return (r["feasible"] and r["on30"] >= 0.9999 and r["on20"] >= 0.9999 and r["cov30"] >= COV_BASE
            and r["gap_other"] * MM >= 0.5)


GRAZE_BASE, HIT_BASE = 35.0, 0.5987   # b40e1d7 values (gen3d at lam = chi = psi = 0)
GRAZE_TOL = 5.0                       # screening choice (not physics): keep the shear geometry near what b40e1d7 assumed


def strict_ok(r):
    """hotspot_ok plus: GOX-to-sheet grazing angle within GRAZE_TOL of b40e1d7, and GOX covers at least the b40e1d7 share
    of the sheet width at the 30 deg fan (no wider unsheared sheet edges)."""
    return hotspot_ok(r) and abs(r["graze"] - GRAZE_BASE) <= GRAZE_TOL and r["hit30"] >= HIT_BASE - 1e-3
