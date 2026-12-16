# MR-02 angled diesel doublets and GOX ports (Laser pt39u), PREDICTED, awaiting sign-off

Built by `angled_report.py` from `ANGLED_head.md`, the sweeps, and `ANGLED_tail.md`. Derivation: D_injector.md section 20. Code: `gen3d.py`, `gen3d_sweep.py`, `gen3d_refine.py`, `gen3d_pick.py`. Tests: `test_angled.py`. Plot: `top_angled.png` (`plot_angled.py`).

Kept from b40e1d7: 1.25 in bore, GOX 2 x 5/32 in (3.969 mm), diesel 4 x 1/16 in (1.588 mm) like-doublets, 30 deg doublet half-angle, design Pc 5 bar (Pc 4 check), Zf 1.0 in, 30 deg fan, diesel free-jet length to impingement 4 d (the "GOX L/d 4" in the briefs is this diesel distance), element 2 = element 1 rotated 180 deg.

## What is angled
- Diesel doublet: radial tilt th_d of the bisector (as before), tangential lean lam of the bisector, and yaw chi of the doublet's jet plane about the bisector. Yaw moves the two diesel holes off the radial line without changing the sheet momentum (Lemma 8).
- GOX hole: radius rho and azimuth psi, aimed at a point on the sheet centreline at distance s_b from the impingement point, so the shear is centred by construction.
- Each element's resultant is anti-radial and meets the axis at Zf = 1.0 in at Pc 5 (Theorem 5). The two elements cancel laterally, so the net exit is axial.

## What the physics allows (section 20)
- Lemma 9: with no lean (lam = 0) the GOX hole must stay on its element's line (psi = 0). The diesel holes can still move off the line through yaw. Moving the GOX off the line needs a diesel lean, and the lean then fixes psi; psi is not a free choice.
- Lemma 10: with lean, the anti-radial balance holds exactly only at the design Pc. At another Pc, L_z = P_d r_I sin(lam) (1 - P_ox(Pc)/P_ox(5 bar)). With lam = 0 the resultant meets the axis at every Pc.

## Screens
- Geometric floors: every hole-hole and hole-wall web >= 1 mm, GOX jet to every diesel jet >= 0.5 mm (both ASSUMED, section 18), fan wall clearance at 30 deg >= 1 mm, s_b > 0, s/l_s <= 0.6.
- Base hotspot screen (not worse than b40e1d7 on Laser's drivers): GOX bypassing the sheet means 100% of the GOX width on the sheet at both the 30 deg and 20 deg fans. Off-centre shear is 0 by construction. Wall impingement is the floor above. Coverage at Zf must be >= 78.0%.
- Strict screen: the base screen, plus GOX grazing angle to the sheet within 5 deg of b40e1d7's 35 deg, plus the GOX hitting at least b40e1d7's 60% of the sheet width. The 5 deg tolerance is my screening choice, not physics. It keeps the shear geometry near the one b40e1d7 was judged on, because no correlation here says how grazing angle changes the shear.
- Spacing score = min(min web / 1 mm, GOX-jet gap / 0.5 mm). b40e1d7 scores 1.03.

Sweep: th_d -15..5 step 5, lam 0..30 step 5 (negative lam is the mirror image with identical metrics), chi 0..90 step 15, r_I 0.10..0.34 in step 0.01, s_b 0.10..0.50 in step 0.01, at L/d 4 and 5. Refined at L/d 4 for lam <= 10: th_d -20..5 step 1, lam step 2.5, chi step 5, r_I step 0.005, s_b step 0.005.
