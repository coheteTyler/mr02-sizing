"""Diagnose the GOX jet speed-up above the 180.5 m/s inlet value in the 5 bar Geometry D coarse case.
Plane integrals perpendicular to the GOX axis: volume flux, momentum flux, mass-weighted mean speed."""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sweep"))
import numpy as np
import generate_case as G, metrics as M, shear as S
from cfd.geometries.mr02_vof import load_angled_panel

C = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "runs/sweep/dev_D_coarse/cases/geometry_D__coarse__pc5"
g = M.Grid(str(C)); F = S.Fields(g); n = len(g.cc)
gm = load_angled_panel(G.D_GEOMETRY, G.D_ROWS)
d = np.array(gm["d_ox"]); G0 = np.array(gm["G"])
rho_g, rho_l = 6.2865, 846.9
out = {}
for t in ("0.001", "0.0014", "0.0018"):
    U = S.read_internal_vector(f"{C}/{t}/U", n)
    p = M.read_internal_scalar(f"{C}/{t}/p_rgh", n)
    a = np.clip(M.read_internal_scalar(f"{C}/{t}/alpha.diesel", n), 0, 1)
    rho = a * rho_l + (1 - a) * rho_g
    rows = []
    # build orthonormal basis
    e1 = np.array([d[2], 0, -d[0]]); e1 /= np.linalg.norm(e1); e2 = np.cross(d, e1)
    for s_mm in (1, 2, 3, 4, 6, 8, 10, 12):
        c = G0 + s_mm * 1e-3 * d
        h = 0.25e-3
        N = 81
        q = (np.arange(N) - (N - 1) / 2) * h
        X, Y = np.meshgrid(q, q)
        pts = c + X.ravel()[:, None] * e1 + Y.ravel()[:, None] * e2
        u = F.interp(U, pts)
        al = F.interp(a, pts)
        pr = F.interp(p, pts)
        un = u @ d
        rr = np.sqrt(X.ravel() ** 2 + Y.ravel() ** 2)
        ok = np.isfinite(un)
        m = ok & (un > 0.5 * np.nanmax(un)) & (rr < 4e-3)
        dA = h * h
        Q = (un[m] * dA)
        mom = ((rho_g * (1 - al[m]) + rho_l * al[m]) * un[m] ** 2 * dA).sum()
        # pressure force over same area relative to far field? report mean p
        rows.append(dict(s_mm=s_mm, area_half_mm2=m.sum() * dA * 1e6, Q_cm3_s=Q.sum() * 1e6,
                         mean_un_flux=Q.sum() / (m.sum() * dA), max_un=un.max(),
                         mom_flux_N=mom, mean_p_Pa=pr[m].mean(), alpha_mean=al[m].mean()))
    out[t] = rows
    print("t", t)
    for r in rows:
        print("  s %2d  A_half %5.2f mm2  Q %6.3f cm3/s  <un> %6.1f  max un %6.1f  mom %.4f N  <p> %7.0f Pa  alpha %.3f" % (
            r["s_mm"], r["area_half_mm2"], r["Q_cm3_s"], r["mean_un_flux"], r["max_un"], r["mom_flux_N"], r["mean_p_Pa"], r["alpha_mean"]))
Path(__file__).with_name("jet203_check.json").write_text(json.dumps(out, indent=1))
