"""General 3D element: diesel doublet and GOX port both angled out of line (Laser pt39u). PREDICTED.
Units: inches, N. Frame: impingement point I at azimuth 0, I = (r_I, 0, z_I); x radial at I, y tangential, z downstream.
Diesel bisector b: radial tilt th_d (positive inward), tangential lean lam (positive toward +y):
    b = (-sin th_d cos lam, sin lam, cos th_d cos lam).
Jet-plane yaw chi: rotation of the doublet's jet plane about b. chi = 0 is the b40e1d7 radial stacking.
    n0 = unit(x - (x.b) b), t0 = b x n0, n = cos chi n0 + sin chi t0 (sheet normal), f = b x n (fan spread direction).
    inner jet e1 = cos30 b + sin30 n, outer jet e2 = cos30 b - sin30 n; holes H_k = I - L_k e_k on z = 0; max L_k = Lmax d.
GOX: hole G = (rho cos psi, rho sin psi, 0), aimed at C = I + s_b b on the sheet centreline (centred shear by construction).
Unknowns (s_b, rho) solved so the resultant meets the axis at Zf. Derivation: D_injector.md section 20."""
import math
import numpy as np
from scipy.optimize import fsolve

import twofam as T
import twofam_sweep as S
import breakup as B

D_D = T.D_DIESEL
D_OX = 5 / 32
R = 0.625
HALF = math.radians(30)
WEB, GMIN = T.WEB, T.GAP_MIN


def loads(pc):
    ds = S.diesel_state()
    g0, Pox = S.gox_state(D_OX, pc)
    ls = B.sheet_breakup(ds["u"], D_D * 0.0254)["ls"] / 0.0254
    return ds["Pd"], Pox, ls


def unit(v):
    return v / np.linalg.norm(v)


def rot180(v):
    return np.array([-v[0], -v[1], v[2]])


def doublet(r_i, td, lam, chi, lmax):
    td, lam, chi = map(math.radians, (td, lam, chi))
    b = np.array([-math.sin(td) * math.cos(lam), math.sin(lam), math.cos(td) * math.cos(lam)])
    x = np.array([1.0, 0, 0])
    n0 = unit(x - (x @ b) * b)
    t0 = np.cross(b, n0)
    n = math.cos(chi) * n0 + math.sin(chi) * t0
    f = np.cross(b, n)
    e1 = math.cos(HALF) * b + math.sin(HALF) * n
    e2 = math.cos(HALF) * b - math.sin(HALF) * n
    z_i = lmax * D_D * min(e1[2], e2[2])
    I = np.array([r_i, 0.0, z_i])
    H1 = I - (z_i / e1[2]) * e1
    H2 = I - (z_i / e2[2]) * e2
    return dict(b=b, n=n, f=f, e1=e1, e2=e2, I=I, H1=H1, H2=H2, L1=z_i / e1[2], L2=z_i / e2[2], z_i=z_i)


def gox(dd, s_b, rho, psi):
    p = math.radians(psi)
    G = np.array([rho * math.cos(p), rho * math.sin(p), 0.0])
    C = dd["I"] + s_b * dd["b"]
    d = unit(C - G)
    return G, C, d


def resultant(dd, C, d, Pd, Pox):
    M = Pd * dd["b"] + Pox * d
    L = np.cross(C, M)              # both lines of action pass through C (diesel line I->C along b)
    Mh = math.hypot(M[0], M[1])
    Ch = math.hypot(C[0], C[1])
    miss = abs(L[2]) / Mh if Mh > 0 else float("nan")
    inward = (C[0] * M[0] + C[1] * M[1]) < 0
    t = Ch / Mh if Mh > 0 else float("nan")
    z_axis = C[2] + t * M[2]
    return dict(M=M, L=L, Lz=float(L[2]), miss=miss, inward=inward, z_axis=float(z_axis),
                angle=math.degrees(math.atan2(Mh, M[2])), plane_az=math.degrees(math.atan2(-M[1], -M[0])))


def solve(dd, psi, zf, Pd, Pox, guess=(0.226, 0.488)):
    def F(v):
        s_b, rho = v
        G, C, d = gox(dd, s_b, rho, psi)
        M = Pd * dd["b"] + Pox * d
        Ch, Mh = math.hypot(C[0], C[1]), math.hypot(M[0], M[1])
        e1 = (C[0] * M[1] - C[1] * M[0]) / (Ch * Mh)
        e2 = C[2] + Ch / Mh * M[2] - zf
        return [e1, e2]
    sol, info, ier, msg = fsolve(F, guess, full_output=True, xtol=1e-12)
    if ier != 1 or max(abs(x) for x in F(sol)) > 1e-8:
        return None
    return float(sol[0]), float(sol[1])


def ellipse_ext(u, axis, dia):
    """Half-extent along face direction u of the exit ellipse of a hole with travel direction 'axis' (flat face z = 0)."""
    u = unit(np.array([u[0], u[1]]))
    tilt = math.acos(min(1.0, abs(axis[2])))
    h = np.array([axis[0], axis[1]])
    if np.linalg.norm(h) < 1e-12:
        return dia / 2
    e = unit(h)
    c = float(u @ e)
    a, bb = dia / (2 * math.cos(tilt)), dia / 2
    return math.sqrt((a * c) ** 2 + bb * bb * max(0.0, 1 - c * c))


def holes(dd, G, d):
    """Six holes: element 1 (inner diesel, outer diesel, GOX) and element 2 = element 1 rotated 180 deg."""
    h1 = [("D1", dd["H1"], dd["e1"], D_D), ("D2", dd["H2"], dd["e2"], D_D), ("G", G, d, D_OX)]
    h2 = [(k + "'", rot180(p), rot180(a), dia) for k, p, a, dia in h1]
    return h1 + h2


def webs(dd, G, d):
    hs = holes(dd, G, d)
    pair = {}
    for i in range(len(hs)):
        for j in range(i + 1, len(hs)):
            ki, pi, ai, di = hs[i]
            kj, pj, aj, dj = hs[j]
            v = pj[:2] - pi[:2]
            dist = float(np.linalg.norm(v))
            pair[ki + "-" + kj] = dist - ellipse_ext(v, ai, di) - ellipse_ext(v, aj, dj)
    wall = {}
    for k, p, a, dia in hs[:3]:
        rr = float(np.linalg.norm(p[:2]))
        wall[k + "-wall"] = R - rr - ellipse_ext(p[:2], a, dia)
    return pair, wall


def seg_dist(p1, q1, p2, q2):
    d1, d2, r = q1 - p1, q2 - p2, p1 - p2
    a, e, f = d1 @ d1, d2 @ d2, d2 @ r
    c, b = d1 @ r, d1 @ d2
    den = a * e - b * b
    s = 0.0 if den < 1e-15 else min(1.0, max(0.0, (b * f - c * e) / den))
    t = (b * s + f) / e
    if t < 0:
        t, s = 0.0, min(1.0, max(0.0, -c / a))
    elif t > 1:
        t, s = 1.0, min(1.0, max(0.0, (b - c) / a))
    return float(np.linalg.norm((p1 + d1 * s) - (p2 + d2 * t)))


def jet_clearance(dd, G, C):
    """GOX jet (G to C, radius D_OX/2) to each unmerged diesel jet (hole to I, radius D_D/2), own element and the other element."""
    own = min(seg_dist(G, C, dd["H1"], dd["I"]), seg_dist(G, C, dd["H2"], dd["I"])) - D_OX / 2 - D_D / 2
    I2, H12, H22 = rot180(dd["I"]), rot180(dd["H1"]), rot180(dd["H2"])
    other = min(seg_dist(G, C, H12, I2), seg_dist(G, C, H22, I2)) - D_OX / 2 - D_D / 2
    return own, other


def fan(dd, C, z_axis, phi, n=300):
    """Straight-ray fan spread along f from I (ASSUMED half-angle). Path I -> C -> axis point."""
    I = dd["I"]
    A = np.array([0.0, 0.0, z_axis])
    pts = np.vstack([np.linspace(I, C, n), np.linspace(C, A, n + 1)[1:]])
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    w = seg * math.tan(math.radians(phi))
    f = dd["f"]
    e = np.maximum(np.hypot(pts[:, 0] + w * f[0], pts[:, 1] + w * f[1]), np.hypot(pts[:, 0] - w * f[0], pts[:, 1] - w * f[1]))
    fh = math.hypot(f[0], f[1])
    clear = R - float(e.max())
    cov = 2 * w[-1] * fh / (2 * R)
    # fan-fan gap at the crossing depth: segment C +- w_C f (horizontal) vs its 180 deg image
    k = n - 1
    wc = w[k]
    Ch = C[:2]; fhv = f[:2]
    tt = np.clip(-(Ch @ fhv) / max(fhv @ fhv, 1e-15), -wc, wc)
    gap = 2 * float(np.linalg.norm(Ch + tt * fhv))
    return dict(clear=clear, cov=cov, gap_ff=gap, w_end=float(w[-1]))


def gox_on_sheet(dd, C, d, phi):
    hw = float(np.linalg.norm(C - dd["I"])) * math.tan(math.radians(phi))
    fd = float(dd["f"] @ d)
    half = (D_OX / 2) / math.sqrt(max(1e-12, 1 - fd * fd))
    return min(1.0, hw / half), min(1.0, half / hw), hw


def evaluate(r_i, td, lam, chi, lmax, psi, zf, Pd, Pox, ls, guess=(0.226, 0.488), sol=None):
    dd = doublet(r_i, td, lam, chi, lmax)
    if sol is None:
        sol = solve(dd, psi, zf, Pd, Pox, guess)
    if sol is None:
        return None
    s_b, rho = sol
    G, C, d = gox(dd, s_b, rho, psi)
    res = resultant(dd, C, d, Pd, Pox)
    pair, wall = webs(dd, G, d)
    own, other = jet_clearance(dd, G, C)
    out = dict(r_i=r_i, td=td, lam=lam, chi=chi, lmax=lmax, psi=psi, zf=zf, s_b=s_b, rho=rho, s_over_ls=s_b / ls,
               tox=math.degrees(math.acos(d[2])), beta=math.degrees(math.atan2(-d[1], -d[0])),
               graze=math.degrees(math.asin(min(1.0, abs(float(d @ dd["n"]))))),
               tilt_max=max(math.degrees(math.acos(dd["e1"][2])), math.degrees(math.acos(dd["e2"][2])), math.degrees(math.acos(d[2]))),
               H1=dd["H1"].tolist(), H2=dd["H2"].tolist(), G=G.tolist(), C=C.tolist(), I=dd["I"].tolist(),
               L1_d=dd["L1"] / D_D, L2_d=dd["L2"] / D_D,
               web_min=min(min(pair.values()), min(wall.values())), web_pair_min=min(pair.values()), web_wall_min=min(wall.values()),
               webs={**pair, **wall}, gap=own, gap_other=other, miss=res["miss"], inward=res["inward"], z_axis=res["z_axis"],
               angle=res["angle"], plane_az=res["plane_az"], Lz=res["Lz"], Mz=float(res["M"][2]), offset=0.0)
    for phi in (20, 30, 35, 40):
        fm = fan(dd, C, res["z_axis"], phi)
        on, hit, hw = gox_on_sheet(dd, C, d, phi)
        out.update({"clear%d" % phi: fm["clear"], "cov%d" % phi: fm["cov"], "on%d" % phi: on, "hit%d" % phi: hit, "gapff%d" % phi: fm["gap_ff"]})
    return out


def off_design(row, pc):
    """Same hardware at another Pc: Pd unchanged, Pox changes. Resultant miss distance and swirl number S = sum L_z / (sum M_z R)."""
    Pd, Pox, ls = loads(pc)
    dd = doublet(row["r_i"], row["td"], row["lam"], row["chi"], row["lmax"])
    G, C, d = gox(dd, row["s_b"], row["rho"], row["psi"])
    res = resultant(dd, C, d, Pd, Pox)
    return dict(pc=pc, miss=res["miss"], z_axis=res["z_axis"], Lz=res["Lz"], swirl=2 * res["Lz"] / (2 * float(res["M"][2]) * R), angle=res["angle"])


def feasible(e):
    return (e is not None and e["inward"] and e["s_b"] > 0 and e["s_over_ls"] <= 0.6 and e["miss"] < 1e-6
            and e["web_min"] >= WEB and e["gap"] >= GMIN and e["gap_other"] >= GMIN and e["clear30"] >= WEB)


def solve_sb(dd, s_b, zf, Pd, Pox, guess=(0.488, 0.0)):
    """Given the crossing distance s_b on the sheet centreline, solve the GOX hole (rho, psi) so the resultant meets the axis at zf."""
    def F(v):
        rho, psi = v
        G, C, d = gox(dd, s_b, rho, psi)
        M = Pd * dd["b"] + Pox * d
        Ch, Mh = math.hypot(C[0], C[1]), math.hypot(M[0], M[1])
        return [(C[0] * M[1] - C[1] * M[0]) / (Ch * Mh), C[2] + Ch / Mh * M[2] - zf]
    sol, info, ier, msg = fsolve(F, guess, full_output=True, xtol=1e-12)
    if ier != 1 or max(abs(x) for x in F(sol)) > 1e-8:
        return None
    return float(sol[0]), float(sol[1])


def fan_touch(dd, C, z_axis, phi, n=400):
    """Depth at which element 1's fan first reaches the chamber axis (where it meets element 2's fan, its 180 deg image).
    Horizontal distance of the spread segment P +- w f from the axis; the fans touch where it reaches 0. Base (chi = 0): z_axis."""
    I = dd["I"]
    A = np.array([0.0, 0.0, z_axis])
    pts = np.vstack([np.linspace(I, C, n), np.linspace(C, A, n + 1)[1:]])
    seg = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    w = seg * math.tan(math.radians(phi))
    fh = dd["f"][:2]
    ff = max(fh @ fh, 1e-15)
    for k in range(len(pts)):
        P = pts[k, :2]
        t = np.clip(-(P @ fh) / ff, -w[k], w[k])
        if np.linalg.norm(P + t * fh) < 1e-4:
            return float(pts[k, 2])
    return float(z_axis)
