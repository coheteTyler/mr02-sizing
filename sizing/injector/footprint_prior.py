"""Full GOX footprint on the diesel sheet for the six panels, plus s_b moves. PREDICTED.
Sheet = plane through I spanned by b and f, normal n. Fan half-width at station u along b is u*tan(phi) (ASSUMED straight-ray spread).
GOX = circular cylinder of diameter D_OX along d. Intersection with the sheet plane is an ellipse.
Uniform area sampling of the jet cross-section maps affinely onto the ellipse, so sample fraction = area fraction."""
import json, math
import numpy as np
import gen3d as G
import angled_report as AR

MM = 25.4

def basis_perp(d):
    a = np.array([1.0, 0, 0]) if abs(d[0]) < 0.9 else np.array([0, 1.0, 0])
    u = G.unit(a - (a @ d) * d)
    v = np.cross(d, u)
    return u, v

def footprint(dd, Gp, C, d, phi, n=241):
    nrm = dd["n"]
    dn = float(d @ nrm)
    if abs(dn) < 1e-9:
        return None
    uvec, vvec = basis_perp(d)
    r = G.D_OX / 2
    xs = np.linspace(-r, r, n)
    X, Y = np.meshgrid(xs, xs)
    m = X**2 + Y**2 <= r**2
    Q = Gp + X[m][:, None] * uvec + Y[m][:, None] * vvec
    t = ((dd["I"] - Q) @ nrm) / dn
    P = Q + t[:, None] * d
    rel = P - dd["I"]
    uu = rel @ dd["b"]
    ww = rel @ dd["f"]
    half = np.maximum(uu, 0) * math.tan(math.radians(phi))
    outside = (uu <= 0) | (np.abs(ww) > half)
    # sheet width hit: GOX span in f at the centre station, vs sheet width there. Use ellipse extent in f.
    return dict(outside=float(outside.mean()), u_min=float(uu.min()), u_max=float(uu.max()),
                u_c=float((C - dd["I"]) @ dd["b"]))

def min_phi_full(dd, Gp, C, d, lo=1.0, hi=80.0):
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if footprint(dd, Gp, C, d, mid)["outside"] <= 1e-4:
            hi = mid
        else:
            lo = mid
    return hi

def panel_geom(name):
    Pd, Pox, ls = G.loads(5e5)
    if name == "b, GOX-only 10":
        row = [x for x in json.load(open("offset_fixed_L4_A.json")) if abs(x["psi"] - 10) < 1e-9][0]
        dd = G.doublet(row["r_i"], -5, 0, 0, 4.0)
        # GOX hole at azimuth? offset model: need hole position. Use stored C and psi.
        return dd, row, ls
    spec = AR.SPECS[name]
    e = AR.full(spec)
    dd = G.doublet(e["r_i"], e["td"], e["lam"], e["chi"], e["lmax"])
    Gp, C, d = G.gox(dd, e["s_b"], e["rho"], e["psi"])
    return dd, dict(e=e, Gp=Gp, C=C, d=d, rho=e["rho"], psi=e["psi"], s_b=e["s_b"]), ls

def main():
    names = ["b40e1d7", "A yaw only (recommended)", "B yaw + 5 deg lean", "C L/d 5", "D max spacing, base screen only"]
    labels = {"b40e1d7": "a", "A yaw only (recommended)": "c", "B yaw + 5 deg lean": "d", "C L/d 5": "e", "D max spacing, base screen only": "f"}
    for name in names:
        dd, pack, ls = panel_geom(name)
        Gp, C, d = pack["Gp"], pack["C"], pack["d"]
        f30 = footprint(dd, Gp, C, d, 30)
        f32 = footprint(dd, Gp, C, d, 32)
        phi = min_phi_full(dd, Gp, C, d)
        e = pack["e"]
        fm = G.fan(dd, C, e["z_axis"], phi)
        print(f"{labels[name]} {name}: s_b={e['s_b']:.4f} in ({e['s_b']*MM:.2f} mm) s/ls={e['s_b']/ls:.3f} "
              f"graze={e['graze']:.1f} outside30={100*f30['outside']:.2f}% outside32={100*f32['outside']:.2f}% "
              f"phi100={phi:.2f} clear_at_phi={fm['clear']*MM:.2f} mm "
              f"u_range {f30['u_min']*MM:.2f}..{f30['u_max']*MM:.2f} mm  hit30={e['hit30']*100:.1f}% "
              f"web={e['web_min']*MM:.2f} gap={e['gap']*MM:.2f}")

if __name__ == "__main__":
    main()
