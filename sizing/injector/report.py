"""Build the MR-02 injector option tables. Output: options_tables.md. All values PREDICTED."""
from __future__ import annotations
import math
import drills as dr
import orifice as o
import options as op
import coax as cx

IN = dr.IN
PSI = 6894.757

def bpsi(p):  # bar abs/diff with psi
    return f"{p/1e5:.2f} ({p/PSI:.0f})"

def dlab(d_in):
    f, alt = dr.nearest_fraction(d_in), None
    s = f"{dr.frac_label(f['label'].split()[0]).replace(' in','')} in ({f['d_in']*25.4:.3f} mm)"
    return s

def drill_str(d_m):
    d_in = d_m / IN
    f, alt = dr.pick(d_in)
    s = f"{f['label']} ({f['d_in']*25.4:.3f} mm)"
    if alt:
        s += f"; nearest number/letter {alt['label']} ({alt['d_in']*25.4:.3f} mm, area {alt['area_err']*100:+.1f} %)"
    return s

def frac64(x_m):
    return f"{x_m/IN:.3f} in ({x_m*1e3:.2f} mm)"

L = []
def w(s=""): L.append(s)

CD_L = 0.75
CD_G = 0.75

def diesel_block(d_in, n, cd=CD_L):
    return op.diesel_side(d_in * IN, n, cd)

def gox_block(d_in, n, pc, cd=CD_G):
    return op.gox_side(d_in * IN, n, cd, pc)

# ------------------------------------------------------------------ header
w("# MR-02 injector options: computed tables")
w()
w("All values PREDICTED. Point: 0.40 kg/s, O/F 0.282 (diesel %.4f kg/s, GOX %.4f kg/s), 1.25 in ID chamber, diesel density 846.9 kg/m3, GOX 293.15 K (ASSUMED), Cd 0.75 unless stated. Pressures in bar with psi in parentheses." % (op.MDOT_F, op.MDOT_O))
w(f"GOX critical pressure ratio Pc/P0 = {o.critical_ratio():.4f}; a GOX hole is choked when P0 > {1/o.critical_ratio():.3f} Pc.")
w()

# ------------------------------------------------------------------ Option 0
w("## Option 0: current layout, 3 diesel like-doublets (6 x 1/16 in) + 6 x 3/16 in GOX")
w()
w("| Pc bar | diesel dP | diesel feed (Pc+dP) | diesel dP/Pc | diesel u m/s | GOX dP | GOX P0 abs | GOX dP/Pc | GOX choked | GOX M exit | GOX u m/s | J = (rho u^2)g/(rho u^2)d |")
w("|---|---|---|---|---|---|---|---|---|---|---|---|")
for pc in op.PCS:
    d = diesel_block(1/16, 6)
    g = gox_block(3/16, 6, pc)
    w(f"| {pc/1e5:.0f} | {bpsi(d['dP'])} | {bpsi(pc+d['dP'])} | {d['dP']/pc:.2f} | {d['u']:.1f} | {bpsi(g['dP'])} | {bpsi(g['P0'])} | {g['dP']/pc:.2f} | {'yes' if g['choked'] else 'no'} | {g['M']:.2f} | {g['u']:.0f} | {g['momentum_flux']/d['mf']:.3f} |")
w()
w("Diesel Cd sensitivity (6 x 1/16 in):")
w()
w("| Cd | diesel dP | u m/s | dP/Pc at 5 bar |")
w("|---|---|---|---|")
for cd in (0.75, 0.60, 0.45):
    d = diesel_block(1/16, 6, cd)
    w(f"| {cd} | {bpsi(d['dP'])} | {d['u']:.1f} | {d['dP']/5e5:.2f} |")
w()
w("GOX Cd sensitivity at Pc 5 bar:")
w()
w("| Cd | GOX dP | GOX P0 | choked | J |")
w("|---|---|---|---|---|")
dd = diesel_block(1/16, 6)
for cd in (0.75, 0.60, 0.45):
    g = gox_block(3/16, 6, 5e5, cd)
    w(f"| {cd} | {bpsi(g['dP'])} | {bpsi(g['P0'])} | {'yes' if g['choked'] else 'no'} | {g['momentum_flux']/dd['mf']:.3f} |")
w()

# ------------------------------------------------------------------ Option 1
w("## Option 1: same diesel, GOX holes resized")
w()
w("Ideal diameters for target J (exit-plane momentum flux), Cd 0.75, then nearest drills and the J actually obtained with the drill.")
w()
w("| GOX holes | target J | Pc | ideal d | nearest 1/64 drill (area err) | alt drill | drill used | J with drill | GOX P0 abs | GOX dP | choked | GOX u exit m/s | GOX M |")
w("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
opt1 = {}
for n in (6, 3):
    for J in (0.5, 0.8):
        for pc in op.PCS:
            di = op.ideal_d_for_J(J, dd['dP'], pc, n, CD_G)
            f, alt = dr.pick(di / IN)
            # choose drill: fraction if within 5% area else number/letter
            use = alt if alt else f
            g = gox_block(use['d_in'], n, pc)
            opt1[(n, J, pc)] = (di, f, alt, use, g)
            w(f"| {n} | {J} | {pc/1e5:.0f} | {di/IN:.4f} in ({di*1e3:.3f} mm) | {f['label']} ({f['d_in']*25.4:.3f} mm, {f['area_err']*100:+.1f} %) | {(alt['label'] + ' (' + format(alt['d_in']*25.4, '.3f') + ' mm)') if alt else '-'} | {use['label']} | {g['momentum_flux']/dd['mf']:.3f} | {bpsi(g['P0'])} | {bpsi(g['dP'])} | {'yes' if g['choked'] else 'no'} | {g['u']:.0f} | {g['M']:.2f} |")
w()
w("Fixed candidate GOX drills, all Pc:")
w()
w("| GOX holes x drill | Pc | GOX P0 abs | dP | dP/Pc | choked | u exit | M | J (exit flux) | J incl. pressure thrust |")
w("|---|---|---|---|---|---|---|---|---|---|")
for n, d_in, lab in ((6, 1/8, "1/8"), (6, 7/64, "7/64"), (6, 9/64, "9/64"), (3, 9/64, "9/64"), (3, 5/32, "5/32"), (6, 3/32, "3/32"), (6, 0.0995, "#39"), (3, 3/16, "3/16")):
    for pc in op.PCS:
        g = gox_block(d_in, n, pc)
        w(f"| {n} x {lab} in ({d_in*25.4:.3f} mm) | {pc/1e5:.0f} | {bpsi(g['P0'])} | {bpsi(g['dP'])} | {g['dP']/pc:.2f} | {'yes' if g['choked'] else 'no'} | {g['u']:.0f} | {g['M']:.2f} | {g['momentum_flux']/dd['mf']:.3f} | {g['mf_thrust']/dd['mf']:.3f} |")
w()
w("GOX Cd sensitivity, 6 x 1/8 in, Pc 5 bar:")
w()
w("| Cd | P0 abs | choked | J |")
w("|---|---|---|---|")
for cd in (0.75, 0.60, 0.45):
    g = gox_block(1/8, 6, 5e5, cd)
    w(f"| {cd} | {bpsi(g['P0'])} | {'yes' if g['choked'] else 'no'} | {g['momentum_flux']/dd['mf']:.3f} |")
w()
# decoupling
w("O/F sensitivity to Pc at fixed feed pressures (feed pressures set at Pc 5 bar design flow):")
w()
w("| GOX | GOX P0 abs | diesel feed abs | Pc 4 bar: mdot ox / fuel / O/F | Pc 6 bar: mdot ox / fuel / O/F |")
w("|---|---|---|---|---|")
for lab, d_in, n in (("6 x 3/16 (current)", 3/16, 6), ("6 x 1/8 (choked)", 1/8, 6)):
    g5 = gox_block(d_in, n, 5e5)
    dpf = dd['dP']
    Pf = 5e5 + dpf
    row = [lab, bpsi(g5['P0']), bpsi(Pf)]
    for pc in (4e5, 6e5):
        mo = o.gas_flow_at(g5['P0'], pc, CD_G, o.hole_area(d_in * IN, n))
        mfuel = CD_L * o.hole_area(1/16 * IN, 6) * math.sqrt(2 * op.RHO_D * (Pf - pc))
        row.append(f"{mo:.4f} / {mfuel:.4f} / {mo/mfuel:.3f}")
    w("| " + " | ".join(row) + " |")
w()

# ------------------------------------------------------------------ Option 2
w("## Option 2: diesel holes re-picked for dP/Pc 0.15-0.25 (SP-8089: like-impinging elements typically need dP/Pc 15-25 %)")
w()
kp = op.kprop_diesel()
w(f"Drop size: NASA SP-8089 eq. (4), like-impinging doublet, 60 deg included angle: D = 1.6e5 Vj^-1 (Pc/Pj)^-0.10 dj^0.57 Kprop, Vj ft/s, dj in, D microns mass median. Pc/Pj = 1 assumed (flat profile). Kprop diesel = {kp:.3f} (eq. 3; mu from 2.8 mm2/s at 40 C, sigma 27.9 dyn/cm). Validity range of eq. (4) is not stated in SP-8089; treat as indicative.")
w()
w("| holes | drill | Cd | diesel dP | dP/Pc 4 / 5 / 6 bar | u m/s | We_liquid | SP-8089 D micron | feed abs at Pc 5 |")
w("|---|---|---|---|---|---|---|---|---|")
cands = [(6, 1/16), (6, 3/32), (6, 7/64), (6, 1/8), (6, 9/64), (12, 1/16), (12, 5/64), (12, 3/32), (18, 1/16), (18, 5/64), (24, 1/16)]
for n, d_in in cands:
    for cd in (0.75, 0.45):
        d = diesel_block(d_in, n, cd)
        D = op.sp8089_like_doublet_D(d['u'], d_in * IN, 1.0, kp)
        we = op.weber_liquid(d['u'], d_in * IN)
        w(f"| {n} | {d_in:.4f} in ({d_in*25.4:.3f} mm){' **sub-0.5 mm**' if d_in*25.4 < 0.5 else ''} | {cd} | {bpsi(d['dP'])} | {d['dP']/4e5:.2f} / {d['dP']/5e5:.2f} / {d['dP']/6e5:.2f} | {d['u']:.1f} | {we:.0f} | {D:.0f} | {bpsi(5e5 + d['dP'])} |")
w()

# ------------------------------------------------------------------ Option 3
w("## Option 3: coaxial shear elements")
w()
w("Post wall 1/32 in (0.794 mm) ASSUMED for both variants. Literature: SP-8089 says the relative (differential) velocity between annulus gas and centre liquid is of critical importance for gas/liquid concentric tubes, and recess = 1 post diameter maximises mixing; no numeric velocity-ratio or momentum-flux-ratio range was verified from a primary source, so J = 1, 3, 5 are shown as a sweep, not a cited target.")
w()
w("### 3a. Liquid-centred: diesel post + GOX annulus, Pc 5 bar")
w()
w("| elements | post ID drill | post OD (ID + 2/32 in) | diesel dP | diesel u | target J | annulus OD ideal | gap ideal | nearest 1/64 outer drill | gap with drill | GOX P0 abs | choked | gas u | u_g/u_l | J with drill |")
w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
wall = 1/32 * IN
for n, posts in ((1, (1/8, 5/32, 3/16)), (3, (1/16, 3/32, 1/8)), (7, (1/16, 5/64, 3/32))):
    for p in posts:
        din = p * IN
        Ld = op.diesel_side(din, n, CD_L)
        for J in (1, 3, 5):
            do = cx.outer_for_J(J, din, wall, n, CD_G, 5e5, Ld['dP'])
            if do is None:
                continue
            d_in_ann = din + 2 * wall
            f, alt = dr.pick(do / IN)
            use = alt if alt else f
            if use['d_in'] * IN <= d_in_ann:
                w(f"| {n} | {p:.4f} in ({p*25.4:.3f}) | - | {bpsi(Ld['dP'])} | {Ld['u']:.1f} | {J} | {do/IN:.4f} in ({do*1e3:.3f} mm) | {frac64(cx.gap(do, d_in_ann))} | {use['label']}: drill not larger than post OD, no annulus | | | | | | |")
                continue
            g = cx.gas_annulus(use['d_in'] * IN, d_in_ann, n, CD_G, 5e5)
            w(f"| {n} | {p:.4f} in ({p*25.4:.3f}) | {(din+2*wall)/IN:.4f} in ({(din+2*wall)*1e3:.3f} mm) | {bpsi(Ld['dP'])} | {Ld['u']:.1f} | {J} | {do/IN:.4f} in ({do*1e3:.3f} mm) | {frac64(cx.gap(do, d_in_ann))}{' **sub-0.5 mm**' if cx.gap(do, d_in_ann) < 0.5e-3 else ''} | {use['label']} ({use['d_in']*25.4:.3f} mm) | {frac64(cx.gap(use['d_in']*IN, d_in_ann))}{' **sub-0.5 mm**' if cx.gap(use['d_in']*IN, d_in_ann) < 0.5e-3 else ''} | {bpsi(g['P0'])} | {'yes' if g['choked'] else 'no'} | {g['u']:.0f} | {g['u']/Ld['u']:.1f} | {g['momentum_flux']/Ld['mf']:.2f} |")
w()
w("### 3b. Gas-centred: GOX centre hole + diesel annulus, Pc 5 bar")
w()
w("| elements | GOX centre drill | GOX P0 abs | choked | gas u | diesel annulus dP | diesel u | annulus gap (ideal outer) | outer ideal | J = (rho u^2)g/(rho u^2)l |")
w("|---|---|---|---|---|---|---|---|---|---|")
for n in (1, 3, 7):
    for gd in (1/16, 3/32, 1/8, 5/32, 3/16):
        dg = gd * IN
        g = op.gox_side(dg, n, CD_G, 5e5)
        din = dg + 2 * wall
        for dpt in (1e5, 5e5):
            A_tot = op.MDOT_F / (CD_L * math.sqrt(2 * op.RHO_D * dpt))
            do = math.sqrt(din ** 2 + 4 * (A_tot / n) / math.pi)
            gp = cx.gap(do, din)
            ul = math.sqrt(2 * dpt / op.RHO_D)
            w(f"| {n} | {gd:.4f} in ({gd*25.4:.3f}) | {bpsi(g['P0'])} | {'yes' if g['choked'] else 'no'} | {g['u']:.0f} | {bpsi(dpt)} | {ul:.1f} | {frac64(gp)}{' **sub-0.5 mm**' if gp < 0.5e-3 else ''} | {do/IN:.4f} in ({do*1e3:.3f} mm) | {g['momentum_flux']/(2*dpt):.2f} |")
w()
w("### Fit in the 1.25 in bore (geometric pitch check, element envelope = annulus OD + 1/32 in outer lip ASSUMED)")
w()
w("See D_injector.md section 7 for the count rule.")
w()

open(__file__.replace("report.py", "options_tables.md"), "w").write("\n".join(L) + "\n")
print("wrote options_tables.md", len(L), "lines")
