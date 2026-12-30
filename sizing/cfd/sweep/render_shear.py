"""Render GOX-shear views of an MR-02 sweep case with ParaView (pvbatch).

  pvbatch render_shear.py --case CASE_DIR --out FRAMES_DIR [--label TEXT] [--stride N] [--only t_ms,...]

Writes two image sequences:
  shear_XXXX.png  : slice on the plane y = 0, which contains the GOX jet axis for
                    both baseline panel c and Geometry D. Background coloured by
                    strain-rate magnitude |S| = sqrt(2 S:S) (1/s), velocity glyphs,
                    GOX tracer contours Y_gox = 0.1 / 0.5 / 0.9, liquid surface
                    trace alpha.diesel = 0.5, GOX hole axis drawn as a dashed line.
  ishear_XXXX.png : 3D view, diesel surface alpha.diesel = 0.5 coloured by the
                    gas-side interfacial shear stress tauShearIf (Pa) computed by
                    shear.py, with the GOX tracer Y_gox = 0.5 isosurface in cyan.

Derived fields are computed here in ParaView from U:
  |S| from the gradient-of-U tensor. tauShearIf must already exist (shear.py writes it).
If pvbatch segfaults, rerun with PYTHONNOUSERSITE=1.
All CFD results are PREDICTED.
"""
import argparse
import json
import math
import os

from paraview.simple import *

R_WALL_MM = 16.2305  # NPS 1-1/4 Sch 80S, ID 1.278 in (32.461 mm)

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--case", required=True)
ap.add_argument("--out", default=None)
ap.add_argument("--stride", type=int, default=1)
ap.add_argument("--only", default="")
ap.add_argument("--label", default="MR-02 cold-flow VOF + GOX tracer, PREDICTED")
ap.add_argument("--smax", type=float, default=2.0e5, help="strain-rate colour max (1/s)")
ap.add_argument("--taumax", type=float, default=None, help="interface shear colour max (Pa); default auto from last time")
ap.add_argument("--glyph-mm", type=float, default=0.8, help="glyph spacing on the slice, mm")
args = ap.parse_args()
if args.out is None:
    args.out = os.path.join(args.case, "frames_shear")
os.makedirs(args.out, exist_ok=True)

meta = {}
mp = os.path.join(args.case, "case_meta.json")
if os.path.exists(mp):
    meta = json.load(open(mp))
geo = meta.get("geometry", "geometry_D")
rows = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                    "wall_fix" if geo == "geometry_D" else os.path.join("..", "injector"),
                    "panel_c_wall_fix_rows.json" if geo == "geometry_D" else "angled_rows.json")
panel = "D_narrow_inward" if geo == "geometry_D" else "c"
gox_G, gox_d = [0.0103, 0.0, 0.0], [-0.4228, 0.0, 0.9062]
try:
    import sys
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "injector"))
    from cfd.geometries.mr02_vof import load_angled_panel
    gg = load_angled_panel(panel, rows)
    gox_G = [float(v) for v in gg["G"]]
    gox_d = [float(v) for v in gg["d_ox"]]
except Exception as e:  # geometry only used to draw the axis line
    print(f"[warn] GOX axis from geometry rows unavailable ({e}); using defaults", flush=True)

BG = [0.07, 0.08, 0.11]
FG = [0.93, 0.94, 0.96]


def solid(disp, rgb, opacity=1.0):
    disp.SetScalarColoring(None, 0)
    disp.AmbientColor = rgb
    disp.DiffuseColor = rgb
    disp.Opacity = opacity


def text(view, s, x, y, size=18, color=FG, bold=0):
    t = Text()
    t.Text = s
    d = Show(t, view)
    d.WindowLocation = "Any Location"
    d.Position = [x, y]
    d.FontSize = size
    d.Color = color
    d.Bold = bold
    d.Shadow = 1
    return t


foam = os.path.join(args.case, "case.foam")
open(foam, "a").close()
reader = OpenFOAMReader(FileName=foam)
decomposed = not any(d[0].isdigit() and d != "0" for d in os.listdir(args.case) if os.path.isdir(os.path.join(args.case, d)))
reader.CaseType = "Decomposed Case" if decomposed else "Reconstructed Case"
reader.UpdatePipelineInformation()
reader.MeshRegions = ["internalMesh", "patch/injectorFace", "patch/gox"]
arrays = ["alpha.diesel", "U"]
have_y = os.path.exists(os.path.join(args.case, "0", "Y_gox"))
if have_y:
    arrays.append("Y_gox")
reader.CellArrays = arrays + ["tauShearIf", "strainRateMag", "vorticityMag"]
reader.UpdatePipelineInformation()
times = list(reader.TimestepValues)
scene = GetAnimationScene()
scene.UpdateAnimationUsingDataTimeSteps()

internal = ExtractBlock(Input=reader)
internal.Selectors = ["/Root/internalMesh"]
c2p = CellDatatoPointData(Input=internal)
c2p.ProcessAllArrays = 1
grad = c2p



strn = c2p
pass
umag = Calculator(Input=strn)
umag.ResultArrayName = "Umag"
umag.Function = "mag(U)"
scaled = Transform(Input=umag)
scaled.Transform = "Transform"
scaled.Transform.Scale = [1000.0, 1000.0, 1000.0]

sl = Slice(Input=scaled)
sl.SliceType = "Plane"
sl.SliceType.Origin = [0.0, 0.0, 0.0]
sl.SliceType.Normal = [0.0, 1.0, 0.0]

liq_trace = Contour(Input=sl)
liq_trace.ContourBy = ["POINTS", "alpha.diesel"]
liq_trace.Isosurfaces = [0.5]
ycont = None
if have_y:
    ycont = Contour(Input=sl)
    ycont.ContourBy = ["POINTS", "Y_gox"]
    ycont.Isosurfaces = [0.1, 0.5, 0.9]
    yiso = Contour(Input=scaled)
    yiso.ContourBy = ["POINTS", "Y_gox"]
    yiso.Isosurfaces = [0.5]

glyphs = Glyph(Input=sl, GlyphType="Arrow")
glyphs.OrientationArray = ["POINTS", "U"]
glyphs.ScaleArray = ["POINTS", "Umag"]
glyphs.ScaleFactor = 0.012  # mm per (m/s); 180 m/s -> 2.2 mm
glyphs.GlyphMode = "Uniform Spatial Distribution (Bounds Based)"
glyphs.MaximumNumberOfSamplePoints = 900
glyphs.GlyphType.TipResolution = 8
glyphs.GlyphType.ShaftResolution = 8

iso_liq = Contour(Input=scaled)
iso_liq.ContourBy = ["POINTS", "alpha.diesel"]
iso_liq.Isosurfaces = [0.5]


def patch(name):
    e = ExtractBlock(Input=reader)
    e.Selectors = [f"/Root/boundary/{name}"]
    tr = Transform(Input=e)
    tr.Transform = "Transform"
    tr.Transform.Scale = [1000.0, 1000.0, 1000.0]
    return tr


face = patch("injectorFace")

# GOX axis line on the slice plane
axis = Line()
L = 0.016
axis.Point1 = [gox_G[0] * 1e3, 0.0, gox_G[2] * 1e3]
axis.Point2 = [(gox_G[0] + L * gox_d[0]) * 1e3, 0.0, (gox_G[2] + L * gox_d[2]) * 1e3]

W, H = 1920, 1080
layout = CreateLayout("shear")
layout.SplitHorizontal(0, 0.5)
vs = CreateRenderView()
layout.AssignView(1, vs)
vi = CreateRenderView()
layout.AssignView(2, vi)
for v in (vs, vi):
    v.ViewSize = [960, 1080]
    v.UseColorPaletteForBackground = 0
    v.Background = BG
    v.BackgroundColorMode = "Single Color"
layout.SeparatorWidth = 2
layout.SeparatorColor = [0.3, 0.3, 0.35]

# ---- left: slice
d = Show(sl, vs)
d.Representation = "Surface"
ColorBy(d, ("POINTS", "strainRateMag"))
slut = GetColorTransferFunction("strainRateMag")
slut.ApplyPreset("Inferno (matplotlib)", True)
slut.AutomaticRescaleRangeMode = "Never"
slut.RescaleTransferFunction(0.0, args.smax)
d.SetScalarBarVisibility(vs, True)
d = Show(glyphs, vs)
ColorBy(d, None)
solid(d, [0.85, 0.9, 1.0], 0.9)
d = Show(liq_trace, vs)
solid(d, [1.0, 1.0, 1.0], 1.0)
d.LineWidth = 3.0
if ycont is not None:
    d = Show(ycont, vs)
    solid(d, [0.1, 1.0, 0.95], 1.0)
    d.LineWidth = 2.0
d = Show(axis, vs)
solid(d, [0.4, 1.0, 0.4], 0.9)
d.LineWidth = 1.5
d = Show(face, vs)
solid(d, [0.42, 0.44, 0.48], 1.0)

bar = GetScalarBar(slut, vs)
bar.Title = "|S| (1/s)"
bar.ComponentTitle = ""
bar.TitleColor = FG
bar.LabelColor = FG
bar.WindowLocation = "Any Location"
bar.Position = [0.80, 0.10]
bar.ScalarBarLength = 0.34

# slice camera: look along -y at the y=0 plane, +z up
vs.CameraParallelProjection = 1
vs.CameraPosition = [2.0, 60.0, 8.0]
vs.CameraFocalPoint = [2.0, 0.0, 8.0]
vs.CameraViewUp = [0.0, 0.0, 1.0]
vs.CameraParallelScale = 12.5
vs.OrientationAxesVisibility = 1
vs.OrientationAxesLabelColor = FG

# ---- right: interface shear
d = Show(iso_liq, vi)
d.Representation = "Surface"
ColorBy(d, ("POINTS", "tauShearIf"))
tlut = GetColorTransferFunction("tauShearIf")
tlut.ApplyPreset("Plasma (matplotlib)", True)
tlut.AutomaticRescaleRangeMode = "Never"
if ycont is not None:
    d2 = Show(yiso, vi)
    solid(d2, [0.1, 0.95, 0.95], 0.22)
d = Show(face, vi)
solid(d, [0.42, 0.44, 0.48], 0.25)
vi.CameraPosition = [38.0, -46.0, 30.0]
vi.CameraFocalPoint = [1.0, 0.5, 7.0]
vi.CameraViewUp = [0.0, 0.0, 1.0]
vi.CameraParallelProjection = 1
vi.CameraParallelScale = 15.0
vi.OrientationAxesVisibility = 1
vi.OrientationAxesLabelColor = FG

text(vs, args.label, 0.03, 0.945, 18, FG, 1)
text(vs, "Slice y = 0 through the GOX jet axis, coloured by strain rate |S|", 0.03, 0.905, 15)
text(vs, "Arrows: velocity (length ~ |U|).  White: liquid surface alpha = 0.5", 0.03, 0.875, 15)
text(vs, "Cyan lines: GOX tracer Y_gox = 0.1, 0.5, 0.9.  Green: GOX hole axis", 0.03, 0.845, 15)
ts = text(vs, "", 0.03, 0.05, 26, [1.0, 0.85, 0.3], 1)
text(vi, "Diesel surface alpha = 0.5 coloured by gas-side", 0.03, 0.945, 17, FG, 1)
text(vi, "interfacial shear stress tau = |2 mu_gas S n - normal part|", 0.03, 0.912, 15)
text(vi, "Cyan translucent: GOX tracer Y_gox = 0.5", 0.03, 0.880, 15)
text(vi, "tau = 0 away from the interface (not coloured data)", 0.03, 0.848, 15)
ti = text(vi, "", 0.03, 0.05, 26, [1.0, 0.85, 0.3], 1)

if args.only:
    want = [float(x) for x in args.only.split(",")]
    idx = [min(range(len(times)), key=lambda i: abs(times[i] * 1e3 - w)) for w in want]
else:
    idx = list(range(0, len(times), max(1, args.stride)))

# colour range for tau from the last requested time if not given
if args.taumax is None:
    iso_liq.UpdatePipeline(times[idx[-1]])
    from paraview import servermanager as sm
    data = sm.Fetch(iso_liq)
    tmax = 0.0
    blocks = []
    if data.IsA("vtkMultiBlockDataSet"):
        it = data.NewIterator()
        it.InitTraversal()
        while not it.IsDoneWithTraversal():
            blocks.append(it.GetCurrentDataObject())
            it.GoToNextItem()
    else:
        blocks.append(data)
    for b in blocks:
        if b is None:
            continue
        arr = b.GetPointData().GetArray("tauShearIf")
        if arr is not None and arr.GetNumberOfTuples():
            tmax = max(tmax, arr.GetRange()[1])
    args.taumax = tmax if tmax > 0 else 1.0
tlut.RescaleTransferFunction(0.0, args.taumax)
d = GetDisplayProperties(iso_liq, vi)
d.SetScalarBarVisibility(vi, True)
tbar = GetScalarBar(tlut, vi)
tbar.Title = "tau_interface (Pa)"
tbar.ComponentTitle = ""
tbar.TitleColor = FG
tbar.LabelColor = FG
tbar.WindowLocation = "Any Location"
tbar.Position = [0.80, 0.10]
tbar.ScalarBarLength = 0.34

for k, i in enumerate(idx):
    t = times[i]
    scene.AnimationTime = t
    reader.UpdatePipeline(t)
    ts.Text = f"t = {t * 1e3:.2f} ms"
    ti.Text = f"t = {t * 1e3:.2f} ms"
    Render(vs)
    Render(vi)
    SaveScreenshot(os.path.join(args.out, f"shear_{k:04d}.png"), vs, ImageResolution=[960, 1080])
    SaveScreenshot(os.path.join(args.out, f"ishear_{k:04d}.png"), vi, ImageResolution=[960, 1080])
    print(f"[shear frame] {k} t={t * 1e3:.3f} ms", flush=True)
print(f"tau colour max {args.taumax} Pa; strain colour max {args.smax} 1/s", flush=True)
