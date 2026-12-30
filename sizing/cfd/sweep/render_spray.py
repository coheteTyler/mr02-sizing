"""Render MR-02 cold-flow VOF spray frames with ParaView (pvbatch), then optionally MP4.

Portable: all paths come from CLI arguments; nothing is tied to one machine.
Works with pvbatch on Linux, WSL, or Windows.

  pvbatch render_spray.py --case CASE_DIR --out FRAMES_DIR [--label TEXT]
                          [--stride N] [--only t_ms,...] [--decomposed]

If pvbatch fails at startup or render with a segfault, a user-site VTK can be
shadowing ParaView's own libraries: rerun with PYTHONNOUSERSITE=1 (Linux/WSL) or
by removing the user site-packages from PYTHONPATH.

Left panel : 3D view. alpha.diesel = 0.5 isosurface (liquid) coloured by |U|,
             alpha.diesel = 0.05 isosurface (spray envelope) translucent,
             chamber wall R = 16.23 mm drawn as translucent cylinder + cage,
             injector face with diesel and GOX inlet patches.
Right panel: view down the chamber axis (+z toward the injector face) with the
             same surfaces, wall circle, and a live clearance readout.
All CFD results are PREDICTED.
"""
import argparse
import json
import math
import os

from paraview.simple import *
from paraview import servermanager as sm
import vtk

R_WALL_MM = 16.2305  # NPS 1-1/4 Sch 80S, ID 1.278 in (32.461 mm)
Z_MAX_MM = 19.8
HERE = os.path.dirname(os.path.abspath(__file__))

ap = argparse.ArgumentParser(description="Render MR-02 spray frames (PREDICTED).")
ap.add_argument("--case", required=True, help="OpenFOAM case directory (reconstructed, or decomposed with --decomposed)")
ap.add_argument("--out", default=None, help="frames directory (default: <case>/frames)")
ap.add_argument("--stride", type=int, default=1)
ap.add_argument("--only", default="", help="comma list of times in ms; writes still_<t>ms.png")
ap.add_argument("--label", default="MR-02 cold-flow VOF, PREDICTED")
ap.add_argument("--umax", type=float, default=25.0)
ap.add_argument("--decomposed", action="store_true", help="read processor* directories instead of reconstructed times")
ap.add_argument("--zmax-mm", type=float, default=Z_MAX_MM, help="domain height used for the wall cylinder")
args = ap.parse_args()
Z_MAX_MM = args.zmax_mm
if args.out is None:
    args.out = os.path.join(args.case, "frames")
os.makedirs(args.out, exist_ok=True)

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
    return t, d


def _poly(points, lines):
    pd = vtk.vtkPolyData()
    pd.SetPoints(points)
    pd.SetLines(lines)
    src = TrivialProducer()
    src.GetClientSideObject().SetOutput(pd)
    return src


def circle(radius, z, n=240):
    pts = vtk.vtkPoints()
    lines = vtk.vtkCellArray()
    lines.InsertNextCell(n + 1)
    for i in range(n + 1):
        a = 2 * math.pi * i / n
        lines.InsertCellPoint(pts.InsertNextPoint(radius * math.cos(a), radius * math.sin(a), z))
    return _poly(pts, lines)


def wall_cage(z0=0.0, z1=None, n_vert=24):
    z1 = Z_MAX_MM if z1 is None else z1
    pts = vtk.vtkPoints()
    lines = vtk.vtkCellArray()
    n = 240
    for z in (z0, z1):
        lines.InsertNextCell(n + 1)
        for i in range(n + 1):
            a = 2 * math.pi * i / n
            lines.InsertCellPoint(pts.InsertNextPoint(R_WALL_MM * math.cos(a), R_WALL_MM * math.sin(a), z))
    for k in range(n_vert):
        a = 2 * math.pi * k / n_vert
        x, y = R_WALL_MM * math.cos(a), R_WALL_MM * math.sin(a)
        lines.InsertNextCell(2)
        lines.InsertCellPoint(pts.InsertNextPoint(x, y, z0))
        lines.InsertCellPoint(pts.InsertNextPoint(x, y, z1))
    return _poly(pts, lines)


def line_segment(p0, p1):
    pts = vtk.vtkPoints()
    pts.InsertNextPoint(*p0)
    pts.InsertNextPoint(*p1)
    lines = vtk.vtkCellArray()
    lines.InsertNextCell(2)
    lines.InsertCellPoint(0)
    lines.InsertCellPoint(1)
    return _poly(pts, lines)


def scale_case(src):
    tr = Transform(Input=src)
    tr.Transform = "Transform"
    tr.Transform.Scale = [1000.0, 1000.0, 1000.0]
    return tr


# ---------------- data ----------------
foam = os.path.join(args.case, "case.foam")
open(foam, "a").close()
reader = OpenFOAMReader(FileName=foam)
decomposed = args.decomposed or not any(
    d[0].isdigit() and d != "0" for d in os.listdir(args.case) if os.path.isdir(os.path.join(args.case, d))
)
reader.CaseType = "Decomposed Case" if decomposed else "Reconstructed Case"
reader.UpdatePipelineInformation()
reader.MeshRegions = ["internalMesh", "patch/injectorFace", "patch/diesel1", "patch/diesel2", "patch/gox"]
reader.CellArrays = ["alpha.diesel", "U", "p_rgh"]
have_y = "Y_gox" in list(reader.CellArrays.Available) if hasattr(reader.CellArrays, "Available") else True
if have_y:
    reader.CellArrays = ["alpha.diesel", "U", "p_rgh", "Y_gox"]
reader.UpdatePipelineInformation()
times = list(reader.TimestepValues)
if not times:
    raise SystemExit(f"no time steps found in {args.case}")
scene = GetAnimationScene()
scene.UpdateAnimationUsingDataTimeSteps()

internal = ExtractBlock(Input=reader)
internal.Selectors = ["/Root/internalMesh"]
c2p = CellDatatoPointData(Input=internal)
c2p.ProcessAllArrays = 1
# Compute |U| before the m -> mm transform: ParaView's Transform also scales vectors by 1000.
calc0 = Calculator(Input=c2p)
calc0.ResultArrayName = "Umag"
calc0.Function = "mag(U)"
calc = scale_case(calc0)
iso_liq = Contour(Input=calc)
iso_liq.ContourBy = ["POINTS", "alpha.diesel"]
iso_liq.Isosurfaces = [0.5]
iso_env = Contour(Input=calc)
iso_env.ContourBy = ["POINTS", "alpha.diesel"]
iso_env.Isosurfaces = [0.05]
iso_gox = None
if have_y:
    iso_gox = Contour(Input=calc)
    iso_gox.ContourBy = ["POINTS", "Y_gox"]
    iso_gox.Isosurfaces = [0.5]


def patch(name):
    e = ExtractBlock(Input=reader)
    e.Selectors = [f"/Root/boundary/{name}"]
    return scale_case(e)


face = patch("injectorFace")
inlets = {n: patch(n) for n in ("diesel1", "diesel2", "gox")}

cyl = Cylinder()
cyl.Radius = R_WALL_MM
cyl.Height = Z_MAX_MM
cyl.Resolution = 240
cyl.Center = [0.0, Z_MAX_MM / 2, 0.0]  # default axis is +y; rotation below maps +y to +z
cyl.Capping = 0
cyl_z = Transform(Input=cyl)
cyl_z.Transform = "Transform"
cyl_z.Transform.Rotate = [90.0, 0.0, 0.0]
cage = wall_cage()
wall_top = circle(R_WALL_MM, Z_MAX_MM)

# ---------------- views ----------------
W, H = 1920, 1080
layout = CreateLayout("spray")
layout.SplitHorizontal(0, 0.5)
v3 = CreateRenderView()
layout.AssignView(1, v3)
vtop = CreateRenderView()
layout.AssignView(2, vtop)
v3.ViewSize = [960, 1080]
vtop.ViewSize = [960, 1080]
for v in (v3, vtop):
    v.UseColorPaletteForBackground = 0
    v.Background = BG
    v.BackgroundColorMode = "Single Color"
layout.SeparatorWidth = 2
layout.SeparatorColor = [0.3, 0.3, 0.35]

lut = GetColorTransferFunction("Umag")
lut.ApplyPreset("Turbo", True)
lut.AutomaticRescaleRangeMode = "Never"

for v in (v3, vtop):
    d = Show(iso_env, v)
    solid(d, [0.55, 0.78, 1.0], 0.16)
    d.Specular = 0.1
    d = Show(iso_liq, v)
    d.Representation = "Surface"
    ColorBy(d, ("POINTS", "Umag"))
    d.SetScalarBarVisibility(v, v is v3)
    d.Specular = 0.25
    if iso_gox is not None:
        d = Show(iso_gox, v)
        solid(d, [0.10, 0.95, 0.95], 0.28)
    d = Show(face, v)
    # axial (top) view looks straight at the injector face, so keep it faint there
    solid(d, [0.42, 0.44, 0.48], 0.85 if v is v3 else 0.15)
    for n, p in inlets.items():
        d = Show(p, v)
        solid(d, [0.95, 0.55, 0.15] if n.startswith("diesel") else [0.35, 0.85, 0.95], 1.0)

d = Show(cyl_z, v3)
solid(d, [0.75, 0.77, 0.82], 0.07)
d.Representation = "Surface"
d = Show(cage, v3)
solid(d, [0.80, 0.82, 0.88], 0.55)
d.LineWidth = 1.5

d = Show(wall_top, vtop)
solid(d, [0.95, 0.95, 0.97], 1.0)
d.LineWidth = 3.0

lut.RescaleTransferFunction(0.0, args.umax)
bar = GetScalarBar(lut, v3)
bar.Title = "|U| (m/s)"
bar.ComponentTitle = ""
bar.TitleColor = FG
bar.LabelColor = FG
bar.TitleFontSize = 18
bar.LabelFontSize = 16
bar.Orientation = "Vertical"
bar.WindowLocation = "Any Location"
bar.Position = [0.80, 0.10]
bar.ScalarBarLength = 0.36
bar.ScalarBarThickness = 16
bar.RangeLabelFormat = "%-#4.0f"

v3.CameraPosition = [38.0, -46.0, 30.0]
v3.CameraFocalPoint = [1.0, 0.5, 7.0]
v3.CameraViewUp = [0.0, 0.0, 1.0]
v3.CameraParallelProjection = 1
v3.CameraParallelScale = 17.5
v3.OrientationAxesVisibility = 1
v3.OrientationAxesLabelColor = FG

vtop.CameraParallelProjection = 1
vtop.CameraPosition = [0.0, 0.0, 80.0]
vtop.CameraFocalPoint = [0.0, 0.0, 0.0]
vtop.CameraViewUp = [0.0, 1.0, 0.0]
vtop.CameraParallelScale = 18.5
vtop.OrientationAxesVisibility = 1
vtop.OrientationAxesLabelColor = FG

# ---------------- overlays ----------------
text(v3, args.label, 0.03, 0.945, 19, FG, 1)
text(v3, "3D view: liquid surface alpha = 0.5 (coloured by |U|)", 0.03, 0.905, 15)
text(v3, "Translucent blue: spray envelope alpha = 0.05", 0.03, 0.875, 15)
text(v3, "Grey cylinder: chamber wall, R = 16.23 mm (1.278 in Sch 80S bore)", 0.03, 0.845, 15)
text(v3, "Orange: diesel inlets (1/16 in).  Cyan: GOX inlet (5/32 in)", 0.03, 0.815, 15)
if iso_gox is not None:
    text(v3, "Cyan translucent surface: GOX tracer Y_gox = 0.5", 0.03, 0.785, 15)
time3, _ = text(v3, "", 0.03, 0.05, 26, [1.0, 0.85, 0.3], 1)
text(v3, "10 mm", 0.06, 0.20, 16, FG, 1)
text(vtop, "View down the chamber axis", 0.03, 0.945, 20, FG, 1)
text(vtop, "(looking from +z toward the injector face)", 0.03, 0.910, 15)
text(vtop, "White circle: chamber wall R = 16.23 mm", 0.03, 0.880, 15)
clr_txt, _ = text(vtop, "", 0.03, 0.05, 20, [1.0, 0.85, 0.3], 1)

sb_top = line_segment((5.0, -17.2, 0.0), (15.0, -17.2, 0.0))
d = Show(sb_top, vtop)
solid(d, [1.0, 1.0, 1.0])
d.LineWidth = 4
text(vtop, "10 mm", 0.72, 0.085, 16, FG, 1)
sb_3d = line_segment((-16.0, -13.0, 0.0), (-6.0, -13.0, 0.0))
d = Show(sb_3d, v3)
solid(d, [1.0, 1.0, 1.0])
d.LineWidth = 4


def liquid_clearance(t):
    """Max cylindrical radius of the alpha=0.05 envelope in 4 <= z <= 19 mm, from the contour points."""
    iso_env.UpdatePipeline(t)
    data = sm.Fetch(iso_env)
    pts = []
    if data.IsA("vtkMultiBlockDataSet"):
        it = data.NewIterator()
        it.InitTraversal()
        while not it.IsDoneWithTraversal():
            b = it.GetCurrentDataObject()
            if b is not None and b.GetPoints() is not None:
                pts.extend(b.GetPoints().GetPoint(i) for i in range(b.GetNumberOfPoints()))
            it.GoToNextItem()
    elif data.GetPoints() is not None:
        pts = [data.GetPoints().GetPoint(i) for i in range(data.GetNumberOfPoints())]
    rr = [math.hypot(p[0], p[1]) for p in pts if 4.0 <= p[2] <= 19.0]
    if not rr:
        return None, None
    return max(rr), R_WALL_MM - max(rr)


# ---------------- frames ----------------
if args.only:
    want = [float(x) for x in args.only.split(",")]
    idx = [min(range(len(times)), key=lambda i: abs(times[i] * 1e3 - w)) for w in want]
else:
    idx = list(range(0, len(times), max(1, args.stride)))

records = []
for k, i in enumerate(idx):
    t = times[i]
    scene.AnimationTime = t
    reader.UpdatePipeline(t)
    rmax, clr = liquid_clearance(t)
    time3.Text = f"t = {t * 1e3:.2f} ms"
    if rmax is None:
        clr_txt.Text = "No alpha = 0.05 liquid in 4 <= z <= 19 mm"
    else:
        clr_txt.Text = f"Envelope max radius {rmax:.2f} mm   wall clearance {clr:.2f} mm"
    Render(v3)
    Render(vtop)
    name = f"frame_{k:04d}.png" if not args.only else f"still_{t * 1e3:.2f}ms.png"
    SaveScreenshot(os.path.join(args.out, name), layout, ImageResolution=[W, H])
    records.append(dict(frame=k, time_s=t, file=name, env_max_radius_mm=rmax, env_clearance_mm=clr))
    print(f"[frame] {name} t={t * 1e3:.3f} ms rmax={rmax} clr={clr}", flush=True)

with open(os.path.join(args.out, "frames_index.json"), "w") as f:
    json.dump(dict(status="PREDICTED", case=os.path.abspath(args.case), n_times=len(times), frames=records), f, indent=1)
