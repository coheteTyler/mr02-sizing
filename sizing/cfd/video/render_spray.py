"""Render MR-02 Geometry D cold-flow VOF spray frames with ParaView (pvbatch).

Usage:
  PYTHONNOUSERSITE=1 pvbatch --force-offscreen-rendering render_spray.py [--case DIR] [--out DIR] [--stride N] [--only t_ms,...]

Left panel : 3D view. alpha.diesel = 0.5 isosurface (liquid) coloured by |U|,
             alpha.diesel = 0.05 isosurface (spray envelope) translucent,
             chamber wall R = 15.875 mm drawn as translucent cylinder + rings,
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

R_WALL_MM = 15.875
Z_MAX_MM = 19.8
HERE = os.path.dirname(os.path.abspath(__file__))

ap = argparse.ArgumentParser()
ap.add_argument('--case', default='/workspace/mr02/work/sizing/cfd/runs/video_D_fine')
ap.add_argument('--out', default=os.path.join(HERE, 'frames'))
ap.add_argument('--stride', type=int, default=1)
ap.add_argument('--only', default='')
ap.add_argument('--label', default='MR-02 Geometry D, cold-flow VOF, Pc = 5 bar, PREDICTED')
ap.add_argument('--umax', type=float, default=25.0)
args = ap.parse_args()
os.makedirs(args.out, exist_ok=True)

BG = [0.07, 0.08, 0.11]
FG = [0.93, 0.94, 0.96]


def solid(disp, rgb, opacity=1.0):
    disp.SetScalarColoring(None, 0)
    disp.AmbientColor = rgb
    disp.DiffuseColor = rgb
    disp.Opacity = opacity


def text(view, s, x, y, size=18, color=FG, bold=0, font='Arial'):
    t = Text()
    t.Text = s
    d = Show(t, view)
    d.WindowLocation = 'Any Location'
    d.Position = [x, y]
    d.FontSize = size
    d.Color = color
    d.Bold = bold
    d.FontFamily = font
    d.Shadow = 1
    return t, d


def circle(radius, z, n=240):
    pts = vtk.vtkPoints()
    lines = vtk.vtkCellArray()
    lines.InsertNextCell(n + 1)
    for i in range(n + 1):
        a = 2 * math.pi * i / n
        pid = pts.InsertNextPoint(radius * math.cos(a), radius * math.sin(a), z)
        lines.InsertCellPoint(pid)
    pd = vtk.vtkPolyData()
    pd.SetPoints(pts)
    pd.SetLines(lines)
    src = TrivialProducer()
    src.GetClientSideObject().SetOutput(pd)
    return src


def wall_cage(z0=0.0, z1=Z_MAX_MM, n_vert=24):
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
    pd = vtk.vtkPolyData()
    pd.SetPoints(pts)
    pd.SetLines(lines)
    src = TrivialProducer()
    src.GetClientSideObject().SetOutput(pd)
    return src


def line_segment(p0, p1):
    pts = vtk.vtkPoints()
    pts.InsertNextPoint(*p0)
    pts.InsertNextPoint(*p1)
    lines = vtk.vtkCellArray()
    lines.InsertNextCell(2)
    lines.InsertCellPoint(0)
    lines.InsertCellPoint(1)
    pd = vtk.vtkPolyData()
    pd.SetPoints(pts)
    pd.SetLines(lines)
    src = TrivialProducer()
    src.GetClientSideObject().SetOutput(pd)
    return src


def scale_case(src):
    tr = Transform(Input=src)
    tr.Transform = 'Transform'
    tr.Transform.Scale = [1000.0, 1000.0, 1000.0]
    return tr


# ---------------- data ----------------
foam = os.path.join(args.case, 'case.foam')
open(foam, 'a').close()
reader = OpenFOAMReader(FileName=foam)
reader.CaseType = 'Decomposed Case' if any(d.startswith('processor') for d in os.listdir(args.case)) else 'Reconstructed Case'
reader.UpdatePipelineInformation()
reader.MeshRegions = ['internalMesh', 'patch/injectorFace', 'patch/diesel1', 'patch/diesel2', 'patch/gox']
reader.CellArrays = ['alpha.diesel', 'U', 'p_rgh']
reader.UpdatePipelineInformation()
times = list(reader.TimestepValues)
scene = GetAnimationScene()
scene.UpdateAnimationUsingDataTimeSteps()

internal = ExtractBlock(Input=reader)
internal.Selectors = ['/Root/internalMesh']
c2p = CellDatatoPointData(Input=internal)
c2p.ProcessAllArrays = 1
# Compute |U| before the m -> mm transform: ParaView's Transform also scales vectors by 1000.
calc0 = Calculator(Input=c2p)
calc0.ResultArrayName = 'Umag'
calc0.Function = 'mag(U)'
mm = scale_case(calc0)
calc = mm
iso_liq = Contour(Input=calc)
iso_liq.ContourBy = ['POINTS', 'alpha.diesel']
iso_liq.Isosurfaces = [0.5]
iso_env = Contour(Input=calc)
iso_env.ContourBy = ['POINTS', 'alpha.diesel']
iso_env.Isosurfaces = [0.05]


def patch(name):
    e = ExtractBlock(Input=reader)
    e.Selectors = [f'/Root/boundary/{name}']
    return scale_case(e)


face = patch('injectorFace')
inlets = {n: patch(n) for n in ('diesel1', 'diesel2', 'gox')}

cyl = Cylinder()
cyl.Radius = R_WALL_MM
cyl.Height = Z_MAX_MM
cyl.Resolution = 240
cyl.Center = [0.0, Z_MAX_MM / 2, 0.0]  # default axis is +y; rotation below maps +y to +z
cyl.Capping = 0
cyl_z = Transform(Input=cyl)
cyl_z.Transform = 'Transform'
cyl_z.Transform.Rotate = [90.0, 0.0, 0.0]
cage = wall_cage()
wall_top = circle(R_WALL_MM, Z_MAX_MM)
wall_bot = circle(R_WALL_MM, 0.0)

# ---------------- views ----------------
W, H = 1920, 1080
layout = CreateLayout('spray')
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
    v.BackgroundColorMode = 'Single Color'
layout.SeparatorWidth = 2
layout.SeparatorColor = [0.3, 0.3, 0.35]

lut = GetColorTransferFunction('Umag')
lut.ApplyPreset('Turbo', True)
lut.RescaleTransferFunction(0.0, args.umax)
lut.AutomaticRescaleRangeMode = 'Never'

for v in (v3, vtop):
    d = Show(iso_env, v)
    solid(d, [0.55, 0.78, 1.0], 0.16)
    d.Specular = 0.1
    d = Show(iso_liq, v)
    d.Representation = 'Surface'
    ColorBy(d, ('POINTS', 'Umag'))
    d.SetScalarBarVisibility(v, v is v3)
    d.Specular = 0.25
    d = Show(face, v)
    solid(d, [0.42, 0.44, 0.48], 0.85)
    for n, p in inlets.items():
        d = Show(p, v)
        solid(d, [0.95, 0.55, 0.15] if n.startswith('diesel') else [0.35, 0.85, 0.95], 1.0)

# 3D wall: translucent surface plus cage lines
d = Show(cyl_z, v3)
solid(d, [0.75, 0.77, 0.82], 0.07)
d.Representation = 'Surface'
d = Show(cage, v3)
solid(d, [0.80, 0.82, 0.88], 0.55)
d.LineWidth = 1.5

# top view wall circle, bold
d = Show(wall_top, vtop)
solid(d, [0.95, 0.95, 0.97], 1.0)
d.LineWidth = 3.0

lut.RescaleTransferFunction(0.0, args.umax)
bar = GetScalarBar(lut, v3)
bar.Title = '|U| (m/s)'
bar.ComponentTitle = ''
bar.TitleColor = FG
bar.LabelColor = FG
bar.TitleFontSize = 18
bar.LabelFontSize = 16
bar.Orientation = 'Vertical'
bar.WindowLocation = 'Any Location'
bar.Position = [0.80, 0.10]
bar.ScalarBarLength = 0.36
bar.ScalarBarThickness = 16
bar.RangeLabelFormat = '%-#4.0f'

# cameras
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
text(v3, '3D view: liquid surface alpha = 0.5 (coloured by |U|)', 0.03, 0.905, 15)
text(v3, 'Translucent blue: spray envelope alpha = 0.05', 0.03, 0.875, 15)
text(v3, 'Grey cylinder: chamber wall, R = 15.875 mm (1.25 in bore)', 0.03, 0.845, 15)
text(v3, 'Orange: diesel inlets (1/16 in).  Cyan: GOX inlet (5/32 in)', 0.03, 0.815, 15)
time3, _ = text(v3, '', 0.03, 0.05, 26, [1.0, 0.85, 0.3], 1)
text(v3, '10 mm', 0.06, 0.20, 16, FG, 1)
text(vtop, 'View down the chamber axis', 0.03, 0.945, 20, FG, 1)
text(vtop, '(looking from +z toward the injector face)', 0.03, 0.910, 15)
text(vtop, 'White circle: chamber wall R = 15.875 mm', 0.03, 0.880, 15)
clr_txt, _ = text(vtop, '', 0.03, 0.05, 20, [1.0, 0.85, 0.3], 1)

# scale bars in data coordinates (mm), drawn as geometry so they track the camera
sb3 = line_segment((-12.0, -14.0, 0.0), (-2.0, -14.0, 0.0))


def liquid_clearance(t):
    """Max cylindrical radius of the alpha=0.05 envelope in 4 <= z <= 19 mm (cell-free, from the contour)."""
    iso_env.UpdatePipeline(t)
    data = sm.Fetch(iso_env)
    if data.IsA('vtkMultiBlockDataSet'):
        pts = []
        it = data.NewIterator()
        it.InitTraversal()
        while not it.IsDoneWithTraversal():
            b = it.GetCurrentDataObject()
            if b is not None and b.GetPoints() is not None:
                pts.extend(b.GetPoints().GetPoint(i) for i in range(b.GetNumberOfPoints()))
            it.GoToNextItem()
    else:
        pts = [data.GetPoints().GetPoint(i) for i in range(data.GetNumberOfPoints())]
    rr = [math.hypot(p[0], p[1]) for p in pts if 4.0 <= p[2] <= 19.0]
    if not rr:
        return None, None
    return max(rr), R_WALL_MM - max(rr)


sb_top = line_segment((5.0, -17.2, 0.0), (15.0, -17.2, 0.0))
d = Show(sb_top, vtop); solid(d, [1.0, 1.0, 1.0]); d.LineWidth = 4
text(vtop, '10 mm', 0.72, 0.085, 16, FG, 1)
sb_3d = line_segment((-16.0, -13.0, 0.0), (-6.0, -13.0, 0.0))
d = Show(sb_3d, v3); solid(d, [1.0, 1.0, 1.0]); d.LineWidth = 4

# ---------------- frames ----------------
if args.only:
    want = [float(x) for x in args.only.split(',')]
    idx = [min(range(len(times)), key=lambda i: abs(times[i] * 1e3 - w)) for w in want]
else:
    idx = list(range(0, len(times), args.stride))

records = []
for k, i in enumerate(idx):
    t = times[i]
    scene.AnimationTime = t
    reader.UpdatePipeline(t)
    rmax, clr = liquid_clearance(t)
    time3.Text = f't = {t * 1e3:.2f} ms'
    if rmax is None:
        clr_txt.Text = 'No alpha = 0.05 liquid in 4 <= z <= 19 mm'
    else:
        clr_txt.Text = f'Envelope max radius {rmax:.2f} mm   wall clearance {clr:.2f} mm'
    Render(v3); Render(vtop)
    name = f'frame_{k:04d}.png' if not args.only else f'still_{t * 1e3:.2f}ms.png'
    SaveScreenshot(os.path.join(args.out, name), layout, ImageResolution=[W, H])
    records.append(dict(frame=k, time_s=t, file=name, env_max_radius_mm=rmax, env_clearance_mm=clr))
    print(f'[frame] {name} t={t * 1e3:.3f} ms rmax={rmax} clr={clr}', flush=True)

with open(os.path.join(args.out, 'frames_index.json'), 'w') as f:
    json.dump(dict(status='PREDICTED', case=args.case, n_times=len(times), frames=records), f, indent=1)
