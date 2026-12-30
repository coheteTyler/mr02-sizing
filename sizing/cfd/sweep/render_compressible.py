"""ParaView pvbatch renderer for MR-02 compressible VOF cases (Groups A and C).

  pvbatch render_compressible.py CASE_DIR [--out-dir frames_comp]

Renders the y = 0 plane (through the GOX hole axis) coloured by |U| (m/s),
overlaid with the alpha.diesel = 0.5 liquid contour (white) and Y_gox = 0.5
contour (cyan, if present). All results are PREDICTED.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from paraview.simple import (  # type: ignore
    AssignViewToLayout,
    ColorBy,
    Contour,
    CreateLayout,
    CreateView,
    GetColorTransferFunction,
    GetScalarBar,
    OpenFOAMReader,
    SaveScreenshot,
    Show,
    Slice,
    Text,
    UpdatePipeline,
)


def render(case_dir: Path, out_dir: Path) -> list[str]:
    case_dir = Path(case_dir).resolve()
    out_dir = Path(out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    foam = case_dir / "case.foam"
    if not foam.exists():
        foam.write_text("")
    meta = json.loads((case_dir / "case_meta.json").read_text()) if (case_dir / "case_meta.json").exists() else {}

    reader = OpenFOAMReader(FileName=str(foam))
    reader.CaseType = "Reconstructed Case"
    reader.MeshRegions = ["internalMesh"]
    reader.UpdatePipeline()
    times = [t for t in list(reader.TimestepValues) if t > 0]
    if not times:
        return []

    view = CreateView("RenderView")
    view.ViewSize = [1280, 720]
    view.Background = [0.08, 0.09, 0.11]
    view.OrientationAxesVisibility = 1
    layout = CreateLayout("CompLayout")
    AssignViewToLayout(view=view, layout=layout)

    sl = Slice(Input=reader)
    sl.SliceType = "Plane"
    sl.SliceType.Origin = [0.0, 0.0, 0.015]
    sl.SliceType.Normal = [0.0, 1.0, 0.0]

    disp = Show(sl, view)
    ColorBy(disp, ("CELLS", "U", "Magnitude"))
    lut = GetColorTransferFunction("U")
    lut.ApplyPreset("Viridis (matplotlib)", True)
    lut.RescaleTransferFunction(0.0, 460.0)
    bar = GetScalarBar(lut, view)
    bar.Title = "|U| (m/s)"
    bar.ComponentTitle = ""
    disp.SetScalarBarVisibility(view, True)

    cont = Contour(Input=sl)
    cont.ContourBy = ["POINTS", "alpha.diesel"]
    cont.Isosurfaces = [0.5]
    cdisp = Show(cont, view)
    cdisp.DiffuseColor = [1.0, 1.0, 1.0]
    cdisp.LineWidth = 2.0

    # Camera looking along +y at the x-z plane
    z_max = float(meta.get("local_box_mm", [0, 0, 0, 0, 0, 60])[5]) * 1e-3
    z_mid = min(z_max * 0.5, 0.045)
    view.CameraPosition = [0.005, -0.09, z_mid]
    view.CameraFocalPoint = [0.005, 0.0, z_mid]
    view.CameraViewUp = [0.0, 0.0, 1.0]
    view.CameraParallelProjection = 1
    view.CameraParallelScale = max(0.025, z_mid * 0.85)

    lbl = Text()
    ldisp = Show(lbl, view)
    ldisp.WindowLocation = "Upper Left Corner"
    ldisp.FontSize = 14
    ldisp.Color = [1.0, 1.0, 1.0]

    written = []
    for k, t in enumerate(times):
        UpdatePipeline(time=t, proxy=reader)
        lbl.Text = f"MR-02 {case_dir.name} | t = {t*1e3:.3f} ms | Sch 80S 1.278 in | PREDICTED"
        out = out_dir / f"frame_{k:04d}.png"
        SaveScreenshot(str(out), view, ImageResolution=[1280, 720])
        written.append(str(out))
    return written


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("case_dir")
    ap.add_argument("--out-dir", default="frames_comp")
    a = ap.parse_args(argv)
    out = Path(a.case_dir) / a.out_dir
    frames = render(Path(a.case_dir), out)
    print(f"rendered {len(frames)} frames into {out}")


if __name__ == "__main__":
    main()
