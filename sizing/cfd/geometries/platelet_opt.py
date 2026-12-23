"""Parametric etched-platelet manifold generator and post-processor.

Side-fed, center-fed, and dual-fed headers with a linear height taper
``h_end / h_inlet``. Built for repeated runs from a YAML mapping or from
:class:`PlateletOptSpec`. Steady incompressible RANS is simpleFoam
(k-omega SST) with ``-noFunctionObjects`` via ``cfd.openfoam``.

The side-fed station layout matches ``geometries/platelet.py`` (uniform
header at ``taper_ratio = 1``). Center-fed and dual-fed layouts are
symmetric about the header mid-plane.

Maldistribution uses the Tier-1 definition
``(q_max - q_min) / q_mean * 100%``.
"""
from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np

from ..correlations import incompressible_cd
from ..openfoam import (
    foam_header,
    latest_time_dir,
    patch_owner_scalar_average,
    read_boundary_info,
    read_patch_flux,
    write_case_files,
)
from ..schema import IN_TO_M, FluidProps

FEED_ALIASES = {
    "side": "side",
    "side-fed": "side",
    "side_fed": "side",
    "center": "center",
    "center-fed": "center",
    "center_fed": "center",
    "dual": "dual",
    "dual-fed": "dual",
    "dual_fed": "dual",
}

FEED_LABEL = {"side": "side-fed", "center": "center-fed", "dual": "dual-fed"}


def normalize_feed(feed: str) -> str:
    key = feed.strip().lower()
    if key not in FEED_ALIASES:
        raise ValueError(f"feed must be one of {sorted(FEED_ALIASES)}, got {feed!r}")
    return FEED_ALIASES[key]


def length_record(metres: float, denom: int = 64) -> dict[str, Any]:
    """Exact millimetre and inch conversion, plus the nearest 1/64 inch label.

    The CFD geometry uses ``metres``. The fraction is only a shop label.
    """
    inches = metres / IN_TO_M
    num = int(round(inches * denom))
    if num == 0:
        fractional = "0 in"
    else:
        g = math.gcd(abs(num), denom)
        fractional = f"{num // g}/{denom // g} in"
    return {
        "m": metres,
        "mm": metres * 1.0e3,
        "in": inches,
        "nearest_64th_in": fractional,
    }


@dataclass
class PlateletOptSpec:
    """Reusable platelet-manifold inputs (SI). Fluid is passed separately."""

    n_ports: int = 3
    orifice_width_m: float = 0.8e-3
    orifice_length_m: float = 3.2e-3
    pitch_m: float = 3.2e-3
    header_height_m: float = 3.2e-3
    taper_ratio: float = 1.0
    channel_depth_m: float = 0.8e-3
    feed: str = "side"
    inlet_width_m: float | None = None
    margin_m: float | None = None
    mdot_total_kg_s: float = 0.015
    max_iter: int = 800
    ny_header: int = 14
    ny_orifice: int = 16
    ny_inlet: int = 10
    cells_per_width: int = 8

    def feed_key(self) -> str:
        return normalize_feed(self.feed)

    def h_end_m(self) -> float:
        return self.taper_ratio * self.header_height_m

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["feed"] = self.feed_key()
        return data

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "PlateletOptSpec":
        known = {f.name for f in cls.__dataclass_fields__.values()}  # type: ignore[attr-defined]
        kw = {k: v for k, v in data.items() if k in known}
        spec = cls(**kw)
        spec.feed = spec.feed_key()
        return spec


def _unique_sorted(values: list[float], tol: float = 1.0e-9) -> list[float]:
    ordered = sorted(values)
    out = [ordered[0]]
    for value in ordered[1:]:
        if value - out[-1] > tol:
            out.append(value)
    return out


def manifold_layout(spec: PlateletOptSpec) -> dict[str, Any]:
    """Station coordinates, port intervals, and the linear header-height function.

    Side-fed stations match ``build_platelet_case`` in ``platelet.py``.
    Center-fed and dual-fed ports are symmetric about x = 0.
    ``h_inlet`` is the height at the feed. ``h_end = taper_ratio * h_inlet``
    is the height at the dead end (side, center) or at the mid-plane (dual).
    """
    feed = spec.feed_key()
    if spec.n_ports < 2:
        raise ValueError("n_ports must be >= 2")
    if spec.pitch_m <= spec.orifice_width_m:
        raise ValueError("pitch_m must exceed orifice_width_m")
    if spec.taper_ratio <= 0.0:
        raise ValueError("taper_ratio must be positive")
    if spec.header_height_m <= 0.0 or spec.channel_depth_m <= 0.0:
        raise ValueError("header height and channel depth must be positive")

    w = spec.orifice_width_m
    pitch = spec.pitch_m
    if feed == "side":
        lead_in = pitch
        tail = pitch - w
        xs_seed = [0.0]
        port_intervals: list[tuple[float, float]] = []
        for k in range(spec.n_ports):
            x_left = lead_in + k * pitch
            port_intervals.append((x_left, x_left + w))
            xs_seed.extend((x_left, x_left + w))
        xs_seed.append(xs_seed[-1] + tail)
        x_min = xs_seed[0]
        x_max = xs_seed[-1]
        inlet_intervals: list[tuple[float, float]] = []
    else:
        margin = spec.pitch_m if spec.margin_m is None else spec.margin_m
        centers = [(k - (spec.n_ports - 1) / 2.0) * pitch for k in range(spec.n_ports)]
        port_intervals = [(c - 0.5 * w, c + 0.5 * w) for c in centers]
        x_min = port_intervals[0][0] - margin
        x_max = port_intervals[-1][1] + margin
        xs_seed = [x_min, x_max]
        for a, b in port_intervals:
            xs_seed.extend((a, b))
        inlet_width = spec.header_height_m if spec.inlet_width_m is None else spec.inlet_width_m
        if feed == "center":
            if inlet_width <= 0.0:
                raise ValueError("inlet_width_m must be positive")
            inlet_intervals = [(-0.5 * inlet_width, 0.5 * inlet_width)]
            xs_seed.extend(inlet_intervals[0])
        else:
            inlet_intervals = []

    xs = _unique_sorted(xs_seed)
    h_in = spec.header_height_m
    h_end = spec.h_end_m()
    span = x_max - x_min
    if span <= 0.0:
        raise ValueError("header length must be positive")

    def height_at(x: float) -> float:
        # Linear taper is applied along the distributing section (first port
        # leading edge to last port trailing edge). The inlet lead-in stays at
        # h_inlet and the dead-end tail stays at h_end. At taper_ratio = 1 the
        # header is the uniform channel used by geometries/platelet.py.
        x0 = port_intervals[0][0]
        x1 = port_intervals[-1][1]
        if feed == "side":
            if x <= x0:
                return h_in
            if x >= x1:
                return h_end
            t = (x - x0) / max(x1 - x0, 1.0e-12)
            return h_in + t * (h_end - h_in)
        x_mid = 0.5 * (x0 + x1)
        half = max(0.5 * (x1 - x0), 1.0e-12)
        t = min(abs(x - x_mid) / half, 1.0)
        if feed == "center":
            # Full height on the centerline, linear to h_end at the outer ports.
            return h_in + t * (h_end - h_in)
        # Dual-fed: full height at both outer feeds, linear to h_end at mid-plane.
        return h_end + t * (h_in - h_end)

    return {
        "feed": feed,
        "xs": xs,
        "x_min": x_min,
        "x_max": x_max,
        "port_intervals": port_intervals,
        "inlet_intervals": inlet_intervals,
        "height_at": height_at,
        "h_inlet_m": h_in,
        "h_end_m": h_end,
        "header_length_m": span,
    }


def geometry_summary(spec: PlateletOptSpec) -> dict[str, Any]:
    """Shop-floor geometry in mm and nearest 1/64 inch, from the spec exactly."""
    layout = manifold_layout(spec)
    feed = layout["feed"]
    ports = [
        {"x_left_mm": a * 1e3, "x_right_mm": b * 1e3, "width": length_record(b - a)}
        for a, b in layout["port_intervals"]
    ]
    inlet_width = None
    if feed == "center":
        a, b = layout["inlet_intervals"][0]
        inlet_width = length_record(b - a)
    elif feed == "side":
        inlet_width = length_record(layout["height_at"](layout["x_min"]))
    else:
        inlet_width = length_record(layout["height_at"](layout["x_min"]))
    return {
        "feed": FEED_LABEL[feed],
        "n_ports": spec.n_ports,
        "taper_ratio_h_end_over_h_inlet": spec.taper_ratio,
        "orifice_width": length_record(spec.orifice_width_m),
        "orifice_length": length_record(spec.orifice_length_m),
        "orifice_l_over_w": spec.orifice_length_m / spec.orifice_width_m,
        "pitch": length_record(spec.pitch_m),
        "channel_depth": length_record(spec.channel_depth_m),
        "h_inlet": length_record(layout["h_inlet_m"]),
        "h_end": length_record(layout["h_end_m"]),
        "header_length": length_record(layout["header_length_m"]),
        "inlet_width": inlet_width,
        "x_min_mm": layout["x_min"] * 1e3,
        "x_max_mm": layout["x_max"] * 1e3,
        "x_stations_mm": [x * 1e3 for x in layout["xs"]],
        "header_height_at_stations_mm": [layout["height_at"](x) * 1e3 for x in layout["xs"]],
        "ports": ports,
        "length_note": (
            "millimetre and inch values are exact conversions of the SI geometry; "
            "nearest_64th_in is the closest 1/64 inch shop label and is not the meshed size"
        ),
    }


def _segment_index(x0: float, x1: float, intervals: list[tuple[float, float]], tol: float = 1.0e-9) -> int | None:
    mid = 0.5 * (x0 + x1)
    for i, (a, b) in enumerate(intervals):
        if a - tol <= mid <= b + tol:
            return i
    return None


def build_platelet_opt_case(
    case_dir: Path,
    spec: PlateletOptSpec | None = None,
    fluid: FluidProps | None = None,
    **overrides: Any,
) -> dict[str, Any]:
    """Write a simpleFoam case for a linearly tapered platelet manifold.

    ``overrides`` update ``PlateletOptSpec`` fields (so a YAML dict can be
    splatted in). Returns the metadata required to extract Cd and port split.
    """
    if fluid is None:
        from ..schema import mr02_diesel_props

        fluid = mr02_diesel_props()
    if spec is None:
        spec = PlateletOptSpec()
    if overrides:
        data = spec.to_dict()
        data.update(overrides)
        spec = PlateletOptSpec.from_dict(data)

    layout = manifold_layout(spec)
    feed = layout["feed"]
    xs: list[float] = layout["xs"]
    height_at = layout["height_at"]
    ports: list[tuple[float, float]] = layout["port_intervals"]
    inlet_intervals: list[tuple[float, float]] = layout["inlet_intervals"]

    z0, z1 = 0.0, spec.channel_depth_m
    y_ceil = None
    if feed == "center":
        y_ceil = height_at(0.5 * (layout["x_min"] + layout["x_max"])) + spec.header_height_m

    verts: list[tuple[float, float, float]] = []
    vid: dict[tuple[int, str, int], int] = {}

    def add_v(ix: int, ytag: str, iz: int, x: float, y: float, z: float) -> int:
        key = (ix, ytag, iz)
        if key not in vid:
            vid[key] = len(verts)
            verts.append((x, y, z))
        return vid[key]

    for ix, x in enumerate(xs):
        add_v(ix, "bot", 0, x, 0.0, z0)
        add_v(ix, "bot", 1, x, 0.0, z1)
        h = height_at(x)
        add_v(ix, "top", 0, x, h, z0)
        add_v(ix, "top", 1, x, h, z1)
        if y_ceil is not None and _segment_index(x, x, inlet_intervals) is not None or (
            y_ceil is not None and any(a - 1e-12 <= x <= b + 1e-12 for a, b in inlet_intervals)
        ):
            add_v(ix, "ceil", 0, x, y_ceil, z0)
            add_v(ix, "ceil", 1, x, y_ceil, z1)

    port_of_seg = []
    inlet_of_seg = []
    for seg in range(len(xs) - 1):
        port_of_seg.append(_segment_index(xs[seg], xs[seg + 1], ports))
        inlet_of_seg.append(_segment_index(xs[seg], xs[seg + 1], inlet_intervals) if feed == "center" else None)

    # Orifice exit vertices
    for seg, port_i in enumerate(port_of_seg):
        if port_i is None:
            continue
        for ix in (seg, seg + 1):
            add_v(ix, "exit", 0, xs[ix], -spec.orifice_length_m, z0)
            add_v(ix, "exit", 1, xs[ix], -spec.orifice_length_m, z1)

    def nx_for(dx: float) -> int:
        target = spec.orifice_width_m / float(spec.cells_per_width)
        return max(spec.cells_per_width, int(round(dx / target)))

    blocks: list[str] = []
    front_faces: list[tuple[int, int, int, int]] = []
    back_faces: list[tuple[int, int, int, int]] = []
    wall_faces: list[tuple[int, int, int, int]] = []
    # patch name -> faces
    patches: dict[str, list[tuple[int, int, int, int]]] = {}

    def add_patch(name: str, face: tuple[int, int, int, int]) -> None:
        patches.setdefault(name, []).append(face)

    n_y_hdr = spec.ny_header
    n_y_orf = spec.ny_orifice
    for seg in range(len(xs) - 1):
        dx = xs[seg + 1] - xs[seg]
        nx = nx_for(dx)
        v0 = vid[(seg, "bot", 0)]
        v1 = vid[(seg + 1, "bot", 0)]
        v2 = vid[(seg + 1, "top", 0)]
        v3 = vid[(seg, "top", 0)]
        v4 = vid[(seg, "bot", 1)]
        v5 = vid[(seg + 1, "bot", 1)]
        v6 = vid[(seg + 1, "top", 1)]
        v7 = vid[(seg, "top", 1)]
        blocks.append(
            f"    hex ({v0} {v1} {v2} {v3} {v4} {v5} {v6} {v7}) ({nx} {n_y_hdr} 1) simpleGrading (1 1 1)"
        )
        back_faces.append((v0, v3, v2, v1))
        front_faces.append((v4, v5, v6, v7))
        if inlet_of_seg[seg] is None:
            wall_faces.append((v3, v7, v6, v2))
        if port_of_seg[seg] is None:
            wall_faces.append((v0, v1, v5, v4))

    # End walls / dual inlets / side inlet
    last = len(xs) - 1
    left_face = (vid[(0, "bot", 0)], vid[(0, "bot", 1)], vid[(0, "top", 1)], vid[(0, "top", 0)])
    right_face = (vid[(last, "bot", 0)], vid[(last, "top", 0)], vid[(last, "top", 1)], vid[(last, "bot", 1)])
    if feed == "side":
        add_patch("inlet", left_face)
        wall_faces.append(right_face)
    elif feed == "center":
        wall_faces.append(left_face)
        wall_faces.append(right_face)
    else:
        add_patch("inlet_0", left_face)
        add_patch("inlet_1", right_face)

    # Orifice blocks, grouped into one outlet patch per port
    for seg, port_i in enumerate(port_of_seg):
        if port_i is None:
            continue
        nx = nx_for(xs[seg + 1] - xs[seg])
        e0 = vid[(seg, "exit", 0)]
        e1 = vid[(seg + 1, "exit", 0)]
        b1 = vid[(seg + 1, "bot", 0)]
        b0 = vid[(seg, "bot", 0)]
        e4 = vid[(seg, "exit", 1)]
        e5 = vid[(seg + 1, "exit", 1)]
        b5 = vid[(seg + 1, "bot", 1)]
        b4 = vid[(seg, "bot", 1)]
        blocks.append(
            f"    hex ({e0} {e1} {b1} {b0} {e4} {e5} {b5} {b4}) ({nx} {n_y_orf} 1) simpleGrading (1 1 1)"
        )
        back_faces.append((e0, b0, b1, e1))
        front_faces.append((e4, e5, b5, b4))
        wall_faces.append((e0, b0, b4, e4))
        wall_faces.append((e1, e5, b5, b1))
        add_patch(f"outlet_{port_i}", (e0, e1, e5, e4))

    # Center-fed inlet duct
    if feed == "center":
        assert y_ceil is not None
        inlet_segs = [s for s, flag in enumerate(inlet_of_seg) if flag is not None]
        if not inlet_segs:
            raise RuntimeError("center-fed inlet did not intersect the header stations")
        for seg in inlet_segs:
            nx = nx_for(xs[seg + 1] - xs[seg])
            c0 = vid[(seg, "top", 0)]
            c1 = vid[(seg + 1, "top", 0)]
            c2 = vid[(seg + 1, "ceil", 0)]
            c3 = vid[(seg, "ceil", 0)]
            c4 = vid[(seg, "top", 1)]
            c5 = vid[(seg + 1, "top", 1)]
            c6 = vid[(seg + 1, "ceil", 1)]
            c7 = vid[(seg, "ceil", 1)]
            blocks.append(
                f"    hex ({c0} {c1} {c2} {c3} {c4} {c5} {c6} {c7}) ({nx} {spec.ny_inlet} 1) simpleGrading (1 1 1)"
            )
            back_faces.append((c0, c3, c2, c1))
            front_faces.append((c4, c5, c6, c7))
            add_patch("inlet", (c3, c7, c6, c2))
        first_in = inlet_segs[0]
        last_in = inlet_segs[-1]
        # Left duct wall (outward -x) and right duct wall (outward +x)
        wall_faces.append(
            (
                vid[(first_in, "top", 0)],
                vid[(first_in, "top", 1)],
                vid[(first_in, "ceil", 1)],
                vid[(first_in, "ceil", 0)],
            )
        )
        wall_faces.append(
            (
                vid[(last_in + 1, "top", 0)],
                vid[(last_in + 1, "ceil", 0)],
                vid[(last_in + 1, "ceil", 1)],
                vid[(last_in + 1, "top", 1)],
            )
        )

    def fmt_faces(flist: list[tuple[int, int, int, int]]) -> str:
        return "\n".join(f"            ({a} {b} {c} {d})" for a, b, c, d in flist)

    v_str = "\n".join(f"    ({x:.9e} {y:.9e} {z:.9e}) // {i}" for i, (x, y, z) in enumerate(verts))
    patch_order = sorted(patches, key=lambda n: (0 if n.startswith("inlet") else 1, n))
    patch_str = ""
    for name in patch_order:
        faces = patches[name]
        body = " ".join(f"({a} {b} {c} {d})" for a, b, c, d in faces)
        patch_str += f"    {name}\n    {{\n        type patch;\n        faces ( {body} );\n    }}\n"

    bm = (
        foam_header("dictionary", "blockMeshDict", "system")
        + "scale 1;\n\n"
        + f"vertices\n(\n{v_str}\n);\n\n"
        + "blocks\n(\n"
        + "\n".join(blocks)
        + "\n);\n\n"
        + "edges ();\n\n"
        + "boundary\n(\n"
        + patch_str
        + f"    walls\n    {{\n        type wall;\n        faces\n        (\n{fmt_faces(wall_faces)}\n        );\n    }}\n"
        + f"    frontAndBack\n    {{\n        type empty;\n        faces\n        (\n{fmt_faces(front_faces + back_faces)}\n        );\n    }}\n"
        + ");\n\nmergePatchPairs ();\n"
    )

    area_orf = spec.n_ports * spec.orifice_width_m * spec.channel_depth_m
    if feed == "center":
        a, b = inlet_intervals[0]
        area_in_one = (b - a) * spec.channel_depth_m
        u_mag = spec.mdot_total_kg_s / (fluid.rho * area_in_one)
        inlet_velocity = {"inlet": (0.0, -u_mag, 0.0)}
        turb_len = spec.header_height_m
    elif feed == "dual":
        h_face = height_at(layout["x_min"])
        area_in_one = h_face * spec.channel_depth_m
        u_mag = (0.5 * spec.mdot_total_kg_s) / (fluid.rho * area_in_one)
        inlet_velocity = {"inlet_0": (u_mag, 0.0, 0.0), "inlet_1": (-u_mag, 0.0, 0.0)}
        turb_len = h_face
    else:
        h_face = height_at(layout["x_min"])
        area_in_one = h_face * spec.channel_depth_m
        u_mag = spec.mdot_total_kg_s / (fluid.rho * area_in_one)
        inlet_velocity = {"inlet": (u_mag, 0.0, 0.0)}
        turb_len = h_face

    u_orf_nom = spec.mdot_total_kg_s / (fluid.rho * area_orf)
    d_hyd = 2.0 * spec.orifice_width_m * spec.channel_depth_m / (spec.orifice_width_m + spec.channel_depth_m)
    re_orf = u_orf_nom * d_hyd / fluid.nu
    k_in = 1.5 * (0.05 * u_mag) ** 2
    omega_in = math.sqrt(k_in) / (0.09 ** 0.25 * 0.07 * max(turb_len, 1.0e-6))
    nut_in = k_in / max(omega_in, 1.0e-6)

    slope = abs(layout["h_end_m"] - layout["h_inlet_m"]) / layout["header_length_m"]
    taper_angle_deg = math.degrees(math.atan(slope))
    n_non_ortho = 2 if taper_angle_deg > 8.0 else (1 if taper_angle_deg > 1.0 else 0)

    def vec(name: str) -> str:
        ux, uy, uz = inlet_velocity[name]
        return f"({ux:.6e} {uy:.6e} {uz:.6e})"

    inlet_names = list(inlet_velocity)
    u_inlet_bc = "".join(
        f"    {name} {{ type fixedValue; value uniform {vec(name)}; }}\n" for name in inlet_names
    )
    p_inlet_bc = "".join(f"    {name} {{ type zeroGradient; }}\n" for name in inlet_names)
    k_inlet_bc = "".join(
        f"    {name} {{ type fixedValue; value uniform {k_in:.6e}; }}\n" for name in inlet_names
    )
    w_inlet_bc = "".join(
        f"    {name} {{ type fixedValue; value uniform {omega_in:.6e}; }}\n" for name in inlet_names
    )
    n_inlet_bc = "".join(
        f"    {name} {{ type calculated; value uniform {nut_in:.6e}; }}\n" for name in inlet_names
    )

    out_names = [f"outlet_{k}" for k in range(spec.n_ports)]
    u0 = vec(inlet_names[0])
    out_u = "".join(
        f"    {name} {{ type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }}\n"
        for name in out_names
    )
    out_p = "".join(f"    {name} {{ type fixedValue; value uniform 0; }}\n" for name in out_names)
    out_k = "".join(
        f"    {name} {{ type inletOutlet; inletValue uniform {k_in:.6e}; value uniform {k_in:.6e}; }}\n"
        for name in out_names
    )
    out_w = "".join(
        f"    {name} {{ type inletOutlet; inletValue uniform {omega_in:.6e}; value uniform {omega_in:.6e}; }}\n"
        for name in out_names
    )
    out_n = "".join(f"    {name} {{ type calculated; value uniform {nut_in:.6e}; }}\n" for name in out_names)

    # Internal velocity: point from the feed into the header so the first iteration is not reversed.
    if feed == "center":
        u_internal = f"(0 {-u_mag:.6e} 0)"
    elif feed == "dual":
        u_internal = "(0 0 0)"
    else:
        u_internal = f"({u_mag:.6e} 0 0)"

    files: dict[str, str] = {"system/blockMeshDict": bm}
    files["0/U"] = (
        foam_header("volVectorField", "U", "0")
        + "dimensions [0 1 -1 0 0 0 0];\n"
        + f"internalField uniform {u_internal};\n"
        + "boundaryField {\n"
        + u_inlet_bc
        + out_u
        + "    walls { type noSlip; }\n    frontAndBack { type empty; }\n}\n"
    )
    files["0/p"] = (
        foam_header("volScalarField", "p", "0")
        + "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\n"
        + "boundaryField {\n"
        + p_inlet_bc
        + out_p
        + "    walls { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n"
    )
    files["0/k"] = (
        foam_header("volScalarField", "k", "0")
        + f"dimensions [0 2 -2 0 0 0 0];\ninternalField uniform {k_in:.6e};\n"
        + "boundaryField {\n"
        + k_inlet_bc
        + out_k
        + f"    walls {{ type kqRWallFunction; value uniform {k_in:.6e}; }}\n    frontAndBack {{ type empty; }}\n}}\n"
    )
    files["0/omega"] = (
        foam_header("volScalarField", "omega", "0")
        + f"dimensions [0 0 -1 0 0 0 0];\ninternalField uniform {omega_in:.6e};\n"
        + "boundaryField {\n"
        + w_inlet_bc
        + out_w
        + f"    walls {{ type omegaWallFunction; value uniform {omega_in:.6e}; }}\n    frontAndBack {{ type empty; }}\n}}\n"
    )
    files["0/nut"] = (
        foam_header("volScalarField", "nut", "0")
        + f"dimensions [0 2 -1 0 0 0 0];\ninternalField uniform {nut_in:.6e};\n"
        + "boundaryField {\n"
        + n_inlet_bc
        + out_n
        + "    walls { type nutkWallFunction; value uniform 0; }\n    frontAndBack { type empty; }\n}\n"
    )
    files["constant/transportProperties"] = (
        foam_header("dictionary", "transportProperties", "constant")
        + f"transportModel Newtonian;\nnu [0 2 -1 0 0 0 0] {fluid.nu:.6e};\n"
    )
    files["constant/turbulenceProperties"] = (
        foam_header("dictionary", "turbulenceProperties", "constant")
        + "simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }\n"
    )
    files["system/controlDict"] = (
        foam_header("dictionary", "controlDict", "system")
        + "application simpleFoam;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\n"
        + f"endTime {spec.max_iter};\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval {spec.max_iter};\n"
        + "purgeWrite 2;\nwriteFormat ascii;\nwritePrecision 8;\nwriteCompression off;\n"
        + "timeFormat general;\ntimePrecision 6;\n"
    )
    files["system/fvSchemes"] = (
        foam_header("dictionary", "fvSchemes", "system")
        + "ddtSchemes { default steadyState; }\n"
        + "gradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; }\n"
        + "divSchemes {\n"
        + "    default none;\n"
        + "    div(phi,U) bounded Gauss linearUpwindV grad(U);\n"
        + "    div(phi,k) bounded Gauss limitedLinear 1;\n"
        + "    div(phi,omega) bounded Gauss limitedLinear 1;\n"
        + "    div((nuEff*dev2(T(grad(U))))) Gauss linear;\n"
        + "}\n"
        + "laplacianSchemes { default Gauss linear corrected; }\n"
        + "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n"
        + "wallDist { method meshWave; }\n"
    )
    files["system/fvSolution"] = (
        foam_header("dictionary", "fvSolution", "system")
        + "solvers {\n"
        + "    p { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.05; }\n"
        + '    "(U|k|omega)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-7; relTol 0.1; }\n'
        + "}\nSIMPLE {\n"
        + f"    nNonOrthogonalCorrectors {n_non_ortho}; consistent yes;\n"
        + '    residualControl { p 1e-4; U 1e-5; "(k|omega)" 1e-4; }\n'
        + "}\nrelaxationFactors { fields { p 0.3; } equations { U 0.5; k 0.5; omega 0.5; } }\n"
    )

    write_case_files(case_dir, files, solver="simpleFoam")
    # u0 is referenced so a side-fed uniform vector stays available for debugging dumps
    _ = u0
    return {
        "case_dir": str(case_dir),
        "feed": feed,
        "feed_label": FEED_LABEL[feed],
        "n_ports": spec.n_ports,
        "taper_ratio": spec.taper_ratio,
        "orifice_width_m": spec.orifice_width_m,
        "orifice_length_m": spec.orifice_length_m,
        "pitch_m": spec.pitch_m,
        "header_height_m": spec.header_height_m,
        "h_end_m": layout["h_end_m"],
        "channel_depth_m": spec.channel_depth_m,
        "header_length_m": layout["header_length_m"],
        "area_orf_total_m2": area_orf,
        "area_inlet_one_m2": area_in_one,
        "mdot_total_kg_s": spec.mdot_total_kg_s,
        "u_in": u_mag,
        "u_orf_nom": u_orf_nom,
        "re_orf": re_orf,
        "rho": fluid.rho,
        "nu": fluid.nu,
        "inlet_patches": inlet_names,
        "taper_angle_deg": taper_angle_deg,
        "n_non_orthogonal_correctors": n_non_ortho,
        "geometry": geometry_summary(spec),
    }


def maldistribution_pct(port_q: list[float]) -> float:
    """(q_max - q_min) / q_mean * 100, matching the Tier-1 platelet metric."""
    if len(port_q) < 2:
        raise ValueError("maldistribution needs at least two ports")
    mean_q = float(sum(port_q)) / len(port_q)
    if mean_q <= 0.0:
        return float("nan")
    return (max(port_q) - min(port_q)) / mean_q * 100.0


def extract_platelet_opt(case_dir: Path, meta: dict[str, Any]) -> dict[str, Any]:
    """Overall Cd, dP, mass balance, port splits, and maldistribution from a finished case."""
    case_dir = Path(case_dir)
    tdir = latest_time_dir(case_dir)
    rho = float(meta["rho"])
    n_ports = int(meta["n_ports"])
    binfo = read_boundary_info(case_dir)
    inlet_names = list(meta.get("inlet_patches") or [])
    if not inlet_names:
        inlet_names = sorted(name for name in binfo if name == "inlet" or name.startswith("inlet_"))

    phi_path = tdir / "phi"
    q_in = 0.0
    p_num = 0.0
    p_den = 0.0
    for name in inlet_names:
        phi = read_patch_flux(phi_path, name)
        q_in += float(np.sum(phi))
        weight = float(np.abs(phi).sum())
        if weight > 0.0:
            p_num += patch_owner_scalar_average(case_dir, tdir, "p", name) * weight
            p_den += weight
    q_in = abs(q_in)
    p_in = p_num / p_den if p_den > 0.0 else float("nan")

    port_q: list[float] = []
    for k in range(n_ports):
        phi_k = read_patch_flux(phi_path, f"outlet_{k}")
        port_q.append(abs(float(np.sum(phi_k))))
    q_out = float(sum(port_q))
    mass_err_pct = abs(q_out - q_in) / max(q_in, 1.0e-18) * 100.0
    port_fracs = [q / q_out * 100.0 for q in port_q]
    maldist = maldistribution_pct(port_q)

    u_in = float(meta["u_in"])
    dp_pa = rho * p_in + 0.5 * rho * (u_in ** 2)
    mdot_cfd = q_out * rho
    cd = incompressible_cd(mdot_cfd, float(meta["area_orf_total_m2"]), rho, dp_pa)
    return {
        "time": tdir.name,
        "mdot_cfd_kg_s": mdot_cfd,
        "mass_error_pct": mass_err_pct,
        "dP_pa": dp_pa,
        "dP_bar": dp_pa / 1.0e5,
        "Cd_overall": cd,
        "port_flow_pct": port_fracs,
        "port_q_m3_s": port_q,
        "maldistribution_pct": maldist,
        "p_in_kinematic": p_in,
    }
