"""Tier 3 MR-02 full-chamber cold-flow mixing and wall O/F map.

Two symmetric elements (0 deg and 180 deg) of an angled-row doublet + aimed GOX
injector sit on the face of a 1.25 in (31.75 mm ID) cylindrical chamber.
Steady incompressible RANS (simpleFoam, k-omega SST) supplies the velocity
field. scalarTransportFoam then advances two passive markers whose ratio is
the fuel mass fraction Yf.

Cold-flow model (constant-density simpleFoam cannot carry two densities):
  * Reference density rho_ref is chamber GOX at Pc. Kinematic viscosity is
    GOX at the same state (the chamber volume is gas-continuous).
  * Bulk jet speed u_bulk = mdot_hole / (rho_stream * A_geom) is the L/d = 4
    flowing-full exit speed.
  * The velocity imposed on simpleFoam is
        u_model = u_bulk * sqrt(rho_stream / rho_ref)
    so rho_ref * u_model^2 equals the true jet dynamic pressure. The
    momentum-flux ratio seen by the constant-density solver is the physical
        J = (rho_g * u_g,bulk^2) / (rho_l * u_l,bulk^2).
  * Two passive scalars (OpenFOAM field name T, one run each) carry
    fuel and oxidizer mass-flux markers. Inlet values are
        s = mdot_hole / (u_model * A_geom) = sqrt(rho_stream * rho_ref)
    on that stream and 0 on the other, so the convective flux of each marker
    equals the stream mass flow. Fuel mass fraction is
        Yf = s_f / (s_f + s_o)
    which is 1 at diesel inlets and 0 at GOX inlets. Local mixture ratio is
        O/F = (1 - Yf) / max(Yf, eps).
  * Turbulent diffusivity is DT = max(<nut>, nu) / Sc_t with Sc_t = 0.7,
    using the volume-averaged nut of the converged SST field. Walls are
    zeroGradient (adiabatic, no scalar flux).

OpenFOAM v1912 is always launched with -noFunctionObjects (Debian OSHA1stream
bug). Solvers go through cfd.openfoam helpers.
"""
from __future__ import annotations

import math
import re
import shutil
from pathlib import Path
from typing import Any

import numpy as np

from ..openfoam import (
    foam_header,
    latest_time_dir,
    parse_check_mesh,
    read_boundary_info,
    read_internal_scalar,
    read_owner,
    read_patch_flux,
    run_foam_cmd,
    write_case_files,
)
from ..schema import IN_TO_M, load_mr02_spec
from .mr02_vof import load_angled_panel

CHAMBER_RADIUS_M = 0.5 * 1.25 * IN_TO_M  # 15.875 mm
DEFAULT_LENGTH_M = 0.075
SC_T = 0.7
OF_EPS = 1.0e-4
Z_STATIONS_M = (0.005, 0.010, 0.020, 0.030, 0.040, 0.050, 0.060, 0.070)
SLAB_HALF_WIDTH_M = 0.0025
PANELS = ("a", "c", "e")

# O-grid resolution. Inner-square cells are ~0.66 mm so the 1.59 mm diesel
# orifices capture several injector-face faces. Axial grading clusters cells
# at the injector.
_NI = 24
_NR = 6
_NZ = 30
_GZ = 4.0
_A_OVER_R = 0.50


def _unit(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    if n <= 0.0:
        raise ValueError("zero vector")
    return v / n


def _rot180(v: np.ndarray) -> np.ndarray:
    return np.array([-float(v[0]), -float(v[1]), float(v[2])], dtype=float)


def _fmt(v: float) -> str:
    return f"{v:.8e}"


def _vec(v: np.ndarray) -> str:
    return f"({_fmt(v[0])} {_fmt(v[1])} {_fmt(v[2])})"


def mixing_operating_point(pc_bar: float = 5.0) -> dict[str, Any]:
    """Derive jet speeds, J, and scalar inlet levels from the MR-02 spec.

    Every value is computed from load_mr02_spec (angled-row operating point,
    drill diameters, and GOX equation of state). Nothing here is a CFD result.
    """
    spec = load_mr02_spec(pc_bar=pc_bar)
    fuel = spec.operating_point.fuel
    ox = spec.operating_point.ox
    if spec.ox_orifice is None:
        raise RuntimeError("MR-02 spec is missing the GOX orifice")

    mdot_fuel = float(spec.operating_point.mdot_fuel_kg_s)
    mdot_ox = float(spec.operating_point.mdot_ox_kg_s)
    mdot_d_hole = mdot_fuel / float(spec.fuel_orifice.count)
    mdot_g_hole = mdot_ox / float(spec.ox_orifice.count)
    a_d = float(spec.fuel_orifice.area_single_m2)
    a_g = float(spec.ox_orifice.area_single_m2)
    rho_d = float(fuel.rho)
    rho_g = float(ox.rho)
    if rho_g <= 0.0 or rho_d <= 0.0:
        raise RuntimeError("non-positive density in MR-02 spec")

    u_d_bulk = mdot_d_hole / (rho_d * a_d)
    u_g_bulk = mdot_g_hole / (rho_g * a_g)
    # rho_ref * u_model^2 = rho_stream * u_bulk^2
    rho_ref = rho_g
    u_d_model = u_d_bulk * math.sqrt(rho_d / rho_ref)
    u_g_model = u_g_bulk * math.sqrt(rho_g / rho_ref)
    j_ratio = (rho_g * u_g_bulk ** 2) / (rho_d * u_d_bulk ** 2)
    # Marker inlet: s * u_model * A = mdot  =>  s = sqrt(rho_stream * rho_ref)
    s_d = math.sqrt(rho_d * rho_ref)
    s_g = math.sqrt(rho_g * rho_ref)
    nu = float(ox.mu) / rho_g
    q_d = spec.fuel_orifice.count * u_d_model * a_d
    q_g = spec.ox_orifice.count * u_g_model * a_g
    q_tot = q_d + q_g
    yf_design = mdot_fuel / (mdot_fuel + mdot_ox)
    return {
        "pc_bar": float(pc_bar),
        "pc_pa": float(spec.operating_point.pc_pa),
        "chamber_radius_m": CHAMBER_RADIUS_M,
        "chamber_id_m": float(spec.operating_point.chamber_id_m),
        "mdot_fuel_kg_s": mdot_fuel,
        "mdot_ox_kg_s": mdot_ox,
        "mdot_diesel_per_hole_kg_s": mdot_d_hole,
        "mdot_gox_per_hole_kg_s": mdot_g_hole,
        "n_diesel_holes": int(spec.fuel_orifice.count),
        "n_gox_holes": int(spec.ox_orifice.count),
        "d_diesel_m": float(spec.fuel_orifice.diameter_m),
        "d_gox_m": float(spec.ox_orifice.diameter_m),
        "area_diesel_m2": a_d,
        "area_gox_m2": a_g,
        "rho_diesel_kg_m3": rho_d,
        "rho_gox_kg_m3": rho_g,
        "rho_ref_kg_m3": rho_ref,
        "nu_m2_s": nu,
        "mu_gox_Pa_s": float(ox.mu),
        "u_diesel_bulk_m_s": u_d_bulk,
        "u_gox_bulk_m_s": u_g_bulk,
        "u_diesel_model_m_s": u_d_model,
        "u_gox_model_m_s": u_g_model,
        "momentum_flux_diesel_Pa": rho_d * u_d_bulk ** 2,
        "momentum_flux_gox_Pa": rho_g * u_g_bulk ** 2,
        "momentum_flux_ratio_J": j_ratio,
        "s_diesel_inlet": s_d,
        "s_gox_inlet": s_g,
        "Q_diesel_m3_s": q_d,
        "Q_gox_m3_s": q_g,
        "Q_total_m3_s": q_tot,
        "sf_equilibrium": mdot_fuel / q_tot,
        "so_equilibrium": mdot_ox / q_tot,
        "Yf_design": yf_design,
        "OF_design": mdot_ox / mdot_fuel,
        "Sc_t": SC_T,
        "of_eps": OF_EPS,
        "T_ox_k": float(spec.operating_point.T_ox_k),
        "fuel_name": fuel.name,
        "ox_name": ox.name,
    }


def _k_omega(speed_m_s: float, length_m: float) -> tuple[float, float, float]:
    intensity = 0.05
    k = 1.5 * (intensity * max(speed_m_s, 1.0e-3)) ** 2
    omega = math.sqrt(k) / ((0.09 ** 0.25) * max(length_m, 1.0e-6))
    nut = k / omega
    return k, omega, nut


def element_inlets(panel_id: str, op: dict[str, Any] | None = None) -> list[dict[str, Any]]:
    """Six inlets: diesel1, diesel2, GOX, each placed at 0 deg and 180 deg."""
    op = op or mixing_operating_point()
    geom = load_angled_panel(panel_id)
    seeds = (
        ("diesel1", geom["H1"], geom["d1"], op["d_diesel_m"], "diesel"),
        ("diesel2", geom["H2"], geom["d2"], op["d_diesel_m"], "diesel"),
        ("gox", geom["G"], geom["d_ox"], op["d_gox_m"], "gox"),
    )
    inlets: list[dict[str, Any]] = []
    for element, angle in ((0, 0.0), (1, 180.0)):
        for name, origin, direction, diameter, stream in seeds:
            o = np.array(origin, dtype=float) if element == 0 else _rot180(np.array(origin, dtype=float))
            d = np.array(direction, dtype=float) if element == 0 else _rot180(np.array(direction, dtype=float))
            d = _unit(d)
            if float(d[2]) <= 0.0:
                raise RuntimeError(f"{panel_id} {name} e{element} does not point downstream")
            radius = 0.5 * float(diameter)
            r_xy = float(np.hypot(o[0], o[1]))
            if r_xy + radius >= op["chamber_radius_m"]:
                raise RuntimeError(
                    f"{panel_id} {name} e{element} exits the chamber: r={r_xy:.4e} m, hole r={radius:.4e} m"
                )
            if stream == "diesel":
                speed = float(op["u_diesel_model_m_s"])
                s_fuel = float(op["s_diesel_inlet"])
                s_ox = 0.0
                mdot = float(op["mdot_diesel_per_hole_kg_s"])
                rho = float(op["rho_diesel_kg_m3"])
                area = float(op["area_diesel_m2"])
            else:
                speed = float(op["u_gox_model_m_s"])
                s_fuel = 0.0
                s_ox = float(op["s_gox_inlet"])
                mdot = float(op["mdot_gox_per_hole_kg_s"])
                rho = float(op["rho_gox_kg_m3"])
                area = float(op["area_gox_m2"])
            k, omega, nut = _k_omega(speed, diameter)
            inlets.append(
                {
                    "name": f"{name}_e{element}",
                    "element": element,
                    "angle_deg": angle,
                    "stream": stream,
                    "origin_m": o,
                    "direction": d,
                    "radius_m": radius,
                    "diameter_m": float(diameter),
                    "speed_m_s": speed,
                    "velocity_m_s": speed * d,
                    "s_fuel": s_fuel,
                    "s_ox": s_ox,
                    "Yf_inlet": 1.0 if stream == "diesel" else 0.0,
                    "mdot_design_kg_s": mdot,
                    "rho_kg_m3": rho,
                    "area_geom_m2": area,
                    "k": k,
                    "omega": omega,
                    "nut": nut,
                }
            )
    for i, a in enumerate(inlets):
        for b in inlets[i + 1 :]:
            dist = float(np.linalg.norm(a["origin_m"] - b["origin_m"]))
            if dist <= a["radius_m"] + b["radius_m"]:
                raise RuntimeError(f"inlets {a['name']} and {b['name']} overlap (dist={dist:.4e} m)")
    return inlets


def _orient_outward(verts: list[np.ndarray], ids: tuple[int, int, int, int], interior: np.ndarray) -> tuple[int, int, int, int]:
    p = [verts[i] for i in ids]
    normal = np.cross(p[1] - p[0], p[2] - p[0])
    midpoint = 0.25 * (p[0] + p[1] + p[2] + p[3])
    if float(np.dot(normal, midpoint - interior)) < 0.0:
        ids = (ids[0], ids[3], ids[2], ids[1])
    return ids


def _face_str(ids: tuple[int, int, int, int]) -> str:
    return f"({ids[0]} {ids[1]} {ids[2]} {ids[3]})"


def _hex_jacobian(verts: list[np.ndarray], ids: tuple[int, ...]) -> float:
    p = [verts[i] for i in ids]
    return float(np.dot(p[1] - p[0], np.cross(p[3] - p[0], p[4] - p[0])))


def _cylinder_blockmesh(length_m: float, radius_m: float) -> str:
    """Five-block butterfly cylinder. Axial grading is fine at z = 0."""
    a = _A_OVER_R * radius_m
    s = radius_m / math.sqrt(2.0)
    z0, z1 = 0.0, float(length_m)

    def p(x: float, y: float, z: float) -> np.ndarray:
        return np.array([x, y, z], dtype=float)

    verts = [
        p(-a, -a, z0), p(a, -a, z0), p(a, a, z0), p(-a, a, z0),
        p(-s, -s, z0), p(s, -s, z0), p(s, s, z0), p(-s, s, z0),
        p(-a, -a, z1), p(a, -a, z1), p(a, a, z1), p(-a, a, z1),
        p(-s, -s, z1), p(s, -s, z1), p(s, s, z1), p(-s, s, z1),
    ]
    hexes = [
        (0, 1, 2, 3, 8, 9, 10, 11, _NI, _NI, _NZ, 1.0, 1.0, _GZ),
        (1, 0, 4, 5, 9, 8, 12, 13, _NI, _NR, _NZ, 1.0, 1.0, _GZ),
        (2, 1, 5, 6, 10, 9, 13, 14, _NI, _NR, _NZ, 1.0, 1.0, _GZ),
        (3, 2, 6, 7, 11, 10, 14, 15, _NI, _NR, _NZ, 1.0, 1.0, _GZ),
        (0, 3, 7, 4, 8, 11, 15, 12, _NI, _NR, _NZ, 1.0, 1.0, _GZ),
    ]
    for h in hexes:
        jac = _hex_jacobian(verts, h[:8])
        if jac <= 0.0:
            raise RuntimeError(f"inverted blockMesh hex {h[:8]} jacobian {jac}")

    interior = np.array([0.0, 0.0, 0.5 * length_m])
    raw_faces = {
        "injectorFace": [(0, 1, 2, 3), (1, 0, 4, 5), (2, 1, 5, 6), (3, 2, 6, 7), (0, 3, 7, 4)],
        "outlet": [(8, 9, 10, 11), (9, 8, 12, 13), (10, 9, 13, 14), (11, 10, 14, 15), (8, 11, 15, 12)],
        "chamberWall": [(4, 5, 13, 12), (5, 6, 14, 13), (6, 7, 15, 14), (7, 4, 12, 15)],
    }
    faces = {
        name: [_orient_outward(verts, ids, interior) for ids in group]
        for name, group in raw_faces.items()
    }

    arc_mids = [
        (4, 5, (0.0, -radius_m, z0)),
        (5, 6, (radius_m, 0.0, z0)),
        (6, 7, (0.0, radius_m, z0)),
        (7, 4, (-radius_m, 0.0, z0)),
        (12, 13, (0.0, -radius_m, z1)),
        (13, 14, (radius_m, 0.0, z1)),
        (14, 15, (0.0, radius_m, z1)),
        (15, 12, (-radius_m, 0.0, z1)),
    ]
    vert_lines = "\n".join(f"    ({v[0]:.8e} {v[1]:.8e} {v[2]:.8e})" for v in verts)
    hex_lines = "\n".join(
        f"    hex ({' '.join(str(i) for i in h[:8])}) ({h[8]} {h[9]} {h[10]}) simpleGrading ({h[11]} {h[12]} {h[13]})"
        for h in hexes
    )
    edge_lines = "\n".join(
        f"    arc {a} {b} ({m[0]:.8e} {m[1]:.8e} {m[2]:.8e})" for a, b, m in arc_mids
    )
    def patch_block(name: str, ptype: str) -> str:
        body = "\n".join(f"        {_face_str(ids)}" for ids in faces[name])
        return f"    {name}\n    {{\n        type {ptype};\n        faces\n        (\n{body}\n        );\n    }}"

    return (
        foam_header("dictionary", "blockMeshDict", "system")
        + "scale 1;\n\n"
        + f"vertices\n(\n{vert_lines}\n);\n\n"
        + f"blocks\n(\n{hex_lines}\n);\n\n"
        + f"edges\n(\n{edge_lines}\n);\n\n"
        + "boundary\n(\n"
        + patch_block("injectorFace", "wall") + "\n"
        + patch_block("outlet", "patch") + "\n"
        + patch_block("chamberWall", "wall") + "\n"
        + ");\n\nmergePatchPairs ();\n"
    )


def _topo_and_create(inlets: list[dict[str, Any]]) -> tuple[str, str]:
    actions = ["actions\n("]
    patches = ["pointSync false;\npatches\n("]
    for inlet in inlets:
        set_name = f"{inlet['name']}Faces"
        direction = inlet["direction"]
        origin = inlet["origin_m"]
        p1 = origin - 0.008 * direction
        p2 = origin + 0.008 * direction
        actions.append(
            "    {\n"
            f"        name {set_name};\n"
            "        type faceSet;\n"
            "        action new;\n"
            "        source cylinderToFace;\n"
            "        sourceInfo\n"
            "        {\n"
            f"            p1 ({p1[0]:.8e} {p1[1]:.8e} {p1[2]:.8e});\n"
            f"            p2 ({p2[0]:.8e} {p2[1]:.8e} {p2[2]:.8e});\n"
            f"            radius {inlet['radius_m']:.8e};\n"
            "        }\n"
            "    }\n"
            "    {\n"
            f"        name {set_name};\n"
            "        type faceSet;\n"
            "        action subset;\n"
            "        source patchToFace;\n"
            "        sourceInfo { name injectorFace; }\n"
            "    }\n"
        )
        patches.append(
            "    {\n"
            f"        name {inlet['name']};\n"
            "        patchInfo { type patch; }\n"
            "        constructFrom set;\n"
            f"        set {set_name};\n"
            "    }\n"
        )
    actions.append(");\n")
    patches.append(");\n")
    topo = foam_header("dictionary", "topoSetDict", "system") + "".join(actions)
    create = foam_header("dictionary", "createPatchDict", "system") + "".join(patches)
    return topo, create


def _flow_fvschemes() -> str:
    return (
        foam_header("dictionary", "fvSchemes", "system")
        + "ddtSchemes { default steadyState; }\n"
        + "gradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; }\n"
        + "divSchemes\n{\n"
        + "    default none;\n"
        + "    div(phi,U) bounded Gauss linearUpwindV grad(U);\n"
        + "    div(phi,k) bounded Gauss limitedLinear 1;\n"
        + "    div(phi,omega) bounded Gauss limitedLinear 1;\n"
        + "    div(phi,T) bounded Gauss limitedLinear 1;\n"
        + "    div((nuEff*dev2(T(grad(U))))) Gauss linear;\n"
        + "}\n"
        + "laplacianSchemes { default Gauss linear corrected; }\n"
        + "interpolationSchemes { default linear; }\n"
        + "snGradSchemes { default corrected; }\n"
        + "wallDist { method meshWave; }\n"
    )


def _flow_fvsolution() -> str:
    return (
        foam_header("dictionary", "fvSolution", "system")
        + "solvers\n{\n"
        + "    p { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.05; }\n"
        + "    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-7; relTol 0.1; }\n"
        + "    k { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-7; relTol 0.1; }\n"
        + "    omega { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-7; relTol 0.1; }\n"
        + "    T { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0.01; }\n"
        + "}\n"
        + "SIMPLE\n{\n"
        + "    nNonOrthogonalCorrectors 1;\n"
        + "    consistent yes;\n"
        + "}\n"
        + "relaxationFactors\n{\n"
        + "    fields { p 0.3; }\n"
        + "    equations { U 0.6; k 0.5; omega 0.5; T 0.9; }\n"
        + "}\n"
    )


def _control(
    application: str,
    end_time: int,
    write_interval: int,
    start_time: int = 0,
    start_from: str = "startTime",
    purge_write: int = 0,
) -> str:
    return (
        foam_header("dictionary", "controlDict", "system")
        + f"application {application};\n"
        + f"startFrom {start_from};\n"
        + f"startTime {start_time};\n"
        + "stopAt endTime;\n"
        + f"endTime {end_time};\n"
        + "deltaT 1;\n"
        + "writeControl timeStep;\n"
        + f"writeInterval {write_interval};\n"
        + f"purgeWrite {purge_write};\n"
        + "writeFormat ascii;\n"
        + "writePrecision 8;\n"
        + "writeCompression off;\n"
        + "timeFormat general;\n"
        + "timePrecision 8;\n"
    )


def _decompose(n_procs: int) -> str:
    # Scotch is not built in this Debian OpenFOAM. Split in x so the 0 deg
    # and 180 deg elements fall on opposite ranks when n_procs is 2.
    nx = max(int(n_procs), 1)
    return (
        foam_header("dictionary", "decomposeParDict", "system")
        + f"numberOfSubdomains {n_procs};\n"
        + "method hierarchical;\n"
        + f"hierarchicalCoeffs {{ n ({nx} 1 1); delta 0.001; order xyz; }}\n"
    )


def _scalar_field(name: str, internal: float, inlets: list[dict[str, Any]], key: str) -> str:
    lines = [
        foam_header("volScalarField", name, "0"),
        "dimensions [0 0 0 0 0 0 0];\n",
        f"internalField uniform {_fmt(internal)};\n",
        "boundaryField\n{\n",
    ]
    for inlet in inlets:
        lines.append(
            f"    {inlet['name']} {{ type fixedValue; value uniform {_fmt(float(inlet[key]))}; }}\n"
        )
    lines.append("    injectorFace { type zeroGradient; }\n")
    lines.append("    chamberWall { type zeroGradient; }\n")
    lines.append(
        f"    outlet {{ type inletOutlet; inletValue uniform {_fmt(internal)}; value uniform {_fmt(internal)}; }}\n"
    )
    lines.append("}\n")
    return "".join(lines)


def _vector_field_u(inlets: list[dict[str, Any]], u_bulk: float) -> str:
    lines = [
        foam_header("volVectorField", "U", "0"),
        "dimensions [0 1 -1 0 0 0 0];\n",
        f"internalField uniform (0 0 {_fmt(u_bulk)});\n",
        "boundaryField\n{\n",
    ]
    for inlet in inlets:
        lines.append(
            f"    {inlet['name']} {{ type fixedValue; value uniform {_vec(inlet['velocity_m_s'])}; }}\n"
        )
    lines.append("    injectorFace { type noSlip; }\n")
    lines.append("    chamberWall { type noSlip; }\n")
    lines.append("    outlet { type pressureInletOutletVelocity; value uniform (0 0 0); }\n")
    lines.append("}\n")
    return "".join(lines)


def _scalar_bc_flow(name: str, dims: str, internal: float, inlets: list[dict[str, Any]], inlet_key: str, wall_type: str) -> str:
    lines = [
        foam_header("volScalarField", name, "0"),
        f"dimensions {dims};\n",
        f"internalField uniform {_fmt(internal)};\n",
        "boundaryField\n{\n",
    ]
    for inlet in inlets:
        val = float(inlet[inlet_key])
        if wall_type == "calculated_inlet":
            lines.append(f"    {inlet['name']} {{ type calculated; value uniform {_fmt(val)}; }}\n")
        else:
            lines.append(f"    {inlet['name']} {{ type fixedValue; value uniform {_fmt(val)}; }}\n")
    if name == "p":
        lines.append("    injectorFace { type zeroGradient; }\n")
        lines.append("    chamberWall { type zeroGradient; }\n")
        lines.append("    outlet { type fixedValue; value uniform 0; }\n")
    elif name == "nut":
        lines.append("    injectorFace { type nutkWallFunction; value uniform 0; }\n")
        lines.append("    chamberWall { type nutkWallFunction; value uniform 0; }\n")
        lines.append(f"    outlet {{ type calculated; value uniform {_fmt(internal)}; }}\n")
    elif name == "k":
        lines.append(f"    injectorFace {{ type kqRWallFunction; value uniform {_fmt(internal)}; }}\n")
        lines.append(f"    chamberWall {{ type kqRWallFunction; value uniform {_fmt(internal)}; }}\n")
        lines.append(
            f"    outlet {{ type inletOutlet; inletValue uniform {_fmt(internal)}; value uniform {_fmt(internal)}; }}\n"
        )
    elif name == "omega":
        lines.append(f"    injectorFace {{ type omegaWallFunction; value uniform {_fmt(internal)}; }}\n")
        lines.append(f"    chamberWall {{ type omegaWallFunction; value uniform {_fmt(internal)}; }}\n")
        lines.append(
            f"    outlet {{ type inletOutlet; inletValue uniform {_fmt(internal)}; value uniform {_fmt(internal)}; }}\n"
        )
    else:
        raise ValueError(name)
    lines.append("}\n")
    return "".join(lines)


def build_chamber_mixing_case(
    case_dir: Path,
    panel_id: str,
    op: dict[str, Any] | None = None,
    length_m: float = DEFAULT_LENGTH_M,
    n_procs: int = 2,
    flow_iters: int = 250,
    dt_m2_s: float | None = None,
) -> dict[str, Any]:
    """Write a ready-to-mesh simpleFoam + scalarTransportFoam case for one panel."""
    if panel_id not in PANELS and panel_id not in ("a", "c", "e", "d", "f"):
        raise KeyError(panel_id)
    op = op or mixing_operating_point()
    geom = load_angled_panel(panel_id)
    inlets = element_inlets(panel_id, op)
    length_m = float(length_m)
    if not (0.060 - 1e-9) <= length_m <= (0.080 + 1e-9):
        raise ValueError(f"chamber length {length_m} m is outside 60-80 mm")
    if max(Z_STATIONS_M) >= length_m:
        raise ValueError("axial stations must lie inside the chamber")

    nu = float(op["nu_m2_s"])
    # Placeholder DT is molecular-scale. The driver overwrites it with nut/Sc_t
    # after simpleFoam. A positive DT is required for the dictionary to parse.
    dt = float(dt_m2_s) if dt_m2_s is not None else nu / SC_T
    area = math.pi * op["chamber_radius_m"] ** 2
    u_bulk = float(op["Q_total_m3_s"]) / area
    k_int, omega_int, nut_int = _k_omega(u_bulk, 0.07 * 2.0 * op["chamber_radius_m"])

    topo, create = _topo_and_create(inlets)
    files: dict[str, str] = {
        "system/blockMeshDict": _cylinder_blockmesh(length_m, float(op["chamber_radius_m"])),
        "system/topoSetDict": topo,
        "system/createPatchDict": create,
        "system/controlDict": _control("simpleFoam", flow_iters, flow_iters),
        "system/fvSchemes": _flow_fvschemes(),
        "system/fvSolution": _flow_fvsolution(),
        "system/decomposeParDict": _decompose(max(int(n_procs), 1)),
        "constant/transportProperties": (
            foam_header("dictionary", "transportProperties", "constant")
            + "transportModel Newtonian;\n"
            + f"nu [0 2 -1 0 0 0 0] {_fmt(nu)};\n"
            + f"DT [0 2 -1 0 0 0 0] {_fmt(dt)};\n"
        ),
        "constant/turbulenceProperties": (
            foam_header("dictionary", "turbulenceProperties", "constant")
            + "simulationType RAS;\n"
            + "RAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }\n"
        ),
        "0/U": _vector_field_u(inlets, u_bulk),
        "0/p": _scalar_bc_flow("p", "[0 2 -2 0 0 0 0]", 0.0, inlets, "k", "fixed"),
        "0/k": _scalar_bc_flow("k", "[0 2 -2 0 0 0 0]", k_int, inlets, "k", "fixed"),
        "0/omega": _scalar_bc_flow("omega", "[0 0 -1 0 0 0 0]", omega_int, inlets, "omega", "fixed"),
        "0/nut": _scalar_bc_flow("nut", "[0 2 -1 0 0 0 0]", nut_int, inlets, "nut", "calculated_inlet"),
        "0/T": _scalar_field("T", float(op["sf_equilibrium"]), inlets, "s_fuel"),
    }
    # p inlets are zeroGradient, not fixedValue. _scalar_bc_flow writes fixedValue
    # from the "k" key for non-special names. Rebuild p explicitly.
    p_lines = [
        foam_header("volScalarField", "p", "0"),
        "dimensions [0 2 -2 0 0 0 0];\n",
        "internalField uniform 0;\n",
        "boundaryField\n{\n",
    ]
    for inlet in inlets:
        p_lines.append(f"    {inlet['name']} {{ type zeroGradient; }}\n")
    p_lines.append("    injectorFace { type zeroGradient; }\n")
    p_lines.append("    chamberWall { type zeroGradient; }\n")
    p_lines.append("    outlet { type fixedValue; value uniform 0; }\n}\n")
    files["0/p"] = "".join(p_lines)

    case_dir = write_case_files(
        Path(case_dir),
        files,
        solver="simpleFoam",
        use_topo_set=True,
        n_procs=max(int(n_procs), 1),
    )
    allrun = case_dir / "Allrun"
    allrun.write_text(
        "#!/bin/bash\n"
        "set -e\n"
        'cd "$(dirname "$0")" || exit 1\n'
        "if [ -f /usr/share/openfoam/etc/controlDict ]; then\n"
        "    export WM_PROJECT_DIR=/usr/share/openfoam\n"
        "    export FOAM_ETC=/usr/share/openfoam/etc\n"
        "else\n"
        "    for rc in /usr/lib/openfoam/openfoam*/etc/bashrc /opt/openfoam*/etc/bashrc; do\n"
        '        if [ -f "$rc" ]; then source "$rc"; break; fi\n'
        "    done\n"
        "fi\n"
        "blockMesh > log.blockMesh 2>&1\n"
        "topoSet > log.topoSet 2>&1\n"
        "createPatch -overwrite > log.createPatch 2>&1\n"
        "checkMesh > log.checkMesh 2>&1\n"
        + (
            f"decomposePar -force > log.decomposePar 2>&1\n"
            f"mpirun -np {int(n_procs)} simpleFoam -parallel -noFunctionObjects > log.simpleFoam 2>&1\n"
            "reconstructPar -latestTime > log.reconstructPar 2>&1\n"
            if int(n_procs) > 1
            else "simpleFoam -noFunctionObjects > log.simpleFoam 2>&1\n"
        )
        + "echo 'scalarTransportFoam is launched by the Python driver after DT is set from nut'\n"
    )
    allrun.chmod(0o755)

    return {
        "case_dir": str(case_dir),
        "panel_id": panel_id,
        "row_key": geom["row_key"],
        "theta_half_deg": float(geom["theta_half_deg"]),
        "graze_deg": float(geom["graze_deg"]),
        "s_b_m": float(geom["s_b_m"]),
        "length_m": length_m,
        "radius_m": float(op["chamber_radius_m"]),
        "n_procs": int(n_procs),
        "flow_iters": int(flow_iters),
        "n_inlets": len(inlets),
        "inlet_names": [i["name"] for i in inlets],
        "cells_target": (_NI * _NI + 4 * _NI * _NR) * _NZ,
        "u_bulk_m_s": u_bulk,
        "DT_placeholder_m2_s": dt,
        "momentum_flux_ratio_J": float(op["momentum_flux_ratio_J"]),
    }


def read_mesh_fields(case_dir: Path) -> dict[str, Any]:
    """Cell centers, volumes, and face geometry from an ASCII hex mesh."""
    poly = Path(case_dir) / "constant/polyMesh"
    pt_txt = (poly / "points").read_text()
    pm = re.search(r"\n(\d+)\s*\n\((.*?)\n\)", pt_txt, re.S)
    if not pm:
        raise ValueError(f"cannot parse points in {case_dir}")
    n_pts = int(pm.group(1))
    pts = np.fromstring(pm.group(2).replace("(", " ").replace(")", " "), sep=" ").reshape(n_pts, 3)

    f_txt = (poly / "faces").read_text()
    fm = re.search(r"\n(\d+)\s*\n\((.*?)\n\)", f_txt, re.S)
    if not fm:
        raise ValueError(f"cannot parse faces in {case_dir}")
    n_faces = int(fm.group(1))
    body = fm.group(2)
    raw = np.fromstring(body.replace("(", " ").replace(")", " "), dtype=int, sep=" ")
    if raw.size != n_faces * 5 or not np.all(raw[::5] == 4):
        raise ValueError(f"mesh in {case_dir} is not an all-quad mesh")
    quads = raw.reshape(n_faces, 5)[:, 1:]
    p0 = pts[quads[:, 0]]
    p1 = pts[quads[:, 1]]
    p2 = pts[quads[:, 2]]
    p3 = pts[quads[:, 3]]
    sf = 0.5 * np.cross(p2 - p0, p3 - p1)
    cf = 0.25 * (p0 + p1 + p2 + p3)

    owner = read_owner(case_dir)
    n_txt = (poly / "neighbour").read_text()
    nm = re.search(r"\n(\d+)\s*\n\((.*?)\)", n_txt, re.S)
    if not nm:
        raise ValueError(f"cannot parse neighbour in {case_dir}")
    neighbour = np.fromstring(nm.group(2), dtype=int, sep=" ")
    n_int = int(neighbour.size)
    n_cells = int(max(int(owner.max()), int(neighbour.max()) if neighbour.size else 0)) + 1

    vol = np.zeros(n_cells)
    contrib = np.einsum("ij,ij->i", cf[:n_int], sf[:n_int]) / 3.0
    np.add.at(vol, owner[:n_int], contrib)
    np.add.at(vol, neighbour, -contrib)
    if n_faces > n_int:
        contrib_b = np.einsum("ij,ij->i", cf[n_int:], sf[n_int:]) / 3.0
        np.add.at(vol, owner[n_int:], contrib_b)
    if float(vol.sum()) < 0.0:
        vol *= -1.0
    if np.any(vol <= 0.0):
        # A few inverted signs from a face-order mismatch: fall back to |V|
        # only if the absolute sum still matches the cylinder. The caller checks.
        vol = np.abs(vol)

    centers = np.zeros((n_cells, 3))
    counts = np.zeros(n_cells)
    np.add.at(centers, owner, cf)
    np.add.at(counts, owner, 1.0)
    np.add.at(centers, neighbour, cf[:n_int])
    np.add.at(counts, neighbour, 1.0)
    centers /= np.maximum(counts[:, None], 1.0)
    return {
        "centers": centers,
        "volumes": vol,
        "owner": owner,
        "n_internal": n_int,
        "n_cells": n_cells,
    }


def analytical_chamber_volume(length_m: float, radius_m: float = CHAMBER_RADIUS_M) -> float:
    return math.pi * radius_m ** 2 * float(length_m)


def mesh_inlet_report(case_dir: Path, panel_id: str, op: dict[str, Any] | None = None) -> dict[str, Any]:
    """Prescribed mass flow from the meshed inlet area and the fixed velocity."""
    op = op or mixing_operating_point()
    inlets = element_inlets(panel_id, op)
    binfo = read_boundary_info(case_dir)
    rows = []
    for inlet in inlets:
        name = inlet["name"]
        if name not in binfo:
            raise RuntimeError(f"inlet patch {name} missing from {case_dir}")
        n_faces, _ = binfo[name]
        if n_faces < 1:
            raise RuntimeError(f"inlet patch {name} has no faces")
        # Flat z=0 faces: geometric area equals the horizontal area.
        from ..openfoam import read_patch_area

        area = float(read_patch_area(case_dir, name))
        uz = float(inlet["velocity_m_s"][2])
        q = uz * area
        s = float(inlet["s_fuel"] + inlet["s_ox"])
        mdot = s * q
        rows.append(
            {
                "name": name,
                "stream": inlet["stream"],
                "element": inlet["element"],
                "angle_deg": inlet["angle_deg"],
                "n_faces": int(n_faces),
                "origin_m": [float(x) for x in inlet["origin_m"]],
                "direction": [float(x) for x in inlet["direction"]],
                "area_patch_m2": area,
                "area_geom_m2": float(inlet["area_geom_m2"]),
                "Q_imposed_m3_s": q,
                "mdot_imposed_kg_s": mdot,
                "mdot_design_kg_s": float(inlet["mdot_design_kg_s"]),
                "Yf_inlet": float(inlet["Yf_inlet"]),
            }
        )
    mdot_d = sum(r["mdot_imposed_kg_s"] for r in rows if r["stream"] == "diesel")
    mdot_g = sum(r["mdot_imposed_kg_s"] for r in rows if r["stream"] == "gox")
    return {
        "inlets": rows,
        "mdot_diesel_imposed_kg_s": mdot_d,
        "mdot_gox_imposed_kg_s": mdot_g,
        "mdot_diesel_design_kg_s": float(op["mdot_fuel_kg_s"]),
        "mdot_gox_design_kg_s": float(op["mdot_ox_kg_s"]),
        "momentum_flux_diesel_Pa": float(op["momentum_flux_diesel_Pa"]),
        "momentum_flux_gox_Pa": float(op["momentum_flux_gox_Pa"]),
        "momentum_flux_ratio_J": float(op["momentum_flux_ratio_J"]),
    }


def _set_dt(case_dir: Path, nu: float, dt: float) -> None:
    text = (
        foam_header("dictionary", "transportProperties", "constant")
        + "transportModel Newtonian;\n"
        + f"nu [0 2 -1 0 0 0 0] {_fmt(nu)};\n"
        + f"DT [0 2 -1 0 0 0 0] {_fmt(dt)};\n"
    )
    (Path(case_dir) / "constant/transportProperties").write_text(text)


def _write_scalar_controls(case_dir: Path, start: int, n_iter: int) -> None:
    end = start + n_iter
    (Path(case_dir) / "system/controlDict").write_text(
        _control("scalarTransportFoam", end, end, start_time=start, start_from="startTime")
    )
    # Scalar pass: no residualControl on fields this solver does not update.
    (Path(case_dir) / "system/fvSolution").write_text(
        foam_header("dictionary", "fvSolution", "system")
        + "solvers\n{\n"
        + "    T { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }\n"
        + "}\n"
        + "SIMPLE\n{\n"
        + "    nNonOrthogonalCorrectors 1;\n"
        + "    consistent no;\n"
        + "}\n"
        + "relaxationFactors\n{\n"
        + "    fields { }\n"
        + "    equations { T 0.9; }\n"
        + "}\n"
    )


def _time_name(value: float) -> str:
    """Match OpenFOAM 'general' time-directory naming used by our controlDict."""
    text = f"{value:.8g}"
    if text.endswith(".0"):
        text = text[:-2]
    return text


def prepare_mesh(case_dir: Path, of_env: Any) -> dict[str, Any]:
    """blockMesh, topoSet, createPatch, checkMesh. Returns checkMesh info."""
    rc, log = run_foam_cmd(case_dir, ["blockMesh"], "log.blockMesh", of_env, timeout_s=180)
    if rc != 0:
        raise RuntimeError(f"blockMesh failed in {case_dir}:\n{log[-1500:]}")
    rc, log = run_foam_cmd(case_dir, ["topoSet"], "log.topoSet", of_env, timeout_s=180)
    if rc != 0:
        raise RuntimeError(f"topoSet failed in {case_dir}:\n{log[-1500:]}")
    rc, log = run_foam_cmd(case_dir, ["createPatch", "-overwrite"], "log.createPatch", of_env, timeout_s=180)
    if rc != 0:
        raise RuntimeError(f"createPatch failed in {case_dir}:\n{log[-1500:]}")
    rc, log = run_foam_cmd(case_dir, ["checkMesh"], "log.checkMesh", of_env, timeout_s=180)
    info = parse_check_mesh(log)
    if rc != 0 or not info["ok"]:
        raise RuntimeError(f"checkMesh failed in {case_dir}: {info}\n{log[-1500:]}")
    return info


def solve_flow(
    case_dir: Path,
    of_env: Any,
    n_procs: int,
    flow_iters: int,
) -> dict[str, Any]:
    """Run simpleFoam for a fixed iteration count and return residual summary."""
    case_dir = Path(case_dir)
    (case_dir / "system/controlDict").write_text(_control("simpleFoam", flow_iters, flow_iters))
    if n_procs > 1:
        rc, log = run_foam_cmd(case_dir, ["decomposePar", "-force"], "log.decomposePar", of_env, timeout_s=180)
        if rc != 0:
            raise RuntimeError(f"decomposePar failed:\n{log[-1500:]}")
        cmd = ["mpirun", "-np", str(n_procs), "simpleFoam", "-parallel", "-noFunctionObjects"]
        rc, log = run_foam_cmd(case_dir, cmd, "log.simpleFoam", of_env, timeout_s=900)
        if rc != 0:
            raise RuntimeError(f"simpleFoam failed:\n{log[-2000:]}")
        rc, log_r = run_foam_cmd(
            case_dir, ["reconstructPar", "-latestTime"], "log.reconstructPar", of_env, timeout_s=180
        )
        if rc != 0:
            raise RuntimeError(f"reconstructPar failed:\n{log_r[-1500:]}")
        for proc in case_dir.glob("processor*"):
            if proc.is_dir():
                shutil.rmtree(proc)
    else:
        cmd = ["simpleFoam", "-noFunctionObjects"]
        rc, log = run_foam_cmd(case_dir, cmd, "log.simpleFoam", of_env, timeout_s=700)
        if rc != 0:
            raise RuntimeError(f"simpleFoam failed:\n{log[-2000:]}")
    parsed = parse_solver_log(log)
    final = parsed["final_residuals"]
    limits = {"p": 2.5e-3, "Ux": 1.0e-3, "Uy": 1.0e-3, "Uz": 1.0e-3, "k": 1.0e-3, "omega": 1.0e-3}
    converged = bool(final) and all(final.get(k, 1.0) <= lim for k, lim in limits.items())
    return {
        "iterations": parsed["iterations"],
        "final_residuals": final,
        "continuity_sum_local": parsed["continuity_sum_local"],
        "continuity_global": parsed["continuity_global"],
        "execution_time_s": parsed["execution_time_s"],
        "converged": converged,
        "time_dir": latest_time_dir(case_dir).name,
    }


def solve_scalar(
    case_dir: Path,
    of_env: Any,
    start_time: int,
    n_iter: int,
    internal: float,
    inlets: list[dict[str, Any]],
    key: str,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Transport one marker. Returns the final internal field and residual info."""
    case_dir = Path(case_dir)
    start_name = _time_name(float(start_time))
    src = case_dir / start_name
    if not src.is_dir():
        raise FileNotFoundError(f"flow time {start_name} missing in {case_dir}")
    end = start_time + n_iter
    end_dir = case_dir / _time_name(float(end))
    if end_dir.exists():
        shutil.rmtree(end_dir)
    (src / "T").write_text(_scalar_field("T", internal, inlets, key).replace('location    "0";\n', f'location    "{start_name}";\n'))
    _write_scalar_controls(case_dir, start_time, n_iter)
    rc, log = run_foam_cmd(
        case_dir, ["scalarTransportFoam", "-noFunctionObjects"], "log.scalarTransportFoam", of_env, timeout_s=300
    )
    if rc != 0:
        raise RuntimeError(f"scalarTransportFoam failed:\n{log[-2000:]}")
    parsed = parse_solver_log(log)
    field = read_internal_scalar(end_dir / "T")
    info = {
        "iterations": parsed["iterations"],
        "final_residual_T": parsed["final_residuals"].get("T"),
        "execution_time_s": parsed["execution_time_s"],
        "time_dir": end_dir.name,
        "min": float(np.min(field)),
        "max": float(np.max(field)),
    }
    return field, info


def _volume_stats(values: np.ndarray, volumes: np.ndarray) -> tuple[float, float]:
    w = np.maximum(volumes, 0.0)
    total = float(w.sum())
    if total <= 0.0:
        raise RuntimeError("zero cell volume in statistics")
    mean = float(np.sum(values * w) / total)
    var = float(np.sum((values - mean) ** 2 * w) / total)
    return mean, math.sqrt(max(var, 0.0))


def local_of(yf: np.ndarray, eps: float = OF_EPS) -> np.ndarray:
    return (1.0 - yf) / np.maximum(yf, eps)


def extract_profiles(
    centers: np.ndarray,
    volumes: np.ndarray,
    yf: np.ndarray,
    wall_cells: np.ndarray,
    stations: tuple[float, ...] = Z_STATIONS_M,
    half_width: float = SLAB_HALF_WIDTH_M,
    eps: float = OF_EPS,
) -> dict[str, Any]:
    """Axial mixing uniformity and wall-adjacent O/F at the requested stations."""
    z = centers[:, 2]
    r = np.hypot(centers[:, 0], centers[:, 1])
    of_all = local_of(yf, eps)
    axial = []
    wall = []
    for z_s in stations:
        slab = np.abs(z - z_s) <= half_width
        if int(slab.sum()) < 8:
            # Downstream cells are graded coarser than the 5 mm station pitch.
            slab = np.abs(z - z_s) <= max(half_width, 0.004)
        if int(slab.sum()) < 1:
            raise RuntimeError(f"no cells in slab z={z_s}")
        mean_y, rms = _volume_stats(yf[slab], volumes[slab])
        rms0 = math.sqrt(max(mean_y * (1.0 - mean_y), 0.0))
        if rms0 < 1.0e-12:
            mixing = 1.0 if rms < 1.0e-12 else 0.0
        else:
            mixing = 1.0 - rms / rms0
        mean_of = float(np.sum(of_all[slab] * volumes[slab]) / np.sum(volumes[slab]))
        axial.append(
            {
                "z_m": float(z_s),
                "z_mm": float(z_s * 1.0e3),
                "n_cells": int(slab.sum()),
                "mean_Yf": mean_y,
                "rms_Yf": rms,
                "rms_0": rms0,
                "mixing_index": mixing,
                "mean_local_OF": mean_of,
                "OF_of_mean_Yf": (1.0 - mean_y) / max(mean_y, eps),
            }
        )
        wsel = wall_cells[np.abs(z[wall_cells] - float(z_s)) <= max(half_width, 0.004)]
        if wsel.size < 4:
            raise RuntimeError(f"no wall cells near z={z_s}")
        of_w = of_all[wsel]
        theta = np.degrees(np.arctan2(centers[wsel, 1], centers[wsel, 0]))
        bins = np.linspace(-180.0, 180.0, 13)
        bin_id = np.clip(np.digitize(theta, bins) - 1, 0, 11)
        bin_mean = []
        bin_center = []
        for b in range(12):
            mask = bin_id == b
            bin_center.append(float(-165.0 + 30.0 * b))
            if int(mask.sum()) == 0:
                bin_mean.append(None)
            else:
                bin_mean.append(float(np.average(of_w[mask], weights=volumes[wsel][mask])))
        present = [v for v in bin_mean if v is not None]
        wall.append(
            {
                "z_m": float(z_s),
                "z_mm": float(z_s * 1.0e3),
                "n_cells": int(wsel.size),
                "mean_r_m": float(np.average(r[wsel], weights=volumes[wsel])),
                "mean_OF": float(np.average(of_w, weights=volumes[wsel])),
                "max_OF": float(np.max(of_w)),
                "p95_OF": float(np.percentile(of_w, 95)),
                "azimuth_std_OF": float(np.std(present)) if len(present) > 1 else 0.0,
                "azimuth_bin_center_deg": bin_center,
                "azimuth_mean_OF": bin_mean,
            }
        )
    return {
        "axial": axial,
        "wall_of": wall,
        "Yf_min": float(np.min(yf)),
        "Yf_max": float(np.max(yf)),
        "Yf_mean": float(np.sum(yf * volumes) / np.sum(volumes)),
    }


def wall_cell_ids(case_dir: Path, owner: np.ndarray) -> np.ndarray:
    binfo = read_boundary_info(case_dir)
    if "chamberWall" not in binfo:
        raise RuntimeError("chamberWall patch missing")
    n_f, s_f = binfo["chamberWall"]
    cells = np.unique(owner[s_f : s_f + n_f])
    if cells.size < 10:
        raise RuntimeError("chamberWall has too few owner cells")
    return cells


def write_vol_scalar(path: Path, name: str, values: np.ndarray, case_dir: Path) -> None:
    """Write an ASCII volScalarField that reuses the latest boundary types of T."""
    binfo = read_boundary_info(case_dir)
    # Uniform zeroGradient is enough for a post-processed derived field.
    body = [
        foam_header("volScalarField", name, str(path.parent.name)),
        "dimensions [0 0 0 0 0 0 0];\n",
        f"internalField nonuniform List<scalar>\n{values.size}\n(\n",
    ]
    body.append("\n".join(f"{float(v):.8e}" for v in values))
    body.append("\n);\nboundaryField\n{\n")
    for patch in binfo:
        body.append(f"    {patch} {{ type zeroGradient; }}\n")
    body.append("}\n")
    path.write_text("".join(body))


def phi_inflow(case_dir: Path, time_dir: Path, patch: str) -> float:
    """Volume inflow (m^3/s). phi is outward-positive; a uniform value is per face."""
    phi = read_patch_flux(time_dir / "phi", patch)
    n_faces, _ = read_boundary_info(case_dir)[patch]
    if phi.size == 1 and n_faces > 1:
        phi = np.full(n_faces, float(phi[0]))
    return float(-np.sum(phi))


def parse_solver_log(log_text: str) -> dict[str, Any]:
    """First initial-residual of each field on the last time step, max across ranks."""
    blocks: list[dict[str, Any]] = []
    current: dict[str, Any] | None = None
    time_re = re.compile(r"^Time = ([0-9.eE+-]+)$")
    res_re = re.compile(r"Solving for (\w+), Initial residual = ([0-9.eE+-]+)")
    for line in log_text.splitlines():
        mt = time_re.match(line.strip())
        if mt:
            current = {"time": float(mt.group(1)), "res": {}}
            blocks.append(current)
            continue
        if current is None:
            continue
        mr = res_re.search(line)
        if mr and mr.group(1) not in current["res"]:
            current["res"][mr.group(1)] = float(mr.group(2))
    cont = re.findall(
        r"sum local = ([0-9.eE+-]+), global = ([0-9.eE+-]+)",
        log_text,
    )
    exec_times = [float(v) for v in re.findall(r"ExecutionTime = ([0-9.eE+-]+) s", log_text)]
    if not blocks:
        return {
            "iterations": 0,
            "final_residuals": {},
            "continuity_sum_local": None,
            "continuity_global": None,
            "execution_time_s": exec_times[-1] if exec_times else 0.0,
        }
    tmax = max(b["time"] for b in blocks)
    last = [b for b in blocks if b["time"] == tmax]
    fields = set().union(*(b["res"] for b in last))
    final = {name: max(b["res"].get(name, 0.0) for b in last) for name in fields}
    return {
        "iterations": len({b["time"] for b in blocks}),
        "final_residuals": final,
        "continuity_sum_local": float(cont[-1][0]) if cont else None,
        "continuity_global": float(cont[-1][1]) if cont else None,
        "execution_time_s": exec_times[-1] if exec_times else 0.0,
    }


def combine_yf(sf: np.ndarray, so: np.ndarray) -> tuple[np.ndarray, dict[str, float]]:
    """Yf from non-negative markers. Raw mins are retained for the JSON."""
    raw = {
        "sf_min_raw": float(np.min(sf)),
        "sf_max_raw": float(np.max(sf)),
        "so_min_raw": float(np.min(so)),
        "so_max_raw": float(np.max(so)),
    }
    sf_c = np.maximum(sf, 0.0)
    so_c = np.maximum(so, 0.0)
    yf = sf_c / np.maximum(sf_c + so_c, 1.0e-30)
    return yf, raw
