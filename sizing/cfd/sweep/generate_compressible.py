"""Generate MR-02 compressible VOF cases (compressibleInterFoam + Y_gox tracer)
for Configuration A (Phase 1 open pipe, Pc_face = 1.145 bar) and Configuration C
(Phase 2 subsonic stator, matched Pc = 1.065 bar).

Uses NPS 1-1/4 Sch 80S pipe bore everywhere: ID = 1.278 in (32.461 mm, R = 16.2305 mm).
GOX 5/32 in (3.969 mm) hole is choked; effective sonic diameter d_eff = sqrt(Cd) * d_gox
(Cd = 0.75 -> 3.437 mm) is used at the hole-exit plane so the choked mass flow matches
0.0220 kg/s total (0.0110 kg/s per hole). Outlet BC uses waveTransmissive (proven clean
on ESI OpenFOAM v2412). All results are PREDICTED.
"""
from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

import numpy as np

SWEEP_DIR = Path(__file__).resolve().parent
CFD_ROOT = SWEEP_DIR.parent
SIZING_ROOT = CFD_ROOT.parent

for p in (str(SIZING_ROOT), str(SIZING_ROOT / "injector")):
    if p not in sys.path:
        sys.path.insert(0, p)

from cfd.geometries.mr02_vof import load_angled_panel  # noqa: E402
from cfd.openfoam import foam_header  # noqa: E402
from cfd.schema import IN_TO_M  # noqa: E402

import generate_case as G  # noqa: E402

# Sch 80S 1.278 in bore
BORE_IN = 1.278
R_WALL_MM = 16.2305
D_DIESEL_IN = 1.0 / 16.0
D_GOX_IN = 5.0 / 32.0
CD_GOX = 0.75
D_GOX_EFF_M = math.sqrt(CD_GOX) * D_GOX_IN * IN_TO_M

# GOX choked sonic hole-exit state (from sizing/phase1_trade, feed_budget: GAMMA=1.395, R=259.84, T0=293.15 K)
GAMMA_GOX = 1.395
R_GOX = 259.84
T0_GOX = 293.15
P0_GOX_PA = 4.78463e5
RC_GOX = (2.0 / (GAMMA_GOX + 1.0)) ** (GAMMA_GOX / (GAMMA_GOX - 1.0))
PE_GOX_PA = RC_GOX * P0_GOX_PA        # 253,165 Pa (2.532 bar)
TE_GOX_K = T0_GOX * 2.0 / (GAMMA_GOX + 1.0)  # 244.80 K
UE_GOX_M_S = math.sqrt(GAMMA_GOX * R_GOX * TE_GOX_K)  # 297.88 m/s
U_DIESEL_M_S = 15.763

# Grid presets: (local_x_segs, local_y_segs, z_segs_with_grading)
# Each z segment: (z0_mm, z1_mm, n_cells, z_expansion_ratio)
COMP_GRIDS = {
    "quick": {
        "d_x": ((-8.4, -4.8, 2), (-4.8, 8.4, 10), (8.4, 11.4, 2)),
        "d_y": ((-16.2, -10.8, 2), (-10.8, 10.8, 14), (10.8, 16.2, 2)),
        "z": ((0.0, 30.0, 24, 1.5),),
        "base_dx_mm": 1.2,
    },
    "coarse": {
        "d_x": ((-8.4, -4.8, 3), (-4.8, 8.4, 22), (8.4, 11.4, 4)),
        "d_y": ((-16.2, -10.8, 5), (-10.8, 10.8, 34), (10.8, 16.2, 5)),
        "z": ((0.0, 22.0, 34, 1.0), (22.0, 60.0, 20, 2.5)),
        "base_dx_mm": 0.65,
    },
    "medium": {
        "d_x": ((-8.4, -4.8, 4), (-4.8, 8.4, 30), (8.4, 11.4, 5)),
        "d_y": ((-16.2, -10.8, 6), (-10.8, 10.8, 46), (10.8, 16.2, 6)),
        "z": ((0.0, 22.0, 46, 1.0), (22.0, 60.0, 24, 2.5)),
        "base_dx_mm": 0.50,
    },
    "fullpipe": {
        # Full 18 in (457.2 mm) Sch 80S pipe length, graded axially from 0.65 mm near injector to ~10 mm near exit
        "d_x": ((-8.4, -4.8, 3), (-4.8, 8.4, 22), (8.4, 11.4, 4)),
        "d_y": ((-16.2, -10.8, 5), (-10.8, 10.8, 34), (10.8, 16.2, 5)),
        "z": ((0.0, 25.0, 36, 1.0), (25.0, 457.2, 60, 12.0)),
        "base_dx_mm": 0.65,
    },
}


def _w(path: Path, cls: str, name: str, body: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(foam_header(cls, name, path.parent.name) + body)


def _block_mesh_multi_z(T: np.ndarray, x_segs, y_segs, z_segs) -> tuple[str, list[int], list[float]]:
    """Build rotated multi-block hex mesh supporting axial grading across z_segs."""
    xs = [x_segs[0][0]] + [s[1] for s in x_segs]
    ys = [y_segs[0][0]] + [s[1] for s in y_segs]
    zs = [z_segs[0][0]] + [s[1] for s in z_segs]
    nxs = [s[2] for s in x_segs]
    nys = [s[2] for s in y_segs]
    nzs = [s[2] for s in z_segs]
    zgr = [s[3] for s in z_segs]

    nxp, nyp = len(xs), len(ys)
    verts = []
    for z in zs:
        for y in ys:
            for x in xs:
                p = np.array([x, y, z]) * 1e-3 @ T
                verts.append(f"    ({p[0]:.9e} {p[1]:.9e} {p[2]:.9e})")

    def vid(i, j, k):
        return k * (nxp * nyp) + j * nxp + i

    blocks, face_f, out_f = [], [], []
    for k in range(len(nzs)):
        for j in range(len(nys)):
            for i in range(len(nxs)):
                c = [vid(i, j, k), vid(i + 1, j, k), vid(i + 1, j + 1, k), vid(i, j + 1, k),
                     vid(i, j, k + 1), vid(i + 1, j, k + 1), vid(i + 1, j + 1, k + 1), vid(i, j + 1, k + 1)]
                blocks.append(
                    f"    hex ({' '.join(map(str, c))}) ({nxs[i]} {nys[j]} {nzs[k]}) simpleGrading (1 1 {zgr[k]:g})"
                )
                if k == 0:
                    face_f.append((c[0], c[3], c[2], c[1]))
                if k == len(nzs) - 1:
                    out_f.append((c[4], c[5], c[6], c[7]))
                if i == 0:
                    out_f.append((c[0], c[4], c[7], c[3]))
                if i == len(nxs) - 1:
                    out_f.append((c[1], c[2], c[6], c[5]))
                if j == 0:
                    out_f.append((c[0], c[1], c[5], c[4]))
                if j == len(nys) - 1:
                    out_f.append((c[3], c[7], c[6], c[2]))

    fmt = lambda fs: " ".join(f"({' '.join(map(str, f))})" for f in fs)
    bm = (
        foam_header("dictionary", "blockMeshDict", "system")
        + "scale 1;\nvertices (\n" + "\n".join(verts) + "\n);\nblocks (\n"
        + "\n".join(blocks) + "\n);\nedges ();\nboundary (\n"
        + f"    injectorFace {{ type wall; faces ({fmt(face_f)}); }}\n"
        + f"    outlet {{ type patch; faces ({fmt(out_f)}); }}\n"
        + ");\nmergePatchPairs ();\n"
    )
    dims = [sum(nxs), sum(nys), sum(nzs)]
    box = [xs[0], xs[-1], ys[0], ys[-1], zs[0], zs[-1]]
    return bm, dims, box


def unchoked_gox_inlet(pc_bar: float, cd: float = CD_GOX) -> dict:
    """Hole-exit state of the unchoked GOX orifice at chamber pressure pc_bar.

    Uses injector/orifice.py gas_orifice (isentropic nozzle, exit static = Pc when unchoked,
    Cd = 0.75, T0 = 293.15 K), the same law as the 5 bar design point (DESIGN_POINT.md).
    """
    import orifice  # sizing/injector, on sys.path above

    area2 = orifice.hole_area(D_GOX_IN * IN_TO_M, 2)
    g = orifice.gas_orifice(0.022, cd, area2, pc_bar * 1e5)
    if g["choked"]:
        raise ValueError(f"GOX orifice is choked at Pc = {pc_bar} bar; use the sonic inlet")
    return dict(P0_bar=g["P0"] / 1e5, M=g["M"], u_m_s=g["u"], rho_kg_m3=g["rho"],
                p_exit_bar=g["Pe"] / 1e5, T_exit_K=g["Te"], cd=cd,
                d_eff_mm=math.sqrt(cd) * D_GOX_IN * IN_TO_M * 1e3,
                mdot_check_kg_s=g["rho"] * g["u"] * cd * area2)


def _topo_set_and_create_patch(case_dir: Path, geom: dict, r_g: float | None = None) -> None:
    """Create diesel1, diesel2, and gox inlet patches on injectorFace (z = 0)."""
    r_d = 0.5 * D_DIESEL_IN * IN_TO_M
    r_g = 0.5 * D_GOX_EFF_M if r_g is None else r_g
    h1, h2, g0 = np.asarray(geom["H1"], float), np.asarray(geom["H2"], float), np.asarray(geom["G"], float)
    d1, d2, dg = np.asarray(geom["d1"], float), np.asarray(geom["d2"], float), np.asarray(geom["d_ox"], float)

    # Elliptical footprint radius on z=0: use cylinder along hole axis crossing z=0
    def cyl_action(name: str, p0: np.ndarray, d: np.ndarray, r: float) -> str:
        p1 = p0 - 0.002 * d
        p2 = p0 + 0.002 * d
        return f"""    {{
        name {name}Faces;
        type faceSet;
        action new;
        source cylinderToFace;
        p1 ({p1[0]:.9e} {p1[1]:.9e} {p1[2]:.9e});
        p2 ({p2[0]:.9e} {p2[1]:.9e} {p2[2]:.9e});
        radius {r:.9e};
    }}
    {{
        name {name}Faces;
        type faceSet;
        action subset;
        source patchToFace;
        patch injectorFace;
    }}"""

    topo = "actions (\n" + "\n".join([
        cyl_action("diesel1", h1, d1, r_d),
        cyl_action("diesel2", h2, d2, r_d),
        cyl_action("gox", g0, dg, r_g),
    ]) + "\n);\n"
    _w(case_dir / "system/topoSetDict", "dictionary", "topoSetDict", topo)

    cp = """pointSync false;
patches (
    { name diesel1; patchInfo { type patch; } constructFrom set; set diesel1Faces; }
    { name diesel2; patchInfo { type patch; } constructFrom set; set diesel2Faces; }
    { name gox;     patchInfo { type patch; } constructFrom set; set goxFaces; }
);
"""
    _w(case_dir / "system/createPatchDict", "dictionary", "createPatchDict", cp)


def generate_compressible_case(
    case_dir: Path,
    geometry: str,
    grid: str,
    pc_bar: float,
    p_out_bar: float,
    *,
    config_group: str = "phase1_open_pipe",
    end_time_s: float = 2.5e-3,
    write_interval_s: float = 5e-5,
    n_procs: int = 14,
    gox_inlet: str = "choked",
) -> dict:
    """Build a compressibleInterFoam (+ Y_gox scalarTransport FO) case.

    gox_inlet="choked": sonic hole-exit state (A, C). gox_inlet="unchoked": subsonic
    isentropic hole-exit state at Pc (B full pipe, Pc 5 bar), patch area Cd * A_geom.
    """
    if gox_inlet not in ("choked", "unchoked"):
        raise ValueError(f"unknown gox_inlet {gox_inlet!r}")
    case_dir = Path(case_dir)
    if geometry not in G.GEOMETRIES:
        raise ValueError(f"unknown geometry {geometry!r}")
    if grid not in COMP_GRIDS:
        raise ValueError(f"unknown compressible grid {grid!r}; choose from {list(COMP_GRIDS)}")

    preset = COMP_GRIDS[grid]
    if geometry == "baseline_panel_c":
        panel_id, rows = "c", G.ANGLED_ROWS
        geom = load_angled_panel(panel_id, rows)
        T = np.eye(3)
        dx = preset["base_dx_mm"]
        # Axis-aligned box covering baseline panel c holes + full chamber radius clearance
        x_segs = ((-5.0, 16.5, max(8, int(round(21.5 / dx)))),)
        y_segs = ((-11.0, 11.0, max(8, int(round(22.0 / dx)))),)
    else:
        panel_id, rows = G.D_GEOMETRY, G.D_ROWS
        geom = load_angled_panel(panel_id, rows)
        T = G.d_rotation(geom)
        x_segs, y_segs = preset["d_x"], preset["d_y"]

    bm, dims, box = _block_mesh_multi_z(T, x_segs, y_segs, preset["z"])
    (case_dir / "system").mkdir(parents=True, exist_ok=True)
    (case_dir / "system/blockMeshDict").write_text(bm)
    if gox_inlet == "unchoked":
        gi = unchoked_gox_inlet(pc_bar)
        u_gox, p_gox, t_gox = gi["u_m_s"], gi["p_exit_bar"] * 1e5, gi["T_exit_K"]
        r_gox = 0.5 * gi["d_eff_mm"] * 1e-3
    else:
        gi = None
        u_gox, p_gox, t_gox = UE_GOX_M_S, PE_GOX_PA, TE_GOX_K
        r_gox = 0.5 * D_GOX_EFF_M
    _topo_set_and_create_patch(case_dir, geom, r_gox)

    pc_pa = pc_bar * 1e5
    p_out_pa = p_out_bar * 1e5
    u1 = U_DIESEL_M_S * np.asarray(geom["d1"], float)
    u2 = U_DIESEL_M_S * np.asarray(geom["d2"], float)
    ug = u_gox * np.asarray(geom["d_ox"], float)

    # controlDict with built-in v2412 scalarTransport FO for Y_gox
    ctrl = f"""application compressibleInterFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime {end_time_s:.6e};
deltaT 1e-8;
writeControl runTime;
writeInterval {write_interval_s:.6e};
purgeWrite 0;
writeFormat ascii;
writePrecision 8;
writeCompression off;
timeFormat general;
timePrecision 6;
runTimeModifiable true;
adjustTimeStep yes;
maxCo 0.3;
maxAlphaCo 0.3;
maxDeltaT 1e-6;

functions
{{
    YgoxTransport
    {{
        type            scalarTransport;
        libs            (solverFunctionObjects);
        enabled         true;
        writeControl    writeTime;
        field           Y_gox;
        phase           alpha.gas;
        bounded01       true;
        D               0;
        nCorr           1;
        resetOnStartUp  false;
        schemesField    Y_gox;
    }}
}}
"""
    _w(case_dir / "system/controlDict", "dictionary", "controlDict", ctrl)

    # Bounded limitedLinearV 1 on U (addresses 203 m/s unbounded linearUpwind overshoot)
    schemes = """ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes {
    div(phi,alpha) Gauss vanLeer;
    div(phirb,alpha) Gauss linear;
    div(rhoPhi,U) Gauss limitedLinearV 1;
    div(rhoPhi,T) Gauss upwind;
    div(rhoPhi,K) Gauss upwind;
    div(phi,p) Gauss upwind;
    div(phid1,p_rgh) Gauss upwind;
    div(phid2,p_rgh) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
    div(phi,Y_gox) Gauss limitedLinear01 1;
    div(alphaPhi.gas,Y_gox) Gauss limitedLinear01 1;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
"""
    _w(case_dir / "system/fvSchemes", "dictionary", "fvSchemes", schemes)

    soln = """solvers {
    "alpha.diesel.*" {
        nAlphaCorr 1; nAlphaSubCycles 2; cAlpha 1; MULESCorr no; nLimiterIter 5;
        solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0;
    }
    ".*(rho|rhoFinal)" { solver diagonal; }
    "pcorr.*" {
        solver PCG;
        preconditioner { preconditioner GAMG; tolerance 1e-5; relTol 0; smoother DICGaussSeidel; }
        tolerance 1e-5; relTol 0; maxIter 100;
    }
    p_rgh { solver GAMG; tolerance 1e-8; relTol 0.01; smoother GaussSeidel; }
    p_rghFinal { solver GAMG; tolerance 1e-8; relTol 0; smoother GaussSeidel; }
    U { solver smoothSolver; smoother GaussSeidel; tolerance 1e-7; relTol 0; nSweeps 1; }
    "(T|k|B|nuTilda|Y_gox).*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }
}
PIMPLE {
    momentumPredictor no;
    transonic yes;
    nOuterCorrectors 2;
    nCorrectors 2;
    nNonOrthogonalCorrectors 0;
}
"""
    _w(case_dir / "system/fvSolution", "dictionary", "fvSolution", soln)
    (case_dir / "system/decomposeParDict").write_text(G.decompose_dict(n_procs))

    # Thermophysical properties (defaults accepted by Laser t91u)
    _w(case_dir / "constant/thermophysicalProperties", "dictionary", "thermophysicalProperties",
       "phases (diesel gas);\npMin 1000;\nsigma { type constant; sigma 0.0279; }\n")
    _w(case_dir / "constant/thermophysicalProperties.gas", "dictionary", "thermophysicalProperties.gas",
       f"""thermoType {{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}}
mixture {{
    specie {{ molWeight {8314.462618 / R_GOX:.4f}; }}
    thermodynamics {{ Cp {GAMMA_GOX * R_GOX / (GAMMA_GOX - 1.0):.3f}; Hf 0; }}
    transport {{ mu 2.08e-5; Pr 0.7; }}
}}
""")
    _w(case_dir / "constant/thermophysicalProperties.diesel", "dictionary", "thermophysicalProperties.diesel",
       """thermoType {
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture {
    specie { molWeight 170.0; }
    equationOfState { rho 846.9; }
    thermodynamics { Cp 2000.0; Hf 0; }
    transport { mu 2.371e-3; Pr 10.0; }
}
""")
    _w(case_dir / "constant/turbulenceProperties", "dictionary", "turbulenceProperties",
       "simulationType laminar;\n")
    _w(case_dir / "constant/g", "dictionary", "g",
       "dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n")

    # Initial and boundary conditions
    _w(case_dir / "0/U", "volVectorField", "U", f"""dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField {{
    diesel1 {{ type fixedValue; value uniform ({u1[0]:.6f} {u1[1]:.6f} {u1[2]:.6f}); }}
    diesel2 {{ type fixedValue; value uniform ({u2[0]:.6f} {u2[1]:.6f} {u2[2]:.6f}); }}
    gox {{ type fixedValue; value uniform ({ug[0]:.6f} {ug[1]:.6f} {ug[2]:.6f}); }}
    injectorFace {{ type noSlip; }}
    outlet {{ type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }}
}}
""")
    _w(case_dir / "0/p_rgh", "volScalarField", "p_rgh", f"""dimensions [1 -1 -2 0 0 0 0];
internalField uniform {pc_pa:.1f};
boundaryField {{
    diesel1 {{ type fixedFluxPressure; value uniform {pc_pa:.1f}; }}
    diesel2 {{ type fixedFluxPressure; value uniform {pc_pa:.1f}; }}
    gox {{ type fixedValue; value uniform {p_gox:.1f}; }}
    injectorFace {{ type fixedFluxPressure; value uniform {pc_pa:.1f}; }}
    outlet {{
        type waveTransmissive;
        field p_rgh;
        phi phi;
        rho rho;
        psi thermo:psi;
        gamma {GAMMA_GOX};
        fieldInf {p_out_pa:.1f};
        lInf 1.0;
        value uniform {p_out_pa:.1f};
    }}
}}
""")
    _w(case_dir / "0/p", "volScalarField", "p", f"""dimensions [1 -1 -2 0 0 0 0];
internalField uniform {pc_pa:.1f};
boundaryField {{ ".*" {{ type calculated; value uniform {pc_pa:.1f}; }} }}
""")
    _w(case_dir / "0/T", "volScalarField", "T", f"""dimensions [0 0 0 1 0 0 0];
internalField uniform {T0_GOX};
boundaryField {{
    diesel1 {{ type fixedValue; value uniform {T0_GOX}; }}
    diesel2 {{ type fixedValue; value uniform {T0_GOX}; }}
    gox {{ type fixedValue; value uniform {t_gox:.3f}; }}
    injectorFace {{ type zeroGradient; }}
    outlet {{ type inletOutlet; inletValue uniform {T0_GOX}; value uniform {T0_GOX}; }}
}}
""")
    _w(case_dir / "0/alpha.diesel", "volScalarField", "alpha.diesel", """dimensions [0 0 0 0 0 0 0];
internalField uniform 0;
boundaryField {
    diesel1 { type fixedValue; value uniform 1; }
    diesel2 { type fixedValue; value uniform 1; }
    gox { type fixedValue; value uniform 0; }
    injectorFace { type zeroGradient; }
    outlet { type inletOutlet; inletValue uniform 0; value uniform 0; }
}
""")
    _w(case_dir / "0/Y_gox", "volScalarField", "Y_gox", """dimensions [0 0 0 0 0 0 0];
internalField uniform 0;
boundaryField {
    diesel1 { type fixedValue; value uniform 0; }
    diesel2 { type fixedValue; value uniform 0; }
    gox { type fixedValue; value uniform 1; }
    injectorFace { type zeroGradient; }
    outlet { type inletOutlet; inletValue uniform 0; value uniform 0; }
}
""")

    rho_e = p_gox / (R_GOX * t_gox)
    meta = {
        "status": "PREDICTED",
        "config_group": config_group,
        "compressible": True,
        "solver": "compressibleInterFoam",
        "geometry": geometry,
        "panel_id": panel_id,
        "grid": grid,
        "bore_in": BORE_IN,
        "r_wall_mm": R_WALL_MM,
        "pipe_spec": "NPS 1-1/4 Sch 80S",
        "pc_bar": float(pc_bar),
        "p_out_bar": float(p_out_bar),
        "outlet_bc": "waveTransmissive (lInf=1.0)",
        "flow": {
            "pc_bar": float(pc_bar),
            "p_out_bar": float(p_out_bar),
            "u_diesel_m_s": U_DIESEL_M_S,
            "u_gox_m_s": u_gox,
            "p_gox_exit_bar": p_gox / 1e5,
            "T_gox_exit_K": t_gox,
            "rho_gox_exit_kg_m3": rho_e,
            "rho_diesel_kg_m3": 846.9,
            "J_hole_exit": float(rho_e * u_gox ** 2 / (846.9 * U_DIESEL_M_S ** 2)),
        },
        "d_diesel_in": D_DIESEL_IN,
        "d_gox_in": D_GOX_IN,
        "d_gox_eff_mm": 2e3 * r_gox,
        "gox_inlet": gox_inlet,
        "gox_choked": gox_inlet == "choked",
        "gox_P0_bar": (gi["P0_bar"] if gi else P0_GOX_PA / 1e5),
        "gox_exit_mach": (gi["M"] if gi else 1.0),
        "cd_gox": CD_GOX,
        "end_time_s": end_time_s,
        "write_interval_s": write_interval_s,
        "maxCo": 0.3,
        "dims": dims,
        "local_box_mm": box,
        "rotation": T.tolist(),
        "cells_nominal": int(np.prod(dims)),
    }
    (case_dir / "case_meta.json").write_text(json.dumps(meta, indent=2))
    return meta
