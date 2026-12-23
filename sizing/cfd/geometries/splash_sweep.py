"""Parametric axisymmetric splash-plate VOF generator (interFoam, 5-deg wedge).

Parameters: standoff H/d, deflector-cone half-angle (0 deg = flat plate),
jet speed U_jet, and optional gas co-flow velocity on the nozzle-plane
ambient boundary. Post-processing reports radial film thickness against
Watson (1964), rim detachment angle, radial sheet speed, and a Coanda
wrap-around check on the plate back face.
"""
from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np

from ..correlations import watson_radial_film
from ..openfoam import (
    foam_header,
    latest_time_dir,
    parse_check_mesh,
    parse_vof_log,
    read_cell_centers,
    read_internal_scalar,
    read_internal_vector,
    write_case_files,
)
from ..schema import FluidProps

WEDGE_ANGLE_DEG = 5.0


@dataclass
class SplashSweepSpec:
    """Reusable splash-plate VOF inputs (SI)."""

    jet_diameter_m: float = (1.0 / 16.0) * 0.0254
    standoff_over_d: float = 2.0
    cone_half_angle_deg: float = 0.0
    u_jet_m_s: float = 15.76
    u_coflow_m_s: float = 0.0
    plate_diameter_over_d: float = 8.0
    plate_thick_over_d: float = 1.0
    r_dom_over_d: float = 8.0
    x_down_over_d: float = 3.5
    end_time_s: float = 1.8e-3
    n_procs: int = 2
    nx_gap: int = 32
    nx_rim: int = 4
    nx_down: int = 12
    nr_jet: int = 8
    nr_plate: int = 22
    nr_out: int = 10
    gx_gap: float = 0.10

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "SplashSweepSpec":
        known = {f.name for f in cls.__dataclass_fields__.values()}  # type: ignore[attr-defined]
        return cls(**{k: v for k, v in data.items() if k in known})


def _blockmesh(spec: SplashSweepSpec) -> str:
    """7-block wedge. Cone half-angle is the plate angle up from the radial plane.

    beta = 0 is a flat plate at x = H. beta > 0 raises the surface linearly,
    x_wall(r) = H + r * tan(beta), apex toward the jet.
    """
    d = spec.jet_diameter_m
    r_j = 0.5 * d
    r_p = 0.5 * spec.plate_diameter_over_d * d
    r_d = spec.r_dom_over_d * d
    if not (0.0 < r_j < r_p < r_d):
        raise ValueError("need 0 < jet radius < plate radius < domain radius")
    if spec.standoff_over_d <= 0.0:
        raise ValueError("standoff_over_d must be positive")
    beta = math.radians(spec.cone_half_angle_deg)
    if not -5.0 <= spec.cone_half_angle_deg < 60.0:
        raise ValueError("cone_half_angle_deg must be in [-5, 60)")
    H = spec.standoff_over_d * d
    t_p = spec.plate_thick_over_d * d
    x_down = spec.x_down_over_d * d
    tan_b = math.tan(beta)

    def x_of(ix: int, r: float) -> float:
        if ix == 0:
            return 0.0
        if ix == 1:
            return H + min(r, r_p) * tan_b
        if ix == 2:
            return H + r_p * tan_b + t_p
        return H + r_p * tan_b + t_p + x_down

    half = math.radians(0.5 * WEDGE_ANGLE_DEG)
    cy, sy = math.cos(half), math.sin(half)
    rs = [0.0, r_j, r_p, r_d]
    verts: list[tuple[float, float, float]] = []
    idx: dict[tuple[int, int, str], int] = {}
    for ix in range(4):
        for ir, rv in enumerate(rs):
            xv = x_of(ix, rv)
            if rv == 0.0:
                idx[(ix, ir, "b")] = len(verts)
                idx[(ix, ir, "f")] = len(verts)
                verts.append((xv, 0.0, 0.0))
            else:
                idx[(ix, ir, "b")] = len(verts)
                verts.append((xv, rv * cy, -rv * sy))
                idx[(ix, ir, "f")] = len(verts)
                verts.append((xv, rv * cy, rv * sy))

    def v(ix: int, ir: int, side: str) -> int:
        return idx[(ix, ir, side)]

    def blk(ix0: int, ix1: int, ir0: int, ir1: int, nx: int, nr: int, gx: float, gr: float) -> str:
        pts = (
            v(ix0, ir0, "b"), v(ix1, ir0, "b"), v(ix1, ir1, "b"), v(ix0, ir1, "b"),
            v(ix0, ir0, "f"), v(ix1, ir0, "f"), v(ix1, ir1, "f"), v(ix0, ir1, "f"),
        )
        return f"    hex ({' '.join(map(str, pts))}) ({nx} {nr} 1) simpleGrading ({gx:.4g} {gr:.4g} 1)"

    def qf(a: int, b: int, c: int, d_: int) -> str:
        return f"({a} {b} {c} {d_})"

    nx_g, nx_r, nx_d = spec.nx_gap, spec.nx_rim, spec.nx_down
    nr_j, nr_p, nr_o = spec.nr_jet, spec.nr_plate, spec.nr_out
    gx = spec.gx_gap
    blocks = [
        blk(0, 1, 0, 1, nx_g, nr_j, gx, 1.0),
        blk(0, 1, 1, 2, nx_g, nr_p, gx, 1.15),
        blk(0, 1, 2, 3, nx_g, nr_o, gx, 2.0),
        blk(1, 2, 2, 3, nx_r, nr_o, 1.0, 2.0),
        blk(2, 3, 0, 1, nx_d, nr_j, 3.0, 1.0),
        blk(2, 3, 1, 2, nx_d, nr_p, 3.0, 1.15),
        blk(2, 3, 2, 3, nx_d, nr_o, 3.0, 2.0),
    ]
    jet_inlet = [qf(v(0, 0, "b"), v(0, 0, "f"), v(0, 1, "f"), v(0, 1, "b"))]
    top_amb = [
        qf(v(0, 1, "b"), v(0, 1, "f"), v(0, 2, "f"), v(0, 2, "b")),
        qf(v(0, 2, "b"), v(0, 2, "f"), v(0, 3, "f"), v(0, 3, "b")),
    ]
    plate_wall = [
        qf(v(1, 0, "b"), v(1, 1, "b"), v(1, 1, "f"), v(1, 0, "f")),
        qf(v(1, 1, "b"), v(1, 2, "b"), v(1, 2, "f"), v(1, 1, "f")),
        qf(v(1, 2, "b"), v(2, 2, "b"), v(2, 2, "f"), v(1, 2, "f")),
        qf(v(2, 0, "b"), v(2, 0, "f"), v(2, 1, "f"), v(2, 1, "b")),
        qf(v(2, 1, "b"), v(2, 1, "f"), v(2, 2, "f"), v(2, 2, "b")),
    ]
    outlet = [
        qf(v(0, 3, "b"), v(0, 3, "f"), v(1, 3, "f"), v(1, 3, "b")),
        qf(v(1, 3, "b"), v(1, 3, "f"), v(2, 3, "f"), v(2, 3, "b")),
        qf(v(2, 3, "b"), v(2, 3, "f"), v(3, 3, "f"), v(3, 3, "b")),
        qf(v(3, 0, "b"), v(3, 1, "b"), v(3, 1, "f"), v(3, 0, "f")),
        qf(v(3, 1, "b"), v(3, 2, "b"), v(3, 2, "f"), v(3, 1, "f")),
        qf(v(3, 2, "b"), v(3, 3, "b"), v(3, 3, "f"), v(3, 2, "f")),
    ]
    block_defs = [(0, 1, 0, 1), (0, 1, 1, 2), (0, 1, 2, 3), (1, 2, 2, 3), (2, 3, 0, 1), (2, 3, 1, 2), (2, 3, 2, 3)]
    wedge_back = [qf(v(a, c, "b"), v(a, d_, "b"), v(b, d_, "b"), v(b, c, "b")) for a, b, c, d_ in block_defs]
    wedge_front = [qf(v(a, c, "f"), v(b, c, "f"), v(b, d_, "f"), v(a, d_, "f")) for a, b, c, d_ in block_defs]
    v_lines = "\n".join(f"    ({x:.8e} {y:.8e} {z:.8e})" for x, y, z in verts)
    return (
        foam_header("dictionary", "blockMeshDict", "system")
        + "scale 1;\n\n"
        + f"vertices\n(\n{v_lines}\n);\n\n"
        + "blocks\n(\n" + "\n".join(blocks) + "\n);\n\n"
        + "edges ();\n\nboundary\n(\n"
        + f"    jetInlet {{ type patch; faces ( {' '.join(jet_inlet)} ); }}\n"
        + f"    topAmbient {{ type patch; faces ( {' '.join(top_amb)} ); }}\n"
        + f"    splashPlate {{ type wall; faces ( {' '.join(plate_wall)} ); }}\n"
        + f"    outlet {{ type patch; faces ( {' '.join(outlet)} ); }}\n"
        + f"    wedgeBack {{ type wedge; faces ( {' '.join(wedge_back)} ); }}\n"
        + f"    wedgeFront {{ type wedge; faces ( {' '.join(wedge_front)} ); }}\n"
        + ");\n\nmergePatchPairs ();\n"
    )


def build_splash_sweep_case(
    case_dir: Path,
    spec: SplashSweepSpec | None = None,
    liquid: FluidProps | None = None,
    gas: FluidProps | None = None,
    **overrides: Any,
) -> dict[str, Any]:
    """Write an interFoam splash-plate case. Overrides update SplashSweepSpec fields."""
    from ..schema import mr02_diesel_props, mr02_gox_props

    liquid = liquid or mr02_diesel_props()
    gas = gas or mr02_gox_props(pc_pa=5.0e5)
    if spec is None:
        spec = SplashSweepSpec()
    if overrides:
        spec = SplashSweepSpec.from_dict({**spec.to_dict(), **overrides})
    if liquid.sigma is None:
        raise ValueError("liquid surface tension is required")

    d = spec.jet_diameter_m
    beta = math.radians(spec.cone_half_angle_deg)
    H = spec.standoff_over_d * d
    r_p = 0.5 * spec.plate_diameter_over_d * d
    t_p = spec.plate_thick_over_d * d
    x_back = H + r_p * math.tan(beta) + t_p
    re_d = spec.u_jet_m_s * d / liquid.nu
    we_d = liquid.rho * (spec.u_jet_m_s ** 2) * d / liquid.sigma
    n_non = 1 if abs(spec.cone_half_angle_deg) >= 5.0 else 0
    coflow = abs(spec.u_coflow_m_s) > 1.0e-8

    if coflow:
        u_top = (
            f"topAmbient {{ type fixedValue; value uniform ({spec.u_coflow_m_s:.6f} 0 0); }}\n"
        )
        a_top = "topAmbient { type fixedValue; value uniform 0; }\n"
        p_top = "topAmbient { type fixedFluxPressure; value uniform 0; }\n"
    else:
        u_top = "topAmbient { type pressureInletOutletVelocity; value uniform (0 0 0); }\n"
        a_top = "topAmbient { type inletOutlet; inletValue uniform 0; value uniform 0; }\n"
        p_top = "topAmbient { type totalPressure; p0 uniform 0; }\n"

    files: dict[str, str] = {"system/blockMeshDict": _blockmesh(spec)}
    files["constant/g"] = (
        foam_header("uniformDimensionedVectorField", "g", "constant")
        + "dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n"
    )
    files["constant/transportProperties"] = (
        foam_header("dictionary", "transportProperties", "constant")
        + "phases (diesel gas);\n"
        + f"diesel {{ transportModel Newtonian; nu [0 2 -1 0 0 0 0] {liquid.nu:.6e}; rho [1 -3 0 0 0 0 0] {liquid.rho:.4f}; }}\n"
        + f"gas {{ transportModel Newtonian; nu [0 2 -1 0 0 0 0] {gas.nu:.6e}; rho [1 -3 0 0 0 0 0] {gas.rho:.4f}; }}\n"
        + f"sigma [1 0 -2 0 0 0 0] {liquid.sigma:.6f};\n"
    )
    files["constant/turbulenceProperties"] = (
        foam_header("dictionary", "turbulenceProperties", "constant")
        + "simulationType laminar;\n"
    )
    files["0/alpha.diesel"] = (
        foam_header("volScalarField", "alpha.diesel", "0")
        + "dimensions [0 0 0 0 0 0 0];\ninternalField uniform 0;\nboundaryField {\n"
        + "    jetInlet { type fixedValue; value uniform 1; }\n"
        + f"    {a_top}"
        + "    splashPlate { type zeroGradient; }\n"
        + "    outlet { type inletOutlet; inletValue uniform 0; value uniform 0; }\n"
        + "    wedgeBack { type wedge; }\n    wedgeFront { type wedge; }\n}\n"
    )
    files["0/U"] = (
        foam_header("volVectorField", "U", "0")
        + "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField {\n"
        + f"    jetInlet {{ type fixedValue; value uniform ({spec.u_jet_m_s:.6f} 0 0); }}\n"
        + f"    {u_top}"
        + "    splashPlate { type noSlip; }\n"
        + "    outlet { type pressureInletOutletVelocity; value uniform (0 0 0); }\n"
        + "    wedgeBack { type wedge; }\n    wedgeFront { type wedge; }\n}\n"
    )
    files["0/p_rgh"] = (
        foam_header("volScalarField", "p_rgh", "0")
        + "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField {\n"
        + "    jetInlet { type fixedFluxPressure; value uniform 0; }\n"
        + f"    {p_top}"
        + "    splashPlate { type fixedFluxPressure; value uniform 0; }\n"
        + "    outlet { type totalPressure; p0 uniform 0; }\n"
        + "    wedgeBack { type wedge; }\n    wedgeFront { type wedge; }\n}\n"
    )
    files["system/controlDict"] = (
        foam_header("dictionary", "controlDict", "system")
        + "application interFoam;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\n"
        + f"endTime {spec.end_time_s:.6e};\ndeltaT 2e-6;\n"
        + f"writeControl adjustableRunTime;\nwriteInterval {spec.end_time_s:.6e};\npurgeWrite 0;\n"
        + "writeFormat ascii;\nwritePrecision 7;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 6;\n"
        + "adjustTimeStep yes;\nmaxCo 0.5;\nmaxAlphaCo 0.5;\nmaxDeltaT 2e-5;\n"
    )
    files["system/fvSchemes"] = (
        foam_header("dictionary", "fvSchemes", "system")
        + "ddtSchemes { default Euler; }\n"
        + "gradSchemes { default Gauss linear; }\n"
        + "divSchemes {\n"
        + "    div(rhoPhi,U) Gauss linearUpwind grad(U);\n"
        + "    div(phi,alpha) Gauss vanLeer;\n"
        + "    div(phirb,alpha) Gauss linear;\n"
        + "    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;\n"
        + "}\n"
        + "laplacianSchemes { default Gauss linear corrected; }\n"
        + "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n"
    )
    files["system/fvSolution"] = (
        foam_header("dictionary", "fvSolution", "system")
        + "solvers {\n"
        + '    "alpha.diesel.*" { nAlphaCorr 2; nAlphaSubCycles 2; cAlpha 1; MULESCorr yes; nLimiterIter 5; '
        + "solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }\n"
        + "    pcorr { solver PCG; preconditioner DIC; tolerance 1e-6; relTol 0; }\n    pcorrFinal { $pcorr; relTol 0; }\n"
        + "    p_rgh { solver GAMG; smoother DICGaussSeidel; tolerance 1e-7; relTol 0.05; }\n"
        + "    p_rghFinal { $p_rgh; relTol 0; }\n"
        + "    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-6; relTol 0.1; }\n"
        + "    UFinal { $U; relTol 0; }\n"
        + "}\nPIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; "
        + f"nNonOrthogonalCorrectors {n_non}; }}\n"
    )
    if spec.n_procs > 1:
        files["system/decomposeParDict"] = (
            foam_header("dictionary", "decomposeParDict", "system")
            + f"numberOfSubdomains {spec.n_procs};\nmethod hierarchical;\n"
            + f"hierarchicalCoeffs {{ n ({spec.n_procs} 1 1); delta 0.001; order xyz; }}\n"
        )
    write_case_files(case_dir, files, solver="interFoam", n_procs=spec.n_procs)
    return {
        "case_dir": str(case_dir),
        "jet_diameter_m": d,
        "standoff_over_d": spec.standoff_over_d,
        "standoff_m": H,
        "cone_half_angle_deg": spec.cone_half_angle_deg,
        "u_jet_m_s": spec.u_jet_m_s,
        "u_coflow_m_s": spec.u_coflow_m_s,
        "plate_diameter_over_d": spec.plate_diameter_over_d,
        "plate_radius_m": r_p,
        "plate_thick_m": t_p,
        "x_back_m": x_back,
        "r_dom_m": spec.r_dom_over_d * d,
        "re_d": re_d,
        "we_d": we_d,
        "rho_liquid": liquid.rho,
        "nu_liquid": liquid.nu,
        "sigma_liquid": liquid.sigma,
        "rho_gas": gas.rho,
        "end_time_s": spec.end_time_s,
        "n_procs": spec.n_procs,
        "spec": spec.to_dict(),
    }


def _column_thickness(x: np.ndarray, alpha: np.ndarray, x_wall: float, window_m: float) -> tuple[float, float]:
    """Liquid thickness and alpha-weighted axial speed proxy along one radial column.

    h = sum(alpha * dx) within ``window_m`` of the wall, with dx taken from
    centre spacing. Returns (h_x, alpha_sum) so the caller can weight velocity.
    """
    dist = x_wall - x
    keep = (dist > -1.0e-6) & (dist < window_m)
    if int(np.count_nonzero(keep)) < 2:
        return float("nan"), 0.0
    xs = x[keep]
    als = alpha[keep]
    order = np.argsort(xs)
    xs, als = xs[order], als[order]
    gaps = np.diff(xs)
    dx = np.empty(xs.size)
    dx[0] = gaps[0]
    dx[-1] = gaps[-1]
    if xs.size > 2:
        dx[1:-1] = 0.5 * (gaps[:-1] + gaps[1:])
    return float(np.sum(als * dx)), float(np.sum(als))


def extract_splash_vof(case_dir: Path, meta: dict[str, Any]) -> dict[str, Any]:
    """Film h(r) vs Watson, rim angle, radial sheet speed, and Coanda check."""
    case_dir = Path(case_dir)
    tdir = latest_time_dir(case_dir)
    cc = read_cell_centers(case_dir)
    alpha = read_internal_scalar(tdir / "alpha.diesel")
    U = read_internal_vector(tdir / "U")
    x = cc[:, 0]
    r = np.hypot(cc[:, 1], cc[:, 2])
    ur = (U[:, 1] * cc[:, 1] + U[:, 2] * cc[:, 2]) / np.maximum(r, 1.0e-12)
    ux = U[:, 0]

    d = float(meta["jet_diameter_m"])
    H = float(meta["standoff_m"])
    beta_deg = float(meta["cone_half_angle_deg"])
    beta = math.radians(beta_deg)
    cos_b = math.cos(beta)
    sin_b = math.sin(beta)
    r_p = float(meta["plate_radius_m"])
    x_back = float(meta["x_back_m"])
    nu = float(meta["nu_liquid"])
    u_jet = float(meta["u_jet_m_s"])

    r_cols = np.unique(np.round(r[(r > 0.5 * d) & (r < r_p)], 6))
    targets_mm = [2.0, 3.0, 4.0, 5.0, 6.0]
    film_rows: list[dict[str, float]] = []
    for r_mm in targets_mm:
        rt = r_mm * 1.0e-3
        if rt >= 0.96 * r_p or r_cols.size == 0:
            continue
        r_best = float(r_cols[np.argmin(np.abs(r_cols - rt))])
        col = np.abs(r - r_best) < 2.0e-5
        if int(np.count_nonzero(col)) < 4:
            col = np.abs(r - r_best) < 8.0e-5
        xw = H + r_best * math.tan(beta)
        h_x, a_sum = _column_thickness(x[col], alpha[col], xw, window_m=1.0e-3)
        if not math.isfinite(h_x):
            continue
        dist = xw - x[col]
        near = col.copy()
        # velocity weight on the same column, inside the window
        mask_local = (dist > -1.0e-6) & (dist < 1.0e-3)
        als = alpha[col][mask_local]
        u_tangent = ux[col][mask_local] * sin_b + ur[col][mask_local] * cos_b
        u_mean = float(np.sum(als * u_tangent) / a_sum) if a_sum > 0.0 else float("nan")
        h_normal = h_x * cos_b
        w = watson_radial_film(r_best, d, u_jet, nu)
        h_w = w["h_watson_dev_m"]
        film_rows.append({
            "r_m": r_best,
            "r_mm": r_best * 1.0e3,
            "h_cfd_m": h_normal,
            "h_cfd_mm": h_normal * 1.0e3,
            "h_inviscid_m": w["h_inviscid_m"],
            "h_watson_m": h_w,
            "h_watson_mm": h_w * 1.0e3,
            "diff_vs_watson_pct": 100.0 * (h_normal - h_w) / h_w,
            "u_sheet_cfd_m_s": u_mean,
            "u_r_watson_m_s": w["u_watson_dev_m_s"],
        })
        _ = near

    r_lo = r_p + 0.25e-3
    r_hi = min(r_p + 3.0e-3, float(meta["r_dom_m"]) - 0.4e-3)
    edges = np.linspace(r_lo, r_hi, 7)
    pts_r, pts_x, pts_ur, pts_ux = [], [], [], []
    for thr in (0.2, 0.05):
        pts_r, pts_x, pts_ur, pts_ux = [], [], [], []
        for a, b in zip(edges[:-1], edges[1:]):
            m = (r >= a) & (r < b) & (alpha > thr)
            if int(np.count_nonzero(m)) == 0:
                continue
            wgt = alpha[m]
            pts_r.append(float(np.sum(r[m] * wgt) / wgt.sum()))
            pts_x.append(float(np.sum(x[m] * wgt) / wgt.sum()))
            pts_ur.append(float(np.sum(ur[m] * wgt) / wgt.sum()))
            pts_ux.append(float(np.sum(ux[m] * wgt) / wgt.sum()))
        if len(pts_r) >= 2:
            break
    if len(pts_r) >= 2:
        slope = float(np.polyfit(np.array(pts_r), np.array(pts_x), 1)[0])
        detach_deg = float(math.degrees(math.atan(slope)))
        ur_sheet = float(np.mean(pts_ur))
        ux_sheet = float(np.mean(pts_ux))
    else:
        detach_deg = float("nan")
        ur_sheet = float("nan")
        ux_sheet = float("nan")

    back = (r < r_p - 0.30e-3) & (x >= x_back - 1.0e-6) & (x <= x_back + 0.80e-3)
    if int(np.count_nonzero(back)):
        back_max = float(alpha[back].max())
        back_cells = int(np.count_nonzero(alpha[back] > 0.30))
    else:
        back_max = 0.0
        back_cells = 0
    liquid = alpha > 0.5
    r_max = float(r[liquid].max()) if int(np.count_nonzero(liquid)) else 0.0

    finite_err = [abs(row["diff_vs_watson_pct"]) for row in film_rows if math.isfinite(row["diff_vs_watson_pct"])]
    return {
        "time_s": float(tdir.name),
        "film_profile": film_rows,
        "mean_abs_watson_error_pct": float(np.mean(finite_err)) if finite_err else float("nan"),
        "rim_detachment_angle_deg": detach_deg,
        "radial_sheet_speed_m_s": ur_sheet,
        "axial_sheet_speed_m_s": ux_sheet,
        "coanda_wrap_around": bool(back_max > 0.30 and back_cells >= 3),
        "backface_max_alpha": back_max,
        "backface_alpha_gt_0p3_cells": back_cells,
        "liquid_r_max_m": r_max,
        "liquid_r_max_mm": r_max * 1.0e3,
        "mesh": parse_check_mesh((case_dir / "log.checkMesh").read_text()) if (case_dir / "log.checkMesh").exists() else {},
        "vof": parse_vof_log((case_dir / "log.interFoam").read_text()) if (case_dir / "log.interFoam").exists() else {},
    }
