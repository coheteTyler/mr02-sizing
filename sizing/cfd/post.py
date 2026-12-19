"""Post-processing and plotting utilities for MR-02, splash-plate, and platelet CFD runs."""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .correlations import compressible_cd, incompressible_cd, solve_gas_p0
from .openfoam import (
    latest_time_dir,
    patch_owner_scalar_average,
    read_boundary_info,
    read_cell_centers,
    read_internal_scalar,
    read_internal_vector,
    read_owner,
    read_patch_flux,
)


def extract_incompressible_orifice(case_dir: Path, meta: dict[str, Any]) -> dict[str, Any]:
    """Extract Cd, dP, mass error, vena contracta peak speed, and exit radial velocity profile."""
    case_dir = Path(case_dir)
    tdir = latest_time_dir(case_dir)
    rho = meta["rho"]
    d = meta["d_m"]
    r_o = 0.5 * d
    L = meta["l_over_d"] * d
    area_o = math.pi * r_o ** 2
    wf = meta["wedge_fraction"]

    phi_in = read_patch_flux(tdir / "phi", "inlet")
    phi_out = read_patch_flux(tdir / "phi", "outlet")
    q_in = float(np.abs(phi_in.sum()))
    q_out = float(np.abs(phi_out.sum()))
    mass_err_pct = abs(q_out - q_in) / max(q_in, 1e-18) * 100.0
    mdot_cfd = q_out * rho / wf

    p_in = patch_owner_scalar_average(case_dir, tdir, "p", "inlet")
    p_out = patch_owner_scalar_average(case_dir, tdir, "p", "outlet")
    dp_pa = rho * (p_in - p_out) + 0.5 * rho * (meta["u_in"] ** 2)
    cd = incompressible_cd(mdot_cfd, area_o, rho, dp_pa)

    # Extract radial profile near exit plane (x ~ L) and peak axial velocity inside orifice (vena contracta)
    cc = read_cell_centers(case_dir)
    U = read_internal_vector(tdir / "U")
    in_orf = (cc[:, 0] >= 0.0) & (cc[:, 0] <= L) & (cc[:, 1] <= r_o)
    u_vena_max = float(U[in_orf, 0].max()) if np.any(in_orf) else float("nan")
    x_at_max = float(cc[in_orf][np.argmax(U[in_orf, 0]), 0]) if np.any(in_orf) else float("nan")

    # Find axial column of cells closest to x = L (inside orifice)
    orf_xs = np.unique(np.round(cc[in_orf, 0], 8))
    x_exit_col = orf_xs[np.argmin(np.abs(orf_xs - (L - 0.02 * d)))]
    exit_mask = in_orf & (np.abs(cc[:, 0] - x_exit_col) < 0.05 * d)
    # Keep closest x per unique y bin
    order = np.argsort(cc[exit_mask, 1])
    r_exit = cc[exit_mask, 1][order]
    ux_exit = U[exit_mask, 0][order]
    # Deduplicate if multiple axial columns fell in tolerance
    if r_exit.size > 30:
        x_nearest = cc[in_orf, 0][np.argmin(np.abs(cc[in_orf, 0] - (L - 1e-6)))]
        exit_mask = in_orf & (np.abs(cc[:, 0] - x_nearest) < 1e-6)
        order = np.argsort(cc[exit_mask, 1])
        r_exit = cc[exit_mask, 1][order]
        ux_exit = U[exit_mask, 0][order]

    return {
        "time": tdir.name,
        "mdot_cfd_kg_s": mdot_cfd,
        "mass_error_pct": mass_err_pct,
        "dP_pa": dp_pa,
        "dP_bar": dp_pa / 1e5,
        "Cd_cfd": cd,
        "u_bulk_m_s": meta["u_bulk"],
        "u_vena_max_m_s": u_vena_max,
        "x_vena_over_d": x_at_max / d,
        "u_exit_centerline_m_s": float(ux_exit[0]) if ux_exit.size else float("nan"),
        "exit_profile_r_over_R": (r_exit / r_o).tolist(),
        "exit_profile_ux_m_s": ux_exit.tolist(),
    }


def extract_compressible_gox_orifice(
    case_dir: Path, meta: dict[str, Any], target_mdot_kg_s: float = 0.0110
) -> dict[str, Any]:
    """Extract compressible Cd, mdot, mass error, exit Mach & velocity profile for GOX."""
    case_dir = Path(case_dir)
    tdir = latest_time_dir(case_dir)
    d = meta["d_m"]
    r_o = 0.5 * d
    L = meta["l_over_d"] * d
    area_o = math.pi * r_o ** 2
    wf = meta["wedge_fraction"]
    gamma, R = meta["gamma"], meta["R"]

    phi_in = read_patch_flux(tdir / "phi", "inlet")
    phi_out = read_patch_flux(tdir / "phi", "outlet")
    m_in = float(np.abs(phi_in.sum()))
    m_out = float(np.abs(phi_out.sum()))
    mass_err_pct = abs(m_out - m_in) / max(m_in, 1e-18) * 100.0
    mdot_full = m_out / wf

    cd = compressible_cd(
        mdot_full, area_o, meta["p0_in_pa"], meta["pc_pa"], meta["T0_k"], gamma, R
    )
    req = solve_gas_p0(target_mdot_kg_s, cd, area_o, meta["pc_pa"], meta["T0_k"], gamma, R)

    cc = read_cell_centers(case_dir)
    U = read_internal_vector(tdir / "U")
    T = read_internal_scalar(tdir / "T")
    p = read_internal_scalar(tdir / "p")
    a = np.sqrt(gamma * R * np.maximum(T, 1.0))
    mach = np.linalg.norm(U, axis=1) / a

    in_orf = (cc[:, 0] >= 0.0) & (cc[:, 0] <= L) & (cc[:, 1] <= r_o)
    x_nearest = cc[in_orf, 0][np.argmin(np.abs(cc[in_orf, 0] - (L - 1e-6)))]
    exit_mask = in_orf & (np.abs(cc[:, 0] - x_nearest) < 1e-5)
    order = np.argsort(cc[exit_mask, 1])
    r_exit = cc[exit_mask, 1][order]
    ux_exit = U[exit_mask, 0][order]
    m_exit = mach[exit_mask][order]

    return {
        "time": tdir.name,
        "p0_run_bar": meta["p0_in_pa"] / 1e5,
        "pc_bar": meta["pc_pa"] / 1e5,
        "mdot_cfd_kg_s": mdot_full,
        "mass_error_pct": mass_err_pct,
        "Cd_cfd": cd,
        "p_min_bar": float(p.min() / 1e5),
        "p_max_bar": float(p.max() / 1e5),
        "T_min_k": float(T.min()),
        "T_max_k": float(T.max()),
        "mach_max_orifice": float(mach[in_orf].max()),
        "mach_exit_centerline": float(m_exit[0]) if m_exit.size else float("nan"),
        "u_exit_centerline_m_s": float(ux_exit[0]) if ux_exit.size else float("nan"),
        "required_P0_bar_for_target_mdot": req["P0_pa"] / 1e5,
        "required_dP_bar_for_target_mdot": req["dP_pa"] / 1e5,
        "exit_profile_r_over_R": (r_exit / r_o).tolist(),
        "exit_profile_ux_m_s": ux_exit.tolist(),
        "exit_profile_mach": m_exit.tolist(),
    }


def extract_splash_plate(case_dir: Path, meta: dict[str, Any]) -> dict[str, Any]:
    """Extract stagnation pressure, radial wall pressure profile, and radial wall-jet speed."""
    case_dir = Path(case_dir)
    tdir = latest_time_dir(case_dir)
    rho = meta["rho"]
    d = meta["jet_diameter_m"]
    q_dyn = 0.5 * rho * (meta["u_bulk"] ** 2)

    phi_in = read_patch_flux(tdir / "phi", "inlet")
    phi_out = read_patch_flux(tdir / "phi", "outlet")
    q_in, q_out = float(np.abs(phi_in.sum())), float(np.abs(phi_out.sum()))
    mass_err_pct = abs(q_out - q_in) / max(q_in, 1e-18) * 100.0

    binfo = read_boundary_info(case_dir)
    owner = read_owner(case_dir)
    cc = read_cell_centers(case_dir)
    p = read_internal_scalar(tdir / "p") * rho  # Pa
    U = read_internal_vector(tdir / "U")

    n_sp, s_sp = binfo["splashPlate"]
    sp_cells = owner[s_sp : s_sp + n_sp]
    r_sp = cc[sp_cells, 1]
    p_sp = p[sp_cells]
    order = np.argsort(r_sp)
    r_sp, p_sp = r_sp[order], p_sp[order]
    p_stag = float(p_sp[0])
    cp_stag = p_stag / q_dyn

    n_out, s_out = binfo["outlet"]
    out_cells = owner[s_out : s_out + n_out]
    x_out = cc[out_cells, 0]
    ur_out = U[out_cells, 1]
    ord_out = np.argsort(x_out)
    x_out, ur_out = x_out[ord_out], ur_out[ord_out]

    return {
        "time": tdir.name,
        "mass_error_pct": mass_err_pct,
        "q_dyn_bar": q_dyn / 1e5,
        "p_stag_bar": p_stag / 1e5,
        "Cp_stag": cp_stag,
        "ur_outlet_max_m_s": float(ur_out.max()),
        "plate_r_over_d": (r_sp / d).tolist(),
        "plate_Cp": (p_sp / q_dyn).tolist(),
        "outlet_x_over_H": (x_out / (meta["standoff_over_d"] * d)).tolist(),
        "outlet_ur_m_s": ur_out.tolist(),
    }


def extract_platelet(case_dir: Path, meta: dict[str, Any]) -> dict[str, Any]:
    """Extract overall Cd, dP, mass error, and port-to-port flow maldistribution (%) for platelet."""
    case_dir = Path(case_dir)
    tdir = latest_time_dir(case_dir)
    rho = meta["rho"]
    n_ports = meta["n_ports"]

    phi_in = read_patch_flux(tdir / "phi", "inlet")
    q_in = float(np.abs(phi_in.sum()))
    port_q = []
    for k in range(n_ports):
        phi_k = read_patch_flux(tdir / "phi", f"outlet_{k}")
        port_q.append(float(np.abs(phi_k.sum())))
    q_out_tot = sum(port_q)
    mass_err_pct = abs(q_out_tot - q_in) / max(q_in, 1e-18) * 100.0

    port_fracs = [q / q_out_tot * 100.0 for q in port_q]
    mean_q = q_out_tot / n_ports
    maldist_pct = (max(port_q) - min(port_q)) / mean_q * 100.0

    p_in = patch_owner_scalar_average(case_dir, tdir, "p", "inlet")
    dp_pa = rho * p_in + 0.5 * rho * (meta["u_in"] ** 2)
    mdot_cfd = q_out_tot * rho
    cd = incompressible_cd(mdot_cfd, meta["area_orf_total_m2"], rho, dp_pa)

    return {
        "time": tdir.name,
        "mdot_cfd_kg_s": mdot_cfd,
        "mass_error_pct": mass_err_pct,
        "dP_bar": dp_pa / 1e5,
        "Cd_overall": cd,
        "port_flow_pct": port_fracs,
        "port_mdot_g_s": [q * rho * 1e3 for q in port_q],
        "maldistribution_pct": maldist_pct,
    }


def plot_validation_and_mr02(
    val_rows: list[dict[str, Any]],
    diesel_res: dict[str, Any],
    gox_res: dict[str, Any],
    out_path: Path,
) -> Path:
    """Plot Validation 1 (Cd vs L/d) alongside MR-02 Diesel & GOX exit profiles."""
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), dpi=160)

    # Panel 1: Cd vs L/d
    ax = axes[0]
    lds = [r["l_over_d"] for r in val_rows]
    ax.plot(lds, [r["Cd_cfd"] for r in val_rows], "o-", lw=2, ms=7, label="OpenFOAM k-omega SST (PREDICTED)")
    ax.plot(lds, [r["Cd_lichtarowicz"] for r in val_rows], "s--", lw=1.8, ms=6, label="Lichtarowicz (1965)")
    ax.plot(lds, [r["Cd_sp8089"] for r in val_rows], "^:", lw=1.6, ms=6, label="NASA SP-8089 Fig. 15")
    ax.axhline(0.738, color="gray", ls="-.", lw=1.2, label="MR-02 sizing assumed (0.738)")
    ax.set_xlabel("Orifice L/d")
    ax.set_ylabel("Discharge Coefficient $C_d$")
    ax.set_title("Validation 1: Sharp-Edged Orifice $C_d$")
    ax.set_ylim(0.55, 0.90)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5, loc="lower right")

    # Panel 2: MR-02 Diesel 1/16 in exit profile
    ax = axes[1]
    ax.plot(diesel_res["exit_profile_r_over_R"], diesel_res["exit_profile_ux_m_s"], lw=2, color="tab:blue", label="CFD exit $u_x(r)$")
    ax.axhline(diesel_res["u_bulk_m_s"], color="tab:orange", ls="--", lw=1.3, label=f"Bulk $u$ = {diesel_res['u_bulk_m_s']:.2f} m/s")
    ax.axhline(15.76, color="tab:red", ls=":", lw=1.3, label="Sizing $u_{vena}$ = 15.76 m/s")
    ax.set_xlabel("Normalized Radius $r / R$")
    ax.set_ylabel("Axial Velocity $u_x$ [m/s]")
    ax.set_title(f"MR-02 Diesel 1/16 in (1.59 mm), L/d=4\n$C_d$={diesel_res['Cd_cfd']:.3f}, $\\Delta P$={diesel_res['dP_bar']:.3f} bar")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5)

    # Panel 3: MR-02 GOX 5/32 in exit Mach & velocity
    ax = axes[2]
    ax.plot(gox_res["exit_profile_r_over_R"], gox_res["exit_profile_mach"], lw=2, color="tab:green", label="CFD exit Mach $M(r)$")
    ax.axhline(0.558, color="tab:red", ls=":", lw=1.3, label="Sizing ideal $M$ = 0.558")
    ax.set_xlabel("Normalized Radius $r / R$")
    ax.set_ylabel("Mach Number $M$")
    ax.set_title(f"MR-02 GOX 5/32 in (3.97 mm), L/d=4\n$C_d$={gox_res['Cd_cfd']:.3f}, $P_0$ req={gox_res['required_P0_bar_for_target_mdot']:.3f} bar")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5)

    fig.tight_layout()
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)
    return out_path


def plot_splash_and_platelet(
    splash_res: dict[str, Any],
    platelet_res: dict[str, Any],
    out_path: Path,
) -> Path:
    """Plot Splash-plate wall Cp(r) and Platelet 3-port flow distribution."""
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.2), dpi=160)

    ax = axes[0]
    ax.plot(splash_res["plate_r_over_d"], splash_res["plate_Cp"], lw=2, color="tab:blue")
    ax.axhline(1.0, color="gray", ls="--", lw=1.1, label="Ideal stagnation $C_p = 1.0$")
    ax.set_xlabel("Radial Position on Splash Plate $r / d$")
    ax.set_ylabel("Pressure Coefficient $C_p = p / (\\frac{1}{2}\\rho u_{bulk}^2)$")
    ax.set_title(f"Splash-Plate Tier 1 (1/16 in jet, H/d=2, D/d=8)\nStagnation $C_p$={splash_res['Cp_stag']:.2f}, max $u_r$={splash_res['ur_outlet_max_m_s']:.1f} m/s")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1]
    n = len(platelet_res["port_flow_pct"])
    ports = [f"Port {k+1}" for k in range(n)]
    bars = ax.bar(ports, platelet_res["port_flow_pct"], color=["#4c78a8", "#f58518", "#54a24b"][:n], width=0.55)
    ax.axhline(100.0 / n, color="black", ls="--", lw=1.2, label=f"Uniform ({100.0/n:.1f}%)")
    for b, pct in zip(bars, platelet_res["port_flow_pct"]):
        ax.text(b.get_x() + b.get_width() / 2, pct + 0.4, f"{pct:.2f}%", ha="center", va="bottom", fontsize=9)
    ax.set_ylabel("Share of Total Mass Flow [%]")
    ax.set_ylim(0, max(platelet_res["port_flow_pct"]) * 1.22)
    ax.set_title(
        f"Platelet Tier 1 (3-port side-fed manifold)\n"
        f"Overall $C_d$={platelet_res['Cd_overall']:.3f}, Maldistribution={platelet_res['maldistribution_pct']:.2f}%"
    )
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(fontsize=8)

    fig.tight_layout()
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)
    return out_path
