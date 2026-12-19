"""Validation 1: Sharp-edged circular orifice Cd vs L/d (OpenFOAM vs Lichtarowicz 1965 & SP-8089)."""
from __future__ import annotations

from pathlib import Path
from typing import Any

from .correlations import lichtarowicz_cd, sp8089_fig15_cd
from .geometries.mr02_doublet_gox import build_incompressible_orifice_case
from .openfoam import run_case
from .post import extract_incompressible_orifice
from .schema import load_mr02_spec


def run_validation1(
    runs_dir: Path,
    l_over_d_values: tuple[float, ...] = (1.0, 2.0, 4.0, 6.0),
    max_iter: int = 1200,
) -> list[dict[str, Any]]:
    """Run axisymmetric sharp-edged orifice sweep at MR-02 diesel Re and compare to prior art."""
    spec = load_mr02_spec(pc_bar=5.0)
    mdot_hole = spec.operating_point.mdot_fuel_kg_s / spec.fuel_orifice.count
    d_m = spec.fuel_orifice.diameter_m
    fluid = spec.operating_point.fuel

    rows: list[dict[str, Any]] = []
    for ld in l_over_d_values:
        case_dir = Path(runs_dir) / f"val1_orifice_Ld{ld:g}"
        meta = build_incompressible_orifice_case(
            case_dir=case_dir,
            d_m=d_m,
            l_over_d=ld,
            mdot_kg_s=mdot_hole,
            fluid=fluid,
            max_iter=max_iter,
        )
        run_info = run_case(case_dir, solver="simpleFoam")
        ext = extract_incompressible_orifice(case_dir, meta)
        cd_lic = lichtarowicz_cd(ld, meta["re_d"])
        cd_sp = sp8089_fig15_cd(ld)
        diff_lic_pct = (ext["Cd_cfd"] - cd_lic) / cd_lic * 100.0
        diff_sp_pct = (ext["Cd_cfd"] - cd_sp) / cd_sp * 100.0
        rows.append({
            "l_over_d": ld,
            "Re_d": meta["re_d"],
            "cells": run_info["mesh"]["cells"],
            "iterations": run_info["iterations"],
            "converged": run_info["converged"],
            "mass_error_pct": ext["mass_error_pct"],
            "dP_bar": ext["dP_bar"],
            "Cd_cfd": ext["Cd_cfd"],
            "Cd_lichtarowicz": cd_lic,
            "Cd_sp8089": cd_sp,
            "diff_vs_lichtarowicz_pct": diff_lic_pct,
            "diff_vs_sp8089_pct": diff_sp_pct,
            "u_vena_max_m_s": ext["u_vena_max_m_s"],
            "x_vena_over_d": ext["x_vena_over_d"],
            "exit_profile_r_over_R": ext["exit_profile_r_over_R"],
            "exit_profile_ux_m_s": ext["exit_profile_ux_m_s"],
            "u_bulk_m_s": ext["u_bulk_m_s"],
        })
    return rows
