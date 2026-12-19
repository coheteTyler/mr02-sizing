"""End-to-end Milestone 1 CFD driver: Validation 1 + MR-02 Tier 1 + Splash-Plate + Platelet."""
from __future__ import annotations

import json
from pathlib import Path

from cfd.geometries.mr02_doublet_gox import (
    build_compressible_gox_orifice_case,
    build_tier2_vof_scaffold,
)
from cfd.geometries.platelet import build_platelet_case
from cfd.geometries.splash_plate import build_splash_plate_case
from cfd.openfoam import detect_openfoam, run_case, run_foam_cmd, parse_check_mesh
from cfd.post import (
    extract_compressible_gox_orifice,
    extract_platelet,
    extract_splash_plate,
    plot_splash_and_platelet,
    plot_validation_and_mr02,
)
from cfd.schema import load_mr02_spec
from cfd.validation import run_validation1


def main() -> None:
    base = Path("/workspace/mr02/work/sizing/cfd")
    runs = base / "runs"
    plots = base / "plots"
    results = base / "results"
    runs.mkdir(parents=True, exist_ok=True)
    plots.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)

    of_env = detect_openfoam()
    spec = load_mr02_spec(pc_bar=5.0)
    spec.save_yaml(results / "mr02_spec.yaml")

    print(f"=== OpenFOAM {of_env.flavor} {of_env.version} ===")

    # 1. Validation 1 (L/d = 1, 2, 4, 6) at MR-02 diesel Re
    print("\n[1/5] Running Validation 1 (L/d = 1, 2, 4, 6)...")
    val_rows = run_validation1(runs, l_over_d_values=(1.0, 2.0, 4.0, 6.0), max_iter=1200)
    for r in val_rows:
        print(
            f"  L/d={r['l_over_d']:g}: Re={r['Re_d']:.0f}, Cd_CFD={r['Cd_cfd']:.4f}, "
            f"Licht={r['Cd_lichtarowicz']:.4f} ({r['diff_vs_lichtarowicz_pct']:+.2f}%), "
            f"SP8089={r['Cd_sp8089']:.4f} ({r['diff_vs_sp8089_pct']:+.2f}%), "
            f"mass_err={r['mass_error_pct']:.4f}%, conv={r['converged']}"
        )

    diesel_res = [r for r in val_rows if abs(r["l_over_d"] - 4.0) < 1e-6][0]

    # 2. MR-02 Tier 1 GOX 5/32 in (3.969 mm), L/d=4, Pc=5 bar, P0=6.1748 bar
    print("\n[2/5] Running MR-02 Tier 1 GOX 5/32 in (compressible rhoPimpleFoam LTS)...")
    gox_dir = runs / "mr02_gox_5_32_Ld4"
    gox_meta = build_compressible_gox_orifice_case(
        case_dir=gox_dir,
        d_m=spec.ox_orifice.diameter_m,
        l_over_d=4.0,
        p0_in_pa=6.174778e5,
        pc_pa=5.0e5,
        T0_k=spec.operating_point.T_ox_k,
        fluid=spec.operating_point.ox,
        max_iter=4500,
    )
    gox_run = run_case(gox_dir, solver="rhoPimpleFoam", timeout_s=360)
    gox_res = extract_compressible_gox_orifice(
        gox_dir, gox_meta, target_mdot_kg_s=spec.operating_point.mdot_ox_kg_s / spec.ox_orifice.count
    )
    gox_res.update({"cells": gox_run["mesh"]["cells"], "iterations": gox_run["iterations"], "converged": gox_run["converged"]})
    print(
        f"  GOX 5/32 in: Cd_CFD={gox_res['Cd_cfd']:.4f} (assumed 0.738), "
        f"mdot={gox_res['mdot_cfd_kg_s']:.6f} kg/s, P0_req={gox_res['required_P0_bar_for_target_mdot']:.4f} bar, "
        f"M_exit_cl={gox_res['mach_exit_centerline']:.3f}, u_exit_cl={gox_res['u_exit_centerline_m_s']:.1f} m/s, "
        f"mass_err={gox_res['mass_error_pct']:.4f}%, conv={gox_res['converged']}"
    )

    # 3. Splash-Plate Tier 1 smoke run
    print("\n[3/5] Running Splash-Plate Tier 1 smoke run...")
    sp_dir = runs / "splash_plate_1_16_Hd2"
    sp_meta = build_splash_plate_case(
        case_dir=sp_dir,
        jet_diameter_m=spec.fuel_orifice.diameter_m,
        l_over_d=4.0,
        standoff_over_d=2.0,
        plate_diameter_over_d=8.0,
        mdot_kg_s=spec.operating_point.mdot_fuel_kg_s / spec.fuel_orifice.count,
        fluid=spec.operating_point.fuel,
        max_iter=1200,
    )
    sp_run = run_case(sp_dir, solver="simpleFoam")
    sp_res = extract_splash_plate(sp_dir, sp_meta)
    sp_res.update({"cells": sp_run["mesh"]["cells"], "iterations": sp_run["iterations"], "converged": sp_run["converged"]})
    print(
        f"  Splash-Plate: p_stag={sp_res['p_stag_bar']:.4f} bar (Cp={sp_res['Cp_stag']:.3f}), "
        f"max_ur={sp_res['ur_outlet_max_m_s']:.2f} m/s, mass_err={sp_res['mass_error_pct']:.4f}%, conv={sp_res['converged']}"
    )

    # 4. Platelet Tier 1 smoke run
    print("\n[4/5] Running Platelet Tier 1 smoke run (3-port side-fed manifold)...")
    pl_dir = runs / "platelet_3port_diesel"
    pl_meta = build_platelet_case(
        case_dir=pl_dir,
        n_ports=3,
        orifice_width_m=0.8e-3,
        orifice_length_m=3.2e-3,
        pitch_m=3.2e-3,
        header_height_m=3.2e-3,
        channel_depth_m=0.8e-3,
        mdot_total_kg_s=0.015,
        fluid=spec.operating_point.fuel,
        max_iter=1200,
    )
    pl_run = run_case(pl_dir, solver="simpleFoam")
    pl_res = extract_platelet(pl_dir, pl_meta)
    pl_res.update({"cells": pl_run["mesh"]["cells"], "iterations": pl_run["iterations"], "converged": pl_run["converged"]})
    print(
        f"  Platelet 3-port: Cd={pl_res['Cd_overall']:.4f}, dP={pl_res['dP_bar']:.4f} bar, "
        f"port_split={[round(x, 2) for x in pl_res['port_flow_pct']]}%, "
        f"maldist={pl_res['maldistribution_pct']:.2f}%, mass_err={pl_res['mass_error_pct']:.4f}%, conv={pl_res['converged']}"
    )

    # 5. Tier 2 VOF scaffold mesh check
    print("\n[5/5] Verifying Tier 2 VOF scaffold mesh...")
    vof_dir = runs / "mr02_tier2_vof_scaffold"
    build_tier2_vof_scaffold(vof_dir, d_diesel_m=spec.fuel_orifice.diameter_m, fluid_diesel=spec.operating_point.fuel)
    run_foam_cmd(vof_dir, ["blockMesh"], "log.blockMesh", of_env)
    _, cm_log = run_foam_cmd(vof_dir, ["checkMesh"], "log.checkMesh", of_env)
    vof_mesh = parse_check_mesh(cm_log)
    print(f"  Tier 2 VOF scaffold: ok={vof_mesh['ok']}, cells={vof_mesh['cells']}")

    # Plots
    p1 = plot_validation_and_mr02(val_rows, diesel_res, gox_res, plots / "validation1_and_mr02_tier1.png")
    p2 = plot_splash_and_platelet(sp_res, pl_res, plots / "splash_and_platelet_tier1.png")
    print(f"\nSaved plots:\n  {p1}\n  {p2}")

    # Save compact summary JSON (strip long arrays from val_rows except keep them for plotting)
    summary = {
        "openfoam": {"flavor": of_env.flavor, "version": of_env.version},
        "validation1": [
            {k: v for k, v in r.items() if not k.startswith("exit_profile_")}
            for r in val_rows
        ],
        "mr02_diesel_1_16_Ld4": {k: v for k, v in diesel_res.items() if not k.startswith("exit_profile_")},
        "mr02_gox_5_32_Ld4": {k: v for k, v in gox_res.items() if not k.startswith("exit_profile_")},
        "splash_plate_tier1": {k: v for k, v in sp_res.items() if not k.startswith(("plate_", "outlet_"))},
        "platelet_tier1": pl_res,
        "tier2_vof_scaffold_mesh": vof_mesh,
        "plots": [str(p1), str(p2)],
    }
    (results / "milestone1_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"Saved summary: {results / 'milestone1_summary.json'}")


if __name__ == "__main__":
    main()
