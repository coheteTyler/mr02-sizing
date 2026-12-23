"""YAML command line for the MR-02, splash-plate, and platelet CFD cases.

Examples:
    python -m cfd list
    python -m cfd run configs/mr02_default.yaml --dry-run
    python -m cfd run configs/splash_plate_default.yaml
    python -m cfd run configs/platelet_default.yaml
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any

import yaml

CFD_ROOT = Path(__file__).resolve().parent
CONFIGS_DIR = CFD_ROOT / "configs"

# Injector families this base knows how to build, and the tiers each one owns.
SUPPORTED: dict[str, dict[str, Any]] = {
    "mr02_doublet_gox": {
        "tiers": (1, 2, 3),
        "solvers": {1: "simpleFoam + rhoPimpleFoam", 2: "interFoam", 3: "simpleFoam + scalarTransportFoam"},
        "description": "MR-02 diesel like-doublet with aimed GOX",
    },
    "splash_plate": {
        "tiers": (1, 2),
        "solvers": {1: "simpleFoam", 2: "interFoam"},
        "description": "Axisymmetric splash-plate impingement",
    },
    "platelet": {
        "tiers": (1,),
        "solvers": {1: "simpleFoam"},
        "description": "Side-fed etched platelet manifold",
    },
}

MAX_PROCS = 2


def resolve_config(path: str | Path) -> Path:
    """Find a YAML config from the cwd or from the cfd package directory."""
    raw = Path(path)
    if raw.is_file():
        return raw.resolve()
    packaged = CFD_ROOT / raw
    if packaged.is_file():
        return packaged.resolve()
    raise FileNotFoundError(f"config not found: {path}")


def load_run_config(path: str | Path) -> dict[str, Any]:
    """Load and validate a run YAML. Raises ValueError on an unsupported tier."""
    cfg_path = resolve_config(path)
    data = yaml.safe_load(cfg_path.read_text())
    if not isinstance(data, dict):
        raise ValueError(f"{cfg_path} did not parse to a mapping")
    injector = str(data.get("injector_type", "")).strip()
    if injector not in SUPPORTED:
        known = ", ".join(sorted(SUPPORTED))
        raise ValueError(f"unknown injector_type '{injector}'. Known: {known}")
    try:
        tier = int(data.get("tier"))
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{cfg_path} is missing an integer tier") from exc
    allowed = SUPPORTED[injector]["tiers"]
    if tier not in allowed:
        raise ValueError(
            f"{injector} supports tiers {list(allowed)}, not tier {tier}"
        )
    n_procs = int(data.get("n_procs", 1))
    if n_procs < 1:
        raise ValueError("n_procs must be >= 1")
    data = dict(data)
    data["injector_type"] = injector
    data["tier"] = tier
    data["n_procs"] = min(n_procs, MAX_PROCS)
    data["config_path"] = str(cfg_path)
    data["solver"] = SUPPORTED[injector]["solvers"][tier]
    return data


def list_configs(configs_dir: Path = CONFIGS_DIR) -> list[Path]:
    if not configs_dir.is_dir():
        return []
    return sorted(p for p in configs_dir.glob("*.yaml") if p.is_file())


def format_list() -> str:
    lines = ["Injector families:"]
    for name, info in SUPPORTED.items():
        tiers = ", ".join(str(t) for t in info["tiers"])
        lines.append(f"  {name:20s}  tiers {tiers:8s}  {info['description']}")
    lines.append("")
    lines.append("Configs:")
    found = list_configs()
    if not found:
        lines.append("  (none)")
    for path in found:
        try:
            cfg = load_run_config(path)
            lines.append(
                f"  {path.relative_to(CFD_ROOT)}  "
                f"{cfg['injector_type']} tier {cfg['tier']}  solver {cfg['solver']}"
            )
        except (ValueError, FileNotFoundError) as exc:
            lines.append(f"  {path.name}  INVALID: {exc}")
    return "\n".join(lines)


def format_dry_run(cfg: dict[str, Any]) -> str:
    """Human-readable plan. Does not mesh and does not launch a solver."""
    lines = [
        f"dry-run: {cfg['config_path']}",
        f"  name: {cfg.get('name', '(unnamed)')}",
        f"  injector_type: {cfg['injector_type']}",
        f"  tier: {cfg['tier']}",
        f"  solver: {cfg['solver']}",
        f"  n_procs: {cfg['n_procs']} (cap {MAX_PROCS})",
        "  action: case will not be executed",
    ]
    if cfg["injector_type"] == "mr02_doublet_gox" and cfg["tier"] == 3:
        from cfd.geometries.mr02_chamber_mixing import mixing_operating_point

        op = mixing_operating_point(float(cfg.get("pc_bar", 5.0)))
        panels = cfg.get("panels", ["a", "c", "e"])
        lines.append(f"  panels: {panels}")
        lines.append(f"  chamber_length_m: {cfg.get('chamber_length_m', 0.075)}")
        lines.append(f"  Pc_bar: {op['pc_bar']}")
        lines.append(f"  mdot_fuel_kg_s: {op['mdot_fuel_kg_s']}")
        lines.append(f"  mdot_ox_kg_s: {op['mdot_ox_kg_s']}")
        lines.append(f"  momentum_flux_ratio_J: {op['momentum_flux_ratio_J']}")
        lines.append(f"  u_diesel_model_m_s: {op['u_diesel_model_m_s']}")
        lines.append(f"  u_gox_model_m_s: {op['u_gox_model_m_s']}")
    elif cfg["injector_type"] == "splash_plate":
        lines.append(f"  l_over_d: {cfg.get('l_over_d', 4.0)}")
        lines.append(f"  standoff_over_d: {cfg.get('standoff_over_d', 2.0)}")
        lines.append(f"  plate_diameter_over_d: {cfg.get('plate_diameter_over_d', 8.0)}")
    elif cfg["injector_type"] == "platelet":
        lines.append(f"  n_ports: {cfg.get('n_ports', 3)}")
        lines.append(f"  mdot_total_kg_s: {cfg.get('mdot_total_kg_s', 0.015)}")
    return "\n".join(lines)


def _case_dir(cfg: dict[str, Any]) -> Path:
    rel = cfg.get("run_dir")
    if rel:
        path = Path(rel)
        if not path.is_absolute():
            path = CFD_ROOT / path
        return path
    name = str(cfg.get("name", "case")).replace(" ", "_")
    return CFD_ROOT / "runs" / f"cli_{name}_tier{cfg['tier']}"


def execute(cfg: dict[str, Any]) -> dict[str, Any]:
    """Build and run the case described by cfg. Tier 3 writes the study summary."""
    injector = cfg["injector_type"]
    tier = cfg["tier"]
    n_procs = cfg["n_procs"]
    if injector == "mr02_doublet_gox" and tier == 3:
        from cfd.run_tier3_mixing import run_study

        panels = tuple(cfg.get("panels", ["a", "c", "e"]))
        return run_study(
            panels=panels,
            pc_bar=float(cfg.get("pc_bar", 5.0)),
            length_m=float(cfg.get("chamber_length_m", 0.075)),
            n_procs=n_procs,
            flow_iters=int(cfg.get("flow_iterations", 400)),
            scalar_iters=int(cfg.get("scalar_iterations", 120)),
        )
    from cfd.openfoam import detect_openfoam, run_case
    from cfd.schema import IN_TO_M, load_mr02_spec, mr02_diesel_props

    of_env = detect_openfoam()
    case_dir = _case_dir(cfg)
    spec = load_mr02_spec(pc_bar=float(cfg.get("pc_bar", 5.0)))
    if injector == "mr02_doublet_gox" and tier == 1:
        from cfd.geometries.mr02_doublet_gox import (
            build_compressible_gox_orifice_case,
            build_incompressible_orifice_case,
        )

        which = str(cfg.get("orifice", "fuel"))
        if which == "ox":
            if spec.ox_orifice is None:
                raise RuntimeError("MR-02 spec has no oxidizer orifice")
            build_compressible_gox_orifice_case(
                case_dir,
                spec.ox_orifice.diameter_m,
                float(cfg.get("l_over_d", 4.0)),
                float(cfg.get("p0_in_pa", 6.1748e5)),
                spec.operating_point.pc_pa,
                spec.operating_point.T_ox_k,
                spec.operating_point.ox,
            )
            return run_case(case_dir, "rhoPimpleFoam", of_env)
        build_incompressible_orifice_case(
            case_dir,
            spec.fuel_orifice.diameter_m,
            float(cfg.get("l_over_d", 4.0)),
            float(cfg.get("mdot_kg_s", spec.operating_point.mdot_fuel_kg_s / spec.fuel_orifice.count)),
            spec.operating_point.fuel,
        )
        return run_case(case_dir, "simpleFoam", of_env)
    if injector == "mr02_doublet_gox" and tier == 2:
        from cfd.geometries.mr02_vof import build_mr02_tier2_vof_case
        from cfd.openfoam import run_parallel_vof_case

        panel = str(cfg.get("panel", "c"))
        build_mr02_tier2_vof_case(case_dir, panel_id=panel, n_procs=n_procs)
        return run_parallel_vof_case(case_dir, solver="interFoam", n_procs=n_procs, use_topo_set=True, of_env=of_env)
    if injector == "splash_plate" and tier == 1:
        from cfd.geometries.splash_plate import build_splash_plate_case

        build_splash_plate_case(
            case_dir,
            jet_diameter_m=float(cfg.get("jet_diameter_m", (1.0 / 16.0) * IN_TO_M)),
            l_over_d=float(cfg.get("l_over_d", 4.0)),
            standoff_over_d=float(cfg.get("standoff_over_d", 2.0)),
            plate_diameter_over_d=float(cfg.get("plate_diameter_over_d", 8.0)),
            mdot_kg_s=float(cfg.get("mdot_kg_s", 0.0195)),
            fluid=mr02_diesel_props(),
        )
        return run_case(case_dir, "simpleFoam", of_env)
    if injector == "splash_plate" and tier == 2:
        from cfd.geometries.splash_plate import build_splash_plate_vof_case
        from cfd.openfoam import run_parallel_vof_case

        build_splash_plate_vof_case(
            case_dir,
            jet_diameter_m=float(cfg.get("jet_diameter_m", (1.0 / 16.0) * IN_TO_M)),
            n_procs=n_procs,
            standoff_over_d=float(cfg.get("standoff_over_d", 2.0)),
            plate_diameter_over_d=float(cfg.get("plate_diameter_over_d", 8.0)),
        )
        return run_parallel_vof_case(case_dir, solver="interFoam", n_procs=n_procs, use_topo_set=False, of_env=of_env)
    if injector == "platelet" and tier == 1:
        from cfd.geometries.platelet import build_platelet_case

        build_platelet_case(
            case_dir,
            n_ports=int(cfg.get("n_ports", 3)),
            orifice_width_m=float(cfg.get("orifice_width_m", 0.8e-3)),
            orifice_length_m=float(cfg.get("orifice_length_m", 3.2e-3)),
            pitch_m=float(cfg.get("pitch_m", 3.2e-3)),
            mdot_total_kg_s=float(cfg.get("mdot_total_kg_s", 0.015)),
            fluid=mr02_diesel_props(),
        )
        return run_case(case_dir, "simpleFoam", of_env)
    raise ValueError(f"no executor for {injector} tier {tier}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="cfd", description="YAML front end for the injector CFD base")
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("list", help="list injector families and YAML configs")
    run_p = sub.add_parser("run", help="run a YAML config, or print the plan with --dry-run")
    run_p.add_argument("config", help="path to a YAML config")
    run_p.add_argument("--dry-run", action="store_true", help="validate and print the plan without solving")
    args = parser.parse_args(argv)
    try:
        if args.command == "list":
            print(format_list())
            return 0
        cfg = load_run_config(args.config)
        if args.dry_run:
            print(format_dry_run(cfg))
            return 0
        result = execute(cfg)
        print(f"completed {cfg['injector_type']} tier {cfg['tier']}")
        if isinstance(result, dict) and "converged" in result:
            print(f"converged: {result['converged']}")
        return 0
    except (FileNotFoundError, ValueError, KeyError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
