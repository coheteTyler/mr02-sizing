"""MR-01 hot-fire validation (O/F 1:1, mild-steel pipe chamber, 34 s total data across 2 hot fires).

Tests the diesel/GOX thermodynamic & transient wall-heating model against MR-01's recorded history
(/workspace/staffing/mr02-context.md: Oct 25, 2025 hot fire melted mild steel).

All model numbers PREDICTED; missing MR-01 telemetry items are explicitly flagged.
"""
from __future__ import annotations

from dataclasses import dataclass

from sizing.cooling.cooling import MATERIALS, simulate_transient_wall
from sizing.thermo import GasState, equilibrium_state
from sizing.throat.throat import IN_TO_M, size_throat


@dataclass(frozen=True)
class Mr01Case:
    label: str
    of_ratio: float
    pc_bar: float
    card_name: str
    gas: GasState
    t0_c: float
    exceeds_mild_steel_solidus: bool
    exceeds_mild_steel_liquidus: bool
    wall_t_inner_17s_c: float
    wall_t_inner_34s_c: float


def run_mr01_validation(
    assumed_mdot_kg_s: float = 0.100,
    assumed_bore_in: float = 1.25,
    assumed_wall_in: float = 0.140,  # Sch 40 mild steel pipe wall (3.56 mm)
) -> list[Mr01Case]:
    """Evaluate MR-01 mild-steel pipe chamber at O/F 1.0 (bulk) and local hot-spot O/F 1.5 & 2.5.

    Note: MR-01 exact Pc, mdot, and pipe schedule are not recorded in mr02-context.md, so we sweep
    Pc = 2, 5 bar and both bulk O/F = 1.0 (DieselTyp & DieselS1 upper bound) and poor-mixing
    local hot spots (O/F = 1.5, 2.5 from single unlike-triplet injector).
    """
    mat = MATERIALS["MildSteel1018"]
    specs = [
        ("MR-01 bulk O/F 1.0, Pc 2 bar (DieselTyp)", 1.0, 2.0, "DieselTyp"),
        ("MR-01 bulk O/F 1.0, Pc 5 bar (DieselTyp)", 1.0, 5.0, "DieselTyp"),
        ("MR-01 bulk O/F 1.0, Pc 5 bar (DieselS1 upper band)", 1.0, 5.0, "DieselS1"),
        ("MR-01 local hot spot O/F 1.5, Pc 5 bar (poor mixing)", 1.5, 5.0, "DieselTyp"),
        ("MR-01 local hot spot O/F 2.5, Pc 5 bar (near-stoich streak)", 2.5, 5.0, "DieselTyp"),
    ]
    out: list[Mr01Case] = []
    bore_m = assumed_bore_in * IN_TO_M
    wall_m = assumed_wall_in * IN_TO_M
    a_c = 0.25 * 3.141592653589793 * bore_m ** 2

    for label, of_r, pc_bar, card in specs:
        pc_pa = pc_bar * 1e5
        gas = equilibrium_state(pc_pa, of_r, card)
        # Approximate throat/exit at same Pc & mdot for Bartz convective scaling
        th = size_throat(mdot_kg_s=assumed_mdot_kg_s, pc_pa=pc_pa, of_ratio=of_r, eta_cstar=0.90, cd_t=0.97, bore_d_m=bore_m, card_name=card)
        ar = min(1.0, th.a_t_drill_m2 / a_c)
        mach_c = 0.15 if ar < 0.5 else 0.50
        sim = simulate_transient_wall(
            gas=gas,
            pc_pa=pc_pa,
            cstar_eff_m_s=th.cstar_eff_m_s,
            d_t_m=th.d_t_drill_m,
            r_inner_m=0.5 * bore_m,
            wall_thickness_m=wall_m,
            area_ratio_at_over_a=ar,
            mach=mach_c,
            material_key="MildSteel1018",
            station="mr01_chamber",
            include_soot_rad=(gas.y_soot > 0.01),
            soot_emissivity=0.50 if gas.y_soot > 0.01 else 0.20,
            sample_times_s=(17.0, 34.0),
        )
        out.append(
            Mr01Case(
                label=label,
                of_ratio=of_r,
                pc_bar=pc_bar,
                card_name=card,
                gas=gas,
                t0_c=gas.t0_k - 273.15,
                exceeds_mild_steel_solidus=gas.t0_k > mat.t_melt_solidus_k,
                exceeds_mild_steel_liquidus=gas.t0_k > mat.t_melt_liquidus_k,
                wall_t_inner_17s_c=sim.t_inner_k[0] - 273.15,
                wall_t_inner_34s_c=sim.t_inner_k[1] - 273.15,
            )
        )
    return out
