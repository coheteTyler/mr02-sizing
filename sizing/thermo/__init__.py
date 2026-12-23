"""MR-02 Diesel/GOX equilibrium and transport thermodynamics (Cantera 3.2.0 + DieselTyp card)."""
from .diesel_gox import (
    DIESEL_CARDS,
    DieselCard,
    GasState,
    R_UNIV,
    equilibrium_state,
    gamma_function,
    reactant_enthalpy_j_per_kg,
)

__all__ = [
    "DIESEL_CARDS",
    "DieselCard",
    "GasState",
    "R_UNIV",
    "equilibrium_state",
    "gamma_function",
    "reactant_enthalpy_j_per_kg",
]
