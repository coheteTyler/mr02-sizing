"""US pump diesel (ASTM D975 No. 2-D S15) CEA fuel cards, derived from sourced samples.

Derivation: DIESEL_CARD.md. Every input below is a measured sample value from a cited source
(see DIESEL_PROPERTIES.md); nothing is fitted. Card = one 'CH_a' formula unit per mole.
"""
from __future__ import annotations
from dataclasses import dataclass
from rocketcea.cea_obj import add_new_fuel

# --- constants (kJ/mol, 298.15 K, 1 bar). CODATA Key Values (Cox et al. 1989) / NIST WebBook.
# NIST WebBook pages could not be fetched from this box; values cross-checked against Cantera's
# GRI-Mech 3.0 thermo (CO2 -393.5, H2O(g) -241.8) in test_adapter.py.
HF_CO2_G = -393.51
HF_H2O_L = -285.83
HF_H2O_G = -241.826
DHVAP_H2O = HF_H2O_G - HF_H2O_L          # 44.004 kJ/mol; NIST WebBook dHvap(298 K) = 43.99
M_C, M_H, M_H2O = 12.011, 1.008, 18.015  # g/mol (IUPAC conventional)

@dataclass(frozen=True)
class Sample:
    key: str
    source: str
    wC: float            # wt %
    wH: float            # wt %
    hhv: float | None = None   # MJ/kg gross (constant-pressure, liquid water), as reported
    lhv: float | None = None   # MJ/kg net, as reported
    rho15: float | None = None  # kg/m3 near 15 C
    visc40: float | None = None  # mm2/s
    note: str = ""

    @property
    def a(self) -> float:           # H atoms per C atom
        return (self.wH / M_H) / (self.wC / M_C)
    @property
    def m_unit(self) -> float:      # kg/mol of the CH_a unit
        return (M_C + self.a * M_H) / 1000.0
    @property
    def water_per_kg(self) -> float:  # kg H2O per kg fuel
        return self.wH / 100 * M_H2O / (2 * M_H)
    @property
    def hhv_mj(self) -> float:
        if self.hhv is not None:
            return self.hhv
        return self.lhv + self.water_per_kg * DHVAP_H2O / M_H2O * 1000 / 1000  # MJ/kg water latent
    @property
    def lhv_mj(self) -> float:
        return self.lhv if self.lhv is not None else self.hhv - self.water_per_kg * DHVAP_H2O / M_H2O
    @property
    def hf_kj_mol(self) -> float:   # per CH_a unit; DIESEL_CARD.md eq. (3)
        return HF_CO2_G + self.a / 2 * HF_H2O_L + self.hhv_mj * 1000 * self.m_unit
    @property
    def hf_kj_kg(self) -> float:
        return self.hf_kj_mol / self.m_unit

# --- measured No. 2-D S15 samples ------------------------------------------------------------
S1 = Sample("D2-S1", "PNNL/CRC ULSD, Bays et al. SAE Int.J.Fuels Lubr. 2022, OSTI 1922451 Table A1 (D5291, D4809)",
            86.7, 13.3, hhv=47.20, lhv=44.32, rho15=853.6, visc40=2.8, note="density at 15.6 C")
S2 = Sample("D2-S2", "Commercial ULSD, DTIC AD1106511 (TFLRF) Table 4 (C/H, net HoC D4809)",
            86.48, 13.68, lhv=43.295, rho15=832.8)
S3 = Sample("D2-S3", "NREL ULSD-A, McCormick et al. 2024 (LHV, H wt%; C = 100 - H, S 5 ppm neglected)",
            100 - 13.34, 13.34, lhv=43.12, rho15=843.0, visc40=3.2)
S4 = Sample("D2-S4", "TFLRF No.415 ULSD (gross D240); SECONDARY, quoted by KasperCalc (primary PDF not fetchable)",
            86.96, 13.02, hhv=45.287, rho15=858.0)
SAMPLES = [S1, S2, S3, S4]

def mean_sample() -> Sample:
    n = len(SAMPLES)
    m = lambda f: sum(f(s) for s in SAMPLES) / n
    return Sample("D2-typ", "mean of D2-S1..S4 (equal weight; wt% C/H, gross HHV, density)",
                  m(lambda s: s.wC / (s.wC + s.wH) * 100), m(lambda s: s.wH / (s.wC + s.wH) * 100),
                  hhv=m(lambda s: s.hhv_mj), rho15=m(lambda s: s.rho15))

# --- No. 1-D S15 (winter bound): PROXY, no direct No.1-D elemental/heating-value dataset found ----
# CRC Report 647 (2006) World Fuel Sampling Program, jet fuel survey: H typically 14-14.5 wt%,
# average net heat content 18,512 Btu/lb. Jet/kerosene stands in for No. 1-D (same fuel family).
BTU_LB_TO_MJ_KG = 2.326e-3
D1_PROXY = Sample("D1-proxy", "CRC-647 jet survey: H 14.25 wt% (mid of 14-14.5), net 18,512 Btu/lb; PROXY for No.1-D S15",
                  100 - 14.25, 14.25, lhv=18512 * BTU_LB_TO_MJ_KG, rho15=810.0,
                  note="rho 806-825 EPA 1-D test fuel (API 44-40); 810 = Marathon No.1 ULSD SDS 6.76 lb/gal")

def cea_card(s: Sample, name: str) -> str:
    return (f"fuel {name}  C 1 H {s.a:.5f}\n"
            f"h,kj/mol={s.hf_kj_mol:.4f}  t(k)=298.15\n")

CARDS = {}
def register():
    for tag, s in {"DieselTyp": mean_sample(), "DieselS1": S1, "DieselS2": S2, "DieselS3": S3,
                   "DieselS4": S4, "D1Proxy": D1_PROXY}.items():
        add_new_fuel(tag, cea_card(s, tag))
        CARDS[tag] = s
register()

# --- verification: does the CEA card reproduce its source heating value? ---------------------
def cea_heats_mj_per_kg(fuel_name: str, a: float, m_unit: float, pc_psi: float = 100.0):
    """HHV and LHV (MJ/kg fuel) implied by a CEA fuel card, via CEA's own reactant enthalpy
    (get_Chamber_H, BTU/lb of mixture) at 298.15 K and the stoichiometric mixture
    CH_a + (1+a/4) O2 -> CO2 + (a/2) H2O. Product enthalpies from Cantera GRI-Mech 3.0 at 298.15 K."""
    import cantera as ct
    from rocketcea.cea_obj import CEA_Obj
    n_o2 = 1 + a / 4
    mr = n_o2 * 31.998 / (m_unit * 1000)                      # kg O2 / kg fuel
    cea = CEA_Obj(oxName="GOX", fuelName=fuel_name)
    h_mix = cea.get_Chamber_H(pc_psi, mr, 1.0) * 2326.0      # J/kg mixture (BTU/lb -> J/kg)
    h_react_mol = h_mix * (m_unit * (1 + mr))                # J per mol CH_a unit
    g = ct.Solution("gri30.yaml")
    g.TP = 298.15, 1e5
    h = {sp: g.species(sp).thermo.h(298.15) / 1e6 for sp in ("CO2", "H2O")}   # J/kmol -> kJ/mol
    h_prod = h["CO2"] + a / 2 * h["H2O"]                     # kJ/mol, H2O(g)
    lhv = (h_react_mol / 1e3 - h_prod) / m_unit / 1e3        # MJ/kg
    hhv = lhv + a / 2 * DHVAP_H2O / m_unit / 1e3
    return hhv, lhv
