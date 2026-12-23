"""Roache / Celik grid-convergence index and MR-02 wall-spacing estimates.

Grid Convergence Index
----------------------
Roache (1994, 1998) and the ASME J. Fluids Engineering procedure of
Celik, Ghia, Roache, Freitas, Coleman and Raad (2008), which is the
procedure associated with ASME V&V 20:

    r21 = h2 / h1,   r32 = h3 / h2,   h1 < h2 < h3
    ε21 = φ2 - φ1,   ε32 = φ3 - φ2
    p = |ln|ε32/ε21| + q(p)| / ln(r21)
    q(p) = ln( (r21^p - s) / (r32^p - s) )
    s = sign(ε32/ε21)

q = 0 when r21 = r32. Otherwise p is the fixed point of that equation,
started from the q = 0 term as Celik et al. specify. Negative ε32/ε21 is
oscillatory convergence.

    φ_ext = (r21^p * φ1 - φ2) / (r21^p - 1)
    e_a   = |φ1 - φ2| / |φ1|
    GCI_fine = Fs * e_a / (r21^p - 1)
    GCI_coarse = r21^p * GCI_fine          (Roache coarse-grid scaling)
    GCI_32 = Fs * |φ2 - φ3| / |φ2| / (r32^p - 1)
    asymptotic ratio = GCI_32 / (r21^p * GCI_21)

Fs = 1.25 for a three-grid study and Fs = 3 for a two-grid study
(Roache 1998; Celik et al. 2008). For a pure power-law error the
asymptotic ratio equals |φ1/φ2| once p is fitted to the same three
grids, so a value near 1 means the fine-pair solution has settled.

Wall spacing
------------
Skin friction from Schlichting's flat-plate laws and the Colebrook-White
pipe law, then u_τ = U * sqrt(Cf / 2) and y1 = y+ * ν / u_τ.
OpenFOAM is cell-centred, so the wall-adjacent hex height that places the
centroid at y1 is 2*y1. MR-02 orifice results are PREDICTED: they are
correlation estimates, not a resolved CFD y+.

References
----------
- Roache, P. J. (1994). ASME J. Fluids Eng. 116(3), 405-413.
- Roache, P. J. (1998). Verification and Validation in Computational
  Science and Engineering. Hermosa.
- Celik, I. B., Ghia, U., Roache, P. J., Freitas, C. J., Coleman, H. W.
  and Raad, P. E. (2008). ASME J. Fluids Eng. 130(7), 078001.
- Colebrook, C. F. (1939). J. Inst. Civil Engineers 11(4), 133-156.
- Schlichting, H. (1979). Boundary-Layer Theory, 7th ed. McGraw-Hill.
- Blasius, H. (1908). Z. Math. Phys. 56, 1-37 (laminar law as given by
  Schlichting).
- Hagen (1839) / Poiseuille (1840): laminar pipe λ = 64/Re.
- Swamee, P. K. and Jain, A. K. (1976). J. Hydraul. Div. ASCE 102(5),
  657-664. Explicit guess only; the returned λ is the Colebrook root.
"""
from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass, field
from fractions import Fraction
from typing import Any, Sequence

import numpy as np

from .schema import IN_TO_M, load_mr02_spec

# ---------------------------------------------------------------------------
# Citations
# ---------------------------------------------------------------------------

REF_ROACHE_1994 = (
    "Roache, P. J. (1994). Perspective: A method for uniform reporting of "
    "grid refinement studies. ASME J. Fluids Eng. 116(3), 405-413."
)
REF_ROACHE_1998 = (
    "Roache, P. J. (1998). Verification and Validation in Computational "
    "Science and Engineering. Hermosa Publishers. Fs = 1.25 (three or more "
    "grids) and Fs = 3 (two grids)."
)
REF_CELIK_2008 = (
    "Celik, I. B., Ghia, U., Roache, P. J., Freitas, C. J., Coleman, H. W. "
    "and Raad, P. E. (2008). Procedure for estimation and reporting of "
    "uncertainty due to discretization in CFD applications. ASME J. Fluids "
    "Eng. 130(7), 078001. ASME V&V 20 procedure."
)
REF_COLEBROOK_1939 = (
    "Colebrook, C. F. (1939). Turbulent flow in pipes, with particular "
    "reference to the transition region between the smooth and rough pipe "
    "laws. J. Inst. Civil Engineers 11(4), 133-156."
)
REF_SCHLICHTING = (
    "Schlichting, H. (1979). Boundary-Layer Theory, 7th ed. McGraw-Hill. "
    "Local 1/7-power c_f = 0.0592 Re_x^{-1/5}; matching average "
    "C_F = 0.074 Re_L^{-1/5}; Prandtl-Schlichting average "
    "C_F = 0.455 / (log10 Re_L)^{2.58}; turbulent δ/x = 0.37 Re_x^{-1/5}."
)
REF_BLASIUS = (
    "Blasius, H. (1908). Grenzschichten in Fluessigkeiten mit kleiner "
    "Reibung. Z. Math. Phys. 56, 1-37. Local c_f = 0.664 Re_x^{-1/2} and "
    "δ_99/x = 5.0 Re_x^{-1/2}, as stated by Schlichting."
)
REF_HAGEN_POISEUILLE = (
    "Hagen (1839) / Poiseuille (1840) laminar pipe law: Darcy λ = 64/Re_D, "
    "so Fanning Cf = λ/4 = 16/Re_D."
)
REF_SWAMEE_JAIN = (
    "Swamee, P. K. and Jain, A. K. (1976). J. Hydraul. Div. ASCE 102(5), "
    "657-664. Used only as the initial guess for the Colebrook iteration."
)

# Classical regime switches used with the laws above. They are the usual
# textbook limits of those correlations, not MR-02 measurements.
PIPE_TRANSITION_RE = 2300.0
PLATE_TRANSITION_RE = 5.0e5

# Task-specified MR-02 fluids for the wall-spacing estimator.
# Diesel differs from schema.mr02_diesel_props (rho=846.9, nu=2.8e-6).
# GOX density is the 5-bar value used in D_cfd.md §5.2. schema.mr02_gox_props
# at Pc=5 bar, T=306.094 K, R=259.84 J/(kg·K) rounds to this density;
# schema uses mu=2.08e-5 Pa·s, this estimator uses 2.06e-5 Pa·s.
DIESEL_RHO_KG_M3 = 830.0
DIESEL_MU_PA_S = 2.5e-3
GOX_RHO_KG_M3 = 6.286
GOX_MU_PA_S = 2.06e-5

# Tier-2 jet speeds imposed in the VOF studies (D_cfd.md §5.2 and §6.1).
# Not recomputed here. Bulk bore speeds are reported separately from continuity.
DIESEL_JET_U_M_S = 15.76
GOX_JET_U_M_S = 180.5

DIESEL_HOLE = Fraction(1, 16)  # in
GOX_HOLE = Fraction(5, 32)  # in
_INCH_MM = Fraction(254, 10)  # 25.4 mm per inch


def fractional_inch(inches: Fraction | float, *, limit_den: int = 64) -> str:
    """Format a length as a reduced imperial fraction plus millimetres.

    Hole, post and gap sizes that are binary-inch drills stay on the
    standard fraction (1/16, 5/32, ...). Millimetres are the exact
    conversion inches * 25.4, not a rounded float of metres.
    """
    frac = Fraction(inches).limit_denominator(limit_den)
    if frac.denominator == 1:
        inch_s = f"{frac.numerator} in"
    else:
        inch_s = f"{frac.numerator}/{frac.denominator} in"
    mm = frac * _INCH_MM
    mm_s = format(float(mm), ".6f").rstrip("0").rstrip(".")
    return f"{inch_s} ({mm_s} mm)"


def inches_to_m(inches: Fraction | float) -> float:
    """Metres from an exact inch fraction. 1 in = 0.0254 m (schema.IN_TO_M)."""
    return float(Fraction(inches) * Fraction(254, 10000))


# ---------------------------------------------------------------------------
# GCI
# ---------------------------------------------------------------------------


def default_safety_factor(n_grids: int) -> float:
    """Fs = 1.25 for three or more grids, 3.0 for two grids (Roache 1998)."""
    if n_grids >= 3:
        return 1.25
    if n_grids == 2:
        return 3.0
    raise ValueError("GCI safety factor is defined for 2 or 3+ grids, got %s" % n_grids)


def representative_cell_size(
    n_cells: int,
    *,
    volume_m3: float,
    dimension: int = 3,
) -> float:
    """Celik et al. (2008) representative spacing.

    3D: h = (1/N * Σ ΔV_i)^(1/3) = (V/N)^(1/3) when only the total volume
    is known. 2D uses h = (A/N)^(1/2). 1D uses h = L/N.
    """
    if n_cells <= 0:
        raise ValueError("n_cells must be positive")
    if volume_m3 <= 0.0:
        raise ValueError("volume_m3 must be positive")
    if dimension not in (1, 2, 3):
        raise ValueError("dimension must be 1, 2 or 3")
    return (volume_m3 / float(n_cells)) ** (1.0 / float(dimension))


def observed_order(
    r21: float,
    r32: float,
    eps21: float,
    eps32: float,
    *,
    tol: float = 1e-12,
    max_iter: int = 80,
) -> tuple[float, int]:
    """Apparent order p from Celik et al. (2008) Eqs. (3a-c).

    Returns (p, iterations). iterations is 0 when r21 == r32, because
    q(p) = 0 and the fixed-point equation collapses to
    p = |ln|ε32/ε21|| / ln(r21).

    The iteration is the fixed-point map Celik specifies, with the initial
    guess equal to that first term. A second pass under-relaxes by one half
    if the plain map does not converge. The fixed point is unchanged.
    """
    if r21 <= 1.0 or r32 <= 1.0:
        raise ValueError(f"refinement ratios must be > 1 (r21={r21}, r32={r32})")
    if eps21 == 0.0 or eps32 == 0.0:
        raise ValueError("observed order is undefined when a successive difference is zero")
    s = 1.0 if (eps32 / eps21) > 0.0 else -1.0
    ln_ratio = math.log(abs(eps32 / eps21))
    ln_r21 = math.log(r21)
    constant_r = abs(r21 - r32) <= 1e-14 * max(1.0, abs(r21))
    if constant_r:
        return abs(ln_ratio) / ln_r21, 0

    def p_map(p: float) -> float:
        num = math.pow(r21, p) - s
        den = math.pow(r32, p) - s
        if num <= 0.0 or den <= 0.0:
            raise ValueError("q(p) argument is non-positive")
        q = math.log(num / den)
        return abs(ln_ratio + q) / ln_r21

    p0 = abs(ln_ratio) / ln_r21
    if p0 < 1e-8:
        p0 = 1.0

    def _iterate(start: float, relax: float) -> tuple[float, int] | None:
        p = start
        for it in range(1, max_iter + 1):
            try:
                p_new = p_map(p)
            except (ValueError, OverflowError):
                p = min(max(p * 1.25, 0.25), 12.0)
                continue
            if not math.isfinite(p_new) or p_new <= 0.0:
                p = min(max(p * 1.25, 0.25), 12.0)
                continue
            p_next = (1.0 - relax) * p + relax * p_new
            if abs(p_next - p) <= tol * max(1.0, abs(p_next)):
                return p_next, it
            p = p_next
        return None

    found = _iterate(p0, 1.0)
    if found is not None:
        return found
    found = _iterate(p0, 0.5)
    if found is not None:
        # Count both passes so a caller can see the fallback was used.
        return found[0], max_iter + found[1]
    raise RuntimeError(
        "Celik fixed-point solver for p did not converge "
        f"(r21={r21}, r32={r32}, eps21={eps21}, eps32={eps32})"
    )


@dataclass(frozen=True)
class GridConvergenceResult:
    """One Roache / Celik GCI study on a scalar quantity of interest.

    Relative errors and GCI values are fractions (0.016 = 1.6%), not
    percentages. GCI_fine is the fine-grid band. GCI_coarse is Roache's
    r21^p * GCI_fine scaling onto the coarser member of the fine pair.
    GCI_32 is the fine-style GCI of the medium/coarse pair.
    """

    quantity: str
    n_grids: int
    h: tuple[float, ...]
    phi: tuple[float, ...]
    r21: float
    r32: float | None
    eps21: float
    eps32: float | None
    convergence: str  # "monotonic", "oscillatory", "divergent", "identical"
    oscillatory: bool
    oscillatory_fraction: float
    order_used: float | None
    observed_order: float | None
    formal_order: float | None
    order_iterations: int
    safety_factor: float
    phi_ext: float | None
    phi_ext_32: float | None
    e_a_21: float | None
    e_ext_21: float | None
    e_a_32: float | None
    gci_fine: float | None
    gci_coarse: float | None
    gci_32: float | None
    asymptotic_ratio: float | None
    asymptotic_identity: float | None
    in_asymptotic_range: bool
    ratios_meet_recommendation: bool
    gci_reliable: bool
    input_reordered: bool
    phi_fine_low: float | None
    phi_fine_high: float | None
    notes: tuple[str, ...] = ()
    references: tuple[str, ...] = (
        REF_ROACHE_1994,
        REF_ROACHE_1998,
        REF_CELIK_2008,
    )

    def to_dict(self) -> dict[str, Any]:
        return _jsonable(asdict(self))

    def to_json(self, *, indent: int = 2) -> str:
        return json.dumps(self.to_dict(), indent=indent, sort_keys=False)

    def to_markdown(self) -> str:
        return format_gci_markdown(self)


def format_gci_markdown(result: GridConvergenceResult) -> str:
    """Markdown summary of one GCI study. Fractions are also shown as percents."""

    def pct(x: float | None) -> str:
        if x is None:
            return "n/a"
        return f"{100.0 * x:.4g}% ({x:.6g})"

    def num(x: float | None, spec: str = ".8g") -> str:
        if x is None:
            return "n/a"
        return format(x, spec)

    lines = [
        f"# Grid Convergence Index — {result.quantity}",
        "",
        f"Convergence: **{result.convergence}**. "
        f"Safety factor Fs = {result.safety_factor:g} "
        f"({'three-grid' if result.n_grids >= 3 else 'two-grid'} Roache / Celik value).",
        "",
        "| Grid | h | φ |",
        "|---|---:|---:|",
    ]
    labels = ("fine (1)", "medium (2)", "coarse (3)")
    for i, (h, phi) in enumerate(zip(result.h, result.phi)):
        label = labels[i] if i < len(labels) else str(i + 1)
        lines.append(f"| {label} | {h:.8g} | {phi:.8g} |")
    lines.extend(
        [
            "",
            f"- r21 = h2/h1 = {result.r21:.8g}",
            f"- r32 = h3/h2 = {num(result.r32)}",
            f"- ε21 = φ2 − φ1 = {result.eps21:.8g}",
            f"- ε32 = φ3 − φ2 = {num(result.eps32)}",
            f"- Order used p = {num(result.order_used)} "
            f"(observed {num(result.observed_order)}, formal {num(result.formal_order)}, "
            f"fixed-point iterations {result.order_iterations})",
            f"- Richardson φ_ext = {num(result.phi_ext)}",
            f"- φ_ext,32 = {num(result.phi_ext_32)}",
            f"- Approximate relative error e_a,21 = {pct(result.e_a_21)}",
            f"- Extrapolated relative error e_ext,21 = {pct(result.e_ext_21)}",
            f"- GCI_fine (GCI_21) = {pct(result.gci_fine)}",
            f"- GCI_coarse = r21^p · GCI_fine = {pct(result.gci_coarse)}",
            f"- GCI_32 = {pct(result.gci_32)}",
            f"- Asymptotic ratio GCI_32 / (r21^p · GCI_21) = {num(result.asymptotic_ratio)}",
            f"- |φ1/φ2| (algebraic identity for a fitted monotonic p) = {num(result.asymptotic_identity)}",
            f"- In asymptotic range (|ratio − 1| small, monotonic, r ≥ 1.3): "
            f"{'yes' if result.in_asymptotic_range else 'no'}",
            f"- Oscillatory fraction = {100.0 * result.oscillatory_fraction:.4g}%",
            f"- GCI treated as reliable: {'yes' if result.gci_reliable else 'no'}",
        ]
    )
    if result.gci_fine is not None and result.phi_fine_low is not None:
        lines.append(
            f"- Fine-grid band: φ1 = {result.phi[0]:.8g} "
            f"± GCI → [{result.phi_fine_low:.8g}, {result.phi_fine_high:.8g}]"
        )
    if result.notes:
        lines.append("")
        lines.append("Notes:")
        for note in result.notes:
            lines.append(f"- {note}")
    lines.extend(["", "References:", *[f"- {ref}" for ref in result.references], ""])
    return "\n".join(lines)


def grid_convergence(
    phi: Sequence[float],
    h: Sequence[float] | None = None,
    *,
    n_cells: Sequence[int] | None = None,
    volume_m3: float | None = None,
    dimension: int = 3,
    formal_order: float | None = None,
    fs: float | None = None,
    quantity: str = "phi",
    asymptotic_tolerance: float = 0.1,
    min_refinement_ratio: float = 1.3,
) -> GridConvergenceResult:
    """Roache GCI for two grids, or the Celik three-grid procedure.

    ``phi`` and ``h`` may arrive in any order. They are sorted so that
    index 1 is the finest grid (smallest h). Pass ``n_cells`` and
    ``volume_m3`` instead of ``h`` to use Celik's representative spacing.

    Two grids require ``formal_order`` (the design order of the scheme)
    and use Fs = 3 unless ``fs`` is set. Three grids solve for the
    observed order and use Fs = 1.25 unless ``fs`` is set.
    """
    phi_in = [float(v) for v in phi]
    if h is None:
        if n_cells is None or volume_m3 is None:
            raise ValueError("pass h, or both n_cells and volume_m3")
        if len(n_cells) != len(phi_in):
            raise ValueError("n_cells and phi must have the same length")
        h_in = [
            representative_cell_size(int(n), volume_m3=volume_m3, dimension=dimension)
            for n in n_cells
        ]
    else:
        h_in = [float(v) for v in h]
    if len(phi_in) != len(h_in):
        raise ValueError("phi and h must have the same length")
    if len(phi_in) not in (2, 3):
        raise ValueError("GCI study needs 2 or 3 grids (Celik uses three; Roache also allows two)")
    if any(not math.isfinite(v) for v in phi_in + h_in):
        raise ValueError("phi and h must be finite")
    if any(v <= 0.0 for v in h_in):
        raise ValueError("grid spacing h must be positive")
    if formal_order is not None and formal_order <= 0.0:
        raise ValueError("formal_order must be positive")
    if fs is not None and fs <= 0.0:
        raise ValueError("safety factor Fs must be positive")

    order = sorted(range(len(h_in)), key=lambda i: (h_in[i], i))
    input_reordered = order != list(range(len(h_in)))
    h_sorted = tuple(h_in[i] for i in order)
    phi_sorted = tuple(phi_in[i] for i in order)
    if len(set(h_sorted)) != len(h_sorted):
        raise ValueError("grid spacings must be distinct")

    n_grids = len(h_sorted)
    safety = float(fs) if fs is not None else default_safety_factor(n_grids)
    h1, h2 = h_sorted[0], h_sorted[1]
    phi1, phi2 = phi_sorted[0], phi_sorted[1]
    r21 = h2 / h1
    eps21 = phi2 - phi1
    notes: list[str] = []
    if input_reordered:
        notes.append("Inputs were reordered so h1 < h2 < h3 (index 1 is the finest grid).")
    if r21 < min_refinement_ratio:
        notes.append(
            f"r21 = {r21:.4g} is below the Celik recommendation r ≥ {min_refinement_ratio:g}."
        )

    if n_grids == 2:
        if formal_order is None:
            raise ValueError(
                "two-grid GCI needs formal_order (observed p cannot be computed); "
                "Fs defaults to 3"
            )
        return _finish_gci(
            quantity=quantity,
            h=h_sorted,
            phi=phi_sorted,
            r21=r21,
            r32=None,
            eps21=eps21,
            eps32=None,
            order_used=float(formal_order),
            observed_order=None,
            formal_order=float(formal_order),
            order_iterations=0,
            safety=safety,
            input_reordered=input_reordered,
            notes=tuple(notes),
            asymptotic_tolerance=asymptotic_tolerance,
            min_refinement_ratio=min_refinement_ratio,
            identical=eps21 == 0.0,
        )

    h3 = h_sorted[2]
    phi3 = phi_sorted[2]
    r32 = h3 / h2
    eps32 = phi3 - phi2
    if r32 < min_refinement_ratio:
        notes.append(
            f"r32 = {r32:.4g} is below the Celik recommendation r ≥ {min_refinement_ratio:g}."
        )
    if eps21 == 0.0 or eps32 == 0.0:
        notes.append(
            "A successive solution difference is zero, so the observed order is undefined. "
            "GCI_fine is 0 when the fine pair agrees."
        )
        return _finish_gci(
            quantity=quantity,
            h=h_sorted,
            phi=phi_sorted,
            r21=r21,
            r32=r32,
            eps21=eps21,
            eps32=eps32,
            order_used=None,
            observed_order=None,
            formal_order=formal_order,
            order_iterations=0,
            safety=safety,
            input_reordered=input_reordered,
            notes=tuple(notes),
            asymptotic_tolerance=asymptotic_tolerance,
            min_refinement_ratio=min_refinement_ratio,
            identical=eps21 == 0.0,
        )

    p_obs, n_iter = observed_order(r21, r32, eps21, eps32)
    return _finish_gci(
        quantity=quantity,
        h=h_sorted,
        phi=phi_sorted,
        r21=r21,
        r32=r32,
        eps21=eps21,
        eps32=eps32,
        order_used=p_obs,
        observed_order=p_obs,
        formal_order=formal_order,
        order_iterations=n_iter,
        safety=safety,
        input_reordered=input_reordered,
        notes=tuple(notes),
        asymptotic_tolerance=asymptotic_tolerance,
        min_refinement_ratio=min_refinement_ratio,
        identical=False,
    )


def _finish_gci(
    *,
    quantity: str,
    h: tuple[float, ...],
    phi: tuple[float, ...],
    r21: float,
    r32: float | None,
    eps21: float,
    eps32: float | None,
    order_used: float | None,
    observed_order: float | None,
    formal_order: float | None,
    order_iterations: int,
    safety: float,
    input_reordered: bool,
    notes: tuple[str, ...],
    asymptotic_tolerance: float,
    min_refinement_ratio: float,
    identical: bool,
) -> GridConvergenceResult:
    phi1 = phi[0]
    phi2 = phi[1]
    note_list = list(notes)
    oscillatory = False
    convergence = "identical" if identical else "monotonic"
    if eps32 is not None and eps21 != 0.0 and eps32 != 0.0:
        ratio = eps32 / eps21
        if ratio < 0.0:
            oscillatory = True
            convergence = "oscillatory"
            note_list.append(
                "ε32/ε21 < 0: oscillatory convergence (Celik et al. 2008). "
                "The GCI is still computed with the absolute-value order, and is not treated as reliable."
            )
        elif abs(eps32) < abs(eps21):
            convergence = "divergent"
            note_list.append(
                "Monotonic but |ε21| > |ε32|: the fine-pair change exceeds the coarse-pair change. "
                "Celik's absolute value still returns a positive p; the GCI is not treated as reliable."
            )
    osc_fraction = 1.0 if oscillatory else 0.0

    phi_ext: float | None = None
    phi_ext_32: float | None = None
    e_a_21: float | None = None
    e_ext_21: float | None = None
    e_a_32: float | None = None
    gci_fine: float | None = None
    gci_coarse: float | None = None
    gci_32: float | None = None
    asymptotic_ratio: float | None = None
    asymptotic_identity: float | None = None
    phi_low: float | None = None
    phi_high: float | None = None
    reliable = False

    if identical or order_used is None:
        if identical:
            phi_ext = phi1
            e_a_21 = 0.0
            gci_fine = 0.0
            gci_coarse = 0.0
            phi_low = phi1
            phi_high = phi1
            if phi2 != 0.0:
                asymptotic_identity = abs(phi1 / phi2)
        reliable = False
    else:
        if phi1 == 0.0:
            raise ValueError(
                "relative GCI divides by φ1; the fine-grid value is 0. "
                "Report an absolute difference instead of a relative GCI."
            )
        rp21 = math.pow(r21, order_used)
        denom21 = rp21 - 1.0
        if denom21 == 0.0:
            raise ValueError("r21^p - 1 = 0; GCI is undefined at this order")
        phi_ext = (rp21 * phi1 - phi2) / denom21
        e_a_21 = abs(phi1 - phi2) / abs(phi1)
        gci_fine = safety * e_a_21 / denom21
        gci_coarse = rp21 * gci_fine
        if phi_ext != 0.0:
            e_ext_21 = abs(phi_ext - phi1) / abs(phi_ext)
        else:
            e_ext_21 = None
            note_list.append("φ_ext is 0, so the extrapolated relative error is undefined.")
        phi_low = phi1 * (1.0 - gci_fine)
        phi_high = phi1 * (1.0 + gci_fine)
        if phi2 != 0.0:
            asymptotic_identity = abs(phi1 / phi2)
        reliable = convergence == "monotonic"

        if r32 is not None and eps32 is not None and len(phi) == 3:
            phi3 = phi[2]
            rp32 = math.pow(r32, order_used)
            denom32 = rp32 - 1.0
            if denom32 == 0.0:
                note_list.append("r32^p - 1 = 0; GCI_32 was not formed.")
            elif phi2 == 0.0:
                note_list.append("φ2 is 0, so GCI_32 (normalised by φ2) was not formed.")
            else:
                phi_ext_32 = (rp32 * phi2 - phi3) / denom32
                e_a_32 = abs(phi2 - phi3) / abs(phi2)
                gci_32 = safety * e_a_32 / denom32
                if gci_fine != 0.0:
                    asymptotic_ratio = gci_32 / (rp21 * gci_fine)
                else:
                    note_list.append("GCI_fine is 0, so the asymptotic ratio is undefined.")

    ratios_ok = r21 >= min_refinement_ratio and (r32 is None or r32 >= min_refinement_ratio)
    in_range = False
    if (
        reliable
        and ratios_ok
        and asymptotic_ratio is not None
        and abs(asymptotic_ratio - 1.0) <= asymptotic_tolerance
    ):
        in_range = True
    if convergence == "monotonic" and asymptotic_ratio is not None:
        note_list.append(
            "For a monotonic triplet, once p is the Celik fixed point of these same three "
            "grids, GCI_32 / (r21^p · GCI_21) equals |φ1/φ2|. A value near 1 means the "
            "fine and medium solutions are close, which is the practical asymptotic check."
        )

    return GridConvergenceResult(
        quantity=quantity,
        n_grids=len(phi),
        h=h,
        phi=phi,
        r21=r21,
        r32=r32,
        eps21=eps21,
        eps32=eps32,
        convergence=convergence,
        oscillatory=oscillatory,
        oscillatory_fraction=osc_fraction,
        order_used=order_used,
        observed_order=observed_order,
        formal_order=formal_order,
        order_iterations=order_iterations,
        safety_factor=safety,
        phi_ext=phi_ext,
        phi_ext_32=phi_ext_32,
        e_a_21=e_a_21,
        e_ext_21=e_ext_21,
        e_a_32=e_a_32,
        gci_fine=gci_fine,
        gci_coarse=gci_coarse,
        gci_32=gci_32,
        asymptotic_ratio=asymptotic_ratio,
        asymptotic_identity=asymptotic_identity,
        in_asymptotic_range=in_range,
        ratios_meet_recommendation=ratios_ok,
        gci_reliable=reliable,
        input_reordered=input_reordered,
        phi_fine_low=phi_low,
        phi_fine_high=phi_high,
        notes=tuple(note_list),
    )


def oscillatory_fraction(
    phi_fine: Sequence[float] | float,
    phi_medium: Sequence[float] | float,
    phi_coarse: Sequence[float] | float,
) -> float:
    """Fraction of samples with ε32/ε21 < 0.

    Celik et al. (2008) ask for the percentage occurrence of oscillatory
    convergence when the check is applied to a field rather than one scalar.
    Samples with ε21 = 0 are left out of the fraction.
    """
    e21 = np.asarray(phi_medium, dtype=float) - np.asarray(phi_fine, dtype=float)
    e32 = np.asarray(phi_coarse, dtype=float) - np.asarray(phi_medium, dtype=float)
    e21 = np.atleast_1d(e21)
    e32 = np.atleast_1d(e32)
    if e21.shape != e32.shape:
        raise ValueError("phi arrays must have the same shape")
    valid = e21 != 0.0
    if not np.any(valid):
        return 0.0
    return float(np.mean((e32[valid] / e21[valid]) < 0.0))


def study_convergence(
    quantities: dict[str, Sequence[float]],
    h: Sequence[float],
    **kwargs: Any,
) -> dict[str, Any]:
    """Run ``grid_convergence`` on each named quantity and report the oscillatory percentage."""
    results = {
        name: grid_convergence(values, h, quantity=name, **kwargs)
        for name, values in quantities.items()
    }
    n = len(results)
    n_osc = sum(1 for result in results.values() if result.oscillatory)
    return {
        "results": results,
        "n_quantities": n,
        "oscillatory_count": n_osc,
        "oscillatory_percent": (100.0 * n_osc / n) if n else 0.0,
        "reference": REF_CELIK_2008,
    }


# ---------------------------------------------------------------------------
# Skin friction, y+, prism layers
# ---------------------------------------------------------------------------


def cf_blasius_local(re_x: float) -> float:
    """Local laminar flat-plate skin friction, Blasius / Schlichting.

    c_f = 0.664 * Re_x^(-1/2), with c_f = τ_w / (0.5 ρ U^2).
    """
    _positive_re(re_x)
    return 0.664 * re_x ** (-0.5)


def cf_blasius_average(re_x: float) -> float:
    """Average laminar flat-plate friction, C_F = 1.328 * Re_x^(-1/2)."""
    _positive_re(re_x)
    return 1.328 * re_x ** (-0.5)


def cf_schlichting_local(re_x: float) -> float:
    """Local turbulent flat-plate skin friction, Schlichting 1/7-power law.

    c_f = 0.0592 * Re_x^(-1/5). This is the local coefficient whose average
    is C_F = 0.074 * Re_x^(-1/5). Intended for about 5e5 < Re_x < 1e7.
    """
    _positive_re(re_x)
    return 0.0592 * re_x ** (-0.2)


def cf_schlichting_power_average(re_l: float) -> float:
    """Average 1/7-power friction, C_F = 0.074 * Re_L^(-1/5) (Schlichting)."""
    _positive_re(re_l)
    return 0.074 * re_l ** (-0.2)


def cf_prandtl_schlichting_average(re_l: float) -> float:
    """Prandtl–Schlichting average turbulent friction.

    C_F = 0.455 / (log10(Re_L))^2.58. Schlichting quotes this for a
    smooth plate with a turbulent boundary layer from the leading edge,
    roughly 1e6 to 1e9.
    """
    _positive_re(re_l)
    log_re = math.log10(re_l)
    if log_re <= 0.0:
        raise ValueError("Prandtl-Schlichting log law needs Re_L > 1")
    return 0.455 / (log_re ** 2.58)


def blasius_thickness(re_x: float, x_m: float) -> float:
    """Laminar 99% thickness, δ/x = 5.0 * Re_x^(-1/2) (Blasius / Schlichting)."""
    _positive_re(re_x)
    if x_m <= 0.0:
        raise ValueError("x_m must be positive")
    return 5.0 * x_m * re_x ** (-0.5)


def schlichting_thickness(re_x: float, x_m: float) -> float:
    """Turbulent 99% thickness, δ/x = 0.37 * Re_x^(-1/5) (Schlichting 1/7-power)."""
    _positive_re(re_x)
    if x_m <= 0.0:
        raise ValueError("x_m must be positive")
    return 0.37 * x_m * re_x ** (-0.2)


def swamee_jain_darcy(re_d: float, eps_over_d: float = 0.0) -> float:
    """Explicit Swamee–Jain approximation to the Colebrook Darcy factor.

    λ = 0.25 / [log10(ε/D/3.7 + 5.74/Re^0.9)]^2.
    This is an initial guess, not the value returned by ``darcy_colebrook``.
    """
    _positive_re(re_d)
    if eps_over_d < 0.0:
        raise ValueError("eps_over_d must be >= 0")
    arg = eps_over_d / 3.7 + 5.74 / (re_d ** 0.9)
    return 0.25 / (math.log10(arg) ** 2)


def colebrook_residual(darcy_lambda: float, re_d: float, eps_over_d: float = 0.0) -> float:
    """Left-hand side minus right-hand side of the Colebrook (1939) equation.

    1/sqrt(λ) + 2 log10(ε/D/3.7 + 2.51/(Re sqrt(λ))) = 0 at the root.
    """
    if darcy_lambda <= 0.0:
        raise ValueError("darcy_lambda must be positive")
    _positive_re(re_d)
    sqrt_l = math.sqrt(darcy_lambda)
    return 1.0 / sqrt_l + 2.0 * math.log10(eps_over_d / 3.7 + 2.51 / (re_d * sqrt_l))


def darcy_colebrook(
    re_d: float,
    eps_over_d: float = 0.0,
    *,
    tol: float = 1e-14,
    max_iter: int = 50,
) -> float:
    """Darcy friction factor λ from Colebrook (1939), solved by fixed-point iteration.

    1/sqrt(λ) = -2 log10( ε/D / 3.7 + 2.51 / (Re_D sqrt(λ)) ).
    The Swamee–Jain value is the initial guess only.
    """
    _positive_re(re_d)
    if eps_over_d < 0.0:
        raise ValueError("eps_over_d must be >= 0")
    lam = swamee_jain_darcy(re_d, eps_over_d)
    for _ in range(max_iter):
        sqrt_l = math.sqrt(lam)
        inv = -2.0 * math.log10(eps_over_d / 3.7 + 2.51 / (re_d * sqrt_l))
        if inv <= 0.0:
            raise RuntimeError("Colebrook iteration produced a non-positive 1/sqrt(λ)")
        lam_new = 1.0 / (inv * inv)
        if abs(lam_new - lam) <= tol * lam_new:
            return lam_new
        lam = lam_new
    raise RuntimeError(f"Colebrook iteration did not converge at Re_D={re_d}")


def cf_from_darcy(darcy_lambda: float) -> float:
    """Fanning skin friction Cf = λ/4, with Cf = τ_w / (0.5 ρ U^2).

    Darcy-Weisbach gives τ_w = λ ρ U^2 / 8, so Cf = λ/4 and
    u_τ = U * sqrt(λ/8) = U * sqrt(Cf/2).
    """
    if darcy_lambda <= 0.0:
        raise ValueError("darcy_lambda must be positive")
    return darcy_lambda / 4.0


def cf_hagen_poiseuille(re_d: float) -> tuple[float, float]:
    """Laminar pipe law. Returns (Darcy λ, Fanning Cf) = (64/Re, 16/Re)."""
    _positive_re(re_d)
    darcy = 64.0 / re_d
    return darcy, darcy / 4.0


def friction_velocity(u_m_s: float, cf: float) -> float:
    """u_τ = U * sqrt(Cf / 2), with Cf = τ_w / (0.5 ρ U^2)."""
    if u_m_s <= 0.0:
        raise ValueError("u_m_s must be positive")
    if cf <= 0.0:
        raise ValueError("cf must be positive")
    return u_m_s * math.sqrt(cf / 2.0)


def y1_from_yplus(y_plus: float, nu_m2_s: float, u_tau_m_s: float) -> float:
    """Wall distance of the first solution node, y1 = y+ * ν / u_τ.

    In a cell-centred code the node is the cell centroid. The wall-adjacent
    hex height that puts the centroid at y1 is ``2 * y1`` (flat wall, the
    centroid of a prism of height Δy sits at Δy/2).
    """
    if y_plus <= 0.0:
        raise ValueError("y_plus must be positive")
    if nu_m2_s <= 0.0 or u_tau_m_s <= 0.0:
        raise ValueError("nu and u_tau must be positive")
    return y_plus * nu_m2_s / u_tau_m_s


def _positive_re(re: float) -> None:
    if re <= 0.0 or not math.isfinite(re):
        raise ValueError(f"Reynolds number must be positive and finite, got {re}")


@dataclass(frozen=True)
class YPlusTarget:
    """One target y+ and the two lengths an OpenFOAM mesh needs."""

    y_plus: float
    centroid_y_m: float
    first_cell_height_m: float


@dataclass(frozen=True)
class YPlusEstimate:
    """PREDICTED wall spacing from a skin-friction correlation.

    ``centroid_y_m`` is y1 = y+ ν / u_τ. ``first_cell_height_m`` is 2*y1,
    the OpenFOAM wall-layer thickness whose centroid sits at that y+.
    """

    fluid: str
    method: str
    correlation: str
    outside_correlation_range: bool
    flow: str
    rho_kg_m3: float
    mu_pa_s: float
    nu_m2_s: float
    u_m_s: float
    length_m: float
    diameter_m: float | None
    re: float
    cf: float
    darcy_lambda: float | None
    eps_over_d: float | None
    tau_w_pa: float
    u_tau_m_s: float
    targets: tuple[YPlusTarget, ...]
    label: str = "PREDICTED"
    references: tuple[str, ...] = ()

    def target(self, y_plus: float) -> YPlusTarget:
        for item in self.targets:
            if abs(item.y_plus - y_plus) <= 1e-9 * max(1.0, abs(y_plus)):
                return item
        raise KeyError(f"y+ = {y_plus} was not requested")

    def to_dict(self) -> dict[str, Any]:
        return _jsonable(asdict(self))

    def to_json(self, *, indent: int = 2) -> str:
        return json.dumps(self.to_dict(), indent=indent)

    def to_markdown(self) -> str:
        return format_yplus_markdown(self)


def format_yplus_markdown(est: YPlusEstimate) -> str:
    lines = [
        f"# Wall spacing — {est.fluid} ({est.label})",
        "",
        f"Correlation: {est.correlation}",
        f"Method `{est.method}`, flow `{est.flow}`, "
        f"outside the stated Re range: {'yes' if est.outside_correlation_range else 'no'}.",
        "",
        f"- ρ = {est.rho_kg_m3:.6g} kg/m³, μ = {est.mu_pa_s:.6g} Pa·s, ν = {est.nu_m2_s:.6g} m²/s",
        f"- U = {est.u_m_s:.6g} m/s, L = {est.length_m:.6g} m"
        + (f", D = {est.diameter_m:.6g} m" if est.diameter_m is not None else ""),
        f"- Re = {est.re:.6g}",
        f"- Cf = {est.cf:.6g}"
        + (f", Darcy λ = {est.darcy_lambda:.6g}" if est.darcy_lambda is not None else ""),
        f"- τ_w = {est.tau_w_pa:.6g} Pa, u_τ = {est.u_tau_m_s:.6g} m/s",
        "",
        "| target y+ | centroid distance y1 [m] | OpenFOAM first-cell height 2·y1 [m] |",
        "|---:|---:|---:|",
    ]
    for item in est.targets:
        lines.append(
            f"| {item.y_plus:.6g} | {item.centroid_y_m:.6g} | {item.first_cell_height_m:.6g} |"
        )
    lines.extend(
        [
            "",
            "y1 = y+ · ν / u_τ with u_τ = U · sqrt(Cf / 2). "
            "The first-cell height is 2·y1 because OpenFOAM stores the solution at the cell centroid.",
            "Wall-resolved target is y+ ≤ 1. Wall functions use the log layer, y+ = 30 to 100.",
            f"Label: **{est.label}** (correlation estimate, not a CFD-measured y+).",
            "",
            "References:",
            *[f"- {ref}" for ref in est.references],
            "",
        ]
    )
    return "\n".join(lines)


def estimate_yplus(
    *,
    rho: float,
    mu: float,
    u_m_s: float,
    length_m: float,
    method: str = "auto",
    flow: str = "internal",
    diameter_m: float | None = None,
    eps_m: float = 0.0,
    y_plus_targets: Sequence[float] = (1.0, 30.0, 100.0),
    fluid: str = "fluid",
) -> YPlusEstimate:
    """First-node distance and OpenFOAM cell height for each target y+.

    ``method`` is ``auto``, ``colebrook``, ``hagen_poiseuille``,
    ``schlichting`` (local 1/7-power), ``prandtl_schlichting`` (average
    log law) or ``blasius`` (local laminar).

    ``auto`` picks the law whose textbook range contains the Reynolds
    number: internal flow uses Hagen–Poiseuille below Re_D = 2300 and
    Colebrook at and above it; external flow uses Blasius below
    Re_x = 5e5 and the Schlichting 1/7-power law at and above it.
    Forcing a method outside that range sets ``outside_correlation_range``.

    Internal flow uses Re_D (``diameter_m`` is required). External flow
    uses Re_x based on ``length_m``. ε = 0 is the smooth-wall Colebrook
    limit; a drill-roughness height is not assumed.
    """
    if rho <= 0.0 or mu <= 0.0:
        raise ValueError("rho and mu must be positive")
    if u_m_s <= 0.0 or length_m <= 0.0:
        raise ValueError("u_m_s and length_m must be positive")
    if eps_m < 0.0:
        raise ValueError("eps_m must be >= 0")
    if flow not in ("internal", "external"):
        raise ValueError("flow must be 'internal' or 'external'")
    if not y_plus_targets:
        raise ValueError("at least one y+ target is required")

    nu = mu / rho
    darcy: float | None = None
    eps_over_d: float | None = None
    outside = False
    refs: list[str] = []

    if flow == "internal":
        if diameter_m is None or diameter_m <= 0.0:
            raise ValueError("internal flow needs a positive diameter_m")
        re = rho * u_m_s * diameter_m / mu
        eps_over_d = eps_m / diameter_m
        chosen = method
        if method == "auto":
            chosen = "hagen_poiseuille" if re < PIPE_TRANSITION_RE else "colebrook"
        if chosen == "colebrook":
            darcy = darcy_colebrook(re, eps_over_d)
            cf = cf_from_darcy(darcy)
            outside = re < PIPE_TRANSITION_RE
            correlation = (
                "Colebrook (1939) Darcy λ, smooth wall if ε=0; Fanning Cf = λ/4"
            )
            refs.extend([REF_COLEBROOK_1939, REF_SWAMEE_JAIN])
        elif chosen == "hagen_poiseuille":
            darcy, cf = cf_hagen_poiseuille(re)
            outside = re >= PIPE_TRANSITION_RE
            correlation = "Hagen-Poiseuille λ = 64/Re_D, Cf = 16/Re_D"
            refs.append(REF_HAGEN_POISEUILLE)
        elif chosen in ("schlichting", "prandtl_schlichting", "blasius"):
            raise ValueError(f"method {chosen} is a flat-plate law; set flow='external'")
        else:
            raise ValueError(f"unknown method {method}")
        method_used = chosen
    else:
        re = rho * u_m_s * length_m / mu
        chosen = method
        if method == "auto":
            chosen = "blasius" if re < PLATE_TRANSITION_RE else "schlichting"
        if chosen == "schlichting":
            cf = cf_schlichting_local(re)
            outside = re < PLATE_TRANSITION_RE
            correlation = "Schlichting (1979) local 1/7-power c_f = 0.0592 Re_x^{-1/5}"
            refs.append(REF_SCHLICHTING)
        elif chosen == "prandtl_schlichting":
            cf = cf_prandtl_schlichting_average(re)
            outside = re < 1.0e6 or re > 1.0e9
            correlation = "Prandtl-Schlichting average C_F = 0.455 / (log10 Re_L)^{2.58}"
            refs.append(REF_SCHLICHTING)
        elif chosen == "blasius":
            cf = cf_blasius_local(re)
            outside = re >= PLATE_TRANSITION_RE
            correlation = "Blasius / Schlichting local laminar c_f = 0.664 Re_x^{-1/2}"
            refs.extend([REF_BLASIUS, REF_SCHLICHTING])
        elif chosen in ("colebrook", "hagen_poiseuille"):
            raise ValueError(f"method {chosen} is a pipe law; set flow='internal'")
        else:
            raise ValueError(f"unknown method {method}")
        method_used = chosen

    u_tau = friction_velocity(u_m_s, cf)
    tau_w = cf * 0.5 * rho * u_m_s ** 2
    targets = []
    for y_plus in y_plus_targets:
        y1 = y1_from_yplus(float(y_plus), nu, u_tau)
        targets.append(YPlusTarget(float(y_plus), y1, 2.0 * y1))
    return YPlusEstimate(
        fluid=fluid,
        method=method_used,
        correlation=correlation,
        outside_correlation_range=outside,
        flow=flow,
        rho_kg_m3=rho,
        mu_pa_s=mu,
        nu_m2_s=nu,
        u_m_s=u_m_s,
        length_m=length_m,
        diameter_m=diameter_m,
        re=re,
        cf=cf,
        darcy_lambda=darcy,
        eps_over_d=eps_over_d,
        tau_w_pa=tau_w,
        u_tau_m_s=u_tau,
        targets=tuple(targets),
        references=tuple(refs),
    )


def prism_total_thickness(y1_m: float, growth: float, n_layers: int) -> float:
    """Total prism thickness T = y1 * (g^n - 1) / (g - 1).

    Layer i (1-based) has height y1 * g^(i-1). At g = 1, T = n * y1.
    """
    _check_prism_args(y1_m, growth, n_layers)
    if abs(growth - 1.0) <= 1e-15:
        return n_layers * y1_m
    return y1_m * (math.pow(growth, n_layers) - 1.0) / (growth - 1.0)


def prism_layer_heights(y1_m: float, growth: float, n_layers: int) -> tuple[float, ...]:
    """Wall-normal height of each prism layer, first layer closest to the wall."""
    _check_prism_args(y1_m, growth, n_layers)
    return tuple(y1_m * math.pow(growth, i) for i in range(n_layers))


def prism_layers_to_cover(y1_m: float, growth: float, total_thickness_m: float) -> int:
    """Smallest n whose stack thickness is at least ``total_thickness_m``."""
    if total_thickness_m <= 0.0:
        raise ValueError("total_thickness_m must be positive")
    if y1_m <= 0.0 or growth <= 0.0:
        raise ValueError("y1_m and growth must be positive")
    if y1_m >= total_thickness_m:
        return 1
    if abs(growth - 1.0) <= 1e-15:
        return int(math.ceil(total_thickness_m / y1_m - 1e-15))
    # T/y1 = (g^n - 1)/(g - 1) >= S  =>  g^n >= 1 + S*(g-1)
    s = total_thickness_m / y1_m
    target = 1.0 + s * (growth - 1.0)
    if target <= 1.0:
        return 1
    n = int(math.ceil(math.log(target) / math.log(growth) - 1e-12))
    n = max(n, 1)
    # ceil can be one low when the log argument sits on a power.
    while prism_total_thickness(y1_m, growth, n) < total_thickness_m - 1e-12 * total_thickness_m:
        n += 1
        if n > 500:
            raise ValueError("prism layer count exceeds 500; check y1, growth and thickness")
    return n


def prism_growth_for_thickness(y1_m: float, n_layers: int, total_thickness_m: float) -> float:
    """Growth ratio g > 0 such that the n-layer stack has thickness ``total``.

    g = 1 when the thickness is exactly n*y1. g > 1 when the stack is thicker
    than that (the usual expanding prism). 0 < g < 1 when it is thinner.
    """
    if y1_m <= 0.0 or n_layers < 1 or total_thickness_m <= 0.0:
        raise ValueError("y1, n_layers and total thickness must be positive")
    if n_layers > 500:
        raise ValueError("n_layers exceeds 500")
    s = total_thickness_m / y1_m
    if abs(s - n_layers) <= 1e-10 * max(1.0, s):
        return 1.0
    if s <= 1.0:
        raise ValueError("total thickness must exceed the first-layer height")

    def thickness_ratio(g: float) -> float:
        if abs(g - 1.0) <= 1e-15:
            return float(n_layers)
        return (math.pow(g, n_layers) - 1.0) / (g - 1.0)

    if s > n_layers:
        lo, hi = 1.0 + 1e-12, 1.2
        while thickness_ratio(hi) < s:
            hi *= 1.5
            if hi > 20.0:
                raise ValueError("growth ratio would exceed 20; increase n_layers")
    else:
        # Contracting stack: 0 < g < 1, and the ratio increases with g.
        lo, hi = 1e-6, 1.0 - 1e-12
        if thickness_ratio(lo) > s:
            raise ValueError("total thickness is below what n layers can reach")
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if thickness_ratio(mid) < s:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _check_prism_args(y1_m: float, growth: float, n_layers: int) -> None:
    if y1_m <= 0.0 or growth <= 0.0:
        raise ValueError("y1_m and growth must be positive")
    if n_layers < 1 or n_layers > 500:
        raise ValueError("n_layers must be in 1..500")


@dataclass(frozen=True)
class PrismStack:
    """Geometric prism stack. Thicknesses are PREDICTED mesh dimensions."""

    y1_m: float
    growth: float
    n_layers: int
    total_thickness_m: float
    y_last_m: float
    heights_m: tuple[float, ...]
    target_thickness_m: float | None = None
    covers_target: bool | None = None
    core_dx_m: float | None = None
    expansion_to_core: float | None = None
    expansion_ok: bool | None = None
    label: str = "PREDICTED"

    def to_dict(self) -> dict[str, Any]:
        return _jsonable(asdict(self))

    def to_json(self, *, indent: int = 2) -> str:
        return json.dumps(self.to_dict(), indent=indent)


def design_prism_stack(
    y1_m: float,
    total_thickness_m: float,
    *,
    growth: float = 1.2,
    core_dx_m: float | None = None,
    max_expansion_to_core: float = 1.2,
) -> PrismStack:
    """Cover ``total_thickness_m`` with a constant growth ratio.

    ``growth`` defaults to 1.2, a usual mesh-quality cap on the expansion
    ratio, not a fluid property. If ``core_dx_m`` is set,
    ``expansion_to_core`` is the last prism height divided by that spacing.
    It is flagged when it exceeds ``max_expansion_to_core``.
    """
    n_layers = prism_layers_to_cover(y1_m, growth, total_thickness_m)
    heights = prism_layer_heights(y1_m, growth, n_layers)
    total = prism_total_thickness(y1_m, growth, n_layers)
    expansion = None
    expansion_ok = None
    if core_dx_m is not None:
        if core_dx_m <= 0.0:
            raise ValueError("core_dx_m must be positive")
        expansion = heights[-1] / core_dx_m
        expansion_ok = expansion <= max_expansion_to_core
    return PrismStack(
        y1_m=y1_m,
        growth=growth,
        n_layers=n_layers,
        total_thickness_m=total,
        y_last_m=heights[-1],
        heights_m=heights,
        target_thickness_m=total_thickness_m,
        covers_target=total + 1e-12 * total >= total_thickness_m,
        core_dx_m=core_dx_m,
        expansion_to_core=expansion,
        expansion_ok=expansion_ok,
    )


def mr02_wall_spacing() -> dict[str, Any]:
    """PREDICTED orifice-wall y+ for MR-02 diesel and 5-bar GOX.

    Holes and bore lengths use the schema drills and L/D = 4:

    - diesel hole 1/16 in (1.5875 mm), bore length 1/4 in (6.35 mm)
    - GOX hole 5/32 in (3.96875 mm), bore length 5/8 in (15.875 mm)

    Densities and viscosities are the estimator values (diesel 830 kg/m³,
    2.5e-3 Pa·s; GOX 6.286 kg/m³, 2.06e-5 Pa·s). Jet speeds are the Tier-2
    values in D_cfd.md §5.2 and §6.1 (diesel 15.76 m/s, GOX 180.5 m/s).
    Bulk bore speeds are mdot / (ρ A) at those densities and are labelled
    PREDICTED because they are continuity, not a measured profile.

    The recommended spacing is the internal-flow (Colebrook or
    Hagen–Poiseuille) estimate. A flat-plate Schlichting or Blasius
    estimate along the bore is included beside it. Prism thickness is the
    zero-pressure-gradient 99% thickness, capped at the hole radius so the
    layers do not cross the centreline. That cap is a geometric limit.
    """
    spec = load_mr02_spec(pc_bar=5.0)
    diesel_d = inches_to_m(DIESEL_HOLE)
    gox_d = inches_to_m(GOX_HOLE)
    diesel_l_over_d = spec.fuel_orifice.l_over_d
    gox_l_over_d = spec.ox_orifice.l_over_d if spec.ox_orifice is not None else 4.0
    diesel_len_in = DIESEL_HOLE * diesel_l_over_d
    gox_len_in = GOX_HOLE * gox_l_over_d

    diesel_mdot = spec.operating_point.mdot_fuel_kg_s / spec.fuel_orifice.count
    gox_mdot = spec.operating_point.mdot_ox_kg_s / spec.ox_orifice.count if spec.ox_orifice else 0.0

    def one_fluid(
        name: str,
        rho: float,
        mu: float,
        u_jet: float,
        diameter_m: float,
        length_m: float,
        hole: Fraction,
        length_in: Fraction,
        mdot: float,
        u_source: str,
    ) -> dict[str, Any]:
        area = 0.25 * math.pi * diameter_m ** 2
        u_bulk = mdot / (rho * area)
        internal = estimate_yplus(
            rho=rho,
            mu=mu,
            u_m_s=u_jet,
            length_m=length_m,
            diameter_m=diameter_m,
            method="auto",
            flow="internal",
            fluid=name,
        )
        external = estimate_yplus(
            rho=rho,
            mu=mu,
            u_m_s=u_jet,
            length_m=length_m,
            diameter_m=diameter_m,
            method="auto",
            flow="external",
            fluid=name,
        )
        schlichting_forced = estimate_yplus(
            rho=rho,
            mu=mu,
            u_m_s=u_jet,
            length_m=length_m,
            method="schlichting",
            flow="external",
            fluid=name,
        )
        re_x = rho * u_jet * length_m / mu
        if external.method == "blasius":
            delta = blasius_thickness(re_x, length_m)
            delta_law = "Blasius δ/x = 5/sqrt(Re_x)"
        else:
            delta = schlichting_thickness(re_x, length_m)
            delta_law = "Schlichting δ/x = 0.37 Re_x^{-1/5}"
        radius = 0.5 * diameter_m
        capped = min(delta, radius)
        y1_resolved = internal.target(1.0).first_cell_height_m
        prism = None
        prism_note = ""
        if capped > y1_resolved:
            prism = design_prism_stack(y1_resolved, capped, growth=1.2)
            prism_note = (
                "PREDICTED prism stack for the wall-resolved (y+ = 1) OpenFOAM "
                "cell height, growth 1.2, covering the capped 99% thickness."
            )
        return {
            "label": "PREDICTED",
            "fluid": name,
            "hole": fractional_inch(hole),
            "bore_length": fractional_inch(length_in),
            "l_over_d": l_over_d_of(length_in, hole),
            "diameter_m": diameter_m,
            "length_m": length_m,
            "rho_kg_m3": rho,
            "mu_pa_s": mu,
            "mdot_per_hole_kg_s": mdot,
            "area_m2": area,
            "u_jet_m_s": u_jet,
            "u_jet_source": u_source,
            "u_bulk_m_s": u_bulk,
            "u_bulk_note": (
                "PREDICTED bulk speed mdot/(ρ A) at the estimator density. "
                "The y+ below uses the cited jet speed, which is the Tier-2 inlet velocity."
            ),
            "internal": internal.to_dict(),
            "external_auto": external.to_dict(),
            "schlichting_local_forced": schlichting_forced.to_dict(),
            "boundary_layer": {
                "law": delta_law,
                "delta_99_m": delta,
                "radius_m": radius,
                "prism_target_m": capped,
                "capped_at_radius": capped < delta,
                "label": "PREDICTED",
            },
            "wall_resolved_prism": None if prism is None else prism.to_dict(),
            "wall_resolved_prism_note": prism_note,
            "wall_function_yplus_band": [30.0, 100.0],
        }

    diesel = one_fluid(
        "MR-02 diesel",
        DIESEL_RHO_KG_M3,
        DIESEL_MU_PA_S,
        DIESEL_JET_U_M_S,
        diesel_d,
        inches_to_m(diesel_len_in),
        DIESEL_HOLE,
        diesel_len_in,
        diesel_mdot,
        "D_cfd.md §5.2 and §6.1 diesel jet speed 15.76 m/s",
    )
    gox = one_fluid(
        "MR-02 5-bar GOX",
        GOX_RHO_KG_M3,
        GOX_MU_PA_S,
        GOX_JET_U_M_S,
        gox_d,
        inches_to_m(gox_len_in),
        GOX_HOLE,
        gox_len_in,
        gox_mdot,
        "D_cfd.md §5.2 GOX jet speed 180.5 m/s (J = 0.973 match)",
    )
    report = {
        "label": "PREDICTED",
        "diesel": diesel,
        "gox": gox,
        "schema_crosscheck": {
            "diesel_drill_label": spec.fuel_orifice.drill_label,
            "gox_drill_label": None if spec.ox_orifice is None else spec.ox_orifice.drill_label,
            "diesel_diameter_m": spec.fuel_orifice.diameter_m,
            "gox_diameter_m": None if spec.ox_orifice is None else spec.ox_orifice.diameter_m,
            "note": (
                "Drills and L/D come from schema.load_mr02_spec. Densities and "
                "viscosities are the estimator values, not schema.mr02_diesel_props "
                "(846.9 kg/m³) or schema GOX μ = 2.08e-5 Pa·s."
            ),
        },
        "references": [
            REF_SCHLICHTING,
            REF_COLEBROOK_1939,
            REF_BLASIUS,
            REF_HAGEN_POISEUILLE,
            "D_cfd.md §5.2 and §6.1 for jet speeds 15.76 m/s and 180.5 m/s.",
            "schema.py orifice drills 1/16 in and 5/32 in, L/D = 4.",
        ],
    }
    return report


def l_over_d_of(length_in: Fraction, hole: Fraction) -> float:
    return float(Fraction(length_in) / Fraction(hole))


def format_mr02_wall_markdown(report: dict[str, Any]) -> str:
    """Markdown for ``mr02_wall_spacing``. The spacing is PREDICTED."""
    lines = [
        "# MR-02 wall spacing (PREDICTED)",
        "",
        "Correlation estimates for the orifice wall. Not a resolved CFD y+.",
        "",
    ]
    for key in ("diesel", "gox"):
        item = report[key]
        internal = item["internal"]
        lines.append(f"## {item['fluid']}")
        lines.append("")
        lines.append(f"- Hole: {item['hole']}")
        lines.append(f"- Bore length: {item['bore_length']} (L/D = {item['l_over_d']:g})")
        lines.append(
            f"- ρ = {item['rho_kg_m3']} kg/m³, μ = {item['mu_pa_s']} Pa·s"
        )
        lines.append(f"- Jet speed: {item['u_jet_m_s']} m/s ({item['u_jet_source']})")
        lines.append(
            f"- Bulk speed: {item['u_bulk_m_s']:.6g} m/s ({item['u_bulk_note']})"
        )
        lines.append(
            f"- Internal Cf law: {internal['correlation']} (Re_D = {internal['re']:.6g})"
        )
        lines.append("")
        lines.append("| target y+ | y1 centroid [m] | OpenFOAM cell height [m] |")
        lines.append("|---:|---:|---:|")
        for target in internal["targets"]:
            lines.append(
                f"| {target['y_plus']:g} | {target['centroid_y_m']:.6g} | "
                f"{target['first_cell_height_m']:.6g} |"
            )
        bl = item["boundary_layer"]
        lines.append("")
        lines.append(
            f"Developing-layer thickness ({bl['law']}): δ = {bl['delta_99_m']:.6g} m, "
            f"hole radius {bl['radius_m']:.6g} m, prism target {bl['prism_target_m']:.6g} m "
            f"({'capped at the radius' if bl['capped_at_radius'] else 'not capped'})."
        )
        if item["wall_resolved_prism"] is not None:
            prism = item["wall_resolved_prism"]
            lines.append(
                f"Wall-resolved prism: n = {prism['n_layers']}, growth = {prism['growth']}, "
                f"total = {prism['total_thickness_m']:.6g} m, last layer = {prism['y_last_m']:.6g} m."
            )
        lines.append("")
    lines.append("References:")
    for ref in report["references"]:
        lines.append(f"- {ref}")
    lines.append("")
    return "\n".join(lines)


def _jsonable(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, Fraction):
        return float(obj)
    if isinstance(obj, float) and (math.isnan(obj) or math.isinf(obj)):
        return None
    return obj
