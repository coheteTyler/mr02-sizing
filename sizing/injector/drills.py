"""Standard drill sizes, inches first. Fractional drills in 1/64 in steps; number drills 80..1; letter drills A..Z.
Number/letter diameters are the common published decimal-inch values (e.g. Machinery's Handbook drill tables)."""
from fractions import Fraction

IN = 0.0254  # m per inch

FRACTIONS = [(n, n / 64) for n in range(1, 65)]          # 1/64 .. 64/64

NUMBER = {80: .0135, 79: .0145, 78: .0160, 77: .0180, 76: .0200, 75: .0210, 74: .0225, 73: .0240, 72: .0250,
          71: .0260, 70: .0280, 69: .0292, 68: .0310, 67: .0320, 66: .0330, 65: .0350, 64: .0360, 63: .0370,
          62: .0380, 61: .0390, 60: .0400, 59: .0410, 58: .0420, 57: .0430, 56: .0465, 55: .0520, 54: .0550,
          53: .0595, 52: .0635, 51: .0670, 50: .0700, 49: .0730, 48: .0760, 47: .0785, 46: .0810, 45: .0820,
          44: .0860, 43: .0890, 42: .0935, 41: .0960, 40: .0980, 39: .0995, 38: .1015, 37: .1040, 36: .1065,
          35: .1100, 34: .1110, 33: .1130, 32: .1160, 31: .1200, 30: .1285, 29: .1360, 28: .1405, 27: .1440,
          26: .1470, 25: .1495, 24: .1520, 23: .1540, 22: .1570, 21: .1590, 20: .1610, 19: .1660, 18: .1695,
          17: .1730, 16: .1770, 15: .1800, 14: .1820, 13: .1850, 12: .1890, 11: .1910, 10: .1935, 9: .1960,
          8: .1990, 7: .2010, 6: .2040, 5: .2055, 4: .2090, 3: .2130, 2: .2210, 1: .2280}
LETTER = dict(zip("ABCDEFGHIJKLMNOPQRSTUVWXYZ",
                  [.234, .238, .242, .246, .250, .257, .261, .266, .272, .277, .281, .290, .295,
                   .302, .316, .323, .332, .339, .348, .358, .368, .377, .386, .397, .404, .413]))

def frac_label(n64: int) -> str:
    f = Fraction(n64, 64)
    return f"{f.numerator}/{f.denominator} in"

def fmt(d_in: float) -> str:
    return f"{d_in:.4f} in ({d_in * 25.4:.3f} mm)"

def nearest_fraction(d_in: float):
    """Nearest fractional drill. Returns dict(label, d_in, area_err) where area_err = (d/d_target)^2 - 1."""
    n = min(FRACTIONS, key=lambda t: abs(t[1] - d_in))
    return dict(label=frac_label(n[0]), d_in=n[1], area_err=(n[1] / d_in) ** 2 - 1)

def nearest_number_letter(d_in: float):
    cands = [(f"#{k}", v) for k, v in NUMBER.items()] + [(k, v) for k, v in LETTER.items()]
    lab, v = min(cands, key=lambda t: abs(t[1] - d_in))
    return dict(label=lab, d_in=v, area_err=(v / d_in) ** 2 - 1)

def pick(d_in: float, area_tol: float = 0.05):
    """Fractional pick; if its area is more than area_tol off, also return the nearest number/letter drill."""
    f = nearest_fraction(d_in)
    alt = nearest_number_letter(d_in) if abs(f["area_err"]) > area_tol else None
    return f, alt
