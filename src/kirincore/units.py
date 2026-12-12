"""SI constants and mandatory input validation."""
import math

MU0 = 1.25663706212e-6  # N/A^2 (NIST value; post-2019 not an exact constant)
E_CHARGE = 1.602176634e-19
KEV_J = E_CHARGE * 1_000.0
MEV_J = E_CHARGE * 1_000_000.0
M_PROTON = 1.67262192595e-27
COPPER_RHO_20C = 1.724e-8  # ohm*m representative at 20C; material, alloy and temperature vary


def positive(name: str, value: float, allow_zero: bool = False) -> float:
    x = float(value)
    if not math.isfinite(x) or x < 0 or (x == 0 and not allow_zero):
        raise ValueError(f"{name} must be finite and {'nonnegative' if allow_zero else 'positive'}")
    return x


def bounded(name: str, value: float, lo: float, hi: float) -> float:
    x = float(value)
    if not math.isfinite(x) or not lo <= x <= hi:
        raise ValueError(f"{name} must be within [{lo}, {hi}]")
    return x
