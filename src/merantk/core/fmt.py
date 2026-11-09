"""Number formatting compatible with the output of the original Perl tools."""

from __future__ import annotations

import math


def perl_num(x: float | int) -> str:
    """Format a number the way Perl stringifies it (``%.15g``, integers without decimals)."""
    if isinstance(x, int):
        return str(x)
    if math.isnan(x):
        return "NaN"
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    s = f"{x:.15g}"
    if "e" in s:
        mant, exp = s.split("e")
        sign = exp[0]
        digits = exp[1:].lstrip("0")
        s = f"{mant}e{sign}{digits.zfill(2)}"
    return s


def f3(x: float) -> str:
    return "NaN" if x is None or math.isnan(x) else f"{x:.3f}"


def f5(x: float) -> str:
    return "NaN" if x is None or math.isnan(x) else f"{x:.5f}"


def e3(x: float) -> str:
    return "NaN" if x is None or math.isnan(x) else f"{x:.3e}"


def e6(x: float) -> str:
    return "NaN" if x is None or math.isnan(x) else f"{x:.6e}"
