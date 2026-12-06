"""MATLAB semantics the faithful port must reproduce exactly.

Python's round() rounds half to even and str.startswith is not strmatch; these helpers make the differences explicit
so the port can be checked line by line against the authors' MATLAB.
"""

from __future__ import annotations

from typing import Iterable, Sequence

import numpy as np


def mround(x, digits: int = 0):
    """MATLAB round(x, n): scale by 10^n, round half away from zero, scale back.

    This differs from decimal rounding at knife-edges: 2.675 is stored as 2.67499999..., but 2.675*100 evaluates to
    exactly 267.5, so MATLAB (and this function) give 2.68 where Decimal rounding gives 2.67. The P1 regression on the
    female weights (round(f, 4) every day) checks this assumption.
    """
    y = np.asarray(x, dtype=float) * (10.0 ** digits)
    r = np.trunc(y)
    r = r + np.sign(y) * (np.abs(y - r) >= 0.5)  # y - trunc(y) is exact, unlike floor(y + 0.5)
    out = r / (10.0 ** digits)
    return float(out) if np.ndim(out) == 0 else out


def fix(x):
    """MATLAB fix: round toward zero."""
    return np.trunc(x)


def strmatch(prefix: str, items: Sequence[str], exact: bool = False) -> np.ndarray:
    """MATLAB strmatch(str, strarray[, 'exact']): 0-based indices of items that start with prefix (or equal it)."""
    if exact:
        return np.array([i for i, s in enumerate(items) if s.rstrip() == prefix], dtype=int)
    return np.array([i for i, s in enumerate(items) if s.startswith(prefix)], dtype=int)


def contains(items: Iterable[str], pattern: str) -> np.ndarray:
    """MATLAB contains(strarray, pattern) as a boolean mask."""
    return np.array([pattern in s for s in items], dtype=bool)


def num2str(x: float, precision: int | None = None) -> str:
    """MATLAB num2str for scalars: integers print without decimals; others with %.<p>g (default 4 significant
    digits beyond the integer part, i.e. max(log10(|x|)) + 5, as MATLAB does)."""
    if float(x).is_integer() and abs(x) < 1e15:
        return str(int(x))
    if precision is None:
        return num2str_column([x])[0]
    return f"{x:.{precision}g}"


def num2str_column(x) -> list[str]:
    """cellstr(num2str(x)) for a numeric column, with the padding removed (regexprep(s, ' ', '')).

    MATLAB formats a whole matrix with one precision: integers with %d; otherwise %.<p>g with
    p = min(max(floor(log10(max|x|)) + 5, 5), 16), so small values in a column with large ones keep more digits.
    """
    x = np.asarray(x, dtype=float).ravel()
    finite = x[np.isfinite(x)]

    def special(v: float) -> str | None:
        if np.isnan(v):
            return "NaN"
        if np.isinf(v):
            return "Inf" if v > 0 else "-Inf"
        return None

    if finite.size == 0 or np.all(finite == np.trunc(finite)):
        return [special(v) or str(int(v)) for v in x]
    xmax = float(np.max(np.abs(finite)))
    ndgt = int(np.floor(np.log10(xmax))) if xmax > 0 else 0
    p = min(max(ndgt + 5, 5), 16)
    return [special(v) or f"{v:.{p}g}" for v in x]


def str2num(s: str) -> float:
    """str2num on a number formatted by num2str."""
    s = s.strip()
    if s in ("NaN", "nan"):
        return float("nan")
    if s in ("Inf", "inf"):
        return float("inf")
    if s in ("-Inf", "-inf"):
        return float("-inf")
    return float(s)
