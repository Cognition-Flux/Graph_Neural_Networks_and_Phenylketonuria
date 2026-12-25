"""Chemical formulas and atomic masses.

`parse_formula` and the masses follow `poc/pku_poc/graph.py`, which the main environment does not have. Human-GEM needs five more
symbols: Ba, Br, As and Li, and Y. In Human-GEM, R, X and Y stand for an unspecified group, not for an atom (Y is the signal
peptide of the GPI anchors, not yttrium), so a formula with one of them has only a partial mass.
"""

from __future__ import annotations

import re
from typing import Iterable, Mapping

import numpy as np

ATOMIC_MASS: dict[str, float] = {
    "H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "P": 30.973762, "S": 32.06, "F": 18.998403, "Cl": 35.45, "Br": 79.904,
    "I": 126.90447, "Se": 78.971, "Fe": 55.845, "Co": 58.933194, "Na": 22.98977, "K": 39.0983, "Li": 6.94, "Mg": 24.305,
    "Ca": 40.078, "Zn": 65.38, "Cu": 63.546, "As": 74.921595, "Ba": 137.327, "Mn": 54.938043, "Mo": 95.95}
GROUPS = ("R", "X", "Y")
"""Placeholders of an unspecified group."""

ELEMENTS: tuple[str, ...] = tuple(e for e in ATOMIC_MASS if e not in ("Mn", "Mo")) + GROUPS
"""Columns of the element counts of the graph: the 22 elements of Human-GEM 2.2.0, then the three placeholders."""

_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")
_WHOLE = re.compile(r"([A-Z][a-z]?\d*)+")


def parse_formula(formula: str | None) -> dict[str, int] | None:
    """Atoms per symbol, or None when there is no formula or it is not a plain one (polymers, mixtures)."""
    text = (formula or "").strip()
    if not text or text in ("[]", "NA") or not _WHOLE.fullmatch(text):
        return None
    counts: dict[str, int] = {}
    for symbol, number in _TOKEN.findall(text):
        counts[symbol] = counts.get(symbol, 0) + (int(number) if number else 1)
    return counts


def is_generic(counts: Mapping[str, int] | None) -> bool:
    """True when the formula holds an unspecified group."""
    return bool(counts) and any(counts.get(g, 0) for g in GROUPS)


def element_matrix(formulas: Iterable[str | None]) -> np.ndarray:
    """Counts, formulas x ELEMENTS, int64. A row without formula is zero: mask it with the formulas that exist."""
    column = {e: i for i, e in enumerate(ELEMENTS)}
    rows = [parse_formula(f) for f in formulas]
    out = np.zeros((len(rows), len(ELEMENTS)), dtype=np.int64)
    for i, counts in enumerate(rows):
        for symbol, number in (counts or {}).items():
            if symbol not in column:
                raise ValueError(f"element {symbol} is not in ELEMENTS")
            out[i, column[symbol]] = number
    return out


def masses(counts: np.ndarray) -> np.ndarray:
    """Mass in Da of each row of an element matrix. The placeholders weigh nothing: with one of them the mass is partial."""
    weight = np.array([ATOMIC_MASS.get(e, 0.0) for e in ELEMENTS])
    return counts @ weight
