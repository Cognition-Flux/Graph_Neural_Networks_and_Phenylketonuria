"""A COBRA model with MATLAB's name-lookup semantics, for the faithful port.

The authors' code finds reactions in four different ways, and they disagree when IDs are duplicated or are
substrings of each other:

    model.lb(ismember(model.rxns, 'X'))      every reaction named X            -> `all_named`
    changeRxnBounds(model, 'X', v, 'l')       the first reaction named X        -> `change_bounds`
    strmatch('X', model.rxns)                 every reaction whose name starts with X   -> `prefixed`
    contains(model.rxns, 'X') / strfind       every reaction whose name contains X      -> `containing`

The loader renames duplicates to `<id>__dup<k>`; `names` keeps the original MATLAB names so all four behave as in
MATLAB.
"""

from __future__ import annotations

import collections
import re

import numpy as np
import scipy.sparse as sp

from ..io.matlab import CbModel

_DUP = re.compile(r"__dup\d+$")


class MatModel:
    def __init__(self, cb: CbModel):
        self.cb = cb
        self.names = [_DUP.sub("", r) for r in cb.rxns]
        self.mets = [_DUP.sub("", m) for m in cb.mets]
        self.lb = cb.lb.astype(float).copy()
        self.ub = cb.ub.astype(float).copy()
        self.S = cb.S.tocsc(copy=True)
        self._idx: dict[str, list[int]] = collections.defaultdict(list)
        for i, n in enumerate(self.names):
            self._idx[n].append(i)
        self._met_idx: dict[str, list[int]] = collections.defaultdict(list)
        for i, m in enumerate(self.mets):
            self._met_idx[m].append(i)
        self.missing: list[str] = []  # changeRxnBounds calls on absent reactions (MATLAB prints and skips)
        self.sex = str(cb.fields.get("sex", ""))

    # -- lookups
    def all_named(self, name: str) -> list[int]:
        return self._idx.get(name, [])

    def first(self, name: str) -> int | None:
        hits = self._idx.get(name)
        return hits[0] if hits else None

    def prefixed(self, prefix: str) -> list[int]:
        return [i for i, n in enumerate(self.names) if n.startswith(prefix)]

    def containing(self, sub: str) -> list[int]:
        return [i for i, n in enumerate(self.names) if sub in n]

    def met_rows(self, name: str) -> list[int]:
        return self._met_idx.get(name, [])

    def mets_prefixed(self, prefix: str) -> list[int]:
        return [i for i, m in enumerate(self.mets) if m.startswith(prefix)]

    def mets_containing(self, sub: str) -> list[int]:
        return [i for i, m in enumerate(self.mets) if sub in m]

    def column_mets(self, j: int, sign: int) -> list[str]:
        """Metabolites with a positive (sign=1) or negative (sign=-1) coefficient in reaction j, in row order."""
        col = self.S[:, j]
        rows, vals = col.indices, col.data
        order = np.argsort(rows)
        return [self.mets[rows[k]] for k in order if (vals[k] > 0 if sign > 0 else vals[k] < 0)]

    # -- changes
    def change_bounds(self, name: str, value: float, which: str) -> None:
        """COBRA changeRxnBounds on one reaction: the first match only; a missing reaction is reported and skipped."""
        j = self.first(name)
        if j is None:
            self.missing.append(name)
            return
        if which in ("l", "b"):
            self.lb[j] = value
        if which in ("u", "b"):
            self.ub[j] = value

    def set_all(self, idx, lb=None, ub=None) -> None:
        idx = list(idx)
        if lb is not None:
            self.lb[idx] = lb
        if ub is not None:
            self.ub[idx] = ub

    def set_coefficient(self, row: int, col: int, value: float) -> None:
        S = self.S.tolil() if not sp.isspmatrix_lil(self.S) else self.S
        S[row, col] = value
        self.S = S.tocsc()

    def to_cbmodel(self, model_id: str | None = None) -> CbModel:
        """The modified model as a CbModel: current S and bounds, the base model's coupling constraints (the day
        builder never changes C, d or dsense), objective cleared."""
        cb = self.cb
        return CbModel(id=model_id or cb.id, rxns=list(cb.rxns), mets=list(cb.mets), S=self.S.tocsc(copy=True),
                       lb=self.lb.copy(), ub=self.ub.copy(), c=np.zeros(len(cb.rxns)), b=cb.b.copy(),
                       csense=cb.csense.copy(), osense=-1, C=cb.C, d=cb.d, dsense=cb.dsense, ctrs=cb.ctrs,
                       fields=dict(cb.fields), repairs=list(cb.repairs))
