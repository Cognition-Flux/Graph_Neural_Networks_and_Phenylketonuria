"""Tests of the instance: impossible conversions, the model's functions, inborn errors.

    python -m pku_wbm.liver.acceptance conversions|functions|inborn [--stage v0|v1|v2] [--processes 3]

* `impossible_conversions`: with every exchange closed, nothing may turn NADH into NADPH, make ATP, and so on.
* `functions`: the task lists that Human-GEM ships (data/metabolicTasks), as linear programs with a closed boundary.
* `inborn_errors`: without the enzyme, a faithful fasting liver must lose something that was measured in people.
"""

from __future__ import annotations

import argparse
import csv
import functools
import re
import time
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp

from ..campaign_io import Network
from ..paths import raw_dir
from . import linalg, parallel
from .bounds import close_unexpressed, read_bounds, table_bounds
from .model import STAGES, corrected, liver, load_model, metabolite_index

# ---------------------------------------------------------------- conversions that must be impossible

_TRANSHYDROGENASE = {"NADH": -1, "NADP+": -1, "NAD+": 1, "NADPH": 1}
CONVERSIONS: dict[str, dict[tuple[str, str], float]] = {
    **{f"NADH + NADP+ -> NAD+ + NADPH [{c}]": {(m, c): x for m, x in _TRANSHYDROGENASE.items()} for c in "cmrx"},
    "NADH -> NAD+ + H+, no acceptor": {("NADH", "c"): -1, ("NAD+", "c"): 1, ("H+", "c"): 1},
    "acetate + H+ -> acetaldehyde + 1/2 O2": {("acetate", "r"): -1, ("H+", "r"): -1, ("acetaldehyde", "r"): 1,
                                              ("O2", "r"): 0.5},
    "xylulose-5-P + ADP -> xylulose + ATP": {("D-xylulose-5-phosphate", "c"): -1, ("ADP", "c"): -1, ("H+", "c"): -1,
                                             ("D-xylulose", "c"): 1, ("ATP", "c"): 1},
    "BH4 + NAD+ -> qBH2 + NADH": {("tetrahydrobiopterin", "c"): -1, ("NAD+", "c"): -1, ("dihydrobiopterin", "c"): 1,
                                  ("H+", "c"): 1, ("NADH", "c"): 1},  # "dihydrobiopterin" is the quinonoid form there
    "ADP + Pi -> ATP": {("ADP", "c"): -1, ("Pi", "c"): -1, ("H+", "c"): -1, ("ATP", "c"): 1, ("H2O", "c"): 1},
}


def impossible_conversions(network: Network) -> dict[str, float]:
    """Conversion -> largest t <= 1 such that t of it runs with every exchange closed: 0 impossible, 1 possible.

    Only the signs of the bounds count, so the answer does not depend on units.
    """
    exchange = network.reactions["exchange"].to_numpy()
    low = np.where((network.reactions["lb"] < 0) & ~exchange, -linalg.INF, 0.0)
    up = np.where((network.reactions["ub"] > 0) & ~exchange, linalg.INF, 0.0)
    B, r, _ = linalg.equilibrate(network.S)
    at, found = metabolite_index(network), {}
    for name, terms in CONVERSIONS.items():
        d = np.zeros(network.S.shape[0])
        for metabolite, x in terms.items():
            d[at[metabolite]] = x
        A = sp.hstack([B, sp.csc_matrix(-(r * d)[:, None])], format="csc")
        status, x = linalg.solve(A, np.r_[np.zeros(B.shape[1]), -1.0], np.r_[low, 0.0], np.r_[up, 1.0], 0.0, 0.0,
                                 solver="ipm", time_limit=200.0)
        if status != "Optimal":
            raise ArithmeticError(f"{name}: {status}")
        found[name] = round(float(x[-1]), 6) + 0.0
    return found


# ---------------------------------------------------------------- the model's own functions

@dataclass
class Task:
    """One entry of a RAVEN task list: what may enter and leave, and what must run."""

    name: str
    should_fail: bool
    enter: list[tuple[str, float, float]] = field(default_factory=list)
    leave: list[tuple[str, float, float]] = field(default_factory=list)
    equations: list[tuple[str, float, float]] = field(default_factory=list)
    changed: list[tuple[str, float, float]] = field(default_factory=list)


def read_tasks(which: str, free_protons: bool = True) -> list[Task]:
    """A task list of Human-GEM 2.2.0: "Essential", "Full" or "VerifyModel".

    free_protons lets H+[e] enter and leave in every task that must succeed: without it, 77 correct functions of the
    full list fail on proton bookkeeping alone.
    """
    path = raw_dir() / "Human-GEM-2.2.0" / "data" / "metabolicTasks" / f"metabolicTasks_{which}.txt"
    number = lambda text, default: float(text) if text.strip() else default
    split = lambda text: [x.strip() for x in text.split(";") if x.strip()]
    tasks: list[Task] = []
    with open(path, encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            cell = lambda key: (row.get(key) or "").strip()
            if row[""] == "#" or not any(cell(k) for k in ("ID", "DESCRIPTION", "IN", "OUT", "EQU", "CHANGED RXN")):
                continue
            if cell("ID") or cell("DESCRIPTION"):
                tasks.append(Task(cell("DESCRIPTION"), cell("SHOULD FAIL").upper() == "TRUE"))
            task = tasks[-1]
            for key, into in (("IN", task.enter), ("OUT", task.leave), ("CHANGED RXN", task.changed)):
                stem = key.split()[0]
                limits = number(cell(f"{stem} LB"), 0.0), number(cell(f"{stem} UB"), 1000.0)
                into += [(name, *limits) for name in split(cell(key))]
            if equ := cell("EQU"):
                task.equations.append((equ, number(cell("EQU LB"), -1000.0 if "<=>" in equ else 0.0),
                                       number(cell("EQU UB"), 1000.0)))
    if free_protons:
        for task in tasks:
            if not task.should_fail:
                task.enter.append(("H+[e]", 0.0, 1000.0))
                task.leave.append(("H+[e]", 0.0, 1000.0))
    return tasks


class TaskChecker:
    """Solves tasks on one network: exchanges closed, what enters and leaves as bounds of the balances."""

    def __init__(self, network: Network):
        self.network = network
        self.inside = np.flatnonzero(~network.reactions["exchange"].to_numpy())
        self.S = network.S[:, self.inside]
        self.row = {f"{name}[{c}]".upper(): i for (name, c), i in reversed(metabolite_index(network).items())}
        self.compartment = network.rows["compartment"].str.upper().to_numpy()

    def rows(self, name: str) -> np.ndarray:
        name = name.upper()
        if name == "ALLMETS":
            return np.arange(self.S.shape[0])
        if group := re.fullmatch(r"ALLMETSIN\[(\w+)\]", name):
            return np.flatnonzero(self.compartment == group.group(1))
        return np.array([self.row[name]] if name in self.row else [], dtype=int)

    def passes(self, task: Task) -> bool:
        low, up = np.zeros(self.S.shape[0]), np.zeros(self.S.shape[0])
        for name, least, most in task.enter:
            i = self.rows(name)
            low[i] = -most
            if least:
                up[i] = -least
        for name, least, most in task.leave:
            i = self.rows(name)
            up[i] = most
            if least > 0:
                low[i] = least
        lb, ub = (self.network.reactions[b].to_numpy(copy=True) for b in ("lb", "ub"))
        for rid, least, most in task.changed:
            lb[self.network.index[rid]], ub[self.network.index[rid]] = least, most
        extra = np.array([self._column(equ) for equ, _, _ in task.equations]).reshape(-1, self.S.shape[0])
        A = sp.hstack([self.S, sp.csc_matrix(extra.T)], format="csc")
        status, _ = linalg.solve(A, 0.0, np.r_[lb[self.inside], [q[1] for q in task.equations]],
                                 np.r_[ub[self.inside], [q[2] for q in task.equations]], low, up, time_limit=60.0)
        if status not in ("Optimal", "Infeasible"):
            raise ArithmeticError(f"{task.name}: {status}")
        return (status == "Optimal") != task.should_fail

    def _column(self, equ: str) -> np.ndarray:
        d = np.zeros(self.S.shape[0])
        for side, sign in zip(re.split(r"<=>|=>", equ), (-1, 1)):
            for term in filter(None, (t.strip() for t in side.split(" + "))):
                number = re.match(r"(\d+\.?\d*(?:[eE]-?\d+)?)\s+(.+)", term)
                x, name = (float(number.group(1)), number.group(2)) if number else (1.0, term)
                d[self.row[name.upper()]] += sign * x
        return d


def functions(model: Network, which: str, free_protons: bool = True, processes: int = 1) -> tuple[int, int, list[str]]:
    """(passed, total, names of the failed ones) of a task list on a model without the additions of the liver."""
    checker, tasks = TaskChecker(model), read_tasks(which, free_protons)
    good = parallel.run(checker.passes, tasks, processes)
    return sum(good), len(tasks), [t.name for t, ok in zip(tasks, good) if not ok]


# ---------------------------------------------------------------- inborn errors

GENES = {
    "PCK1": "ENSG00000124253", "PCK2": "ENSG00000100889", "PC": "ENSG00000173599", "FBP1": "ENSG00000165140",
    "CPS1": "ENSG00000021826", "OTC": "ENSG00000036473", "ASS1": "ENSG00000130707", "ASL": "ENSG00000126522",
    "SLC25A15": "ENSG00000102743", "HMGCS2": "ENSG00000134240", "HMGCL": "ENSG00000117305",
    "CPT1A": "ENSG00000110090", "CPT2": "ENSG00000157184", "SLC25A20": "ENSG00000178537", "ETFDH": "ENSG00000171503",
    "APOB": "ENSG00000084674",
}
ERRORS = ("PCK1+PCK2", *(g for g in GENES if g != "PCK2"), "G6PC1")

# Steps that other genes of the rule keep open in the model, although they do not rescue patients: closed with the gene.
GLUCOSE_6_PHOSPHATASE = "MAR04521"  # G6PC3
CPT1B, CPT1C = "ENSG00000205560", "ENSG00000169169"  # the isoforms of muscle and brain


def _step(network: Network, error: str) -> tuple[list[str], np.ndarray]:
    """(genes lost, columns closed as well) of an inborn error."""
    lost = [GENES[g] for g in error.split("+") if g in GENES]
    closed: list[int] = []
    if error == "G6PC1":
        closed = [network.index[GLUCOSE_6_PHOSPHATASE]]
    elif error == "CPT1A":
        lost += [CPT1B, CPT1C]
    elif error == "SLC25A20":  # the rules also name SLC22A1, SLC22A4 and SLC22A9, carriers of the plasma membrane
        S, compartment = network.S, network.rows["compartment"].to_numpy()
        named = np.flatnonzero(network.reactions["gene_rule"].str.contains(GENES[error], regex=False))
        closed = [j for j in named if set(compartment[S.indices[S.indptr[j]:S.indptr[j + 1]]]) == {"c", "m"}]
    return lost, np.array(closed, dtype=int)


def lost_functions(network: Network, error: str, stage: str = STAGES[-1]) -> list[str]:
    """Measured ranges of the healthy fasting liver that cannot all hold without an enzyme ("" for no error).

    The least total relative change of the ranges that makes the liver feasible names what is lost; [] when nothing is.
    """
    table = read_bounds("healthy", stage)
    lb, ub = table_bounds(network, table)
    genes, closed = _step(network, error)
    close_unexpressed(network, lb, ub, genes)
    lb[closed] = ub[closed] = 0.0
    ranged = table[table["min"].notna() & table["max"].notna() & (table["min"] < table["max"])]
    J = np.array([network.index[r] for r in ranged.index])
    J = J[lb[J] < ub[J]]
    size = np.maximum(np.abs(lb[J]), np.abs(ub[J]))
    model_lb, model_ub = (network.reactions[b].to_numpy() for b in ("lb", "ub"))
    low, up = lb.copy(), ub.copy()
    low[J], up[J] = np.minimum(model_lb[J], lb[J]), np.maximum(model_ub[J], ub[J])

    B, _, scale = linalg.equilibrate(network.S)
    n, m = len(lb), len(J)
    pick = sp.csc_matrix((scale[J] / size, (np.arange(m), J)), shape=(m, n))
    A = sp.bmat([[B, None, None], [pick, sp.identity(m), -sp.identity(m)]], format="csc")
    zero = np.zeros(B.shape[0])
    status, x = linalg.solve(A, np.r_[np.zeros(n), np.ones(2 * m)], np.r_[low / scale, np.zeros(2 * m)],
                             np.r_[up / scale, np.full(2 * m, 1e4)], np.r_[zero, lb[J] / size],
                             np.r_[zero, ub[J] / size], solver="simplex", time_limit=200.0)
    if status != "Optimal":
        raise ArithmeticError(f"{error}: {status}")
    change = x[n:n + m] + x[n + m:]
    if change.sum() <= 1e-6:
        return []
    names = network.reactions["name"].str.replace("Exchange of ", "")
    return [names.iat[J[i]] for i in np.argsort(-change) if change[i] > 1e-6]


def inborn_errors(network: Network, stage: str = STAGES[-1], processes: int = 1) -> dict[str, list[str]]:
    """Error -> measured functions lost, after checking that the healthy liver loses none."""
    lost = parallel.run(functools.partial(lost_functions, network, stage=stage), ["", *ERRORS], processes)
    if lost[0]:
        raise ValueError(f"the healthy liver itself cannot meet {lost[0]}")
    return dict(zip(ERRORS, lost[1:]))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("what", choices=("conversions", "functions", "inborn"))
    parser.add_argument("--stage", choices=STAGES, default=STAGES[-1])
    parser.add_argument("--processes", type=int, default=3)
    parser.add_argument("--closed-protons", action="store_true", help="functions: also the full list without free H+")
    args = parser.parse_args()
    start = time.time()
    raw = load_model()
    model = corrected(raw, args.stage)
    if args.what == "conversions":
        for label, network in (("as distributed", raw), ("corrected", model), ("liver", liver(model, args.stage))):
            found = impossible_conversions(network)
            print(f"{label}: {sum(t > 1e-6 for t in found.values())} of {len(found)} still possible", found)
    elif args.what == "functions":
        for which, protons in (("Essential", True), ("Full", True), ("Full", False))[:3 if args.closed_protons else 2]:
            passed, total, failed = functions(model, which, protons, args.processes)
            print(f"{which}, H+ {'free' if protons else 'closed'}: {passed} of {total}", failed[:5])
    else:
        found = inborn_errors(liver(model, args.stage), args.stage, args.processes)
        print(f"{sum(map(bool, found.values()))} of {len(found)} errors lose a measured function")
        for error, lost in found.items():
            print(f"  {error}: {', '.join(lost) or 'nothing lost'}")
    print(f"{time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
