"""The layer of the sampling on top of Human-GEM: added reactions, linear totals, corrected bounds, and the sampled runs.

Everything comes from the frozen instance and from finished runs (`campaign_io`), and is joined by identifier. Reaction nodes are
the 12,677 reactions of the release, in their order, then those that any network of the runs adds. A run on another release (the
control on Human-GEM 2.1.1) has another matrix: it stays out of the graph and is listed with the reason.
"""

from __future__ import annotations

import functools
import json
import re
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .. import campaign_io as io
from ..paths import CONFIG_DIR, raw_dir
from .core import Core, Rule, parse_rule

SPLIT = {**{f"p{k:02d}": "train" for k in range(14)}, **{f"p{k:02d}": "val" for k in range(14, 17)},
         **{f"p{k:02d}": "test" for k in range(17, 20)}, "avg": "train"}
"""Fixed split by person: draws of one person never fall on two sides. The average person may only train; the HepG2 cell is nobody."""

STATUS = ("usable", "closed in the release", "closed by the corrections", "closed by the liver setting",
          "closed by gene expression", "blocked by mass balance", "open, but the balances and the directions hold it at zero",
          "not in the network of the run")
HELD, OUTSIDE = 6, 7
SKIP = {"loo_*": "drawn without the measurement of {} to predict it: a test of the study, not a state of the liver"}
"""Cases that never enter the graph, by the pattern of their name, and why."""
EXPRESSED = 1.0      # nTPM in liver
KEEP_OPEN = ("MAR06916", "MAR06914")  # ATP synthase and cytochrome oxidase: their rules ask for isoforms that liver lacks
CHAINS = 64


@dataclass(frozen=True)
class Run:
    """A finished run. `columns` gives the row in the graph of every reaction of its network."""

    run_id: str
    folder: Path
    case: io.Case
    seed: int
    columns: np.ndarray
    variant: str
    done: dict[str, Any] = field(repr=False, default_factory=dict)

    @property
    def person(self) -> str:
        """The simulated person. HepG2 is a cell line, even if its case borrows the measurements of the average person."""
        return "hepg2" if self.variant == "hepg2" else str(self.case.info["person"])

    @property
    def condition(self) -> str:
        return str(self.case.info["condition"])

    @property
    def split(self) -> str:
        return SPLIT.get(self.person, "none")


@dataclass
class Layer:
    version: str
    primary: io.Network                 # the network with the linear totals
    reaction_ids: list[str]             # release, then added
    added: pd.DataFrame                 # id, name, lb, ub, equation, kind ("reaction" or "total")
    total: pd.DataFrame                 # id, name, reaction (row in the graph)
    new_entries: sp.coo_matrix          # metabolites of the release x reaction_ids: coefficients of the added reactions
    total_entries: sp.csr_matrix        # totals x reaction_ids, signed; the own column of a total has -1
    lb_refined: np.ndarray
    ub_refined: np.ndarray
    corrections: pd.DataFrame
    runs: list[Run]
    excluded: pd.DataFrame              # run_id, reason
    limit: int | None = None            # only the first draws of each run (for the tests)

    @functools.cached_property
    def row(self) -> dict[str, int]:
        return {r: i for i, r in enumerate(self.reaction_ids)}

    # ------------------------------------------------------------ draws

    def draws(self, run: Run) -> dict[str, np.ndarray]:
        """v: draws x reactions that move, float32, with their rows in the graph; v_uniform and its rows likewise.

        A network without the totals (HepG2) gets them as the sum of its fluxes, in float64."""
        raw = io.read_run(run.folder)
        out = {}
        for key in ("", "_uniform"):
            v, rows = raw["v" + key], run.columns[raw["rxn" + key]]
            keep = rows >= 0
            if not keep.all() and np.any(v[:, ~keep]):
                raise ValueError(f"{run.run_id}: a reaction that is not in the graph carries flux")
            out["v" + key], out["rows" + key] = v[:self.limit, keep], rows[keep]
        lacking = [k for k, r in enumerate(self.total["reaction"]) if r not in set(run.columns.tolist())]
        if lacking:
            sums = self.total_entries[lacking][:, out["rows"]] @ out["v"].T.astype(np.float64)
            out["v"] = np.c_[out["v"], np.asarray(sums).T.astype(np.float32)]
            out["rows"] = np.r_[out["rows"], self.total["reaction"].to_numpy()[lacking]]
        order = np.argsort(out["rows"], kind="stable")
        out["v"], out["rows"] = out["v"][:, order], out["rows"][order].astype(np.int64)
        return out

    def bounds(self, run: Run) -> tuple[np.ndarray, np.ndarray]:
        """Bounds given to the sampler, per reaction node; NaN for a reaction that the network of the run does not have."""
        lb, ub = np.full(len(self.reaction_ids), np.nan), np.full(len(self.reaction_ids), np.nan)
        keep = run.columns >= 0
        lb[run.columns[keep]], ub[run.columns[keep]] = run.case.lb[keep], run.case.ub[keep]
        return lb, ub

    def summary(self, run: Run) -> pd.DataFrame:
        """The table written by the sampler, one row per reaction node (missing values where the network lacks the reaction)."""
        table = pd.read_parquet(run.folder / "summary.parquet")
        return table.set_index("id").reindex(self.reaction_ids)


def finished(version: str, only: Iterable[str] | None = None) -> list[tuple[str, Path, dict[str, Any]]]:
    """Runs with DONE.json whose checks all passed, in the order of their names."""
    only, out = None if only is None else set(only), []
    for path in sorted((io.base_dir() / version / "runs").glob("*/DONE.json")):
        done = json.loads(path.read_text(encoding="utf-8"))
        name = path.parent.name
        if (only is None or name in only) and not done.get("checks", {}).get("failed"):
            out.append((name, path.parent, done))
    if only and only - {r[0] for r in out}:
        raise FileNotFoundError(f"runs not finished: {sorted(only - {r[0] for r in out})}")
    return out


def _fits(network: io.Network, core: Core, S: sp.csc_matrix) -> str:
    """'' when the network is the release plus added reactions, otherwise what is different."""
    kinds = network.rows["kind"].to_numpy()
    met_rows = np.flatnonzero(kinds == "metabolite")
    row = pd.Index(core.nodes["metabolite"]["id"]).get_indexer(network.rows["id"].iloc[met_rows])
    if (row < 0).any():
        return f"{(row < 0).sum()} metabolites are not in Human-GEM 2.2.0"
    old = np.flatnonzero(~network.reactions["added"].to_numpy(bool))
    column = pd.Index(core.nodes["reaction"]["id"]).get_indexer(network.reactions["id"].iloc[old])
    if (column < 0).any():
        return f"{(column < 0).sum()} reactions are not in Human-GEM 2.2.0"
    if abs(network.S[met_rows][:, old] - S[row][:, column]).max() > 0:
        return "another stoichiometry than Human-GEM 2.2.0"
    return ""


def build_layer(core: Core, version: str, only: Iterable[str] | None = None, skip: Mapping[str, str] = SKIP,
                limit: int | None = None) -> Layer:
    """Read an instance and its finished runs. `skip`: patterns of cases that never enter the graph, with the reason."""
    from fnmatch import fnmatch

    S, release = core.matrix(), core.nodes["reaction"]["id"].tolist()
    found, excluded, cases = [], [], {}
    for name, folder, done in finished(version, only):
        case_name = done["params"]["case"]
        if why := next((reason for p, reason in skip.items() if fnmatch(case_name, p)), None):
            excluded.append((name, why.format(case_name.split("_", 1)[-1])))
            continue
        case = cases.setdefault(case_name, io.load_case(version, case_name))
        found.append((name, folder, done, case))
    networks: dict[str, io.Network] = {}
    for name, _, _, case in found:
        networks.setdefault(case.network.name, case.network)
    if not networks:
        raise FileNotFoundError(f"no finished runs of the instance {version}")
    problem = {n: _fits(net, core, S) for n, net in networks.items()}
    fitting = [net for n, net in networks.items() if not problem[n]]
    primary = max(fitting, key=lambda net: (net.rows["kind"].eq("total").sum(), len(net.reactions)))
    fitting = [primary] + [net for net in fitting if net is not primary]

    ids, added = list(release), []
    for net in fitting:
        for row in net.reactions[net.reactions["added"].astype(bool)].itertuples():
            if row.id not in set(ids):
                ids.append(row.id)
                added.append((net, row))
    node = {r: i for i, r in enumerate(ids)}
    kinds = primary.rows["kind"].to_numpy()
    totals = np.flatnonzero(kinds == "total")
    columns = np.array([node[r] for r in primary.reactions["id"]])
    T = primary.S.tocsr()[totals].tocoo()
    total_entries = sp.csr_matrix((T.data, (T.row, columns[T.col])), (len(totals), len(ids)))
    own = [node.get(name) or int(next(c for c in total_entries[k].indices if c >= len(release)))      # a row is named after its total,
           for k, name in enumerate(primary.rows["id"].iloc[totals])]                                  # except in the instance proto
    met_row = {m: i for i, m in enumerate(core.nodes["metabolite"]["id"])}
    I, J, V, table = [], [], [], []
    for net, row in added:
        column = net.S[:, net.index[row.id]].tocoo()
        for i, v in zip(column.row, column.data):
            if net.rows["kind"].iloc[i] == "metabolite":
                I.append(met_row[net.rows["id"].iloc[i]]), J.append(node[row.id]), V.append(v)
        table.append(dict(id=row.id, name=row.name, lb=float(row.lb), ub=float(row.ub), equation=row.equation,
                          kind="total" if node[row.id] in own else "reaction"))
    added_table = pd.DataFrame(table, columns=["id", "name", "lb", "ub", "equation", "kind"])
    lb, ub = np.r_[core.nodes["reaction"]["lb"], added_table["lb"]].astype(float), np.r_[core.nodes["reaction"]["ub"], added_table["ub"]].astype(float)
    lb[columns], ub[columns] = primary.reactions["lb"], primary.reactions["ub"]

    runs = []
    for name, folder, done, case in found:
        if reason := problem[case.network.name]:
            excluded.append((name, reason))
            continue
        runs.append(Run(name, folder, case, int(done["params"]["seed"]), np.array([node.get(r, -1) for r in case.ids]),
                        _variant(case, done), done))
    return Layer(version, primary, ids, added_table,
                 pd.DataFrame(dict(id=[f"CON{k + 1}" for k in range(len(totals))], name=[_name(added_table, ids[r]) for r in own], reaction=own)),
                 sp.coo_matrix((V, (I, J)), (len(met_row), len(ids))), total_entries, lb, ub, primary.corrections,
                 runs, pd.DataFrame(excluded, columns=["run_id", "reason"]), limit)


def _name(added: pd.DataFrame, reaction: str) -> str:
    return f"{reaction}: {added.set_index('id')['name'][reaction]}"


def _variant(case: io.Case, done: dict[str, Any]) -> str:
    """What sets the run apart from the usual one: the part of the case name before the condition, for sensitivity and HepG2."""
    head = case.name.rsplit("_", 1)[0]
    return "main" if head == str(case.info["person"]) or head in SPLIT else head


# ---------------------------------------------------------------- expression and the reason of every bound

def tissue_expression(path: Path | None = None) -> pd.DataFrame:
    """Human Protein Atlas v26, consensus: genes x tissues, nTPM."""
    path = path or raw_dir() / "HPA_v26" / "rna_tissue_consensus.tsv.zip"
    with zipfile.ZipFile(path) as z:
        table = pd.read_csv(z.open(z.namelist()[0]), sep="\t")
    return table.pivot(index="Gene", columns="Tissue", values="nTPM").astype(np.float32)


def silent_reactions(core: Core, liver: pd.Series) -> np.ndarray:
    """Reactions whose gene rule is false without the genes below 1 nTPM in liver. A gene without data counts as expressed."""
    off = {g for g in core.nodes["gene"]["id"] if liver.get(g, np.inf) < EXPRESSED}

    def true(rule: Rule) -> bool:
        if isinstance(rule, str):
            return rule not in off
        return (all if rule[0] == "and" else any)(true(part) for part in rule[1:])

    memo = {r: true(parse_rule(r)) for r in core.nodes["reaction"]["gpr"].dropna().unique()}
    reaction = core.nodes["reaction"]
    return np.array([r is not None and not memo[r] and i not in KEEP_OPEN for i, r in zip(reaction["id"], reaction["gpr"])])


def explain_bounds(core: Core, layer: Layer, liver: pd.Series | None) -> tuple[np.ndarray, pd.DataFrame]:
    """status: reactions x runs, a position in STATUS. changes: one row per changed bound, with stage and reason, for the
    corrections and for the average person in its usual setting; the bounds of the other runs are arrays of the graph."""
    n0, n = len(core.nodes["reaction"]), len(layer.reaction_ids)
    release_lb = np.r_[core.nodes["reaction"]["lb"], layer.added["lb"]].astype(float)
    release_ub = np.r_[core.nodes["reaction"]["ub"], layer.added["ub"]].astype(float)
    silent = np.r_[silent_reactions(core, liver), np.zeros(n - n0, bool)] if liver is not None else np.zeros(n, bool)
    exchange = np.zeros(n, bool)
    exchange[[layer.row[r] for r in layer.primary.reactions.loc[layer.primary.reactions["exchange"].astype(bool), "id"]]] = True
    listed = _setting_table(layer.version)
    inputs = io.load_inputs(layer.version)
    rows = [(r.id, "all", "corrections", r.old_lb, r.old_ub, r.new_lb, r.new_ub, r.reason, r.source or None)
            for r in layer.corrections.itertuples()]
    status, seen = np.zeros((n, len(layer.runs)), np.int8), set()
    for k, run in enumerate(layer.runs):
        lb, ub = layer.bounds(run)
        shut = (lb == 0) & (ub == 0)
        here = listed[listed["condition"].isin(["all", run.condition])]
        by_setting = exchange | np.isin(layer.reaction_ids, here.loc[here["closes"], "reaction"].tolist())
        by_genes = silent & bool(run.case.info.get("closed_by_genes"))
        status[:, k] = np.select([np.isnan(lb), ~shut, (release_lb == 0) & (release_ub == 0), (layer.lb_refined == 0) & (layer.ub_refined == 0),
                                  by_setting, by_genes], [OUTSIDE, 0, 1, 2, 3, 4], 5)
        if run.person != "avg" or run.variant != "main" or run.case.name in seen:
            continue
        seen.add(run.case.name)
        measured = set(inputs.loc[inputs["case"] == run.case.name, "reaction"])
        note = here.groupby("reaction")["source"].agg("; ".join).to_dict()
        for j in np.flatnonzero((lb != layer.lb_refined) | (ub != layer.ub_refined)):
            rid = layer.reaction_ids[j]
            if rid in measured:
                stage, why = "measurement", "window around the mean of the table measured_flux, or the closest feasible value"
            elif status[j, k] == 4:
                stage, why = "gene expression", "gene rule false without the genes below 1 nTPM in liver"
            elif status[j, k] == 5:
                stage, why = "mass balance", "the balances force this flux to zero"
            elif status[j, k] == 3:
                stage, why = "liver setting", "exchange not listed for the fasting liver" if rid not in note else "closed in the fasting liver"
            else:
                stage, why = "liver setting", "range of the fasting liver" if rid in note else "general limit of the fluxes of the liver"
            rows.append((rid, run.case.name, stage, layer.lb_refined[j], layer.ub_refined[j], lb[j], ub[j], why, note.get(rid)))
    return status, pd.DataFrame(rows, columns="reaction case stage lb_old ub_old lb_new ub_new reason source".split())


def _setting_table(version: str) -> pd.DataFrame:
    """The bounds of the fasting liver with their sources, as they were for an instance: of each reaction and condition, the last row
    whose column `since` is not later. `closes` marks the rows that shut a reaction."""
    path = CONFIG_DIR / "liver_fasting_bounds.csv"
    if not path.exists():
        return pd.DataFrame(dict(reaction=[], condition=[], source=[], closes=np.array([], bool)))
    table = pd.read_csv(path, dtype=str, keep_default_na=False)
    stage = version if re.fullmatch(r"v\d+", version) else "v0"       # the instance proto came before the column
    table = table[table["since"] <= stage].sort_values("since", kind="stable")
    table = table.drop_duplicates(["reaction", "condition"], keep="last").sort_index()
    return table.assign(closes=[a != "" and b != "" and float(a) == float(b) == 0 for a, b in zip(table["min"], table["max"])])
