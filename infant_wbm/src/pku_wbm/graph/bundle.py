"""The results graph as a folder that needs no library of this project: assemble, write, check.

    assemble(core, layer, parts) -> Builder      joins the parts by identifier, never by position
    write(builder, layer, folder)                safetensors, Parquet, the PyTorch Geometric view, README, licences, checksums
    check(ResultsGraph(folder)) -> report        reads only the files

Parts that are not built yet are left out and listed as absent in the table `part`. An unknown number is NaN on disk, never 0, with
a mask beside it. The layout is in section 9.6 of the plan and in the README of the bundle.
"""

from __future__ import annotations

import ast
import collections
import functools
import hashlib
import json
import os
import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Iterable, Mapping, Sequence

import numpy as np
import pandas as pd

from .. import campaign_io as io
from . import core as C
from . import runs as R
from . import schema
from .formula import ELEMENTS, element_matrix, masses
from .pyg import CONDITION, CONSTRAINT, PRODUCT, SUBSTRATE, ResultsGraph, balance

EXACT = {"stoich", "lb", "ub", "lb_refined", "ub_refined", "lb_run", "ub_run", "elements", "n_heavy_formula", "mw_formula"}
"""Attributes kept in float64. The psyllium has 18,309,420 heavy atoms, beyond the whole numbers of float32."""

SHIFTED = re.compile("index|batch|ptr|face|adj")
"""PyTorch Geometric adds offsets to attributes with these names when it batches: `ln_reversibility_index` would be corrupted."""

QUANTILES = (0.05, 0.25, 0.5, 0.75, 0.95)
ACTIVE = 1e-9
PARTS = ("compounds", "proteins", "thermo", "describe")
NODE_TYPES = ("metabolite", "compound", "reaction", "gene", "protein", "enzyme", "constraint", "compartment", "subsystem")
STRUCTURE_CLASSES = ("identical", "protons", "filled")   # the structure has exactly the formula and the charge of the model


def bundle_name(version: str) -> str:
    return f"humangem-liver-pku-graph-{version}"


def bundle_dir(version: str) -> Path:
    return io.base_dir() / version / "graph" / bundle_name(version)


# ---------------------------------------------------------------- assembling

@dataclass
class Part:
    """What a part hands over: tables with one row per node (`key` holds its identifier), loose tables, and lists of variable length.

    nodes: [(node type, table)]. The attributes keep the names of the columns; numbers go to the tensors, text to Parquet.
    arrays: {(node type, attribute): (identifiers, array)} for matrices. ragged: {name: (node type, identifiers, ptr, {column: values})}."""

    name: str
    nodes: list[tuple[str, pd.DataFrame]] = field(default_factory=list)
    arrays: dict[tuple[str, str], tuple[Sequence[str], np.ndarray]] = field(default_factory=dict)
    ragged: dict[str, tuple[str, Sequence[str], np.ndarray, dict[str, np.ndarray]]] = field(default_factory=dict)
    tables: dict[str, pd.DataFrame] = field(default_factory=dict)
    vocab: dict[str, Sequence[str]] = field(default_factory=dict)
    loose: dict[str, Any] = field(default_factory=dict)             # by full name: an array, or (node type, identifiers, array) with 0 = absent
    as_table: Sequence[str] = ()        # columns with whole numbers that are identifiers: they go to Parquet
    note: str = ""


class Builder:
    """num: arrays by name. tab: tables; row i of the table of a node type is node i."""

    def __init__(self) -> None:
        self.num: dict[str, np.ndarray] = {}
        self.tab: dict[str, pd.DataFrame] = {}
        self.ids: dict[str, list[str]] = {}
        self.vocab: dict[str, list[str]] = {}
        self.release: dict[str, Any] = {}

    def add_nodes(self, kind: str, ids: Iterable[str]) -> None:
        self.ids[kind] = [str(x) for x in ids]
        if len(set(self.ids[kind])) != len(self.ids[kind]):
            raise ValueError(f"repeated identifier among the nodes {kind}")
        self.num[f"num_nodes/{kind}"] = np.array([len(self.ids[kind])], np.int64)
        self.tab[kind] = pd.DataFrame({"id": self.ids[kind]})

    def where(self, kind: str, ids: Iterable[str]) -> np.ndarray:
        """Row of every node in a table that names its rows with `ids`; -1 when it is absent. Unknown or repeated names fail."""
        index = pd.Index([str(x) for x in ids])
        if not index.is_unique or (lost := set(index) - set(self.ids[kind])):
            raise ValueError(f"{kind}: repeated or unknown identifiers {sorted(lost)[:3] if index.is_unique else ''}")
        return index.get_indexer(pd.Index(self.ids[kind]))

    def put(self, name: str, values: Any, known: Any = None) -> None:
        """A numeric attribute. Unknown entries become NaN with a mask (True = known); whole numbers with gaps become floats and
        bytes stay bytes."""
        short = name.split("/")[-1]
        if name in self.num:
            raise ValueError(f"{name} is defined twice")
        if name.startswith("node/") and SHIFTED.search(short):
            raise ValueError(f"PyTorch Geometric would shift {short} when it batches: use another name")
        a = np.asarray(values)
        keep = np.ones(len(a), bool) if known is None else np.asarray(known, bool)
        keep = np.array(np.broadcast_to(keep.reshape(keep.shape + (1,) * (a.ndim - keep.ndim)), a.shape))
        if a.dtype.kind == "f":
            keep &= ~np.isnan(a)
            if not np.isfinite(a[keep]).all():
                raise ValueError(f"{name}: infinite value")
        whole = keep.all()
        if short in EXACT:
            a = a.astype(np.float64)
        elif a.dtype == np.float64 or (not whole and a.dtype.kind != "f" and a.dtype != np.uint8):
            a = a.astype(np.float32)
        else:
            a = a.copy()
        if not whole:
            a[~keep] = np.nan if a.dtype.kind == "f" else 0
            flat = keep.reshape(len(a), -1)
            self.num[name + "_mask"] = flat[:, 0].copy() if (flat == flat[:, :1]).all() else keep
        self.num[name] = a

    def text(self, kind: str, name: str, values: Iterable[Any]) -> None:
        if name in self.tab[kind] or f"node/{kind}/{name}" in self.num:
            raise ValueError(f"{kind}.{name} is defined twice")
        clean = [None if x is None or x != x or x == "" else x for x in values]
        whole = any(isinstance(x, (int, np.integer)) for x in clean)
        self.tab[kind][name] = pd.Series(clean, dtype="Int64" if whole else object)

    def frame(self, kind: str, table: pd.DataFrame, key: str = "id", *, names: Mapping[str, str] = {}, drop: Iterable[str] = (),
              known: Mapping[str, Any] = {}, as_table: Iterable[str] = ()) -> None:
        """Join a table by identifier: numbers and flags to the tensors, text to the Parquet table. as_table: whole numbers that are
        bookkeeping, kept in the table."""
        row = self.where(kind, table[key])
        found = row >= 0
        for column in table.columns:
            if column == key or column in drop:
                continue
            values, name = table[column], names.get(column, column)
            if values.isna().all():
                values = pd.Series([None] * len(values), dtype=object)     # nothing known: a text column, whatever its type
            if values.dtype == object:
                present = np.array([x is not None and x == x and x != "" for x in values], bool)
                numeric = present.any() and all(isinstance(x, (bool, int, float, np.number, np.bool_)) for x in values[present])
                values = np.array([x if p else 0 for x, p in zip(values, present)]) if numeric else values.to_numpy()
            else:
                present, numeric = values.notna().to_numpy(), True
                values = values.fillna(0).to_numpy() if not present.all() else values.to_numpy()
                values = values.astype(np.float64) if values.dtype == object else values
            if not numeric:
                self.text(kind, name, [values[i] if i >= 0 else None for i in row])
                continue
            ok = (present & np.asarray(known.get(column, present), bool))[row] & found
            if name in as_table:
                self.text(kind, name, [int(x) if k else None for x, k in zip(values[row], ok)])
            else:
                self.put(f"node/{kind}/{name}", values[row], ok)

    def category(self, name: str, labels: Iterable[Any]) -> None:
        """A label as a whole number, for an embedding layer; 0 = unknown."""
        labels = [x if isinstance(x, str) and x else None for x in labels]
        order = ["unknown", *sorted({x for x in labels if x})]
        code = {x: i for i, x in enumerate(order)}
        self.vocab[name.split("/")[-1]] = order
        self.put(name, np.array([code[x] if x else 0 for x in labels], np.int64))

    def edge(self, key: str, edge_index: np.ndarray, **attributes: Any) -> None:
        self.num[f"edge/{key}/edge_index"] = np.asarray(edge_index, np.int64)
        for name, values in attributes.items():
            self.put(f"edge/{key}/{name}", values)

    def join(self, part: Part) -> None:
        for kind, table in part.nodes:
            self.frame(kind, table, as_table=part.as_table)
        for (kind, name), (ids, values) in part.arrays.items():
            row = self.where(kind, ids)
            self.put(f"node/{kind}/{name}", values[row], row >= 0)
        for name, (kind, ids, ptr, columns) in part.ragged.items():
            row = self.where(kind, ids)
            size = np.where(row >= 0, np.diff(ptr)[row], 0)
            take = np.concatenate([np.arange(ptr[i], ptr[i] + s) for i, s in zip(row, size)]).astype(np.int64)
            group = f"ragged/{kind}/{name}"
            self.num[f"{group}_ptr"] = np.r_[0, np.cumsum(size)].astype(np.int64)
            for column, values in columns.items():
                self.num[f"{group}_{column}" if column else group] = values[take]
        for name, table in part.tables.items():
            if name in self.tab:
                raise ValueError(f"the table {name} is defined twice")
            self.tab[name] = table.astype(object).where(table.notna() & (table != ""), None).infer_objects()
        for name, values in part.loose.items():
            if isinstance(values, tuple):
                kind, ids, array = values
                row = self.where(kind, ids)
                values = np.where((row >= 0).reshape((-1,) + (1,) * (array.ndim - 1)), array[row], 0).astype(array.dtype)
            self.num[name] = values
        self.vocab.update({k: list(v) for k, v in part.vocab.items()})


def assemble(core: C.Core, layer: R.Layer, parts: Mapping[str, Part | None], expression: pd.DataFrame | None = None,
             tables: Mapping[str, pd.DataFrame] | None = None) -> Builder:
    """The whole graph but the draws themselves, which `write` copies run by run."""
    b, N = Builder(), core.nodes
    n0, n = len(N["reaction"]), len(layer.reaction_ids)
    in_release = np.arange(n) < n0
    pad = lambda a: np.concatenate([a, np.zeros((n - n0,) + a.shape[1:], a.dtype)])
    for kind in ("metabolite", "compound", "gene", "protein", "enzyme", "compartment", "subsystem"):
        b.add_nodes(kind, N[kind]["id"])
    b.add_nodes("reaction", layer.reaction_ids)
    b.add_nodes("constraint", layer.total["id"])
    b.text("constraint", "name", layer.total["name"])
    # two reactions have a line of references with nothing in it: kept apart, because the graph stores no empty text
    blank = N["reaction"].loc[N["reaction"]["references"].eq(""), "id"].tolist()
    b.release = dict(yaml=core.meta["yaml"], commit=core.meta["commit"], sha256=core.meta["sha256"], blank_references=blank)

    # nodes of Human-GEM. Formula and structure have separate names; a generic formula without C says nothing about carbon
    row = ("annotation_row",)
    cpd = N["compound"]
    has_formula = cpd["has_formula"].to_numpy(bool)
    has_carbon = has_formula & ~(cpd["is_generic"] & (cpd["n_carbon"] == 0)).to_numpy(bool)
    b.frame("metabolite", N["metabolite"], drop=("metsNoComp",), as_table=row)
    b.frame("compound", cpd, names=dict(n_heavy="n_heavy_formula", mw="mw_formula"),
            known=dict(n_carbon=has_carbon, n_heavy=has_formula, is_generic=has_formula))
    rxn = N["reaction"]
    added = layer.added.rename(columns=dict(equation="equation_ids"))[["id", "name", "lb", "ub", "equation_ids"]]
    b.put("node/reaction/lb", np.r_[rxn["lb"], added["lb"]].astype(float))
    b.put("node/reaction/ub", np.r_[rxn["ub"], added["ub"]].astype(float))
    b.put("node/reaction/is_added", ~in_release)
    for column in ("name", "equation_ids"):
        b.text("reaction", column, [*rxn[column], *added[column]])
    b.frame("reaction", rxn, drop=("lb", "ub", "name", "equation_ids"), as_table=row,
            names=dict(dGm="dGm_release", dGm_sd="dGm_release_sd", dGm_usable="dGm_release_usable"),
            known=dict(confidence_score=rxn["confidence_score"] > 0, gpr_id=rxn["gpr_id"] >= 0, dGm_usable=rxn["dGm_sd"].notna()))
    for kind in ("gene", "protein", "enzyme", "subsystem", "compartment"):
        b.frame(kind, N[kind], as_table=row)
    to_compound = core.edges[C.FORM_OF]["edge_index"][1]
    b.put("node/compound/elements", core.elements["compound"], has_formula)
    b.put("node/metabolite/elements", core.elements["metabolite"], N["metabolite"]["formula"].notna())
    known = core.elements["metabolite"]
    b.put("node/metabolite/n_carbon", known[:, ELEMENTS.index("C")], has_carbon[to_compound] & N["metabolite"]["formula"].notna().to_numpy())
    b.put("node/reaction/compartment_flags", pad(core.reaction_compartments), in_release)
    b.put("node/reaction/element_residual", pad(core.elements["reaction"]), pad(rxn["mass_known"].to_numpy(bool)))
    b.put("node/reaction/lb_refined", layer.lb_refined)
    b.put("node/reaction/ub_refined", layer.ub_refined)
    b.vocab.update(elements=list(ELEMENTS), element_residual=list(ELEMENTS), compartment_flags=list(C.COMPARTMENTS))
    for column in ("type", "sbo"):
        b.category(f"node/reaction/{column}_code", b.tab["reaction"][column])

    # edges. stoich is the signed entry of S on the three relations, so that S v = 0 can be read from them alone
    new = layer.new_entries
    left = new.data < 0
    for key, step, mine in ((C.SUBSTRATE, 1, left), (C.PRODUCT, -1, ~left)):
        e = core.edges[key]
        extra = np.stack([new.row[mine], new.col[mine]])[::step]
        b.edge("/".join(key), np.c_[e["edge_index"], extra], stoich=np.r_[e["stoich"], new.data[mine]],
               position=np.r_[e["position"], np.zeros(mine.sum(), np.int16)].astype(np.int16))
    T = layer.total_entries.tocoo()
    b.edge(CONSTRAINT, np.stack([T.col, T.row]), stoich=T.data)
    for key, e in core.edges.items():
        if "stoich" not in e:
            b.edge("/".join(key), e["edge_index"])
    accession = core.edges[C.ENCODES]["edge_index"][1]
    b.put("edge/gene/encodes/protein/shared_accession", np.bincount(accession)[accession] > 1)
    pmid = core.reaction_pmid
    b.num.update({"ragged/gpr/tree_ptr": core.gpr_tree.ptr, "ragged/gpr/tree": core.gpr_tree.value,
                  "ragged/reaction/pmid_ptr": np.r_[pmid.ptr, np.full(n - n0, pmid.ptr[-1])], "ragged/reaction/pmid": pmid.value})
    b.vocab["tree"] = list(C.KIND)

    if expression is not None:
        values = expression.reindex(b.ids["gene"]).to_numpy(np.float32)
        b.put("node/gene/hpa_ntpm", values)
        b.put("node/gene/liver_ntpm", values[:, list(expression.columns).index("liver")])
        b.vocab["hpa_ntpm"] = list(expression.columns)

    states = [("core", "present", "Human-GEM 2.2.0"),
              ("expression", "present" if expression is not None else "absent", "Human Protein Atlas 26")]
    for name in PARTS:
        part = parts.get(name)
        if part is not None:
            b.join(part)
        states.append((name, "present" if part is not None else "absent", part.note if part is not None else "not built yet"))
    _best_energy(b)
    _add_runs(b, core, layer, None if expression is None else expression["liver"])
    for name, table in {**core.tables, **(tables or {})}.items():
        b.tab[name] = table.astype(object).where(table.notna() & (table != ""), None).infer_objects()
    b.tab["part"] = pd.DataFrame(states, columns=["part", "state", "note"])
    b.tab["source"] = pd.DataFrame([vars(s) for s in schema.SOURCES.values()])
    b.tab["vocab"] = pd.DataFrame([(k, i, str(x)) for k, v in b.vocab.items() for i, x in enumerate(v)],
                                  columns=["attribute", "code", "label"])
    return b


def _best_energy(b: Builder) -> None:
    """Own estimate of the reaction energy where there is one, otherwise the published value if its error is below 100 kJ/mol."""
    own = b.num.get("node/reaction/dGm_prime")
    if own is None:
        return
    published, error = b.num["node/reaction/dGm_release"], b.num["node/reaction/dGm_release_sd"]
    mine, usable = ~np.isnan(own), error < 100
    b.put("node/reaction/dGm_best", np.where(mine, own, np.where(usable, published, np.nan)))
    b.put("node/reaction/dGm_best_sd", np.where(mine, b.num["node/reaction/dG_sd"], np.where(usable, error, np.nan)))
    b.category("node/reaction/dGm_best_source_code", np.where(mine, "own", np.where(usable, "release", "")))


def _add_runs(b: Builder, core: C.Core, layer: R.Layer, liver: pd.Series | None) -> None:
    n, k = len(layer.reaction_ids), len(layer.runs)
    out = {name: np.zeros((n, k), np.float32) for name in ("flux_mean", "flux_sd", "p_forward", "p_reverse")}
    quantiles = np.zeros((n, k, len(QUANTILES)), np.float32)
    bounds = np.full((2, n, k), np.nan)
    ess, rhat = np.full((n, k), np.nan), np.full((n, k), np.nan)
    active, loops, fixed, moved = np.zeros(n, bool), np.zeros(n, bool), np.zeros((n, k), bool), np.zeros((n, k), bool)
    inputs, rows = io.load_inputs(layer.version), []
    for j, run in enumerate(layer.runs):
        d = layer.draws(run)
        v, at = d["v"], d["rows"]
        active[at[(v != 0).any(0)]] = True
        loops[d["rows_uniform"]] = True
        moved[at[(v != 0).any(0)], j] = True
        moved[d["rows_uniform"][(d["v_uniform"] != 0).any(0)], j] = True
        out["flux_mean"][at, j], out["flux_sd"][at, j] = v.mean(0, dtype=np.float64), v.std(0, dtype=np.float64)
        out["p_forward"][at, j], out["p_reverse"][at, j] = (v > ACTIVE).mean(0), (v < -ACTIVE).mean(0)
        quantiles[at, j] = np.quantile(v, QUANTILES, axis=0).T
        bounds[0, :, j], bounds[1, :, j] = layer.bounds(run)
        s = layer.summary(run)
        moves = s["moves"].eq(True).to_numpy()
        ess[moves, j], rhat[moves, j] = s["ess"].to_numpy(float)[moves], s["rhat"].to_numpy(float)[moves]
        mine = inputs.loc[inputs["case"] == run.case.name, "reaction"]
        fixed[[layer.row[r] for r in mine], j] = True
        info, checks = run.case.info, {a: x for a, x in run.done.get("checks", {}).items() if a != "failed"}
        rows.append(dict(run_id=run.run_id, case=run.case.name, person=run.person, condition=run.condition, seed=run.seed,
                         variant=run.variant, split=run.split, network=run.case.network.name, dimension=int(info["dimension"]),
                         draws=len(v), file=f"fluxes/run_{run.run_id}.safetensors", options=str(info["options"]),
                         total_flux_cap=run.done["params"].get("total_flux_cap"),
                         checks=json.dumps(checks, sort_keys=True), source_sha256=run.done["sha256"]["fluxes.safetensors"]))
    for name, values in out.items():
        b.put(f"node/reaction/{name}", values)
    b.put("node/reaction/flux_quantiles", quantiles)
    b.put("node/reaction/flux_ess", ess)
    b.put("node/reaction/flux_rhat", np.where(np.isfinite(rhat), rhat, np.nan))
    b.put("node/reaction/lb_run", bounds[0])
    b.put("node/reaction/ub_run", bounds[1])
    b.put("node/reaction/is_active", active)
    b.put("node/reaction/in_loop", loops)
    b.put("node/reaction/is_input", fixed[:, [r.person != "hepg2" for r in layer.runs]].any(1))
    b.put("node/reaction/is_input_run", fixed)
    status, changes = R.explain_bounds(core, layer, liver)
    status[(status == 0) & ~moved] = R.HELD
    b.put("node/reaction/status_run", status)
    b.vocab.update(runs=[r.run_id for r in layer.runs], flux_quantiles=[str(q) for q in QUANTILES], status_run=list(R.STATUS))
    cases = {r.case.name for r in layer.runs}
    b.tab["run"] = pd.DataFrame(rows).astype({"total_flux_cap": float})
    b.tab["excluded_run"] = layer.excluded.reset_index(drop=True)
    b.tab["bound_change"] = changes
    b.tab["measured_flux"] = inputs[inputs["case"].isin(cases)].reset_index(drop=True)


# ---------------------------------------------------------------- writing

def _file_of(name: str) -> str:
    if not name.startswith("ragged/"):
        return "graph"
    return "structures" if re.match(r"ragged/(compound/(atom|bond)_|protein/|experimental/)", name) else "detail"


def _save(folder: Path, name: str, save: Callable[[Path], None]) -> None:
    target = folder / name
    target.parent.mkdir(parents=True, exist_ok=True)
    part = target.with_name("part-" + target.name)
    save(part)
    _open_to_read(part)
    io.publish(part, target)


def _open_to_read(path: Path) -> None:
    """The permissions of any new file: safetensors makes its files readable by their owner only."""
    mask = os.umask(0)
    os.umask(mask)
    path.chmod(0o666 & ~mask)


def _tensors(tensors: Mapping[str, np.ndarray], meta: Mapping[str, Any]) -> Callable[[Path], None]:
    """One key of metadata, as JSON: the library writes several keys in random order, and the file would never be the same twice."""
    from safetensors.numpy import save_file
    header = {"meta": json.dumps(meta, sort_keys=True)}
    return lambda path: save_file({k: np.ascontiguousarray(v) for k, v in tensors.items()}, path, metadata=header)


def write(b: Builder, layer: R.Layer, folder: Path, *, source: bool = True,
          log: Callable[[str], None] = lambda s: None) -> Path:
    """Write the bundle. checksums.sha256 goes last, so a folder with it is complete. Files of draws that are already there and come
    from the same run are kept."""
    import torch

    from . import pyg

    folder.mkdir(parents=True, exist_ok=True)
    (folder / "checksums.sha256").unlink(missing_ok=True)
    for old in folder.rglob("part-*"):
        old.unlink()
    meta = dict(bundle=bundle_name(layer.version), human_gem=C.COMMIT)
    names: list[str] = []

    def save(name: str, how: Callable[[Path], None]) -> None:
        _save(folder, name, how)
        names.append(name)

    for kind in ("graph", "structures", "detail"):
        save(f"{kind}.safetensors", _tensors({k: v for k, v in b.num.items() if _file_of(k) == kind}, meta))
    rows = np.flatnonzero(b.num["node/reaction/is_active"])
    flux_schema: dict[str, list] = {}
    for run in layer.runs:
        name = f"fluxes/run_{run.run_id}.safetensors"
        header = dict(meta, run_id=run.run_id, person=run.person, condition=run.condition, seed=run.seed, variant=run.variant,
                      split=run.split, chains=R.CHAINS, unit="mmol per gram of dry liver and hour", draws=layer.limit,
                      source_sha256=run.done["sha256"]["fluxes.safetensors"], active=hashlib.sha256(rows.tobytes()).hexdigest())
        if not _same_draws(folder / name, header):
            d = layer.draws(run)
            flux = np.zeros((len(d["v"]), len(rows)), np.float32)
            at = np.searchsorted(rows, d["rows"])
            inside = (at < len(rows)) & (rows[np.minimum(at, len(rows) - 1)] == d["rows"])
            flux[:, at[inside]] = d["v"][:, inside]
            _save(folder, name, _tensors({"flux": flux, "active_rows": rows, "flux_uniform": d["v_uniform"],
                                          "uniform_rows": d["rows_uniform"], "num_reactions": np.array([len(layer.reaction_ids)])}, header))
            log(f"{name} written")
        _open_to_read(folder / name)
        names.append(name)
    for name, table in sorted(b.tab.items()):
        save(f"tables/{name}.parquet", lambda p, t=table: t.to_parquet(p, index=False, compression="zstd"))
    save("pyg/hetero_data.pt", lambda p: torch.save(pyg.to_pyg({k: v for k, v in b.num.items() if _file_of(k) == "graph"}).to_dict(), p))
    attributes = describe_attributes(b)
    release = dict(b.release, name="Human-GEM 2.2.0")
    save("schema.json", lambda p: p.write_text(json.dumps(dict(bundle=meta["bundle"], release=release, attributes=attributes),
                                                          indent=1, ensure_ascii=False) + "\n", encoding="utf-8"))
    save("load_bundle.py", lambda p: shutil.copyfile(pyg.__file__, p))
    if source:
        for path in sorted(C.release_dir().rglob("*")):
            relative = path.relative_to(C.release_dir())
            if path.is_file() and relative.parts[0] in ("model", "data", "LICENSE.md", "README.md", "citation.cff", "version.txt"):
                save(f"source/{relative.as_posix()}", lambda p, s=path: shutil.copyfile(s, p))
    from . import card
    save("LICENSES.md", lambda p: p.write_text(card.licences(attributes), encoding="utf-8"))
    save("README.md", lambda p: p.write_text(card.readme(b, meta["bundle"], attributes), encoding="utf-8"))
    expected = {folder / n for n in names} | {folder / "croissant.json", folder / "checksums.sha256"}
    for path in folder.rglob("*"):  # files of an earlier build that this one does not write
        if path.is_file() and path not in expected:
            path.unlink()
    sums = {n: io.sha256(folder / n) for n in sorted(names)}
    save("croissant.json", lambda p: p.write_text(card.croissant(b, meta["bundle"], sums, folder), encoding="utf-8"))
    sums["croissant.json"] = io.sha256(folder / "croissant.json")
    _save(folder, "checksums.sha256", lambda p: p.write_text("".join(f"{s}  {n}\n" for n, s in sorted(sums.items())), encoding="utf-8"))
    return folder


def _same_draws(path: Path, header: Mapping[str, Any]) -> bool:
    from safetensors import safe_open
    if not path.exists():
        return False
    with safe_open(str(path), framework="np") as f:
        return json.loads((f.metadata() or {}).get("meta", "{}")) == json.loads(json.dumps(header))


def describe_attributes(b: Builder) -> list[dict[str, Any]]:
    """The data dictionary: one entry per tensor and per column. An attribute without a rule in schema.py stops the build."""
    out = []
    for name, v in b.num.items():
        if not name.endswith("_mask"):
            mask = b.num.get(name + "_mask")
            out.append(dict(name=name, file=f"{_file_of(name)}.safetensors", dtype=str(v.dtype), shape=list(v.shape),
                            known=1.0 if mask is None else round(float(mask.mean()), 4), **schema.describe(name)))
    for table, frame in sorted(b.tab.items()):
        for column in frame:
            name, dtype = f"tables/{table}.parquet:{column}", str(frame[column].dtype)
            out.append(dict(name=name, file=f"tables/{table}.parquet", dtype="text" if dtype in ("object", "str") else dtype,
                            shape=[len(frame)], known=round(float(frame[column].notna().mean()), 4) if len(frame) else 1.0,
                            **schema.describe(name)))
    for name, dtype in (("flux", "float32"), ("flux_uniform", "float32"), ("active_rows", "int64"), ("uniform_rows", "int64"), ("num_reactions", "int64")):
        out.append(dict(name=f"fluxes/run_<run_id>.safetensors:{name}", file="fluxes/", dtype=dtype, shape=[], known=1.0,
                        **schema.describe(f"fluxes/run.safetensors:{name}")))
    return out


# ---------------------------------------------------------------- checking, from the files alone

def core_from_bundle(g: ResultsGraph) -> C.Core:
    """Human-GEM as `core.py` builds it, read back from the graph: `lossless` then compares it with the files of the release."""
    release = json.loads((g.path / "schema.json").read_text(encoding="utf-8"))["release"]
    num, n0 = g.num, int((~g.num["node/reaction/is_added"]).sum())
    nodes = {k: g.table(k).copy() for k in ("metabolite", "reaction", "gene", "compartment", "subsystem")}
    value = lambda kind, name: num[f"node/{kind}/{name}"]
    e = lambda key: num[f"edge/{'/'.join(key)}/edge_index"]
    met = nodes["metabolite"]
    met["charge"] = value("metabolite", "charge")
    met["metsNoComp"] = np.array(g.ids("compound"), object)[e(C.FORM_OF)[1]]
    met["compartment"] = np.array(g.ids("compartment"), object)[e(C.LOCATED)[1]]
    rxn = nodes["reaction"] = nodes["reaction"].iloc[:n0].reset_index(drop=True)
    for name, column in (("lb", "lb"), ("ub", "ub"), ("objective", "objective"), ("spontaneous", "spontaneous"),
                         ("dGm", "dGm_release"), ("dGm_sd", "dGm_release_sd")):
        rxn[name] = value("reaction", column)[:n0].astype(np.float64)
    rxn["references"] = np.where(rxn["id"].isin(release["blank_references"]), "", rxn["references"])
    rxn["confidence_score"] = np.nan_to_num(value("reaction", "confidence_score")[:n0])
    rxn["gpr_id"] = np.nan_to_num(value("reaction", "gpr_id")[:n0], nan=-1).astype(int)
    edges = {}
    for key, column in ((C.SUBSTRATE, 1), (C.PRODUCT, 0)):
        mine = e(key)[column] < n0
        edges[key] = dict(edge_index=e(key)[:, mine], stoich=num[f"edge/{'/'.join(key)}/stoich"][mine],
                          position=num[f"edge/{'/'.join(key)}/position"][mine])
    for key in (C.BELONGS, C.CATALYSES, C.PART_OF):
        edges[key] = dict(edge_index=e(key))
    ec = C.Ragged.of([x.split(";") if isinstance(x, str) else [] for x in rxn["ec"]], object)
    none = C.Ragged.of([[]] * n0, object)
    return C.Core(nodes=nodes, edges=edges, elements={}, reaction_compartments=np.zeros((0, 0), bool),
                  gpr_tree=C.Ragged(g.detail["ragged/gpr/tree_ptr"], g.detail["ragged/gpr/tree"]), reaction_ec=ec,
                  reaction_reference=none, reaction_pmid=none, meta=dict(yaml=release["yaml"]))


Outcome = tuple[bool | None, str]
CHECKS: dict[str, Callable[[ResultsGraph], Outcome]] = {}


def _check(name: str) -> Callable:
    def register(f: Callable[[ResultsGraph], Outcome]) -> Callable:
        CHECKS[name] = f
        return f
    return register


def check(g: ResultsGraph, only: Iterable[str] | None = None) -> dict[str, Outcome]:
    """{check: (True, False, or None when the part it needs is absent; what was measured)}."""
    out: dict[str, Outcome] = {}
    for name, f in CHECKS.items():
        if only is None or name in only:
            try:
                ok, note = f(g)
                out[name] = (None if ok is None else bool(ok), note)
            except Exception as e:  # a broken bundle must be reported, not hide the other checks
                out[name] = (False, f"{type(e).__name__}: {e}"[:300])
    return out


def _absent(g: ResultsGraph, part: str) -> bool:
    return g.table("part").set_index("part")["state"][part] != "present"


def _kinds(g: ResultsGraph) -> dict[str, int]:
    return {k.split("/")[1]: int(v[0]) for k, v in g.num.items() if k.startswith("num_nodes/")}


@_check("one table row per node, identifiers unique")
def _ids(g):
    kinds = _kinds(g)
    bad = [k for k, n in kinds.items() if len(g.table(k)) != n or not g.table(k)["id"].is_unique
           or any(len(v) != n for a, v in g.num.items() if a.startswith(f"node/{k}/"))]
    return set(kinds) == set(NODE_TYPES) and not bad, ", ".join(f"{k} {n}" for k, n in kinds.items())


@_check("an unknown number is NaN and has a mask")
def _masks(g):
    bad = []
    for name, v in g.num.items():
        if name.endswith("_mask"):
            continue
        mask = g.num.get(name + "_mask")
        full = True if mask is None else mask.reshape(mask.shape + (1,) * (v.ndim - mask.ndim))
        if v.dtype.kind == "f" and not (np.isfinite(v) == full).all():
            bad.append(name)
    return not bad, f"{len(bad)} attributes wrong {bad[:3]}"


@_check("edges in range, none repeated")
def _edges(g):
    kinds, bad = _kinds(g), []
    for name, e in g.num.items():
        if name.startswith("edge/") and name.endswith("/edge_index"):
            _, a, _, z, _ = name.split("/")
            if e.min() < 0 or e[0].max() >= kinds[a] or e[1].max() >= kinds[z] or len(np.unique(e[0] * kinds[z] + e[1])) != e.shape[1]:
                bad.append(name)
    return not bad, f"wrong: {bad}" if bad else "all"


@_check("Human-GEM is rebuilt without differences")
def _release(g):
    source = g.path / "source"
    if not source.exists():
        return None, "the bundle has no source folder"
    report = C.lossless(core_from_bundle(g), C.read_sources(source), draws=200)
    wrong = {k: v[1] for k, v in report.items() if v[1]}
    return not wrong, f"{sum(v[0] for v in report.values())} items compared, differences: {wrong or 0}"


@_check("the changes of the bounds lead from the release to every case")
def _bounds(g):
    row = {r: i for i, r in enumerate(g.ids("reaction"))}
    value = lambda name: g.num[f"node/reaction/{name}"]
    changes = g.table("bound_change")
    lb, ub, bad, cases = value("lb").copy(), value("ub").copy(), 0, 0

    def apply(part: pd.DataFrame, lb: np.ndarray, ub: np.ndarray) -> int:
        at = np.array([row[r] for r in part["reaction"]], int)
        wrong = int((lb[at] != part["lb_old"]).sum() + (ub[at] != part["ub_old"]).sum())
        lb[at], ub[at] = part["lb_new"], part["ub_new"]
        return wrong

    bad += apply(changes[changes["case"] == "all"], lb, ub)
    bad += int((lb != value("lb_refined")).sum() + (ub != value("ub_refined")).sum())
    for j, case in enumerate(g.runs["case"]):
        part = changes[changes["case"] == case]
        if len(part):
            low, high = lb.copy(), ub.copy()
            bad += apply(part, low, high)
            bad += int((low != value("lb_run")[:, j]).sum() + (high != value("ub_run")[:, j]).sum())
            cases += 1
    no_reason = int(changes["reason"].isna().sum())
    return bad == 0 and no_reason == 0, f"{len(changes)} changes, {cases} runs rebuilt, {bad} differences, {no_reason} without reason"


@_check("S v = 0, bounds, summaries and order of the runs")
def _runs(g):
    value = lambda name, j: g.num[f"node/reaction/{name}"][:, j]
    worst, rounded, mislabelled = collections.Counter(), [], 0
    ok, active = [g.labels("runs") == g.runs["run_id"].tolist()], np.zeros(len(g.ids("reaction")), bool)
    for j, run_id in enumerate(g.runs["run_id"]):
        run = g.run(run_id)
        flux, rows = np.asarray(run.flux), np.asarray(run.rows)
        lb, ub = value("lb_run", j)[rows].copy(), value("ub_run", j)[rows].copy()
        lb[np.isnan(lb)], ub[np.isnan(ub)] = -np.inf, np.inf
        low, high = flux.min(0), flux.max(0)
        largest, share = _largest_balance(g, rows, flux)
        worst["|S v|"] = max(worst["|S v|"], largest)
        if largest > BALANCE:
            rounded.append(f"{run_id} ({largest:.2g}, {share:.2g} of the turnover)")
            ok.append(share <= ROUNDING)
        worst["beyond a bound"] = max(worst["beyond a bound"], float(np.max(np.r_[lb - low, high - ub, 0])))
        rest = np.setdiff1d(np.arange(run.size), rows)
        shut = (value("lb_run", j)[rest] > 0) | (value("ub_run", j)[rest] < 0)
        worst["mean"] = max(worst["mean"], float(abs(flux.mean(0, dtype=np.float64).astype(np.float32) - value("flux_mean", j)[rows]).max()))
        worst["share"] = max(worst["share"], float(abs((flux > ACTIVE).mean(0) - value("p_forward", j)[rows]).max()))
        moves = np.zeros(run.size, bool)
        moves[rows[(flux != 0).any(0)]] = True
        active |= moves
        moves[np.asarray(run.uniform_rows)[(np.asarray(run.uniform) != 0).any(0)]] = True
        state, zero = value("status_run", j), json.loads(g.runs["checks"].iloc[j]).get("always_zero")
        held = int((state == R.HELD).sum())
        mislabelled += int((moves != (state == 0))[state != R.OUTSIDE].sum()) + (0 if zero is None else abs(held - zero))
        ok += [run.meta["run_id"] == run_id, len(run) == g.runs["draws"].iloc[j], run.size == len(g.ids("reaction")), np.isfinite(flux).all(), not shut.any(),
               not value("flux_mean", j)[rest].any(), run.meta["condition"] == g.runs["condition"].iloc[j],
               run.meta["person"] == g.runs["person"].iloc[j]]
    ok += [mislabelled == 0, np.isfinite(worst["|S v|"]), worst["beyond a bound"] <= 1e-6, worst["mean"] <= 1e-6, worst["share"] <= 1e-6]
    ok.append((active == g.num["node/reaction/is_active"]).all())
    note = f"{len(g.runs)} runs, largest " + ", ".join(f"{k} {v:.2g}" for k, v in worst.items()) + f"; {mislabelled} states of a reaction that its draws deny"
    if rounded:
        note += f"; |S v| above {BALANCE:g}, judged against {ROUNDING:g} of the turnover of the metabolite: " + ", ".join(rounded)
    return all(map(bool, ok)), note


BALANCE = 1e-6       # mmol per gram of dry liver and hour
ROUNDING = 1e-7      # of the turnover. Rounding every flux to single precision moves a balance by at most 2^-24 = 6e-8 of it


def _largest_balance(g: ResultsGraph, rows: np.ndarray, flux: np.ndarray, step: int = 2048) -> tuple[float, float]:
    """The largest |S v| of a run and, among all the balances above BALANCE, the largest share of the turnover."""
    largest, share = 0.0, 0.0
    for i in range(0, len(flux), step):
        net, gross = balance(g.num, rows, flux[i:i + step].T)
        net = abs(net)
        largest, above = max(largest, float(net.max())), net > BALANCE
        if above.any():
            share = max(share, float((net[above] / gross[above]).max()))
    return largest, share


@_check("the uniform draws also balance")
def _uniform(g):
    """Removing loops changes only the reactions that can loop, so putting back their uniform draws must keep S v = 0. Those reach
    10 mmol/g/h in float32: the residual is measured against the turnover of each metabolite. The runs under a cap on the total flux
    keep their loops, so they have no second set of draws."""
    worst, m, ok = 0.0, _kinds(g)["metabolite"], True
    capped = g.runs["total_flux_cap"].notna().to_numpy()
    for run_id, cap in zip(g.runs["run_id"], capped):
        run = g.run(run_id)
        ok &= (len(run.uniform_rows) == 0) == cap
        if cap:
            continue
        v = np.zeros((run.size, min(512, len(run))))
        v[np.asarray(run.rows)] = np.asarray(run.flux[:512]).T
        v[np.asarray(run.uniform_rows)] = np.asarray(run.uniform[:512]).T
        net, gross = balance(g.num, np.arange(run.size), v)
        worst = max(worst, float((abs(net) / (1e-3 + gross))[:m].max()))
    return bool(ok) and worst < 1e-5, f"largest |S v| over the turnover {worst:.2g}; runs under a cap, without them: {capped.sum()}"


@_check("gene rules = enzyme and gene edges")
def _rules(g):
    genes = g.ids("gene")
    members, catalysts = collections.defaultdict(set), collections.defaultdict(set)
    for a, e in g.num["edge/gene/part_of/enzyme/edge_index"].T:
        members[e].add(genes[a])
    for e, j in g.num["edge/enzyme/catalyses/reaction/edge_index"].T:
        catalysts[j].add(frozenset(members[e]))
    minimal = functools.cache(lambda rule: C.minimal_sets(C.expand_with_python(rule)))
    rules = g.table("reaction")["gpr"]
    wrong = sum(C.minimal_sets(catalysts[j]) != minimal(r) if isinstance(r, str) else j in catalysts for j, r in enumerate(rules))
    return wrong == 0, f"{rules.notna().sum()} rules, {wrong} wrong"


@_check("atoms, mass and carbons follow the formula")
def _formulas(g):
    wrong = 0
    for kind in ("metabolite", "compound"):
        text = g.table(kind)["formula"]
        atoms, known = element_matrix(text), text.notna().to_numpy()
        stored, mask = g.num[f"node/{kind}/elements"], g.num[f"node/{kind}/elements_mask"]
        carbon = g.num[f"node/{kind}/n_carbon"]
        c = atoms[:, ELEMENTS.index("C")]
        wrong += int((known != mask).sum() + (stored[known] != atoms[known]).any(1).sum())
        has = np.isfinite(carbon)
        hidden = ~has & known & (c > 0)
        wrong += int((carbon[has] != c[has]).sum() + (has & ~known).sum() + hidden.sum())
    atoms = element_matrix(g.table("compound")["formula"])
    known = g.table("compound")["formula"].notna().to_numpy()
    wrong += int((abs(g.num["node/compound/mw_formula"][known] - masses(atoms)[known]) > 1e-6 * (1 + masses(atoms)[known])).sum())
    form, charge = g.num["edge/metabolite/form_of/compound/edge_index"][1], g.num["node/metabolite/charge"]
    wrong += int((charge != g.num["node/compound/charge"][form]).sum())
    return wrong == 0, f"{wrong} differences"


@_check("atoms and charge of every whole structure = formula and charge of the model")
def _atoms(g):
    if _absent(g, "compounds"):
        return None, "compounds not built"
    from rdkit.Chem import GetPeriodicTable
    number = {e: GetPeriodicTable().GetAtomicNumber(e) for e in ELEMENTS if e not in ("R", "X", "Y")}
    ptr, atom = g.structures["ragged/compound/atom_ptr"], g.structures["ragged/compound/atom_feat"]
    whole = np.flatnonzero(g.table("compound")["structure_class"].isin(STRUCTURE_CLASSES) & (np.diff(ptr) > 0))
    owner = np.repeat(np.arange(len(ptr) - 1), np.diff(ptr))
    counts = np.zeros((len(ptr) - 1, 120), np.int64)
    np.add.at(counts, (owner, atom[:, 0]), 1)
    charge = np.bincount(owner, weights=atom[:, 1], minlength=len(ptr) - 1)
    elements = g.num["node/compound/elements"][whole]
    wrong = (charge != g.num["node/compound/charge"])[whole]
    for i, e in enumerate(ELEMENTS):
        if e in number:
            wrong = wrong | (counts[whole, number[e]] != elements[:, i])
    wrong = wrong | (counts[whole].sum(1) != elements.sum(1))
    carbon = g.num["node/compound/n_carbon_structure"][whole] != elements[:, ELEMENTS.index("C")]
    return not (wrong | carbon).any(), f"{len(whole)} structures, {int((wrong | carbon).sum())} wrong"


@_check("every structure is the molecule of its compound, stereochemistry included")
def _molecules(g):
    if _absent(g, "compounds"):
        return None, "compounds not built"
    from .compare import compare_structures
    return compare_structures(g)


@_check("residues of the model = sequence of the protein")
def _residues(g):
    if _absent(g, "proteins"):
        return None, "proteins not built"
    code = {a: i for i, a in enumerate("ARNDCQEGHILKMFPSTWYVU")}
    ptr, aa = g.structures["ragged/protein/residue_ptr"], g.structures["ragged/protein/residue_aa"]
    has = np.flatnonzero(np.diff(ptr))
    sequence = g.table("protein")["sequence"]
    wrong = sum([code.get(c, 22) for c in sequence[i]] != aa[ptr[i]:ptr[i + 1]].tolist() for i in has)
    xyz = g.structures["ragged/protein/residue_xyz"]
    step = np.linalg.norm(np.diff(xyz[:, 1], axis=0), axis=1)
    inside = np.ones(len(xyz) - 1, bool)
    inside[ptr[1:-1][(ptr[1:-1] > 0) & (ptr[1:-1] < len(xyz))] - 1] = False
    chain = float((abs(step[inside] - 3.8) < 0.3).mean()) if len(has) else 0
    flag = (g.num["node/protein/has_structure"] == 1) == (np.diff(ptr) > 0)
    return wrong == 0 and chain > 0.95 and flag.all(), f"{len(has)} models, {wrong} wrong; {chain:.3f} of the steps between C-alphas near 3.8 A"


@_check("reaction energies = sum of the energies of the compounds")
def _energies(g):
    if _absent(g, "thermo"):
        return None, "thermo not built"
    f = g.num["node/metabolite/dGf_prime"].astype(np.float64)
    f = np.where(g.table("metabolite")["id"].str.startswith("MAM02039"), 0, f)     # H+ is in the transform
    total = np.zeros(len(g.ids("reaction")))
    for name, side in ((SUBSTRATE, 1), (PRODUCT, 0)):
        e = g.num[f"edge/{name}/edge_index"]
        np.add.at(total, e[side], g.num[f"edge/{name}/stoich"] * f[e[1 - side]])
    known = np.isfinite(total) & (g.num["node/reaction/n_compartments"] == 1) & g.num["node/reaction/dG0_prime_mask"]
    gap = abs(total - g.num["node/reaction/dG0_prime"])[known].max()
    return known.sum() > 2000 and gap < 0.01, f"{known.sum()} reactions, largest difference {gap:.2g} kJ/mol"


@_check("PAH: gene, protein, liver and reaction agree")
def _pah(g):
    gene = g.table("gene")["geneSymbols"].tolist().index("PAH")
    e = g.num["edge/gene/encodes/protein/edge_index"]
    protein = set(e[1][e[0] == gene])
    reaction = g.ids("reaction").index("MAR08539")
    ok = [protein == {g.ids("protein").index("P00439")}, g.table("reaction")["ec"][reaction] == "1.14.16.1",
          g.num["node/reaction/is_input"][reaction]]
    if not _absent(g, "expression"):
        ok.append(g.labels("hpa_ntpm")[int(np.nanargmax(g.num["node/gene/hpa_ntpm"][gene]))] == "liver")
    if not _absent(g, "proteins"):
        ok.append(g.table("protein")["ec"][min(protein)] == "1.14.16.1")
    if not _absent(g, "thermo"):
        ok.append(not g.num["node/reaction/dGm_best_mask"][reaction])
    return all(map(bool, ok)), f"{sum(map(bool, ok))} of {len(ok)}"


@_check("healthy and PKU differ in PAH, and no person is on two sides of the split")
def _split(g):
    runs = g.runs
    sides = runs[runs["split"] != "none"].groupby("person")["split"].nunique()
    pah = g.num["node/reaction/flux_mean"][g.ids("reaction").index("MAR08539")]
    main = runs[runs["variant"] == "main"].assign(pah=pah[runs["variant"] == "main"])
    means = main.pivot_table(index="person", columns="condition", values="pah")
    apart = (means["healthy"] > 2 * means["pku"]).dropna().all() if {"healthy", "pku"} <= set(means) else True
    fixed = all(R.SPLIT.get(p, "none") == s for p, s in zip(runs["person"], runs["split"]))
    return (sides <= 1).all() and apart and fixed, ", ".join(f"{k} {v}" for k, v in runs["split"].value_counts().items())


@_check("the schema covers every attribute, and nothing from the fluxes is an input")
def _schema(g):
    listed = {a["name"]: a for a in g.schema}
    present = {k for part in (g.num, g.detail, g.structures) for k in part if not k.endswith("_mask")}
    present |= {f"tables/{t}.parquet:{c}" for t in g.table_names for c in g.table(t)}
    missing = present ^ {k for k in listed if not k.startswith("fluxes/")}
    leaks = [k for k, a in listed.items() if a["role"] == "input" and re.search(r"flux|_run$|is_active|in_loop|is_input|p_forward|p_reverse", k)]
    leaks += sorted({k for k, a in listed.items() if a["role"] == "condition"} ^ {f"node/reaction/{k}" for k in CONDITION})
    empty = [k for k, a in listed.items() if not a["meaning"] or not a["licence"]]
    return not missing and not leaks and not empty, f"{len(listed)} attributes, {len(missing)} not matched, {len(leaks)} leaks"


@_check("the PyTorch Geometric view opens safely and equals the arrays")
def _view(g):
    import torch
    from torch_geometric.data import HeteroData
    data = HeteroData.from_dict(torch.load(g.path / "pyg" / "hetero_data.pt", weights_only=True, mmap=True))
    fresh, wrong, count = g.hetero(), 0, 0
    for store in [*fresh.node_stores, *fresh.edge_stores]:
        other = data[store._key]
        for name, value in store.items():
            count += 1
            wrong += not (torch.equal(value, other[name]) if torch.is_tensor(value) else value == other[name])
            wrong += torch.is_tensor(value) and value.is_floating_point() and not bool(value.isfinite().all())
    return wrong == 0 and data.validate(), f"{count} attributes, {wrong} wrong"


@_check("checksums")
def _checksums(g):
    lines = (g.path / "checksums.sha256").read_text(encoding="utf-8").split("\n")
    listed = {name: s for s, _, name in (line.partition("  ") for line in lines if line)}
    there = {p.relative_to(g.path).as_posix() for p in g.path.rglob("*") if p.is_file()} - {"checksums.sha256"}
    wrong = [n for n, s in listed.items() if n not in there or io.sha256(g.path / n) != s]
    return not wrong and there == set(listed), f"{len(listed)} files, {len(wrong)} wrong, {len(there - set(listed))} not listed"
