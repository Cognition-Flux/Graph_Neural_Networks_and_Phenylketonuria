"""Reader of the results graph and its views for PyTorch Geometric. Stands alone: the bundle carries a copy, load_bundle.py.

    from load_bundle import ResultsGraph
    g = ResultsGraph("humangem-liver-pku-graph-v1")
    data = g.hetero(reverse=True)                    # HeteroData: numbers only; unknown values are 0 with a mask beside them
    x = features(data, "metabolite", g.inputs("metabolite"))          # standardised inputs; the fluxes are targets, never inputs
    run = g.run("avg_pku_s1")                        # a map-style dataset: run[i] is draw i, one flux per reaction node
    one = run_view(data, run, draws=range(32))       # the graph with 32 draws, and the bounds of that run, on its reaction nodes
    x = features(one, "reaction", g.inputs("reaction", run="avg_pku_s1"))        # what tells this run from the others goes in too
    table = g.table("reaction")                      # names, texts and identifiers; row i is node i

Only numpy, pandas and safetensors are needed to read; PyTorch and PyTorch Geometric only for the views. Nothing in the bundle
is executed when it is opened. Use at least 3 message-passing layers: with 2, what is known about proteins does not reach the
reactions. Draws are not people: split by person (column `split` of the table `run`)."""

from __future__ import annotations

import copy
import functools
import json
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np
import pandas as pd

try:
    import torch
except ImportError:  # reading works without it
    torch = None

SUBSTRATE, PRODUCT, CONSTRAINT = "metabolite/substrate_of/reaction", "reaction/produces/metabolite", "reaction/enters/constraint"
CONDITION = ("lb_run", "ub_run")
"""Attributes of the reactions known before the sampling, with one column per run (role `condition`)."""


# ---------------------------------------------------------------- reading

class ResultsGraph:
    """The bundle on disk. `num` holds the arrays of graph.safetensors; `detail` and `structures` are read when first used.

    Names: num_nodes/<type>, node/<type>/<attribute>, node/<type>/<attribute>_mask (True = known), edge/<a>/<relation>/<b>/<x>,
    ragged/<what>/<x> with the pointers ragged/<what>/<x>_ptr. An unknown number is NaN, never 0."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        self._tables: dict[str, pd.DataFrame] = {}

    def _load(self, name: str) -> dict[str, np.ndarray]:
        from safetensors.numpy import load_file
        return load_file(self.path / f"{name}.safetensors")

    @functools.cached_property
    def num(self) -> dict[str, np.ndarray]:
        return self._load("graph")

    @functools.cached_property
    def detail(self) -> dict[str, np.ndarray]:
        return self._load("detail")

    @functools.cached_property
    def structures(self) -> dict[str, np.ndarray]:
        return self._load("structures")

    @functools.cached_property
    def schema(self) -> list[dict[str, Any]]:
        return json.loads((self.path / "schema.json").read_text(encoding="utf-8"))["attributes"]

    def table(self, name: str) -> pd.DataFrame:
        if name not in self._tables:
            self._tables[name] = pd.read_parquet(self.path / "tables" / f"{name}.parquet")
        return self._tables[name]

    @property
    def table_names(self) -> list[str]:
        return sorted(p.stem for p in (self.path / "tables").glob("*.parquet"))

    def ids(self, node_type: str) -> list[str]:
        return self.table(node_type)["id"].tolist()

    @property
    def runs(self) -> pd.DataFrame:
        return self.table("run")

    def run(self, run_id: str) -> "FluxRun":
        run = FluxRun(self.path / self.runs.set_index("run_id")["file"][run_id])
        run.column = self.labels("runs").index(run_id)
        return run

    def labels(self, attribute: str) -> list[str]:
        """Names of the columns, or of the codes, of an attribute."""
        v = self.table("vocab")
        return v.loc[v["attribute"] == attribute].sort_values("code")["label"].tolist()

    def inputs(self, node_type: str, run: str | None = None) -> list[str]:
        """Attributes of a node type that a model may see; what is computed from the fluxes never is. They are the same for every run.
        With the name of a run, also those that tell it from the others, its bounds: read them from `run_view`, which keeps the column
        of the run. Those bounds tell healthy from PKU by themselves."""
        if run is not None and run not in set(self.runs["run_id"]):
            raise KeyError(f"no run {run!r} in this graph")
        head, roles = f"node/{node_type}/", ("input",) if run is None else ("input", "condition")
        return [a["name"][len(head):] for a in self.schema if a["name"].startswith(head) and a["role"] in roles]

    def hetero(self, reverse: bool = False) -> Any:
        return to_pyg(self.num, reverse)


class FluxRun:
    """The draws of a run, read from disk as they are asked for. mmol per gram of dry liver and hour, loops removed (a run with a
    `total_flux_cap` keeps them, and its `uniform` is empty).

    DataLoader(run, batch_size=32, shuffle=True, collate_fn=run.collate) gives draws x reactions. Reactions outside `rows` are
    exactly 0. Draw i belongs to chain i % 64 and is its step i // 64. `uniform` are the uniform draws of the reactions
    `uniform_rows`, before loops were removed."""

    def __init__(self, path: str | Path):
        from safetensors import safe_open
        self._file = safe_open(str(path), framework="pt" if torch is not None else "np")
        header = self._file.metadata() or {}
        self.meta: dict[str, Any] = json.loads(header.get("meta", "{}"))
        self.flux = self._file.get_tensor("flux")
        self.rows = self._file.get_tensor("active_rows")
        self.size = int(self._file.get_tensor("num_reactions")[0])
        self.column: int | None = None      # of the run in the attributes with one column per run; ResultsGraph.run fills it

    @property
    def uniform(self) -> Any:
        return self._file.get_tensor("flux_uniform")

    @property
    def uniform_rows(self) -> Any:
        return self._file.get_tensor("uniform_rows")

    def __len__(self) -> int:
        return len(self.flux)

    def __getitems__(self, draws: Iterable[int]) -> Any:
        """draws x reactions, float32."""
        if torch is None:
            index = np.asarray(list(draws), np.int64)
            out = np.zeros((len(index), self.size), np.float32)
            out[:, self.rows] = self.flux[index]
            return out
        index = torch.as_tensor(np.asarray(draws, np.int64))
        out = torch.zeros(len(index), self.size)
        out[:, self.rows] = self.flux[index]
        return out

    def __getitem__(self, draw: int) -> Any:
        return self.__getitems__([draw])[0]

    @staticmethod
    def collate(batch: Any) -> Any:
        """The batch is already one tensor."""
        return batch


def balance(num: dict[str, np.ndarray], rows: np.ndarray, v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """S v from the edges alone, metabolites and then constraints, and the gross turnover. v: len(rows) x draws."""
    import scipy.sparse as sp

    n, m = int(num["num_nodes/reaction"][0]), int(num["num_nodes/metabolite"][0])
    parts = [(SUBSTRATE, 0, 1, 0), (PRODUCT, 1, 0, 0), (CONSTRAINT, 1, 0, m)]
    edges = [(num[f"edge/{e}/edge_index"], num[f"edge/{e}/stoich"], i, j, shift) for e, i, j, shift in parts if f"edge/{e}/stoich" in num]
    I = np.concatenate([e[i] + shift for e, _, i, _, shift in edges])
    J = np.concatenate([e[j] for e, _, _, j, _ in edges])
    S = sp.csr_matrix((np.concatenate([w for _, w, *_ in edges]), (I, J)), (m + int(num.get("num_nodes/constraint", [0])[0]), n))[:, rows]
    v = np.asarray(v, np.float64)
    return S @ v, abs(S) @ abs(v)


# ---------------------------------------------------------------- PyTorch Geometric

def to_pyg(num: dict[str, np.ndarray], reverse: bool = False) -> Any:
    """HeteroData with the numbers of the nodes and the edges. NaN becomes 0 with its mask beside it; float64 and float16 become
    float32; the packed fingerprint becomes 2,048 bits. Text and lists of variable length stay outside."""
    from torch_geometric.data import HeteroData

    data = HeteroData()
    for key, value in num.items():
        part = key.split("/")
        if part[0] == "num_nodes":
            data[part[1]].num_nodes = int(value[0])
            continue
        x = torch.from_numpy(np.unpackbits(value, axis=1) if part[-1] == "morgan" else np.array(value))
        x = torch.nan_to_num(x.float()) if x.is_floating_point() else x
        if part[0] == "node":
            data[part[1]][part[2]] = x
        elif part[0] == "edge":
            data[part[1], part[2], part[3]][part[4]] = x
    for a, relation, b in list(data.edge_types) if reverse else ():
        back = data[b, "rev_" + relation, a]
        back.edge_index = data[a, relation, b].edge_index.flip(0)
        if "stoich" in data[a, relation, b]:
            back.stoich = data[a, relation, b].stoich
    return data


LOG_SCALE = ("elements", "n_carbon", "n_heavy", "mw", "mass", "degree", "n_reactions", "length", "ntpm", "n_pdb", "n_genes")
"""Counts and masses that span up to seven decades (the psyllium has 9.6 million carbons): log1p before the z-score."""


def bound_scale(x: Any) -> Any:
    """Bounds from 1e-6 to 1,000 mmol/gDW/h on one scale, the same for every run: signed logarithm, 0 to 5. A z-score would lose the
    differences between people, of about 1e-4, beside the general limit of 1,000."""
    return x.sign() * (x.abs() / 1e-6).log1p() / 4


def features(data: Any, node_type: str, names: Sequence[str], log: Sequence[str] = LOG_SCALE, clip: float = 10.0) -> Any:
    """Columns ready for a network: z-scores over the known values, 0 where unknown, then the masks. The bounds of a run go through
    `bound_scale` instead."""
    n, out = data[node_type].num_nodes, []
    for name in names:
        if name in CONDITION:
            x = data[node_type][name]
            if x.dim() > 1:
                raise ValueError(f"{name} has one column per run: take the graph of a run first, run_view(data, g.run(run_id))")
            out += [bound_scale(x.double())[:, None]] + [data[node_type][k].double()[:, None] for k in (name + "_mask",) if k in data[node_type]]
            continue
        x = data[node_type][name].double().reshape(n, -1)
        if any(part in name for part in log):
            x = x.sign() * x.abs().log1p()
        gaps = name + "_mask" in data[node_type]
        mask = data[node_type][name + "_mask"].reshape(n, -1).double() if gaps else x.new_ones(n, 1)
        known = mask.expand_as(x)
        count = known.sum(0).clamp(min=1)
        mean = (x * known).sum(0) / count
        sd = (((x - mean) * known).pow(2).sum(0) / count).sqrt().clamp(min=1e-6)
        out.append(((x - mean) / sd * known).clamp(-clip, clip))
        if gaps:
            out.append(mask)
    return torch.cat(out, 1).float() if out else torch.zeros(n, 0)


def _on_edges(data: Any) -> Any:
    """edge_flux = coefficient x flux: negative takes the metabolite away, positive makes it, in either direction of the reaction."""
    for name, side in ((SUBSTRATE, 1), (PRODUCT, 0), (CONSTRAINT, 0)):
        key = tuple(name.split("/"))
        if key in data.edge_types:
            flux = data["reaction"].flux
            data[key].edge_flux = data[key].stoich.view((-1,) + (1,) * (flux.dim() - 1)) * flux[data[key].edge_index[side]]
    return data


def _bounds_of(data: Any, run: FluxRun) -> dict[str, Any]:
    """The columns of a run in the attributes of role `condition`, with their masks."""
    if run.column is None:
        return {}
    names = [k for name in CONDITION for k in (name, name + "_mask") if k in data["reaction"]]
    return {k: data["reaction"][k][:, run.column] for k in names if data["reaction"][k].dim() > 1}


def run_view(data: Any, run: FluxRun, draws: Iterable[int] | None = None) -> Any:
    """One graph whose reactions carry the draws of a run (reactions x draws; None = all of them) and only the bounds of that run."""
    out = copy.copy(data)
    for name, value in _bounds_of(data, run).items():
        out["reaction"][name] = value
    out["reaction"].flux = run.__getitems__(np.arange(len(run)) if draws is None else list(draws)).T
    return _on_edges(out)


class DrawDataset:
    """One graph per draw, with the bounds of its run. All of them share the tensors of the topology, so an item costs one flux vector.

    `gather` gives many draws as one tensor, for layers that accept x of shape batch x nodes x channels: much faster. `bounds` holds
    lb_run and ub_run (runs x reactions x 2, 0 where unknown): `bounds[batch["run"]]` are those of a batch."""

    def __init__(self, data: Any, runs: Sequence[FluxRun], draws: Sequence[int] | None = None, edge_flux: bool = False):
        self.data, self.runs, self.edge_flux = data, list(runs), edge_flux
        self.index = np.array([(a, i) for a, r in enumerate(self.runs) for i in (range(len(r)) if draws is None else draws)], np.int64)
        conditions = sorted({r.meta["condition"] for r in self.runs})
        self.conditions = conditions
        self.y = torch.tensor([conditions.index(r.meta["condition"]) for r in self.runs])
        self._own = [_bounds_of(data, r) for r in self.runs]
        whole = all(set(CONDITION) <= set(own) for own in self._own)
        self.bounds = torch.stack([torch.stack([own[k] for k in CONDITION], 1) for own in self._own]) if whole and self.runs else None

    def __len__(self) -> int:
        return len(self.index)

    def __getitem__(self, i: int) -> Any:
        a, draw = map(int, self.index[i])
        out = copy.copy(self.data)
        for name, value in self._own[a].items():
            out["reaction"][name] = value
        out["reaction"].flux = self.runs[a][draw]
        out.y, out.run, out.draw = self.y[a:a + 1], torch.tensor([a]), torch.tensor([draw])
        return _on_edges(out) if self.edge_flux else out

    def gather(self, items: Sequence[int]) -> dict[str, Any]:
        where = self.index[np.asarray(items)]
        flux = torch.zeros(len(where), self.data["reaction"].num_nodes)
        for a in np.unique(where[:, 0]):
            at = np.flatnonzero(where[:, 0] == a)
            flux[torch.from_numpy(at)] = self.runs[a].__getitems__(where[at, 1])
        run = torch.from_numpy(where[:, 0])
        return dict(flux=flux, y=self.y[run], run=run, draw=torch.from_numpy(where[:, 1]))


def hyperedges(num: dict[str, np.ndarray]) -> tuple[Any, Any]:
    """Metabolites as nodes and reactions as hyperedges: (hyperedge_index, signed coefficient)."""
    index = np.c_[num[f"edge/{SUBSTRATE}/edge_index"], num[f"edge/{PRODUCT}/edge_index"][::-1]]
    weight = np.r_[num[f"edge/{SUBSTRATE}/stoich"], num[f"edge/{PRODUCT}/stoich"]]
    return torch.from_numpy(index), torch.from_numpy(weight).float()


# ---------------------------------------------------------------- 3D structures

def compound_graph(structures: dict[str, np.ndarray], i: int, need_3d: bool = True) -> Any:
    """Compound i (row of the table `compound`): z, pos, x (columns `atom_feat`), bonds in both directions.

    Raises KeyError without coordinates, so that no unknown position reaches a network. z = 0 is an unspecified group."""
    from torch_geometric.data import Data

    def cut(what: str, x: str) -> Any:
        a, b = structures[f"ragged/compound/{what}_ptr"][i:i + 2]
        return torch.from_numpy(np.array(structures[f"ragged/compound/{what}_{x}"][a:b]))

    atoms, pos = cut("atom", "feat").long(), cut("atom", "pos")
    known = len(atoms) > 0 and bool(pos.isfinite().all())
    if need_3d and not known:
        raise KeyError(f"compound {i} has no 3D structure")
    ends, bond = cut("bond", "ends").long().T.reshape(2, -1), cut("bond", "feat").float()
    charge = cut("atom", "partial_charge")
    out = Data(z=atoms[:, 0], x=atoms, edge_index=torch.cat([ends, ends.flip(0)], 1), edge_attr=torch.cat([bond, bond]),
               partial_charge=torch.nan_to_num(charge), partial_charge_mask=~charge.isnan(), num_nodes=len(atoms),
               compound=torch.tensor([i]))
    if known:
        out.pos = pos
    return out


def protein_graph(structures: dict[str, np.ndarray], i: int, cutoff: float = 10.0) -> Any:
    """Protein i (row of the table `protein`): one node per residue, pos = C-alpha, edges between C-alphas closer than `cutoff`
    angstrom (edge_kind 1 = neighbours in the sequence). atoms: N, CA, C, O, CB with a mask (glycine has no CB)."""
    from torch_geometric.data import Data

    a, b = structures["ragged/protein/residue_ptr"][i:i + 2]
    if a == b:
        raise KeyError(f"protein {i} has no structure")
    cut = lambda x: torch.from_numpy(np.array(structures[f"ragged/protein/residue_{x}"][a:b]))
    atoms = cut("xyz").float()
    ca = atoms[:, 1]
    # the matrix shortcut of cdist gives distances that are not symmetric
    d = torch.cdist(ca, ca, compute_mode="donot_use_mm_for_euclid_dist").fill_diagonal_(float("inf"))
    e = (d < cutoff).nonzero().T
    return Data(z=cut("aa").long() + 1, pos=ca, atoms=torch.nan_to_num(atoms), atoms_mask=atoms.isfinite().all(-1),
                plddt=cut("plddt"), edge_index=e, edge_attr=d[e[0], e[1]][:, None], edge_kind=((e[0] - e[1]).abs() == 1).long(),
                num_nodes=len(atoms), protein=torch.tensor([i]))


def radius_edges(pos: Any, batch: Any, cutoff: float = 6.0) -> tuple[Any, Any]:
    """Edges closer than `cutoff` and their lengths, without torch-cluster: SchNet(..., interaction_graph=radius_edges)."""
    d = torch.cdist(pos, pos, compute_mode="donot_use_mm_for_euclid_dist")
    near = (d < cutoff) & (batch[:, None] == batch[None]) & ~torch.eye(len(pos), dtype=torch.bool, device=pos.device)
    i, j = near.nonzero().T
    return torch.stack([i, j]), (pos[i] - pos[j]).norm(dim=-1)


if torch is not None:
    class HeteroNet(torch.nn.Module):
        """A plain heterogeneous network that gives one value per reaction. x: nodes x features, or batch x nodes x features.

        GraphConv, because HGTConv is very slow with this many edge types. Edges with a coefficient use it as their weight."""

        def __init__(self, data: Any, width: dict[str, int], hidden: int = 32, layers: int = 3, out: int = 1):
            from torch_geometric.nn import GraphConv, HeteroConv
            super().__init__()
            self.first = torch.nn.ModuleDict({t: torch.nn.Linear(w, hidden) for t, w in width.items()})
            self.layers = torch.nn.ModuleList(
                HeteroConv({e: GraphConv((hidden, hidden), hidden, aggr="mean") for e in data.edge_types}, aggr="sum") for _ in range(layers))
            self.norm = torch.nn.ModuleList(torch.nn.ModuleDict({t: torch.nn.LayerNorm(hidden) for t in width}) for _ in range(layers))
            self.last = torch.nn.Linear(hidden, out)

        def forward(self, x: dict[str, Any], edge_index: dict[Any, Any], edge_weight: dict[Any, Any] | None = None) -> Any:
            h = {t: self.first[t](v) for t, v in x.items()}
            for layer, norm in zip(self.layers, self.norm):
                new = layer(h, edge_index, edge_weight_dict=edge_weight or {})
                h = {t: norm[t](h[t] + torch.nn.functional.gelu(new[t])) if t in new else h[t] for t in h}
            return self.last(h["reaction"]).squeeze(-1)


def edge_weights(data: Any) -> dict[Any, Any]:
    """Coefficients with a compressed size and their sign, for HeteroNet."""
    return {e: data[e].stoich.sign() * data[e].stoich.abs().log1p() for e in data.edge_types if "stoich" in data[e]}
