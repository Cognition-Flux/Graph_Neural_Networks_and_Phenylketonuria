"""The results graph: Human-GEM without losses, the bundle and its planted errors, and the PyTorch views.

Tests marked `data` need the release under raw_dir(). Those that need PyTorch or RDKit are skipped where they are missing (run them
with poc/.venv/bin/python -m pytest tests/test_results_graph.py)."""

from __future__ import annotations

import copy

import numpy as np
import pytest

from pku_wbm.graph import core as C
from pku_wbm.graph.formula import ELEMENTS, element_matrix, is_generic, masses, parse_formula

needs_release = pytest.mark.skipif(not C.release_dir().exists(), reason="Human-GEM 2.2.0 is not downloaded")


@pytest.fixture(scope="module")
def sources():
    return C.read_sources()


@pytest.fixture(scope="module")
def core(sources):
    return C.build_core(sources)


# ---------------------------------------------------------------- formulas and rules

def test_formulas():
    assert parse_formula("C9H11NO2") == {"C": 9, "H": 11, "N": 1, "O": 2}
    assert parse_formula("NO") == {"N": 1, "O": 1} and parse_formula("CoBr2") == {"Co": 1, "Br": 2}
    assert parse_formula(None) is None and parse_formula("(C6H10O5)n") is None
    assert is_generic(parse_formula("C2H3XR")) and not is_generic(parse_formula("C2H4"))
    atoms = element_matrix(["C9H11NO2", None, "H2O"])
    assert atoms.shape == (3, len(ELEMENTS)) and atoms[1].sum() == 0
    np.testing.assert_allclose(masses(atoms), [165.19, 0, 18.015], atol=0.01)


@pytest.mark.parametrize("rule", ["a", "a and b", "a or b and c", "(a or b) and (c or d and e)", "((a and b) or c) and (d or a)"])
def test_rules_round_trip(rule):
    tree, genes = C.parse_rule(rule), list("abcde")
    rows = C.rule_rows(tree, {g: i for i, g in enumerate(genes)})
    assert C.rule_from_rows(rows, genes) == tree and C.parse_rule(C.render_rule(tree)) == tree
    assert C.minimal_sets(C.gene_sets(tree)) == C.minimal_sets(C.expand_with_python(rule))


def test_yaml_keeps_nitric_oxide():
    import yaml
    assert yaml.load("{name: NO, day: 2026-12-16, n: 3}", Loader=C.GemLoader) == {"name": "NO", "day": "2026-12-16", "n": 3}


# ---------------------------------------------------------------- the release

@pytest.mark.data
@needs_release
def test_release_is_rebuilt_without_differences(core, sources):
    report = C.lossless(core, sources)
    assert {k: v for k, v in report.items() if v[1]} == {}
    assert report["Human-GEM.yml lines"][0] == 278632 and report["reactions with a rule"][0] == 7512
    assert {k: len(v) for k, v in core.nodes.items()} == dict(
        metabolite=8349, compound=4096, reaction=12677, gene=2859, protein=2852, enzyme=2913, compartment=9, subsystem=146)


@pytest.mark.data
@needs_release
def test_lossless_sees_a_wrong_subunit_and_a_moved_row(core, sources):
    wrong = copy.copy(core)
    wrong.edges = copy.deepcopy(core.edges)
    e = wrong.edges[C.PART_OF]["edge_index"]
    size = np.bincount(e[1])
    k = int(np.flatnonzero(size[e[1]] > 1)[0])
    e[0, k] = (e[0, k] + 1) % 2859
    assert C.lossless(wrong, sources, draws=50)["GPR minimal gene sets"][1] > 0
    wrong = copy.copy(core)
    wrong.nodes = dict(core.nodes, metabolite=core.nodes["metabolite"].assign(
        metKEGGID=core.nodes["metabolite"]["metKEGGID"].shift(1).where(lambda s: s.notna(), None)))
    assert C.lossless(wrong, sources, draws=50)["metabolites.tsv bytes"][1] == 1


@pytest.mark.data
@needs_release
def test_tasks_and_history(core):
    tasks = C.metabolic_tasks(core)
    named = tasks[tasks["role"].isin(["in", "out"])]
    assert set(named["item"][named["metabolite"].isna()]) == {"ALLMETSIN[e]"}
    assert tasks.groupby("file")["description"].nunique()["metabolicTasks_Full.txt"] == 265
    assert C.curation_history().shape == (7912, 11)


# ---------------------------------------------------------------- the bundle: built from the example instance, 512 draws per run

torch = None
try:
    import torch
    import torch_geometric  # noqa: F401
except ImportError:
    pass
needs_torch = pytest.mark.skipif(torch is None, reason="PyTorch Geometric is not in this environment")


def _example_runs():
    from pku_wbm import campaign_io as io
    return (io.instance_dir("proto") / "INSTANCE.json").exists() and (io.run_dir("proto", "avg_pku_s1") / "DONE.json").exists()


@pytest.fixture(scope="module")
def folder(core, tmp_path_factory):
    pytest.importorskip("torch_geometric")
    if not _example_runs():
        pytest.skip("the instance proto is not on this machine")
    import importlib
    from pku_wbm import campaign_io as io
    from pku_wbm.graph import bundle as B, runs as R

    layer = R.build_layer(core, "proto", limit=512)
    parts = {}
    for name in B.PARTS:
        load = getattr(importlib.import_module(f"pku_wbm.graph.{name}"), "load_part", None)
        parts[name] = load(io.base_dir() / "v1" / "graph_parts" / name) if load else None
    tables = dict(history=C.curation_history(), metabolic_task=C.metabolic_tasks(core))
    built = B.assemble(core, layer, parts, R.tissue_expression(), tables)
    return B.write(built, layer, tmp_path_factory.mktemp("graph") / "bundle")


@pytest.fixture()
def graph(folder):
    """A fresh reader: the tests spoil its arrays in memory."""
    from pku_wbm.graph.pyg import ResultsGraph
    return ResultsGraph(folder)


def verdict(graph, name):
    from pku_wbm.graph import bundle as B
    ok, note = B.check(graph, [name])[name]
    if ok is None:
        pytest.skip(note)
    return ok


@pytest.mark.data
@needs_release
def test_every_check_passes(graph):
    from pku_wbm.graph import bundle as B
    report = B.check(graph)
    assert {k: v for k, v in report.items() if v[0] is False} == {}
    assert len(graph.runs) == 2 and graph.num["num_nodes/reaction"][0] == 12683
    assert (np.bincount(graph.num["node/reaction/status_run"][:, 0]) == [8914, 8, 76, 1569, 421, 1695]).all()


RUNS, RULES, EDGES = "S v = 0, bounds, summaries and order of the runs", "gene rules = enzyme and gene edges", "edges in range, none repeated"
MASKS, FORMULAS = "an unknown number is NaN and has a mask", "atoms, mass and carbons follow the formula"
PAH, RELEASE = "PAH: gene, protein, liver and reaction agree", "Human-GEM is rebuilt without differences"
ATOMS = "atoms and charge of every whole structure = formula and charge of the model"
MOLECULES = "every structure is the molecule of its compound, stereochemistry included"
RESIDUES, ENERGIES = "residues of the model = sequence of the protein", "reaction energies = sum of the energies of the compounds"
BOUNDS, SCHEMA = "the changes of the bounds lead from the release to every case", "the schema covers every attribute, and nothing from the fluxes is an input"


def swap_molecules(g, a, b):
    """Exchange the atoms and bonds of two compounds with as many atoms and bonds each."""
    row = {n: i for i, n in enumerate(g.table("compound")["name"])}
    s = g.structures
    for what in ("atom", "bond"):
        ptr = s[f"ragged/compound/{what}_ptr"]
        x, y = (slice(ptr[row[n]], ptr[row[n] + 1]) for n in (a, b))
        assert x.stop - x.start == y.stop - y.start > 0
        for name, v in s.items():
            if name.startswith(f"ragged/compound/{what}_") and not name.endswith("_ptr"):
                v[x], v[y] = v[y].copy(), v[x].copy()


def unsigned(g):
    for name, v in g.num.items():
        if name.endswith("/stoich"):
            g.num[name] = abs(v)


def swap_runs(g):
    g.runs["file"] = g.runs["file"].to_numpy()[::-1].copy()


def swap_summaries(g):
    g.num["node/reaction/flux_mean"] = g.num["node/reaction/flux_mean"][:, ::-1]


def repeat_edge(g):
    e = g.num["edge/enzyme/catalyses/reaction/edge_index"]
    e[:, 1] = e[:, 0]


def replace_subunit(g):
    e = g.num["edge/gene/part_of/enzyme/edge_index"]
    k = int(np.flatnonzero(np.bincount(e[1])[e[1]] > 1)[0])
    e[0, k] = (e[0, k] + 1) % 2859


def shift_expression(g):
    g.num["node/gene/hpa_ntpm"] = np.roll(g.num["node/gene/hpa_ntpm"], 1, axis=0)


def gap_as_zero(g):
    v, mask = g.num["node/compound/n_carbon"], g.num["node/compound/n_carbon_mask"]
    v[~mask], mask[:] = 0, True


def gap_without_mask(g):
    del g.num["node/compound/n_carbon_mask"]


def move_names(g):
    t = g.table("metabolite")
    t["metKEGGID"] = t["metKEGGID"].shift(1).where(lambda s: s.notna(), None)


def widen_bound(g):
    g.num["node/reaction/ub_run"][g.ids("reaction").index("MAR08539"), 1] *= 2


def shift_residues(g):
    g.structures["ragged/protein/residue_aa"] = np.roll(g.structures["ragged/protein/residue_aa"], 1)


def swap_energies(g):
    f = g.num["node/metabolite/dGf_prime"]
    a, b = (g.ids("metabolite").index(m) for m in ("MAM01371c", "MAM01285c"))   # ATP and ADP
    f[a], f[b] = f[b], f[a]


def leak(g):
    next(a for a in g.schema if a["name"] == "node/reaction/flux_mean")["role"] = "input"


PLANTED = {
    "coefficients without sign": (unsigned, RUNS), "files of two runs exchanged": (swap_runs, RUNS),
    "summaries of two runs exchanged": (swap_summaries, RUNS), "edge repeated": (repeat_edge, EDGES),
    "subunit replaced": (replace_subunit, RULES), "expression moved one row": (shift_expression, PAH),
    "unknown carbons as zero": (gap_as_zero, FORMULAS), "gap without mask": (gap_without_mask, MASKS),
    "identifiers moved one row": (move_names, RELEASE), "bound changed": (widen_bound, BOUNDS),
    "role of a flux changed": (leak, SCHEMA), "residues moved by one": (shift_residues, RESIDUES),
    "energies of ATP and ADP exchanged": (swap_energies, ENERGIES),
    "atoms of phenylalanine and tyrosine exchanged": (lambda g: swap_atoms_of_phe_and_tyr(g), ATOMS),
    "two isomers exchanged": (lambda g: swap_molecules(g, "leucine", "isoleucine"), MOLECULES),
    "two stereoisomers exchanged": (lambda g: swap_molecules(g, "glucose", "galactose"), MOLECULES)}


def swap_atoms_of_phe_and_tyr(g):
    """They have as many C and H each, and differ in one O: the pointers move with them."""
    names, s = g.table("compound")["name"].tolist(), g.structures
    a, b = names.index("phenylalanine"), names.index("tyrosine")
    ptr = s["ragged/compound/atom_ptr"]
    order = list(range(len(names)))
    order[a], order[b] = b, a
    take = np.concatenate([np.arange(ptr[i], ptr[i + 1]) for i in order])
    for name in ("feat", "pos", "partial_charge"):
        s[f"ragged/compound/atom_{name}"] = s[f"ragged/compound/atom_{name}"][take]
    s["ragged/compound/atom_ptr"] = np.r_[0, np.cumsum(np.diff(ptr)[order])]


@pytest.mark.data
@needs_release
@pytest.mark.parametrize("error", PLANTED)
def test_planted_errors_are_found(graph, error):
    from pku_wbm.graph import bundle as B
    spoil, name = PLANTED[error]
    if B.CHECKS[name](graph)[0] is None:
        pytest.skip("the part is not built")
    spoil(graph)
    assert verdict(graph, name) is False


@pytest.mark.data
@needs_release
def test_a_second_write_is_identical(core, folder, tmp_path):
    """Every file but the pickled view, whose tensors are compared by the check of the view."""
    import json
    import subprocess
    import sys
    script = ("import sys; from safetensors.numpy import load_file; from pku_wbm.graph.bundle import _tensors; from pathlib import Path;"
              "_tensors(load_file(sys.argv[1]), {'b': 1, 'a': 2})(Path(sys.argv[2]))")
    sums = set()
    for k in range(2):
        out = tmp_path / f"{k}.safetensors"
        subprocess.run([sys.executable, "-c", script, str(folder / "detail.safetensors"), str(out)], check=True)
        sums.add(out.read_bytes())
    assert len(sums) == 1 and json.loads((folder / "schema.json").read_text())["attributes"]


# ---------------------------------------------------------------- the views for PyTorch Geometric

def inputs_of(graph, data, kinds=("metabolite", "reaction", "gene", "protein", "enzyme", "compound", "compartment", "subsystem", "constraint")):
    from pku_wbm.graph.pyg import features
    out = {}
    for kind in kinds:
        x = features(data, kind, graph.inputs(kind))
        out[kind] = torch.cat([x, torch.ones(len(x), 1)], 1)
    return out


@pytest.mark.data
@needs_release
def test_a_heterogeneous_network_trains(graph):
    from pku_wbm.graph.pyg import HeteroNet, edge_weights
    torch.manual_seed(0)
    data = graph.hetero(reverse=True)
    x = inputs_of(graph, data)
    assert all(bool(v.isfinite().all()) for v in x.values())
    names = graph.inputs("reaction")
    assert "lb" in names and not {"flux_mean", "lb_run", "is_active", "in_loop", "is_input", "status_run"} & set(names)
    y = torch.asinh(data["reaction"].flux_mean[:, 0] / 1e-4)
    net = HeteroNet(data, {k: v.shape[1] for k, v in x.items()}, hidden=16)
    best, weight = torch.optim.Adam(net.parameters(), 1e-2), edge_weights(data)
    losses = []
    for _ in range(12):
        loss = torch.nn.functional.mse_loss(net(x, data.edge_index_dict, weight), y)
        best.zero_grad()
        loss.backward()
        assert all(bool(p.grad.isfinite().all()) for p in net.parameters() if p.grad is not None)
        best.step()
        losses.append(float(loss.detach()))
    assert losses[-1] < 0.8 * losses[0]


@pytest.mark.data
@needs_release
def test_proteins_reach_the_reactions_with_three_layers_only(graph):
    from pku_wbm.graph.pyg import HeteroNet
    data = graph.hetero(reverse=True)
    x = {k: torch.ones(data[k].num_nodes, 2) for k in data.node_types}
    for layers, reached in ((2, False), (3, True)):
        torch.manual_seed(0)
        net = HeteroNet(data, {k: 2 for k in x}, hidden=8, layers=layers)
        x["protein"].requires_grad_(True)
        g, = torch.autograd.grad(net(x, data.edge_index_dict).sum(), x["protein"], allow_unused=True)
        assert (g is not None and bool(g.abs().sum() > 0)) is reached


@pytest.mark.data
@needs_release
def test_draws_as_graphs(graph):
    from torch.utils.data import DataLoader as Plain
    from torch_geometric.loader import DataLoader
    from pku_wbm.graph.pyg import DrawDataset, balance, hyperedges, run_view

    from torch_geometric.data import HeteroData
    full = graph.hetero()
    light = HeteroData()
    for kind in full.node_types:
        light[kind].num_nodes = full[kind].num_nodes
    for key in full.edge_types:
        light[key].edge_index = full[key].edge_index
        if "stoich" in full[key]:
            light[key].stoich = full[key].stoich
    runs = [graph.run(r) for r in graph.runs["run_id"]]
    one = run_view(light, runs[1], draws=[0, 5, 9])
    assert one["reaction"].flux.shape == (12683, 3) and "flux" not in light["reaction"]
    used = torch.zeros(8349, 3).index_add_(0, one["metabolite", "substrate_of", "reaction"].edge_index[0], one["metabolite", "substrate_of", "reaction"].edge_flux)
    used.index_add_(0, one["reaction", "produces", "metabolite"].edge_index[1], one["reaction", "produces", "metabolite"].edge_flux)
    assert float(used.abs().max()) < 1e-5
    data = DrawDataset(light, runs)
    assert len(data) == 1024 and data[0].validate() and data[600].run.item() == 1
    assert data[0]["metabolite", "substrate_of", "reaction"].edge_index is light["metabolite", "substrate_of", "reaction"].edge_index
    batch = next(iter(DataLoader(data, batch_size=3)))
    assert batch.num_graphs == 3 and batch["reaction"].flux.shape == (3 * 12683,)
    many = data.gather([0, 700, 3])
    assert torch.equal(many["flux"][1], data[700]["reaction"].flux) and many["y"].tolist() == [0, 1, 0]
    assert next(iter(Plain(runs[0], batch_size=32, collate_fn=runs[0].collate))).shape == (32, 12683)
    index, weight = hyperedges(graph.num)
    flow = torch.zeros(8349).index_add_(0, index[0], weight * runs[0][7][index[1]])
    assert float(flow.abs().max()) < 1e-5 and balance(graph.num, np.arange(12683), runs[0][7][:, None].numpy())[0].shape == (8353, 1)


@pytest.mark.data
@needs_release
def test_neighbour_sampling(graph):
    pytest.importorskip("pyg_lib")
    from torch_geometric.loader import NeighborLoader
    data = graph.hetero(reverse=True)
    batch = next(iter(NeighborLoader(data, num_neighbors=[8, 8, 8], batch_size=16, input_nodes=("reaction", torch.arange(64)))))
    assert batch["reaction"].batch_size == 16 and batch["protein"].num_nodes > 0


@pytest.mark.data
@needs_release
def test_reading_needs_no_pytorch(folder):
    import subprocess
    import sys
    script = ("import sys; sys.modules['torch'] = None; sys.path.insert(0, sys.argv[1]); from load_bundle import ResultsGraph;"
              "g = ResultsGraph(sys.argv[1]); r = g.run(g.runs.run_id[0]);"
              "assert r[3].shape == (12683,) and g.table('reaction').shape[0] == 12683 and 'lb' in g.inputs('reaction')")
    subprocess.run([sys.executable, "-c", script, str(folder)], check=True)


@pytest.mark.data
@needs_release
def test_croissant_is_valid(folder):
    mlc = pytest.importorskip("mlcroissant")
    data = mlc.Dataset(jsonld=str(folder / "croissant.json"))
    assert {"tables/reaction.parquet", "graph.safetensors"} <= {f.id for f in data.metadata.distribution}
    first = next(iter(data.records("enzyme")))
    assert first["enzyme/id"] in (b"ENZ00001", "ENZ00001")
