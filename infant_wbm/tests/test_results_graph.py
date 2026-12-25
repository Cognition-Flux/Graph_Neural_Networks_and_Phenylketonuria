"""The results graph: Human-GEM without losses, the bundle and its planted errors, and the PyTorch views.

Tests marked `data` need the release under raw_dir(). Those that need PyTorch or RDKit are skipped where they are missing (run them
with poc/.venv/bin/python -m pytest tests/test_results_graph.py)."""

from __future__ import annotations

import copy

import numpy as np
import pandas as pd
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


NAMES = ("phenylalanine tyrosine leucine isoleucine glucose galactose ATP ADP AMP CoA cholesterol cholesterol-ester-13-eicose H2O H+ O2 heme "
         "tRNA-queuine BH4 dihydrobiopterin phenylpyruvate palmitate glycogenin lysosomal-enzyme-N-acetyl-D-glucosaminyl-phospho-D-mannose").split()


@pytest.fixture(scope="module")
def structures():
    pytest.importorskip("rdkit")
    from pku_wbm.graph import compounds as K
    return K.load_structures()


@pytest.fixture(scope="module")
def molecules(structures):
    """Block of the compounds in NAMES."""
    from pku_wbm.graph import compounds as K
    ids = sorted(i for i, r in structures.row.items() if r["name"] in NAMES)
    return K.block(structures, ids, threads=2)


@pytest.fixture(scope="module")
def some_proteins():
    """Block of PAH, TH, HPD and an accession that UniProt has deleted."""
    pytest.importorskip("h5py")
    from pku_wbm.graph import download as D, proteins as P
    ids = ["P00439", "P07101", "P32754", "Q3LFD5"]
    if not all(D.alphafold_file(a).exists() for a in ids[:3]) or not D.uniprot_store().records():
        pytest.skip("the proteins are not downloaded")
    return P.block(ids)


@pytest.fixture(scope="module")
def thermo(core):
    pytest.importorskip("rdkit")
    from pku_wbm.graph import thermo as H
    try:
        H._package_file("equilibrator_cache_data", "mini_compounds.sqlite")
    except RuntimeError as e:
        pytest.skip(str(e))
    return H.energies(core)


@pytest.fixture(scope="module")
def folder(core, molecules, some_proteins, thermo, tmp_path_factory):
    pytest.importorskip("torch_geometric")
    if not _example_runs():
        pytest.skip("the instance proto is not on this machine")
    from pku_wbm import campaign_io as io
    from pku_wbm.graph import bundle as B, compounds as K, describe as W, proteins as P, runs as R, thermo as H

    layer = R.build_layer(core, "proto", limit=512)
    parts = dict(compounds=K.to_part([molecules]), proteins=P.to_part([some_proteins[:3]]), thermo=H.to_part(thermo))
    if load := getattr(W, "load_part", None):
        parts["describe"] = load(io.base_dir() / "v1" / "graph_parts" / "describe")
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
    return B.check(graph, [name])[name][0]


@pytest.mark.data
@needs_release
def test_every_check_passes(graph):
    from pku_wbm.graph import bundle as B
    report = B.check(graph)
    assert {k: v for k, v in report.items() if v[0] is not True} == {}
    assert len(graph.runs) == 2 and graph.num["num_nodes/reaction"][0] == 12683
    count = np.bincount(graph.num["node/reaction/status_run"][:, 0], minlength=8)
    assert count[0] + count[6] == 8914 and count[6] > 2000 and (count[1:6] == [8, 76, 1569, 421, 1695]).all() and count[7] == 0


@pytest.mark.data
@needs_release
@pytest.mark.parametrize("version", ["v1", "v2"])
def test_every_case_of_an_instance(core, monkeypatch, version):
    """One pretended run per case: the state of the bounds agrees with what the instance declares, and no change lacks a reason."""
    from pku_wbm import campaign_io as io
    from pku_wbm.graph import card, runs as R
    if not (io.instance_dir(version) / "INSTANCE.json").exists():
        pytest.skip(f"the instance {version} is not on this machine")
    cases = io.load_cases(version)["case"].tolist()
    pretended = [(f"{c}_s1", io.run_dir(version, c), dict(params=dict(case=c, seed=1))) for c in cases]
    monkeypatch.setattr(R, "finished", lambda version, only=None: pretended)
    layer = R.build_layer(core, version)
    status, changes = R.explain_bounds(core, layer, R.tissue_expression()["liver"])
    assert not changes["reason"].isna().any()
    for k, run in enumerate(layer.runs):
        count = np.bincount(status[:, k], minlength=8)
        assert (count[4], count[5]) == (run.case.info["closed_by_genes"], run.case.info["blocked"]), run.run_id
        assert (count[R.OUTSIDE] > 0) == (run.person == "hepg2")
    side = {r.case.name: r.split for r in layer.runs}
    assert [side[c] for c in ("avg_pku", "p00_pku", "p14_pku", "p19_healthy", "hepg2_pku")] == ["train", "train", "val", "test", "none"]
    # every case is in the graph or in the list of those left out, with its reason; Human-GEM 2.1.1 has other metabolites
    out = layer.excluded.set_index("run_id")["reason"]
    assert set(out.index) == {f"{c}_s1" for c in cases if c.startswith(("loo_", "gem211"))} and len(out) + len(layer.runs) == len(cases)
    assert "MAR09048" in out["loo_MAR09048_s1"] and "Human-GEM 2.2.0" in out["gem211_healthy_s1"]
    assert {r.variant for r in layer.runs} | {"loo", "gem211"} <= set(card.VARIANTS) and {r.condition for r in layer.runs} <= set(card.CONDITIONS)
    rows = layer.primary.rows
    assert [layer.reaction_ids[i] for i in layer.total["reaction"]] == rows.loc[rows["kind"] == "total", "id"].tolist()


def test_the_setting_is_that_of_the_instance(tmp_path, monkeypatch):
    """A later row of the table of bounds replaces the earlier one from its version on, and not before."""
    from pku_wbm.graph import runs as R
    (tmp_path / "liver_fasting_bounds.csv").write_text("reaction,condition,min,max,source,since\nA,all,0,0,old,v0\nA,all,0,1,new,v2\nB,pku,0,1,b,v1\n")
    monkeypatch.setattr(R, "CONFIG_DIR", tmp_path)
    read = lambda version: R._setting_table(version)[["reaction", "source", "closes"]].values.tolist()
    assert read("v0") == [["A", "old", True]] and read("v1") == [["A", "old", True], ["B", "b", False]]
    assert read("v2") == [["A", "new", False], ["B", "b", False]] and read("proto") == read("v0")


@pytest.fixture(scope="module")
def three_runs(core, tmp_path_factory):
    """A small part of v2: the average person healthy and with PKU, and the HepG2 cell."""
    pytest.importorskip("torch_geometric")
    from pku_wbm.graph import bundle as B, runs as R
    names = ["avg_healthy_s1", "avg_pku_s1", "hepg2_pku_s1"]
    if [n for n, *_ in R.finished("v2", names)] != names:
        pytest.skip("the runs of v2 are not on this machine")
    layer = R.build_layer(core, "v2", names, limit=128)
    return B.write(B.assemble(core, layer, {}, R.tissue_expression(), {}), layer, tmp_path_factory.mktemp("three"), source=False)


@pytest.mark.data
@needs_release
def test_the_liver_and_the_cell_line_together(three_runs):
    from pku_wbm.graph import bundle as B, runs as R
    g = B.ResultsGraph(three_runs)
    assert {k: v for k, v in B.check(g).items() if v[0] is False} == {}
    each, liver = g.num["node/reaction/is_input_run"], g.num["node/reaction/is_input"]
    assert (liver == each[:, :2].any(1)).all() and (each[:, 2] & ~liver).any()         # what only HepG2 measured is not an input
    state = g.num["node/reaction/status_run"]
    assert [(state[:, j] == R.HELD).sum() for j in range(3)] == [2749, 2749, 2707] and (state[:, 2] == R.OUTSIDE).sum() == 8
    text = (three_runs / "README.md").read_text(encoding="utf-8")
    assert "- `hepg2`: the HepG2 cell line" in text and "| MAR10439 | Exchange of phenylacetate |" in text and "phenylacetylglutamine output" in text
    assert "0.000578 to 0 | none |" in text.replace("-", "") and "-0.000593 | healthy |" in text      # phenylalanine has a range in PKU


@pytest.mark.data
@needs_release
def test_the_code_of_the_readme_runs(three_runs):
    """As an outsider: only the folder, its reader and the lines of the README."""
    import os
    import re
    import subprocess
    import sys
    code = "\n".join(re.findall(r"```python\n(.*?)```", (three_runs / "README.md").read_text(encoding="utf-8"), re.S))
    end = "\nassert x.shape[0] == len(g.ids('reaction')) and bool(x.isfinite().all()) and one['reaction'].lb_run.dim() == 1"
    subprocess.run([sys.executable, "-B", "-c", code + end], cwd=three_runs, check=True, env={k: v for k, v in os.environ.items() if k != "PYTHONPATH"})
    modes = {p.stat().st_mode for p in three_runs.rglob("*") if p.is_file()}
    assert len(modes) == 1 and modes.pop() & 0o400


@pytest.mark.data
@needs_release
def test_the_bounds_of_a_run_are_its_condition(three_runs):
    from pku_wbm.graph.pyg import CONDITION, DrawDataset, ResultsGraph, bound_scale, features, run_view
    g = ResultsGraph(three_runs)
    shared, own = g.inputs("reaction"), g.inputs("reaction", run="avg_pku_s1")
    assert set(own) - set(shared) == set(CONDITION) and g.inputs("gene", run="avg_pku_s1") == g.inputs("gene")
    with pytest.raises(KeyError):
        g.inputs("reaction", run="nobody_s1")
    data, runs = g.hetero(), [g.run(r) for r in g.runs["run_id"]]
    with pytest.raises(ValueError, match="one column per run"):
        features(data, "reaction", list(CONDITION))
    pah = g.ids("reaction").index("MAR08539")
    for j, run in enumerate(runs):
        one = run_view(data, run, draws=[0])["reaction"]
        assert np.allclose(one.ub_run.numpy(), np.nan_to_num(g.num["node/reaction/ub_run"][:, j])) and data["reaction"].ub_run.dim() == 2
        assert torch.equal(one.lb_run_mask, data["reaction"].lb_run_mask[:, j])
    x = [features(run_view(data, r, draws=[0]), "reaction", list(CONDITION)) for r in runs]
    assert x[0].shape[1] == 4 and float((x[0] - x[1])[pah].abs().max()) > 0.1 and float(x[0].abs().max()) < 6
    assert float(bound_scale(torch.tensor([-1000.0, 0.0, 1000.0])).sum()) == 0
    many = DrawDataset(data, runs)
    assert many.bounds.shape == (3, data["reaction"].num_nodes, 2) and torch.equal(many[130]["reaction"].ub_run, many.bounds[1, :, 1])


RUNS, RULES, EDGES = "S v = 0, bounds, summaries and order of the runs", "gene rules = enzyme and gene edges", "edges in range, none repeated"
MASKS, FORMULAS = "an unknown number is NaN and has a mask", "atoms, mass and carbons follow the formula"
PAH, RELEASE = "PAH: gene, protein, liver and reaction agree", "Human-GEM is rebuilt without differences"
ATOMS = "atoms and charge of every whole structure = formula and charge of the model"
MOLECULES = "every structure is the molecule of its compound, stereochemistry included"
RESIDUES, ENERGIES = "residues of the model = sequence of the protein", "reaction energies = sum of the energies of the compounds"
BOUNDS, SCHEMA = "the changes of the bounds lead from the release to every case", "the schema covers every attribute, and nothing from the fluxes is an input"


def exchange(g, kind, what, a, b):
    """Exchange the lists of two nodes (rows a and b): atoms, bonds or residues, with their pointers."""
    s, group = g.structures, f"ragged/{kind}/{what}_"
    ptr = s[group + "ptr"]
    order = list(range(len(ptr) - 1))
    order[a], order[b] = b, a
    take = np.concatenate([np.arange(ptr[i], ptr[i + 1]) for i in order])
    for name in s:
        if name.startswith(group) and name != group + "ptr":
            s[name] = s[name][take]
    s[group + "ptr"] = np.r_[0, np.cumsum(np.diff(ptr)[order])]


def swap_molecules(g, a, b):
    names = g.table("compound")["name"].tolist()
    for what in ("atom", "bond"):
        exchange(g, "compound", what, names.index(a), names.index(b))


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


def call_it_open(g):
    state = g.num["node/reaction/status_run"]
    state[np.flatnonzero(state[:, 1] == 6)[0], 1] = 0


def leak(g):
    next(a for a in g.schema if a["name"] == "node/reaction/flux_mean")["role"] = "input"


PLANTED = {
    "coefficients without sign": (unsigned, RUNS), "files of two runs exchanged": (swap_runs, RUNS),
    "summaries of two runs exchanged": (swap_summaries, RUNS), "edge repeated": (repeat_edge, EDGES),
    "subunit replaced": (replace_subunit, RULES), "expression moved one row": (shift_expression, PAH),
    "unknown carbons as zero": (gap_as_zero, FORMULAS), "gap without mask": (gap_without_mask, MASKS),
    "identifiers moved one row": (move_names, RELEASE), "bound changed": (widen_bound, BOUNDS),
    "role of a flux changed": (leak, SCHEMA), "a flux held at zero called usable": (call_it_open, RUNS), "residues moved by one": (shift_residues, RESIDUES),
    "energies of ATP and ADP exchanged": (swap_energies, ENERGIES),
    "atoms of phenylalanine and tyrosine exchanged": (lambda g: swap_molecules(g, "phenylalanine", "tyrosine"), ATOMS),
    "two isomers exchanged": (lambda g: swap_molecules(g, "leucine", "isoleucine"), MOLECULES),
    "two stereoisomers exchanged": (lambda g: swap_molecules(g, "glucose", "galactose"), MOLECULES)}


@pytest.mark.data
@needs_release
@pytest.mark.parametrize("error", PLANTED)
def test_planted_errors_are_found(graph, error):
    spoil, name = PLANTED[error]
    assert verdict(graph, name) is True
    spoil(graph)
    assert verdict(graph, name) is False


@pytest.mark.parametrize("smiles, other", [
    ("*/C=C\\OC[C@@H](O)CO", "*/C=C/OC[C@@H](O)CO"),          # beside an R group RDKit names the double bond by its hydrogen
    ("*/C=C\\OC[C@@H](O)CO", "*/C=C\\OC[C@H](O)CO"),
    ("CN(C)C(=N)NC(=N)N", "CN(C)C(=N)NC(N)N"),                # and keeps the hydrogen of an imine
    ("C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O")])
def test_a_molecule_is_recognised_from_its_coordinates(smiles, other):
    Chem = pytest.importorskip("rdkit.Chem")
    from pku_wbm.graph import compounds as K
    from pku_wbm.graph.compare import same_molecule
    arrays = K.describe_molecule(Chem.MolFromSmiles(smiles).ToBinary())[0]
    built = K.rebuild(*(arrays[k] for k in ("atom_feat", "atom_pos", "bond_ends", "bond_feat")))
    assert same_molecule(built, Chem.MolFromSmiles(smiles)) and not same_molecule(built, Chem.MolFromSmiles(other))


@pytest.mark.data
@needs_release
def test_large_fluxes_are_judged_by_their_turnover(graph):
    """Rounding to single precision passes at any size of the fluxes; one flux wrong by 0.01 % does not."""
    from pku_wbm.graph import bundle as B
    run = graph.run(graph.runs["run_id"][0])
    rows, flux = np.asarray(run.rows), np.asarray(run.flux)
    assert B._largest_balance(graph, rows, flux)[1] == 0
    large = flux * np.float32(32)                                         # a power of two adds no rounding of its own
    largest, share = B._largest_balance(graph, rows, large)
    assert largest > B.BALANCE and 0 < share <= 2.0 ** -24 * 1.01 < B.ROUNDING
    large[:, np.argmax(abs(large).max(0))] *= np.float32(1.0001)
    assert B._largest_balance(graph, rows, large)[1] > B.ROUNDING


@pytest.mark.data
@needs_release
def test_a_run_under_a_cap(core, tmp_path, monkeypatch):
    """Such a run keeps its loops and has no uniform draws beside them; the notes of the checks name it when it needs the second limit."""
    if not _example_runs():
        pytest.skip("the instance proto is not on this machine")
    from pku_wbm import campaign_io as io
    from pku_wbm.graph import bundle as B, runs as R
    name, source, done = R.finished("proto")[0]
    raw = io.read_run(source)
    draws, none = 256, np.zeros(0, raw["rxn_uniform"].dtype)
    (tmp_path / "run").mkdir()
    io.write_run(tmp_path / "run", raw["v"][:draws], raw["rxn"], np.zeros((draws, 0), np.float32), none,
                 pd.read_parquet(source / "summary.parquet"), {})
    capped = dict(done, params=dict(done["params"], total_flux_cap=250.0))
    monkeypatch.setattr(R, "finished", lambda version, only=None: [(name, source, done), ("budget_s1", tmp_path / "run", capped)])
    layer = R.build_layer(core, "proto", limit=draws)
    built = B.assemble(core, layer, {}, R.tissue_expression(), {})
    graph = B.ResultsGraph(B.write(built, layer, tmp_path / "graph", source=False))
    assert graph.run("budget_s1").uniform.shape == (draws, 0) and graph.runs["total_flux_cap"].isna().tolist() == [True, False]
    assert "keeps its loops" in (tmp_path / "graph" / "README.md").read_text(encoding="utf-8")
    uniform = "the uniform draws also balance"
    report = B.check(graph, [RUNS, uniform, SCHEMA])
    assert all(ok is True for ok, _ in report.values()) and "budget_s1" not in report[RUNS][1], report
    monkeypatch.setattr(B, "BALANCE", 1e-8)
    ok, note = B.check(graph, [RUNS])[RUNS]
    assert ok is True and "budget_s1 (" in note and "of the turnover" in note
    graph.runs["total_flux_cap"] = np.nan                                 # a run that lost its uniform draws is not a run under a cap
    assert verdict(graph, uniform) is False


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
    for _ in range(40):
        loss = torch.nn.functional.mse_loss(net(x, data.edge_index_dict, weight), y)
        best.zero_grad()
        loss.backward()
        assert all(bool(p.grad.isfinite().all()) for p in net.parameters() if p.grad is not None)
        best.step()
        losses.append(float(loss.detach()))
    assert losses[-1] < 0.92 * float(y.var())      # clearly better than answering the mean of all the reactions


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


@pytest.mark.data
@needs_release
def test_networks_on_structures(graph):
    """SchNet on compounds, unchanged by a rotation, and a graph network on the residues of PAH."""
    from torch_geometric.data import Batch
    from torch_geometric.nn import GCNConv, SchNet
    from pku_wbm.graph.pyg import compound_graph, protein_graph, radius_edges
    torch.manual_seed(0)
    s, table = graph.structures, graph.table("compound")
    rows = np.flatnonzero(np.nan_to_num(graph.num["node/compound/geometry"]) > 0)
    batch = Batch.from_data_list([compound_graph(s, int(i)) for i in rows])
    assert batch.num_graphs == len(rows) >= 15 and batch.validate()
    net = SchNet(hidden_channels=16, num_filters=16, num_interactions=2, num_gaussians=20, cutoff=6.0, interaction_graph=radius_edges)
    turn = torch.linalg.qr(torch.randn(3, 3))[0]
    y = net(batch.z, batch.pos, batch.batch)
    assert bool(y.isfinite().all()) and torch.allclose(y, net(batch.z, batch.pos @ turn + 5, batch.batch), atol=1e-3)
    best, target, losses = torch.optim.Adam(net.parameters(), 1e-2), torch.randn(len(rows), 1), []
    for _ in range(15):
        loss = torch.nn.functional.mse_loss(net(batch.z, batch.pos, batch.batch), target)
        best.zero_grad()
        loss.backward()
        best.step()
        losses.append(float(loss.detach()))
    assert losses[-1] < losses[0]
    with pytest.raises(KeyError):
        compound_graph(s, int(np.flatnonzero(table["smiles"].isna())[0]))
    pah = protein_graph(s, graph.ids("protein").index("P00439"))
    assert pah.num_nodes == 452 and pah.is_undirected() and pah.validate() and abs(float(pah.plddt.mean()) - 88.68) < 0.01
    assert GCNConv(3, 4)(pah.pos, pah.edge_index).isfinite().all()


# ---------------------------------------------------------------- compounds

def test_protonation():
    pytest.importorskip("rdkit")
    from rdkit import Chem
    from pku_wbm.graph.compounds import fit
    same = lambda mol, smiles: Chem.MolToSmiles(mol) == Chem.CanonSmiles(smiles)
    mol, kind, how = fit("N[C@@H](Cc1ccccc1)C(=O)O", "C9H11NO2", 0)
    assert kind == "identical" and how == "zwitterion x1" and same(mol, "[NH3+][C@@H](Cc1ccccc1)C(=O)[O-]")
    mol, kind, how = fit("CC(=O)C(=O)O", "C3H3O3", -1)
    assert kind == "protons" and how == "-1 H+" and same(mol, "CC(=O)C(=O)[O-]")
    assert fit("OP(=O)(O)O", "HO4P", -2)[1] == "protons" and fit("CCO", "C2H6O2", 0)[1] == "different"
    assert fit("*C(=O)O", "C2H3OR", 0)[1] == "generic" and fit("", "H2O", 0)[1] == "missing" and same(fit("[1H+]", "H", 1)[0], "[H+]")


@pytest.mark.data
@needs_release
def test_structures(structures, molecules):
    table, tensors = molecules
    row = table.set_index(table["id"].map(lambda i: structures.row[i]["name"]))
    assert row.loc["cholesterol-ester-13-eicose", "structure_action"] == "acyl + cholesterol"
    assert row.loc["heme", "geometry"] == 4 and row.loc["H+", "geometry"] == 1 and row.loc["ATP", "geometry"] == 2
    generic = row.loc["tRNA-queuine"]
    atom = tensors["atom_feat"][slice(*tensors["atom_ptr"][table["id"].tolist().index(generic["id"]):][:2])]
    assert generic["structure_class"] == "generic" and (atom[atom[:, 6] == 1][:, 0] == 0).all() and atom[:, 6].any()
    assert np.isnan(generic["mw_structure"]) and generic["inchikey"] is None
    assert row.loc["phenylalanine", "inchikey"].startswith("COLNVLDHVKWLRT-QMMMGPOBSA")     # L-phenylalanine
    assert row["stereo_kept"].dropna().all()


@pytest.mark.data
@needs_release
def test_a_block_does_not_depend_on_the_processes(structures, molecules):
    from pku_wbm.graph import compounds as K
    ids = molecules[0]["id"].tolist()[:8]
    a, b = K.block(structures, ids, threads=1), K.block(structures, ids, threads=2)
    assert a[0].equals(b[0]) and all(a[1][k].tobytes() == b[1][k].tobytes() for k in a[1])


# ---------------------------------------------------------------- proteins and energies

@pytest.mark.data
@needs_release
def test_proteins(some_proteins):
    table, notes, tensors, checks = some_proteins
    pah = table.set_index("id").loc["P00439"]
    assert pah["length"] == 452 and pah["ec"] == "1.14.16.1" and pah["reviewed"] and "DI-02159" in pah["disease"]
    assert notes[(notes["protein"] == "P00439") & (notes["type"] == "DISEASE")]["text"].str.contains("phenylketonuria").any()
    assert checks["not_served"] == ["Q3LFD5"] and checks["models"] == 3 and checks["broken_backbone"] == 0
    assert np.isfinite(tensors["emb_prott5"][:3]).all() and np.isnan(tensors["emb_prott5"][3]).all()
    glycine = tensors["residue_aa"] == 7
    assert (np.isnan(tensors["residue_xyz"][:, 4]).any(1) == glycine).all()


@pytest.mark.data
@needs_release
def test_energies(core, thermo):
    r, c = thermo["reaction"].set_index("id"), thermo["compound"].set_index("id")
    assert c["dGf0"].notna().sum() == 1574 and r["dG0_prime"].notna().sum() == 6975
    assert (r["dG0_prime"].notna() == r["dG_skip_reason"].isna()).all()
    assert r.loc["MAR08539", "dG_skip_reason"] == "outside group contribution"    # PAH stays unknown: no measurement fixes its pterins
    assert (r["dG_min"].dropna() <= r["dG_max"].dropna()).all()
    names = core.nodes["reaction"].set_index("id")["equation"]
    hydrolysis = names.index[names.eq("ATP[c] + H2O[c] => ADP[c] + H+[c] + Pi[c]")]
    assert len(hydrolysis) and abs(r.loc[hydrolysis[0], "dG0_prime"] + 30) < 6      # kJ/mol, textbook value near -30
