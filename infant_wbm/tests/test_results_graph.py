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
