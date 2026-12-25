"""Human-GEM as tables and edges, without losing anything of the release.

`build_core(sources)` turns 15 files of the release into node tables, edges and lists of variable length. `lossless(core, sources)`
writes the files again from those tables and counts the differences; any difference must stop the build.

Things a simple loader gets wrong, and this one does not:

- the annotation tables are in another order than the model: everything is joined by identifier;
- YAML 1.1 reads the name and formula of nitric oxide, NO, as False: `GemLoader` keeps such words as text;
- 4.6 % of the stoichiometric coefficients are not exact in float32: they stay in float64;
- 453 of the published reaction energies have an error above 1,000 kJ/mol: `dGm_usable` marks them.
"""

from __future__ import annotations

import ast
import collections
import hashlib
import io
import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Sequence, Union

import numpy as np
import pandas as pd
import scipy.sparse as sp
import yaml

from ..paths import raw_dir
from .formula import ELEMENTS, GROUPS, element_matrix, masses

COMMIT = "142eb12c093b8c713967de3b3699e7a6d9196f13"
"""Human-GEM 2.2.0."""

YAML_FILE = "model/Human-GEM.yml"
MODEL_TABLES = {"metabolite": "model/metabolites.tsv", "reaction": "model/reactions.tsv", "gene": "model/genes.tsv"}
ENERGY_FILE = "data/thermodynamics/reactionDeltaG.tsv"
STRUCTURE_QC = "data/testResults/qc_structure_consistency.csv"
ESSENTIAL = "data/testResults/gene-essential.csv"
REACTION_QC = {  # file -> prefix of its columns in the reaction table
    "data/thermodynamics/loopExceptions.tsv": "loop_exception_",
    "data/thermodynamics/reversibilityExceptions.tsv": "reversibility_exception_",
    "data/testResults/macaw_results.tsv": "macaw_",
    "data/testResults/qc_reversibility.csv": "qc_rev_",
    "data/testResults/balance_results.csv": "qc_bal_",
    "data/testResults/qc_split_compartments.csv": "qc_split_"}
DEPRECATED = {"deprecated_reaction": "data/deprecatedIdentifiers/deprecatedReactions.tsv",
              "deprecated_metabolite": "data/deprecatedIdentifiers/deprecatedMetabolites.tsv"}
FILES = (YAML_FILE, *MODEL_TABLES.values(), ENERGY_FILE, *REACTION_QC, STRUCTURE_QC, ESSENTIAL, *DEPRECATED.values())

SUBSTRATE = ("metabolite", "substrate_of", "reaction")
PRODUCT = ("reaction", "produces", "metabolite")
FORM_OF = ("metabolite", "form_of", "compound")
LOCATED = ("metabolite", "located_in", "compartment")
BELONGS = ("reaction", "belongs_to", "subsystem")
CATALYSES = ("enzyme", "catalyses", "reaction")
PART_OF = ("gene", "part_of", "enzyme")
ENCODES = ("gene", "encodes", "protein")

COMPARTMENTS = tuple("cegilmnrx")
"""Order of the compartments in the YAML file; the .mat file uses another one."""

CURRENCY = frozenset(
    "H2O|H+|O2|CO2|HCO3-|Pi|PPi|ATP|ADP|AMP|GTP|GDP|GMP|UTP|UDP|UMP|CTP|CDP|CMP|NAD+|NADH|NADP+|NADPH|FAD|FADH2|CoA|Na+|K+|chloride|"
    "Ca2+|NH3|NH4+|H2O2|PAPS|PAP|SAM|SAH|ubiquinone|ubiquinol|ferricytochrome C|ferrocytochrome C|sulfate".split("|"))
"""Cofactors and small ions that link everything with everything. The list is a judgement."""

USABLE_SD = 1000.0  # kJ/mol; no published error lies between 100 and 1,000


# ---------------------------------------------------------------- reading

def release_dir() -> Path:
    return raw_dir() / "Human-GEM-2.2.0"


def read_sources(root: Path | None = None, files: Iterable[str] = FILES) -> dict[str, bytes]:
    root = root or release_dir()
    return {f: (root / f).read_bytes() for f in files}


class GemLoader(yaml.CSafeLoader):
    """Safe YAML loader that reads NO, null and dates as text."""


GemLoader.yaml_implicit_resolvers = {
    first: [(tag, pattern) for tag, pattern in rules if not tag.endswith((":bool", ":null", ":timestamp"))]
    for first, rules in yaml.CSafeLoader.yaml_implicit_resolvers.items()}


def read_table(data: bytes, path: str = "") -> pd.DataFrame:
    """A table of the release with every cell as text, empty cells as ''. Tab-separated files do not use quotes."""
    comma = path.endswith(".csv")
    return pd.read_csv(io.BytesIO(data), sep="," if comma else "\t", dtype=str, keep_default_na=False, na_filter=False,
                       quoting=0 if comma else 3)


def _null(values: Iterable[Any]) -> pd.Series:
    return pd.Series([x if x else None for x in values], dtype=object)


# ---------------------------------------------------------------- gene rules

Rule = Union[str, tuple]
"""A gene, or ("and" | "or", rule, rule, ...)."""


def parse_rule(text: str) -> Rule:
    tokens, at = re.findall(r"\(|\)|[^\s()]+", text), 0

    def atom() -> Rule:
        nonlocal at
        token, at = tokens[at], at + 1
        if token == "(":
            inner = level("or")
            if tokens[at] != ")":
                raise ValueError(f"unbalanced rule: {text}")
            at += 1
            return inner
        return token

    def level(operator: str) -> Rule:
        nonlocal at
        below = atom if operator == "and" else lambda: level("and")
        parts = [below()]
        while at < len(tokens) and tokens[at] == operator:
            at += 1
            parts.append(below())
        return parts[0] if len(parts) == 1 else (operator, *parts)

    rule = level("or")
    if at != len(tokens):
        raise ValueError(f"cannot read the whole rule: {text}")
    return rule


def render_rule(rule: Rule, top: bool = True) -> str:
    if isinstance(rule, str):
        return rule
    text = f" {rule[0]} ".join(render_rule(part, False) for part in rule[1:])
    return text if top else f"({text})"


def gene_sets(rule: Rule) -> list[frozenset[str]]:
    """The sets of genes that act together (disjunctive normal form), in order of appearance, without repeats."""
    if isinstance(rule, str):
        return [frozenset([rule])]
    parts = [gene_sets(part) for part in rule[1:]]
    if rule[0] == "or":
        return list(dict.fromkeys(s for part in parts for s in part))
    joined = parts[0]
    for part in parts[1:]:
        joined = list(dict.fromkeys(a | b for a in joined for b in part))
    return joined


KIND = ("gene", "and", "or")


def rule_rows(rule: Rule, gene_row: dict[str, int], parent: int = -1, rows: list | None = None) -> list[tuple[int, int, int]]:
    """The tree as rows (kind, gene or -1, parent row or -1) in reading order; `kind` indexes KIND."""
    rows = [] if rows is None else rows
    here, leaf = len(rows), isinstance(rule, str)
    rows.append((0 if leaf else KIND.index(rule[0]), gene_row[rule] if leaf else -1, parent))
    if not leaf:
        for part in rule[1:]:
            rule_rows(part, gene_row, here, rows)
    return rows


def rule_from_rows(rows: Sequence[Sequence[int]], genes: Sequence[str]) -> Rule:
    children = collections.defaultdict(list)
    for i, row in enumerate(rows):
        children[row[2]].append(i)

    def build(i: int) -> Rule:
        kind, gene, _ = rows[i]
        return genes[gene] if kind == 0 else (KIND[kind], *map(build, children[i]))

    return build(0)


def minimal_sets(sets: Iterable[frozenset[str]]) -> set[frozenset[str]]:
    sets = set(sets)
    return {a for a in sets if not any(b < a for b in sets)}


def expand_with_python(rule: str) -> set[frozenset[str]]:
    """Gene sets of a rule read by the parser of Python: independent of `parse_rule` and `gene_sets`."""
    def walk(node: ast.AST) -> set[frozenset[str]]:
        if isinstance(node, ast.Name):
            return {frozenset([node.id])}
        parts = [walk(v) for v in node.values]
        if isinstance(node.op, ast.Or):
            return set().union(*parts)
        joined = parts[0]
        for part in parts[1:]:
            joined = {a | b for a in joined for b in part}
        return joined

    return walk(ast.parse(rule, mode="eval").body)


# ---------------------------------------------------------------- the graph

@dataclass
class Ragged:
    """Lists of variable length: the items of row i are value[ptr[i]:ptr[i + 1]]."""

    ptr: np.ndarray
    value: np.ndarray

    @classmethod
    def of(cls, lists: Sequence[Sequence[Any]], dtype: Any) -> "Ragged":
        return cls(np.r_[0, np.cumsum([len(x) for x in lists])].astype(np.int64),
                   np.array([y for x in lists for y in x], dtype=dtype))

    def __getitem__(self, i: int) -> np.ndarray:
        return self.value[self.ptr[i]:self.ptr[i + 1]]

    def __len__(self) -> int:
        return len(self.ptr) - 1


@dataclass
class Core:
    """nodes: one table per node type, row i is node i. edges: `edge_index` (2 x edges) and attributes; `stoich` is the signed entry
    of the stoichiometric matrix, so that S v = 0 can be read from the edges alone."""

    nodes: dict[str, pd.DataFrame]
    edges: dict[tuple[str, str, str], dict[str, np.ndarray]]
    elements: dict[str, np.ndarray]                    # metabolite, compound: atoms; reaction: products minus substrates
    reaction_compartments: np.ndarray                  # reactions x COMPARTMENTS, bool
    gpr_tree: Ragged                                   # one tree per distinct rule: kind, gene, parent
    reaction_ec: Ragged
    reaction_reference: Ragged
    reaction_pmid: Ragged
    tables: dict[str, pd.DataFrame] = field(default_factory=dict)
    meta: dict[str, Any] = field(default_factory=dict)

    def matrix(self) -> sp.csc_matrix:
        """The stoichiometric matrix, from the edges alone."""
        a, b = self.edges[SUBSTRATE], self.edges[PRODUCT]
        rows = np.r_[a["edge_index"][0], b["edge_index"][1]]
        columns = np.r_[a["edge_index"][1], b["edge_index"][0]]
        return sp.csc_matrix((np.r_[a["stoich"], b["stoich"]], (rows, columns)),
                             (len(self.nodes["metabolite"]), len(self.nodes["reaction"])))


def _edge(a: Iterable[int], b: Iterable[int], **attributes: np.ndarray) -> dict[str, np.ndarray]:
    return dict(edge_index=np.stack([np.asarray(a, np.int64), np.asarray(b, np.int64)]), **attributes)


def _annotate(nodes: pd.DataFrame, table: pd.DataFrame, key: str) -> pd.DataFrame:
    """Add every column of an annotation table, joined by identifier, and the row it had there."""
    if not table[key].is_unique or set(table[key]) != set(nodes["id"]):
        raise ValueError(f"{key}: the annotation table and the model do not name the same things")
    row = pd.Series(range(len(table)), table[key]).loc[nodes["id"]].to_numpy()
    table = table.iloc[row].reset_index(drop=True)
    extra = {c: _null(table[c]) for c in table.columns.drop(key)}
    return pd.concat([nodes, pd.DataFrame(extra), pd.DataFrame({"annotation_row": row})], axis=1)


def _partial(data: bytes, path: str, ids: Sequence[str], prefix: str = "") -> pd.DataFrame:
    """A table that covers only some nodes, in the order of `ids`; None where the table says nothing."""
    table = read_table(data, path)
    key = table.columns[0]
    if not table[key].is_unique or not set(table[key]) <= set(ids):
        raise ValueError(f"{path}: repeated or unknown identifiers")
    table = table.set_index(key).reindex(ids).reset_index(drop=True).add_prefix(prefix).astype(object)
    return table.where(table.notna(), None)


def build_core(sources: dict[str, bytes]) -> Core:
    release = dict(yaml.load(sources[YAML_FILE], Loader=GemLoader))
    mets, rxns, genes = ([dict(x) for x in release[k]] for k in ("metabolites", "reactions", "genes"))
    met_ids, rxn_ids, gene_ids = ([x["id"] for x in part] for part in (mets, rxns, genes))
    nodes: dict[str, pd.DataFrame] = {}
    edges: dict[tuple[str, str, str], dict[str, np.ndarray]] = {}

    metabolite, compound, met_to_cpd, atoms = _molecules(mets, sources)
    m, n = len(met_ids), len(rxn_ids)
    met_comp = np.array([COMPARTMENTS.index(c) for c in metabolite["compartment"]])

    # stoichiometry; `position` is the place in the source equation
    row_of = {x: i for i, x in enumerate(met_ids)}
    entries = [(row_of[k], j, float(v), q) for j, x in enumerate(rxns) for q, (k, v) in enumerate(x["metabolites"])]
    I, J, V, Q = map(np.array, zip(*entries))
    left, Q = V < 0, Q.astype(np.int16)
    edges[SUBSTRATE] = _edge(I[left], J[left], stoich=V[left], position=Q[left])
    edges[PRODUCT] = _edge(J[~left], I[~left], stoich=V[~left], position=Q[~left])
    S = sp.csc_matrix((V, (I, J)), (m, n))

    ec = [dict(x.get("annotation") or []).get("ec-code", []) for x in rxns]
    references = [x.get("references") for x in rxns]
    reaction = pd.DataFrame(dict(
        id=rxn_ids, name=[x["name"] for x in rxns], lb=np.array([x["lower_bound"] for x in rxns], float),
        ub=np.array([x["upper_bound"] for x in rxns], float),
        objective=np.array([x.get("objective_coefficient", 0) for x in rxns], float),
        subsystem=[x["subsystem"][0] for x in rxns], gpr=_null(x.get("gene_reaction_rule") for x in rxns),
        ec=_null(";".join(x) for x in ec), references=pd.Series(references, dtype=object),
        notes=_null(x.get("notes") for x in rxns), rxnFrom=[x["rxnFrom"] for x in rxns],
        confidence_score=np.array([x["confidence_score"] for x in rxns], np.float32)))
    if any(len(x["subsystem"]) != 1 for x in rxns):
        raise ValueError("a reaction has more than one subsystem")
    reaction = _annotate(reaction, read_table(sources[MODEL_TABLES["reaction"]]), "rxns")
    reaction["spontaneous"] = reaction["spontaneous"].eq("1")
    reaction["reversible"] = (reaction["lb"] < 0) & (reaction["ub"] > 0)

    touched, facts, residual = _reaction_facts(reaction, metabolite, compound, met_to_cpd, met_comp, atoms["metabolite"], S, I, J, V)
    reaction = pd.concat([reaction, facts], axis=1)

    energy = _partial(sources[ENERGY_FILE], ENERGY_FILE, rxn_ids)
    reaction["dGm"] = energy["dGm_kJ_per_mol"].astype(float)
    reaction["dGm_sd"] = energy["sd_kJ_per_mol"].astype(float)
    reaction["dGm_usable"] = reaction["dGm_sd"] < USABLE_SD
    for name, column in (("dG_compartments", "compartments"), ("dG_type", "type"), ("dG_hash", "stoichiometry_hash")):
        reaction[name] = energy[column]

    # genes; enzymes are the sets of genes that act together; proteins are the UniProt accessions of the genes
    gene = _annotate(pd.DataFrame(dict(id=gene_ids, name=[x["name"] for x in genes])),
                     read_table(sources[MODEL_TABLES["gene"]]), "genes")
    gene = pd.concat([gene, _partial(sources[ESSENTIAL], ESSENTIAL, gene_ids, "essential_")], axis=1)
    gene_row = {g: i for i, g in enumerate(gene_ids)}
    rules = list(dict.fromkeys(r for r in reaction["gpr"] if r))
    rule_row = {r: i for i, r in enumerate(rules)}
    trees = [parse_rule(r) for r in rules]
    sets = [[tuple(sorted(gene_row[g] for g in s)) for s in gene_sets(t)] for t in trees]
    rows = [rule_rows(t, gene_row) for t in trees]
    gpr_tree = Ragged(np.r_[0, np.cumsum([len(r) for r in rows])].astype(np.int64),
                      np.array([row for r in rows for row in r], np.int32))
    reaction["gpr_id"] = np.array([rule_row.get(r, -1) for r in reaction["gpr"]], np.int32)
    enzyme_row: dict[tuple[int, ...], int] = {}
    catalyses = np.array([(enzyme_row.setdefault(s, len(enzyme_row)), j)
                          for j, r in enumerate(reaction["gpr_id"]) if r >= 0 for s in sets[r]])
    part_of = np.array([(g, e) for s, e in enzyme_row.items() for g in s])
    edges[CATALYSES], edges[PART_OF] = _edge(*catalyses.T), _edge(*part_of.T)
    reaction["n_isozymes"] = np.bincount(catalyses[:, 1], minlength=n)
    enzyme = pd.DataFrame(dict(
        id=[f"ENZ{i + 1:05d}" for i in range(len(enzyme_row))], genes=[";".join(gene_ids[g] for g in s) for s in enzyme_row],
        n_subunits=[len(s) for s in enzyme_row], n_reactions=np.bincount(catalyses[:, 0])))
    protein_row: dict[str, int] = {}
    encodes = np.array([(i, protein_row.setdefault(p, len(protein_row)))
                        for i, listed in enumerate(gene["geneUniProtID"]) for p in (listed or "").split(";") if p])
    edges[ENCODES] = _edge(*encodes.T)
    protein = pd.DataFrame(dict(id=list(protein_row), n_genes=np.bincount(encodes[:, 1])))

    reaction = pd.concat([reaction, *(_partial(sources[p], p, rxn_ids, prefix) for p, prefix in REACTION_QC.items())], axis=1)
    names = dict(release["compartments"])
    subsystem_row = {s: i for i, s in enumerate(dict.fromkeys(reaction["subsystem"]))}
    edges[BELONGS] = _edge(range(n), reaction["subsystem"].map(subsystem_row))
    edges[FORM_OF] = _edge(range(m), met_to_cpd)
    edges[LOCATED] = _edge(range(m), met_comp)
    nodes.update(metabolite=metabolite, compound=compound, reaction=reaction, gene=gene, protein=protein, enzyme=enzyme,
                 compartment=pd.DataFrame(dict(id=COMPARTMENTS, name=[names[c] for c in COMPARTMENTS])),
                 subsystem=pd.DataFrame(dict(id=list(subsystem_row))))
    if set(names) != set(COMPARTMENTS):
        raise ValueError("the release has other compartments")
    references = [[r.strip() for r in (x or "").split(";") if r.strip()] for x in references]
    return Core(
        nodes=nodes, edges=edges, elements=dict(atoms, reaction=residual), reaction_compartments=touched, gpr_tree=gpr_tree,
        reaction_ec=Ragged.of(ec, object), reaction_reference=Ragged.of(references, object),
        reaction_pmid=Ragged.of([[int(p) for r in x for p in re.findall(r"PMID:\s*(\d+)", r)] for x in references], np.int64),
        tables={name: read_table(sources[p]) for name, p in DEPRECATED.items()},
        meta=dict(yaml=dict(release["metaData"]), commit=COMMIT,
                  sha256={p: hashlib.sha256(b).hexdigest() for p, b in sources.items()}))


def _molecules(mets: list[dict], sources: dict[str, bytes]) -> tuple[pd.DataFrame, pd.DataFrame, np.ndarray, dict[str, np.ndarray]]:
    """Metabolites (one per compartment) and compounds (without compartment), and the atoms of both."""
    metabolite = pd.DataFrame(dict(
        id=[x["id"] for x in mets], name=[x["name"] for x in mets], compartment=[x["compartment"] for x in mets],
        charge=np.array([x["charge"] for x in mets], np.float32), formula=_null(x.get("formula") for x in mets),
        metFrom=_null(x.get("metFrom") for x in mets)))
    metabolite = _annotate(metabolite, read_table(sources[MODEL_TABLES["metabolite"]]), "mets")
    ids = list(dict.fromkeys(metabolite["metsNoComp"]))
    to_compound = metabolite["metsNoComp"].map({c: i for i, c in enumerate(ids)}).to_numpy()
    first = np.unique(to_compound, return_index=True)[1]
    constant = lambda c: metabolite.groupby(to_compound)[c].nunique(dropna=False).to_numpy() == 1
    atoms = element_matrix(metabolite["formula"])

    # a compound takes the columns that are equal in all its compartments; formula and SMILES differ in one compound each
    skip = {"id", "name", "compartment", "charge", "formula", "metFrom", "metsNoComp", "annotation_row"}
    shared = [c for c in metabolite.columns if c not in skip and constant(c).all()]
    compound = metabolite.iloc[first][["name", "charge", "formula", *shared]].reset_index(drop=True)
    compound.insert(0, "id", ids)
    compound["metSmiles"] = metabolite.groupby(to_compound)["metSmiles"].first().to_numpy()
    if not (constant("name").all() and constant("charge").all()):
        raise ValueError("the name or the charge of a compound changes with the compartment")
    Z, group = atoms[first], len(GROUPS)
    compound["has_formula"] = compound["formula"].notna()
    compound["formula_conflict"], compound["smiles_conflict"] = ~constant("formula"), ~constant("metSmiles")
    compound["is_generic"] = Z[:, -group:].any(1)
    compound["n_carbon"] = Z[:, ELEMENTS.index("C")]
    compound["n_heavy"] = Z[:, :-group].sum(1) - Z[:, ELEMENTS.index("H")]
    compound["mw"] = np.where(compound["has_formula"], masses(Z), np.nan)
    compound["charge_sign"] = np.sign(compound["charge"]).astype(np.int8)
    compound["n_compartments"] = np.bincount(to_compound)
    compound["is_currency"] = compound["name"].isin(CURRENCY)
    metabolite = pd.concat([metabolite, _partial(sources[STRUCTURE_QC], STRUCTURE_QC, metabolite["id"], "qc_structure_")], axis=1)
    return metabolite, compound, to_compound, dict(metabolite=atoms, compound=Z)


def _reaction_facts(reaction, metabolite, compound, met_to_cpd, met_comp, atoms, S, I, J, V):
    """What follows from the stoichiometry: equations, type, compartments, and the mass and charge that do not balance."""
    m, n = S.shape
    left = V < 0
    sides: list[tuple[list, list]] = [([], []) for _ in range(n)]
    for i, j, v in zip(I, J, V):
        sides[j][int(v > 0)].append((i, abs(v)))
    readable = [f"{name}[{c}]" for name, c in zip(metabolite["name"], metabolite["compartment"])]
    amount = lambda v: "" if v == 1 else np.format_float_positional(v, trim="-") + " "
    write = lambda side, label: " + ".join(amount(v) + label[i] for i, v in side)
    arrow = np.where(reaction["lb"] < 0, " <=> ", " => ")
    facts = pd.DataFrame(dict(
        equation=[write(a, readable) + w + write(b, readable) for (a, b), w in zip(sides, arrow)],
        equation_ids=[write(a, metabolite["id"]) + w + write(b, metabolite["id"]) for (a, b), w in zip(sides, arrow)],
        n_substrates=np.bincount(J[left], minlength=n), n_products=np.bincount(J[~left], minlength=n)))
    touched = np.zeros((n, len(COMPARTMENTS)), bool)
    touched[J, met_comp[I]] = True
    facts["n_compartments"] = touched.sum(1)

    to_cpd = sp.csc_matrix((np.ones(m), (met_to_cpd, range(m))), (len(compound), m))
    net = to_cpd @ S
    net.data[abs(net.data) < 1e-9] = 0
    net.eliminate_zeros()
    changes = np.diff(net.indptr) > 0                                     # some compound is made or used
    crosses = np.array([bool({met_to_cpd[i] for i, _ in a} & {met_to_cpd[i] for i, _ in b}) for a, b in sides])
    twice = np.asarray((to_cpd @ abs(S).sign()).max(0).todense()).ravel() > 1
    open_end = ((facts["n_substrates"] == 0) | (facts["n_products"] == 0)).to_numpy()
    objective = reaction["objective"].ne(0).to_numpy()
    pool = (reaction["subsystem"].isin(["Pool reactions", "Artificial reactions"]) | objective
            | reaction["name"].str.contains(r"\bpool\b|biomass", case=False)).to_numpy()
    single = (facts["n_substrates"] + facts["n_products"] == 1).to_numpy()
    facts["type"] = np.select(
        [open_end & touched[:, COMPARTMENTS.index("e")] & single, open_end, crosses & ~changes, pool, crosses],
        ["exchange", "demand_or_sink", "transport", "pool_or_biomass", "transport_coupled"], "chemical")
    facts["sbo"] = np.select([objective, open_end, twice], ["SBO:0000629", "SBO:0000627", "SBO:0000655"], "SBO:0000176")

    residual, charge = S.T @ atoms.astype(float), S.T @ metabolite["charge"].to_numpy(float)
    residual[abs(residual) < 1e-6], charge[abs(charge) < 1e-6] = 0, 0
    unknown = metabolite["formula"].isna().to_numpy()
    facts["mass_known"] = np.bincount(J[unknown[I]], minlength=n) == 0
    facts["mass_balanced"] = facts["mass_known"] & ~residual.any(1)
    facts["mass_residual_da"] = np.where(facts["mass_known"], masses(residual), np.nan)
    facts["charge_residual"] = charge
    metabolite["degree"] = np.bincount(I, minlength=m)
    compound["n_reactions"] = np.diff(sp.csr_matrix(to_cpd @ abs(S)).indptr)
    return touched, facts, residual.astype(np.float32)


# ---------------------------------------------------------------- the way back

def yaml_lines(core: Core) -> list[str]:
    """The lines of the release's YAML file, written from the tables alone (words without quotes)."""
    metabolite, reaction, genes = core.nodes["metabolite"], core.nodes["reaction"], core.nodes["gene"]
    missing = lambda x: x is None or x != x
    met_ids, gene_ids = metabolite["id"].to_numpy(), genes["id"].tolist()
    out = ["!!omap", "- metaData: !!omap", *(f"  - {k}: {v}" for k, v in core.meta["yaml"].items()), "- metabolites:"]
    for row in metabolite[["id", "name", "compartment", "charge", "formula", "metFrom"]].itertuples(index=False):
        out += ["  - !!omap", *(f"    - {k}: {float(v) if k == 'charge' else v}" for k, v in row._asdict().items() if not missing(v))]
    terms: list[list] = [[] for _ in range(len(reaction))]
    for key, step in ((SUBSTRATE, 1), (PRODUCT, -1)):
        e = core.edges[key]
        for i, j, v, q in zip(*e["edge_index"][::step], e["stoich"], e["position"]):
            terms[j].append((q, met_ids[i], v))
    rules = [render_rule(rule_from_rows(core.gpr_tree[i].tolist(), gene_ids)) for i in range(len(core.gpr_tree))]
    subsystem = core.nodes["subsystem"]["id"].to_numpy()[core.edges[BELONGS]["edge_index"][1]]
    out.append("- reactions:")
    for j, x in enumerate(reaction.itertuples(index=False)):
        out += ["  - !!omap", f"    - id: {x.id}", f"    - name: {x.name}", "    - metabolites: !!omap"]
        out += [f"      - {k}: {float(v)}" for _, k, v in sorted(terms[j])]
        out += [f"    - lower_bound: {float(x.lb)}", f"    - upper_bound: {float(x.ub)}"]
        out += [f"    - gene_reaction_rule: {rules[int(x.gpr_id)]}"] if x.gpr_id >= 0 else []
        out += [f"    - objective_coefficient: {float(x.objective)}"] if x.objective else []
        out += ["    - subsystem:", f"      - {subsystem[j]}"]
        ec = core.reaction_ec[j]
        out += ["    - annotation: !!omap", "      - ec-code:", *(f"        - {e}" for e in ec)] if len(ec) else []
        out += [] if missing(x.references) else [f"    - references: {x.references}"]
        out += [f"    - rxnFrom: {x.rxnFrom}", f"    - confidence_score: {float(x.confidence_score)}"]
        out += [] if missing(x.notes) else [f"    - notes: {x.notes}"]
    out.append("- genes:")
    for gene, name in zip(gene_ids, genes["name"]):
        out += ["  - !!omap", f"    - id: {gene}", f"    - name: {name}"]
    compartment = core.nodes["compartment"]
    return out + ["- compartments: !!omap", *(f"  - {a}: {b}" for a, b in zip(compartment["id"], compartment["name"]))]


def _unquote(line: str) -> str:
    hit = re.match(r"^(\s*- (?:[A-Za-z_-]+: )?)([\"'])(.*)\2$", line)
    if not hit:
        return line
    return hit[1] + (json.loads(f'"{hit[3]}"') if hit[2] == '"' else hit[3].replace("''", "'"))


def lossless(core: Core, sources: dict[str, bytes], draws: int = 2000) -> dict[str, tuple[int, int]]:
    """Write every source file again from the tables: {check: (cells, lines or bytes compared, differences)}."""
    reaction, metabolite, gene = (core.nodes[k] for k in ("reaction", "metabolite", "gene"))
    out: dict[str, tuple[int, int]] = {}
    raw = sources[YAML_FILE].decode()
    source, again = [_unquote(x) for x in raw.rstrip("\n").split("\n")], yaml_lines(core)
    out["Human-GEM.yml lines"] = len(source), sum(a != b for a, b in zip(source, again)) + abs(len(source) - len(again))

    written = reaction.assign(spontaneous=np.where(reaction["spontaneous"].astype(bool), "1", "0"))
    for kind, table in (("metabolite", metabolite), ("reaction", written), ("gene", gene)):
        path = MODEL_TABLES[kind]
        data = sources[path]
        header = data[:data.index(b"\n")].decode().split("\t")
        table = table.sort_values("annotation_row")[["id", *header[1:]]].astype(object)
        table = table.where(table.notna(), "")
        lines = ["\t".join(header), *("\t".join(r) for r in table.itertuples(index=False, name=None)), ""]
        out[f"{Path(path).name} bytes"] = len(data), int("\n".join(lines).encode() != data)

    number = lambda c: reaction[c].map(lambda x: "" if x != x else f"{x:.1f}")
    energy = reaction.assign(dGm_kJ_per_mol=number("dGm"), sd_kJ_per_mol=number("dGm_sd"), compartments=reaction["dG_compartments"],
                             type=reaction["dG_type"], stoichiometry_hash=reaction["dG_hash"])
    partial = {ENERGY_FILE: (energy, ""), STRUCTURE_QC: (metabolite, "qc_structure_"), ESSENTIAL: (gene, "essential_"),
               **{p: (reaction, prefix) for p, prefix in REACTION_QC.items()}}
    for path, (table, prefix) in partial.items():
        source_table = read_table(sources[path], path)
        columns = list(source_table.columns[1:])
        again_table = table.set_index("id").loc[source_table.iloc[:, 0], [prefix + c for c in columns]].astype(object)
        again_table = again_table.where(again_table.notna(), "").to_numpy()
        out[Path(path).name] = source_table[columns].size, int((again_table != source_table[columns].to_numpy()).sum())
    out.update(_compare_rules(core, raw, draws))
    return out


def _compare_rules(core: Core, raw: str, draws: int) -> dict[str, tuple[int, int]]:
    """The rules three ways. The minimal gene sets decide; random knock-outs alone missed 17 of 20 replaced subunits."""
    rng, genes = np.random.default_rng(0), core.nodes["gene"]["id"].tolist()
    members, catalysts = collections.defaultdict(list), collections.defaultdict(list)
    for g, e in core.edges[PART_OF]["edge_index"].T.tolist():
        members[e].append(genes[g])
    for e, j in core.edges[CATALYSES]["edge_index"].T.tolist():
        catalysts[j].append(e)
    rule_of, current = {}, None
    for rid, rule in re.findall(r"^    - id: (MAR\d+)$|^    - gene_reaction_rule: (.*)$", raw, re.M):
        current = rid or current
        if rule:
            rule_of[current] = rule.strip("\"'")
    seen, sets, wrong_sets, states, wrong_edges, wrong_tree, unmatched = set(), 0, 0, 0, 0, 0, 0
    for j, (rid, k) in enumerate(zip(core.nodes["reaction"]["id"], core.nodes["reaction"]["gpr_id"])):
        rule = rule_of.get(rid)
        unmatched += (rule is None) != (k < 0) or (rule is None and j in catalysts)
        if rule is None or k < 0 or (rule, *catalysts[j]) in seen:
            continue
        seen.add((rule, *catalysts[j]))
        exact = minimal_sets(expand_with_python(rule))
        sets += len(exact)
        wrong_sets += len(exact ^ minimal_sets(frozenset(members[e]) for e in catalysts[j]))
        names = sorted(set(re.findall(r"ENSG\d+", rule)))
        state = rng.random((draws, len(names))) < rng.random((draws, 1))
        if len(names) < 12:
            state = np.r_[state, (np.arange(2 ** len(names))[:, None] >> np.arange(len(names)) & 1).astype(bool)]
        on = dict(zip(names, state.T))
        off = np.zeros(len(state), bool)
        value = lambda r: on.get(r, off) if isinstance(r, str) else (
            np.logical_and if r[0] == "and" else np.logical_or).reduce([value(p) for p in r[1:]])
        truth = np.logical_or.reduce([np.logical_and.reduce([on[g] for g in s]) for s in exact])
        states += len(state)
        by_edges = [np.logical_and.reduce([on.get(g, off) for g in members[e]]) for e in catalysts[j]] or [off]
        wrong_edges += int((truth != np.logical_or.reduce(by_edges)).sum())
        wrong_tree += int((truth != value(rule_from_rows(core.gpr_tree[int(k)].tolist(), genes))).sum())
    return {"reactions with a rule": (len(rule_of), int(unmatched)), "distinct rules": (len(seen), 0),
            "GPR minimal gene sets": (sets, wrong_sets), "GPR states from the enzyme edges": (states, wrong_edges),
            "GPR states from the tree": (states, wrong_tree)}


# ---------------------------------------------------------------- the rest of the release, as tables

def curation_history(root: Path | None = None) -> pd.DataFrame:
    """The curation tables of the release as one long table: file, row, entity, field, before, after, group, note, ..."""
    parts = []
    for path in sorted(((root or release_dir()) / "data" / "modelCuration").glob("*.tsv")):
        table = read_table(path.read_bytes()).rename(columns={
            "id": "entity", "reaction": "entity", "column": "field", "value": "after", "# met name in the model": "entity",
            "synonym": "after"})
        table.insert(0, "row", range(len(table)))
        table.insert(0, "file", path.name)
        if "field" not in table:
            table["field"] = "gene_reaction_rule" if "GPR" in path.name else "name_synonym"
        parts.append(table)
    return pd.concat(parts, ignore_index=True)


TASK_COLUMNS = ("file", "line", "task", "description", "should_fail", "role", "item", "metabolite", "lb", "ub", "comment",
                "reference", "explanation")


def metabolic_tasks(core: Core, root: Path | None = None) -> pd.DataFrame:
    """The task lists of the release, one row per input, output, equation or changed reaction of a task.

    A line without identifier continues the task above it. Metabolites are written name[compartment]; `metabolite` is their
    identifier in the model, or None (the keyword ALLMETSIN[e], and equations, which name several)."""
    table = core.nodes["metabolite"]
    by_name = {f"{name}[{c}]": i for i, name, c in table[["id", "name", "compartment"]].itertuples(index=False)}
    out = []
    for path in sorted(((root or release_dir()) / "data" / "metabolicTasks").glob("*.txt")):
        lines = path.read_text(encoding="utf-8").split("\n")
        header, task = [h.strip() for h in lines[0].split("\t")], ("", "", False)
        for number, line in enumerate(lines[1:], 2):
            if not line.strip() or line.startswith("#"):
                continue
            cell = collections.defaultdict(str, {h: v.strip() for h, v in zip(header, line.split("\t")) if h})
            if cell["DESCRIPTION"]:
                task = cell["ID"], cell["DESCRIPTION"], cell["SHOULD FAIL"].lower() in ("true", "1")
            notes = tuple(cell[c] or None for c in ("COMMENTS", "REFERENCES", "EXPLANATIONS"))
            for role, column, split in (("in", "IN", True), ("out", "OUT", True), ("equation", "EQU", False),
                                        ("changed_reaction", "CHANGED RXN", True)):
                prefix = "CHANGED" if role == "changed_reaction" else column
                for item in cell[column].split(";") if split else [cell[column]]:
                    if item.strip():
                        out.append((path.name, number, *task, role, item.strip(), by_name.get(item.strip()),
                                    cell[prefix + " LB"] or None, cell[prefix + " UB"] or None, *notes))
    return pd.DataFrame(out, columns=TASK_COLUMNS)
