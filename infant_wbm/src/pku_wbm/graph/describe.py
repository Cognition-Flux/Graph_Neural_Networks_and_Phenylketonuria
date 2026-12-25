"""Texts, current identifiers and diseases of the compounds, the reactions and the genes.

    poc/.venv/bin/python scripts/build_results_graph.py --part describe

Reads only what is on disk: ChEBI, ENZYME, Gene Ontology, NCBI Gene, Orphadata and ClinGen (files), Rhea, MetaNetX and Reactome
(blocks of download.py). An outside identifier is added to a compound only when it has the same atoms other than hydrogen. ChEBI
often describes another protonation state: the charge and the formula always come from Human-GEM.

Text of a reaction, one definition for every count: `description` is the first of DESCRIPTIONS that exists. The two counts published
before (4,485 and 6,298 reactions without text) differ in whether the summary of a catalysing gene counts; `build` reports both.
"""

from __future__ import annotations

import collections
import csv
import gzip
import html
import json
import lzma
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Callable, Iterable, Iterator, Mapping

import pandas as pd

from .. import campaign_io as io
from ..paths import raw_dir
from . import core as C
from . import download as D

DESCRIPTIONS = (("reactome_summation", "Reactome event"), ("enzyme_comment", "ENZYME comment"), ("notes", "note of Human-GEM"),
                ("rhea_equation", "Rhea equation"), ("enzyme_name", "ENZYME name"), ("gene_summary", "NCBI summary of a catalysing gene"))
PUBLIC_SUMMARIES = ("RefSeq", "Alliance of Genome Resources")      # the summaries of OMIM are under copyright
EXPERIMENTAL = set("EXP IDA IPI IMP IGI IEP HTP HDA HMP HGI HEP".split())
NAMESPACES = ("bigg.metabolite", "kegg.compound", "hmdb", "lipidmaps", "vmhmetabolite")   # VMH last: it agrees least with the release
TABLES = ("compound", "reaction", "gene", "gene_go", "go_term", "gene_disease", "identifier_status")

split = D.split


def clean(text: str | None) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", html.unescape(text or ""))).strip()


def join(items: Iterable[str], separator: str = ";") -> str | None:
    return separator.join(dict.fromkeys(x for x in items if x)) or None


def heavy_atoms(formula: Any) -> tuple[tuple[str, int], ...] | None:
    """Atoms other than hydrogen; None for a polymer, a formula with groups, or none."""
    if not isinstance(formula, str) or not formula or re.search(r"[^A-Za-z0-9.]|R(?![a-z])|X(?![a-z])|Y(?![a-z])", formula):
        return None
    out = collections.Counter()
    for element, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        out[element] += int(n or 1)
    out.pop("H", None)
    return tuple(sorted(out.items()))


# ---------------------------------------------------------------- compounds: ChEBI and MetaNetX

class Chebi:
    """The flat files of ChEBI 258: name, definition and stars of each entry, secondary identifiers, relations, formulas."""

    def __init__(self) -> None:
        read = lambda name, columns: pd.read_csv(raw_dir() / "ChEBI_258" / f"{name}.tsv.gz", sep="\t", dtype=str, quoting=csv.QUOTE_NONE,
                                                 usecols=columns, keep_default_na=False)
        e = read("compounds", ["id", "name", "definition", "stars"])
        self.entry = {i: (clean(n), clean(d.strip().strip('"')), s) for i, n, d, s in zip(e["id"], e["name"], e["definition"], e["stars"])}
        s = read("secondary_ids", ["compound_id", "secondary_id"])
        self.primary = dict(zip(s["secondary_id"], s["compound_id"]))
        data = read("chemical_data", ["compound_id", "formula", "charge"])
        self.formula = {i: (heavy_atoms(f), int(float(z)) if z else None) for i, f, z in zip(data["compound_id"], data["formula"], data["charge"])}
        self.related: dict[str, dict[str, list[str]]] = {k: collections.defaultdict(list) for k in "4567"}  # role, is a, conjugate base and acid
        r = read("relation", ["relation_type_id", "init_id", "final_id"])
        for kind, a, b in zip(r["relation_type_id"], r["init_id"], r["final_id"]):
            if kind in self.related:
                self.related[kind][a].append(b)
        x = read("database_accession", ["compound_id", "accession_number", "type"])
        x = x[x["type"] == "MANUAL_X_REF"]
        self.by_accession = collections.defaultdict(set)
        for i, number in zip(x["compound_id"], x["accession_number"]):
            self.by_accession[number].add(i)

    def current(self, number: str) -> str:
        return self.primary.get(number, number)

    def best(self, candidates: Iterable[str], atoms: Any, charge: float) -> list[str]:
        """Candidates with the same atoms, those with the same charge first; then more stars and the lowest number."""
        same = {x for x in candidates if x in self.entry and self.formula.get(x, (None, None))[0] == atoms}
        same = {x for x in same if self.formula[x][1] == charge} or same
        return sorted(same, key=lambda x: (-int(self.entry[x][2] or 0), int(x)))

    def text(self, ids: list[str]) -> dict[str, Any]:
        """Name, definition, roles and parents. What the entry lacks is borrowed from its conjugate acid or base, and says so."""
        names = lambda kind, of: sorted({self.entry[r][0] for x in of for r in self.related[kind][x] if r in self.entry})
        near = [j for x in ids for kind in "67" for j in self.related[kind][x] if j in self.entry]
        own, other = next((x for x in ids if self.entry[x][1]), None), next((x for x in near if self.entry[x][1]), None)
        roles, lent = names("4", ids), names("4", near)
        return dict(
            chebi_name=self.entry[ids[0]][0], chebi_stars=int(self.entry[ids[0]][2]) if self.entry[ids[0]][2] else None,
            definition=self.entry[own or other][1] if own or other else None,
            definition_from="itself" if own else f"conjugate acid or base CHEBI:{other}" if other else None,
            roles=join(roles or lent, "; "), roles_from="itself" if roles else "conjugate acid or base" if lent else None,
            chebi_parents=join(names("5", ids), "; "))


def compounds(table: pd.DataFrame) -> tuple[pd.DataFrame, list[tuple]]:
    """(text and current identifiers of each compound, state of every identifier of ChEBI and MetaNetX in the release)."""
    chebi, alive, replaced = Chebi(), D.replacements("compounds")[0], D.replacements("replaced")[1]
    status = []
    for x in sorted({z for cell in table["metChEBIID"] for z in split(cell)}):
        number = x.removeprefix("CHEBI:")
        state = "current" if number in chebi.entry else "secondary" if number in chebi.primary else "missing"
        status.append(("chebi", x, state, f"CHEBI:{chebi.primary[number]}" if state == "secondary" else None))
    for x in sorted({z for cell in table["metMetaNetXID"] for z in split(cell)}):
        state = "replaced" if x in replaced else "current" if x in alive else "missing"
        status.append(("metanetx.chemical", x, state, join(sorted(replaced.get(x, ())))))

    outside: dict[str, dict[str, set[str]]] = collections.defaultdict(lambda: collections.defaultdict(set))
    holders = D.outside_names()
    for block in D.metanetx_store("names").read():
        for r in block:
            for compound in holders.get(f"<{r['x']}>", ()):
                outside[compound][D.last(r["x"]).split(":")[0]].add(D.last(r["s"]))
    formula = {D.last(r["s"]): (heavy_atoms(r.get("f")), int(float(r["z"])) if "z" in r else None)
               for block in D.metanetx_store("formulas").read() for r in block}
    to_chebi = collections.defaultdict(set)
    for block in D.metanetx_store("chebi").read():
        for r in block:
            to_chebi[D.last(r["s"])].add(chebi.current(r["x"].split(":")[-1]))

    rows = []
    for r in table.to_dict("records"):
        atoms, charge = heavy_atoms(r["formula"]), r["charge"]
        mnx = {y for x in split(r["metMetaNetXID"]) for y in replaced.get(x, {x})}
        mnx_from = "release" if mnx else None
        for namespace in NAMESPACES if not mnx and atoms else ():
            same = {x for x in outside[r["id"]][namespace] if formula.get(x, (None, None))[0] == atoms}
            same = {x for x in same if formula[x][1] == charge} or same
            if len(same) == 1:
                mnx, mnx_from = same, f"via {namespace}"
                break
        ids = [x for x in (chebi.current(z.removeprefix("CHEBI:")) for z in split(r["metChEBIID"])) if x in chebi.entry]
        ids_from = "release" if ids else None
        if not ids and atoms:
            routes = [("metanetx", {c for x in mnx for c in to_chebi[x]})]
            routes += [(name, {c for x in split(r[column]) for c in chebi.by_accession.get(x, ())})
                       for name, column in (("kegg", "metKEGGID"), ("hmdb", "metHMDBID"), ("lipidmaps", "metLipidMapsID"))]
            for name, candidates in routes:
                if found := chebi.best(candidates, atoms, charge):
                    ids, ids_from = found[:1], f"via {name}" + (f", best of {len(found)}" if len(found) > 1 else "")
                    break
        rows.append(dict(id=r["id"], chebi_current=join(f"CHEBI:{x}" for x in ids), chebi_from=ids_from, metanetx_current=join(sorted(mnx)),
                         metanetx_from=mnx_from, **(chebi.text(ids) if ids else {})))
    return pd.DataFrame(rows), status


# ---------------------------------------------------------------- reactions: ENZYME, Rhea, Reactome

def enzymes() -> dict[str, dict[str, Any]]:
    """{EC number: name, comments, numbers that replace it, obsolete}."""
    text = lzma.decompress((raw_dir() / f"UniProt_{D.UNIPROT_RELEASE}" / "enzyme.rdf.xz").read_bytes()).decode()
    out = {}
    for block in text.split('<rdf:Description rdf:about="')[1:]:
        number = block[:block.index('"')]
        if re.fullmatch(r"\d+\.[\d-]+\.[\d-]+\.n?[\d-]+", number):
            name = re.search(r"prefLabel>(.*?)</", block, re.S)
            out[number] = dict(name=clean(name[1]) if name else "", comment=" ".join(clean(x) for x in re.findall(r"<rdfs:comment>(.*?)</", block, re.S)),
                               by=re.findall(r'replacedBy rdf:resource="([^"]+)', block), obsolete=bool(re.search(r"<obsolete[^>]*>true", block)))
    return out


def reactions(table: pd.DataFrame) -> tuple[pd.DataFrame, list[tuple]]:
    enzyme, status = enzymes(), []
    for x in sorted({z for cell in table["ec"] for z in split(cell)}):
        e = enzyme.get(x)
        status.append(("ec", x, "missing" if e is None else "obsolete" if e["obsolete"] else "current", join(e["by"]) if e else None))
    rhea = {"RHEA:" + D.last(r["r"]): (D.last(r["s"]), r["l"]) for block in D.rhea_store().read() for r in block}
    for x in sorted({z for column in ("rxnRheaID", "rxnRheaMasterID") for cell in table[column] for z in split(cell)}):
        state = {"Approved": "current", "Preliminary": "preliminary", "Obsolete": "obsolete"}.get(rhea.get(x, ("",))[0], "missing")
        status.append(("rhea", x, state, None))
    event = {e["stId"]: (clean(e["displayName"]), clean(" ".join(s.get("text", "") for s in e.get("summation", []) if isinstance(s, dict))))
             for block in D.reactome_store().read() for e in block}
    short = lambda cell: cell.split(".")[0] if isinstance(cell, str) else ""
    status += [("reactome", x, "current" if x in event else "missing", None) for x in sorted({short(c) for c in table["rxnREACTOMEID"]} - {""})]
    alive, replaced = D.replacements("reactions")
    for x in sorted({z for cell in table["rxnMetaNetXID"] for z in split(cell)}):
        state = "replaced" if x in replaced else "current" if x in alive else "missing"
        status.append(("metanetx.reaction", x, state, join(sorted(replaced.get(x, ())))))

    rows = []
    for r in table.to_dict("records"):
        numbers = [y for x in split(r["ec"]) for y in (enzyme[x]["by"] if x in enzyme and enzyme[x]["obsolete"] and enzyme[x]["by"] else [x])]
        known = [enzyme[x] for x in dict.fromkeys(numbers) if x in enzyme]
        equations = [x for x in split(r["rxnRheaMasterID"]) if x in rhea]
        reactome = short(r["rxnREACTOMEID"])
        name, summation = event.get(reactome, (None, None))
        rows.append(dict(id=r["id"], ec_current=join(numbers), enzyme_name=join((e["name"] for e in known), "; "),
                         enzyme_comment=join((e["comment"] for e in known), " "), rhea_current=join(equations),
                         rhea_equation=join((rhea[x][1] for x in equations), "; "), reactome_current=reactome if reactome in event else None,
                         reactome_name=name, reactome_summation=summation or None))
    return pd.DataFrame(rows), status


def describe_reactions(reaction: pd.DataFrame, notes: Mapping[str, Any], rules: Mapping[str, Any], genes: pd.DataFrame) -> pd.DataFrame:
    """The columns description and description_source. rules: {reaction: gene rule}."""
    public = genes[genes["summary_public"].eq(True)].set_index("id")["summary"].to_dict()
    texts, sources = [], []
    for r in reaction.to_dict("records"):
        r["notes"] = clean(notes.get(r["id"])) if isinstance(notes.get(r["id"]), str) else None
        rule = rules.get(r["id"])
        r["gene_summary"] = next((public[g] for g in re.findall(r"ENSG\d+", rule) if g in public), None) if isinstance(rule, str) else None
        text, source = next(((r[c], label) for c, label in DESCRIPTIONS if isinstance(r[c], str) and r[c]), (None, None))
        texts.append(text)
        sources.append(source)
    return reaction.assign(description=texts, description_source=sources)


# ---------------------------------------------------------------- genes: NCBI, Gene Ontology, Orphadata, ClinGen

def summaries(table: pd.DataFrame) -> pd.DataFrame:
    of = {z: gene for gene, cell in zip(table["id"], table["geneEntrezID"]) for z in split(cell)}
    found: dict[str, tuple[str, str]] = {}
    with gzip.open(raw_dir() / "NCBI_Gene" / "gene_summary.gz", "rt", encoding="utf8") as f:
        for line in f:
            if line.startswith("9606\t"):
                _, number, source, text = line.rstrip("\n").split("\t")[:4]
                if number in of:
                    found.setdefault(of[number], (source, text))
    rows = [(g, *found.get(g, (None, None))) for g in table["id"]]
    out = pd.DataFrame(rows, columns=["id", "summary_source", "summary"])
    out["summary_public"] = [None if s is None else s in PUBLIC_SUMMARIES for s in out["summary_source"]]
    return out


def ontology(table: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(annotations of each gene, terms used). One row per gene and term: the experimental evidence if there is any."""
    text = lzma.decompress((raw_dir() / f"UniProt_{D.UNIPROT_RELEASE}" / "go.owl.xz").read_bytes()).decode()
    term = {}
    for block in text.split("<rdf:Description ")[1:]:
        number, name = re.search(r'obo/GO_(\d+)"', block[:90]), re.search(r"<rdfs:label>(.*?)</", block)
        if number and name:
            definition = re.search(r"IAO_0000115>(.*?)</", block, re.S)
            term["GO:" + number[1]] = (clean(name[1]), clean(definition[1]) if definition else None)
    holders = collections.defaultdict(set)
    for gene, cell in zip(table["id"], table["geneUniProtID"]):
        for accession in split(cell):
            holders[accession].add(gene)
    rows = set()
    with gzip.open(raw_dir() / "GeneOntology" / "goa_human.gaf.gz", "rt", encoding="utf8") as f:
        for line in f:
            p = line.split("\t")
            if len(p) > 8 and p[0] == "UniProtKB" and "NOT" not in p[3]:
                rows |= {(gene, p[1], p[4], p[8], p[6]) for gene in holders.get(p[1], ())}
    out = pd.DataFrame(sorted(rows), columns=["gene", "protein", "go", "aspect", "evidence"])
    out["experimental"] = out["evidence"].isin(EXPERIMENTAL)
    out = out.sort_values(["experimental", "gene", "go"], ascending=[False, True, True], kind="stable").drop_duplicates(["gene", "go"])
    used = sorted(set(out["go"]))
    return out.sort_values(["gene", "go"]).reset_index(drop=True), pd.DataFrame([(x, *term.get(x, (None, None))) for x in used],
                                                                                 columns=["go", "name", "definition"])


def diseases(table: pd.DataFrame) -> pd.DataFrame:
    """Orphadata (germline and other links, with the articles that support them) and ClinGen (class of the evidence, inheritance)."""
    known, by_symbol = set(table["id"]), dict(zip(table["geneSymbols"], table["id"]))
    definition = {}
    code = lambda disorder: disorder.findtext("OrphaCode") or disorder.findtext("OrphaNumber")
    for _, disorder in _elements(raw_dir() / "Orphadata" / "en_product1.xml", "Disorder"):
        sections = (s for s in disorder.iter("TextSection") if s.findtext("TextSectionType/Name") == "Definition")
        definition[code(disorder)] = next((clean(s.findtext("Contents")) for s in sections), None)
    rows = []
    for _, disorder in _elements(raw_dir() / "Orphadata" / "en_product6.xml", "Disorder"):
        for link in disorder.iter("DisorderGeneAssociation"):
            gene = link.find("Gene")
            if gene is None:
                continue
            references = {x.findtext("ExternalReferenceSource/Source"): x.findtext("Reference") for x in gene.iter("GeneExternalReferenceSourceAssociation")}
            mine = references.get("Ensembl") if references.get("Ensembl") in known else by_symbol.get(gene.findtext("Smb"))
            if mine:
                support = re.findall(r"(\d+)\[PMID\]", link.findtext("SourceOfValidation") or "")
                rows.append(dict(gene=mine, disease=f"ORPHA:{code(disorder)}", name=clean(disorder.findtext("Name")),
                                 relation=clean(link.findtext("DisorderGeneAssociationType/Name") or link.findtext("Type/Name")),
                                 status=clean(link.findtext("DisorderGeneAssociationStatus/Name")) or None, inheritance=None,
                                 definition=definition.get(code(disorder)), pubmed=join(support), url=None, source="Orphadata"))
    with (raw_dir() / "ClinGen" / "gene_validity.csv").open(encoding="utf-8", newline="") as f:
        for r in csv.reader(f):
            if len(r) > 7 and r[1].startswith("HGNC:") and r[0] in by_symbol:
                rows.append(dict(gene=by_symbol[r[0]], disease=r[3], name=r[2], relation="gene-disease validity", status=r[6], inheritance=r[4],
                                 definition=None, pubmed=None, url=r[7], source="ClinGen"))
    return pd.DataFrame(rows)


def _elements(path: Path, tag: str) -> Iterator[tuple[str, ET.Element]]:
    """Elements of a large XML file, one at a time."""
    for event, element in ET.iterparse(path):
        if element.tag == tag:
            yield event, element
            element.clear()


# ---------------------------------------------------------------- the part

def describe(core: C.Core) -> dict[str, pd.DataFrame]:
    nodes = core.nodes
    compound, a = compounds(nodes["compound"])
    reaction, b = reactions(nodes["reaction"])
    gene = summaries(nodes["gene"])
    by_reaction = nodes["reaction"].set_index("id")
    reaction = describe_reactions(reaction, by_reaction["notes"].to_dict(), by_reaction["gpr"].to_dict(), gene)
    annotations, terms = ontology(nodes["gene"])
    return dict(compound=compound, reaction=reaction, gene=gene, gene_go=annotations, go_term=terms, gene_disease=diseases(nodes["gene"]),
                identifier_status=pd.DataFrame(a + b, columns=["namespace", "identifier", "status", "replacement"]))


def count(tables: Mapping[str, pd.DataFrame]) -> dict[str, Any]:
    """What was found. A reaction `without own text` may still have the summary of one of its genes."""
    known = lambda table, *columns: {c: int(tables[table][c].notna().sum()) for c in columns}
    source = tables["reaction"]["description_source"]
    own = source.notna() & (source != dict(DESCRIPTIONS)["gene_summary"])
    states = tables["identifier_status"].groupby(["namespace", "status"]).size()
    return dict(compound=known("compound", "chebi_current", "metanetx_current", "definition", "roles"),
                reaction=known("reaction", "ec_current", "enzyme_name", "enzyme_comment", "rhea_current", "reactome_current"),
                reactions_without_own_text=int((~own).sum()), reactions_without_any_text=int(source.isna().sum()),
                gene=known("gene", "summary"), gene_go=len(tables["gene_go"]), go_term=len(tables["go_term"]),
                gene_disease=tables["gene_disease"]["source"].value_counts().to_dict(), identifiers={"/".join(k): int(v) for k, v in states.items()})


def build(folder: Path, log: Callable[[str], None] = print) -> None:
    tables = describe(C.build_core(C.read_sources()))
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "DONE.json").unlink(missing_ok=True)
    for name in TABLES:
        part = folder / f"part-{name}.parquet"
        tables[name].to_parquet(part, index=False, compression="zstd")
        io.publish(part, folder / f"{name}.parquet")
    counts = dict(count(tables), asked=dict(Rhea=D.rhea_store().date(), MetaNetX=D.metanetx_store("compounds").date(), Reactome=D.reactome_store().date()))
    io.write_json(folder / "DONE.json", dict(counts, sha256={f"{n}.parquet": io.sha256(folder / f"{n}.parquet") for n in TABLES}))
    log(json.dumps(counts, ensure_ascii=False))


def load_part(folder: Path) -> Any:
    from .bundle import Part

    if not (folder / "DONE.json").exists():
        return None
    table = {name: pd.read_parquet(folder / f"{name}.parquet") for name in TABLES}
    asked = "; ".join(f"{k} asked on {v}" for k, v in json.loads((folder / "DONE.json").read_text(encoding="utf-8"))["asked"].items())
    return Part("describe", nodes=[(k, table[k]) for k in ("compound", "reaction", "gene")], tables={k: table[k] for k in TABLES[3:]},
                as_table=("chebi_stars", "summary_public"), note=f"{table['reaction']['description'].notna().sum()} reactions with text; {asked}")
