"""Sources that are asked by identifier: UniProt, AlphaFold DB, Rhea, MetaNetX and Reactome. The only module that uses the network.

    poc/.venv/bin/python scripts/build_results_graph.py --part download

Every set of identifiers is asked in blocks of 100 (Reactome accepts 20). A block is one compressed file with the answers as they came
and one record beside it: address, date, SHA-256, how many were asked and which had no answer. A finished block is never asked again.
What a source does not have (404) is recorded as absent, and so is a block that the source refuses (401, 403, 451): nothing is
done to get around a refusal. Files with a fixed address are downloaded by scripts/fetch_inputs.py.
"""

from __future__ import annotations

import collections
import gzip
import hashlib
import io as _io
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Iterable, Sequence

import pandas as pd

from .. import campaign_io as io
from ..paths import raw_dir
from . import core as C

AGENT = {"User-Agent": "research-script", "Accept-Encoding": "gzip"}
BLOCK = 100
UNIPROT_RELEASE = "2026_04"
ALPHAFOLD_VERSION = "v6"
REFUSED = (401, 403, 451)
MODELS = "https://alphafold.ebi.ac.uk/files/"

RHEA, METANETX = "https://sparql.rhea-db.org/sparql", "https://rdf.metanetx.org/sparql"
PREFIXES = ("PREFIX rh:<http://rdf.rhea-db.org/> PREFIX rdfs:<http://www.w3.org/2000/01/rdf-schema#> "
            "PREFIX mnx:<https://rdf.metanetx.org/schema/> PREFIX c:<https://rdf.metanetx.org/chem/> "
            "PREFIX rr:<https://rdf.metanetx.org/reac/> ")
XREFS = {"metBiGGID": "bigg.metabolite:", "metKEGGID": "kegg.compound:", "metHMDBID": "hmdb:", "metLipidMapsID": "lipidmaps:",
         "metRecon3DID": "vmhmetabolite:"}
"""Columns of metabolites.tsv and their names in MetaNetX."""


class Refused(Exception):
    """The source does not serve this to an automatic client."""


def get(url: str, data: bytes | None = None, headers: dict[str, str] | None = None, tries: int = 6, timeout: int = 120) -> tuple[bytes | None, Any]:
    """The answer and its headers; None when the source does not have it. Waits longer after each failure, or what the source asks."""
    error: Exception | None = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data, headers={**AGENT, **(headers or {})}), timeout=timeout) as r:
                body = r.read()
                while body[:2] == b"\x1f\x8b":  # UniProt compresses twice and declares it once; no source here serves .gz files
                    body = gzip.decompress(body)
                return body, r.headers
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None, e.headers
            if e.code in REFUSED:
                raise Refused(f"{e.code} {url.split('?')[0]}") from e
            asked = e.headers.get("Retry-After") or ""
            error, wait = e, max(int(asked) if asked.isdigit() else 0, 60 * (k + 1) if e.code == 429 else 0)
        except (OSError, EOFError) as e:
            error, wait = e, 0
        time.sleep(max(wait, 3 + 4 * k))
    raise ConnectionError(f"no answer from {url.split('?')[0]}: {error}")


# ---------------------------------------------------------------- blocks

@dataclass
class Store:
    """The blocks of one set of answers: <folder>/<name>_<first>.json.gz, and <name>_<first>.json with the record."""

    folder: Path
    name: str

    def paths(self, first: int) -> tuple[Path, Path]:
        stem = f"{self.name}_{first:05d}"
        return self.folder / f"{stem}.json.gz", self.folder / f"{stem}.json"

    def finished(self, first: int, ids: Sequence[str]) -> bool:
        data, record = self.paths(first)
        if not record.exists():
            return False
        r = json.loads(record.read_text(encoding="utf-8"))
        return r["asked_sha256"] == _digest(ids) and (r["state"] == "refused" or data.exists())

    def save(self, first: int, ids: Sequence[str], answer: Any, url: str, absent: Iterable[str], **more: Any) -> None:
        data, record = self.paths(first)
        self.folder.mkdir(parents=True, exist_ok=True)
        part = data.with_name(data.name + ".part")
        buffer = _io.BytesIO()
        with gzip.GzipFile(fileobj=buffer, mode="wb", mtime=0) as z:
            z.write(json.dumps(answer, ensure_ascii=False, separators=(",", ":")).encode())
        part.write_bytes(buffer.getvalue())
        io.publish(part, data)
        io.write_json(record, dict(state="done", url=url, date=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), first=first, asked=len(ids),
                                   asked_sha256=_digest(ids), absent=sorted(absent), sha256=io.sha256(data), **more))

    def refuse(self, first: int, ids: Sequence[str], url: str, why: str) -> None:
        self.folder.mkdir(parents=True, exist_ok=True)
        io.write_json(self.paths(first)[1], dict(state="refused", url=url, date=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), why=why,
                                                 first=first, asked=len(ids), asked_sha256=_digest(ids), absent=sorted(ids)))

    def read(self) -> Iterable[Any]:
        """The answers of every block, in order."""
        for path in sorted(self.folder.glob(f"{self.name}_[0-9]*.json.gz")):
            yield json.loads(gzip.decompress(path.read_bytes()))

    def date(self) -> str:
        """Day, or first and last day, on which the source answered."""
        days = sorted({r["date"][:10] for r in self.records()})
        return " to ".join(dict.fromkeys((days[0], days[-1]))) if days else "never"

    def records(self) -> list[dict[str, Any]]:
        return [json.loads(p.read_text(encoding="utf-8")) for p in sorted(self.folder.glob(f"{self.name}_[0-9]*.json"))]


def _digest(ids: Sequence[str]) -> str:
    return hashlib.sha256("\n".join(ids).encode()).hexdigest()


def in_blocks(store: Store, ids: Iterable[str], ask: Callable[[list[str]], tuple[Any, str, Iterable[str], dict[str, Any]]], *,
              size: int = BLOCK, workers: int = 3, pause: float = 0.3, log: Callable[[str], None] = print) -> None:
    """Ask for every block that is not finished. `ask(ids)` returns the answer, the address, the absent identifiers and notes."""
    ids = sorted(set(ids))
    todo = [(a, ids[a:a + size]) for a in range(0, len(ids), size) if not store.finished(a, ids[a:a + size])]
    log(f"{store.name}: {len(ids)} identifiers, {len(todo)} blocks to ask")

    def one(job: tuple[int, list[str]]) -> None:
        first, block = job
        try:
            answer, url, absent, more = ask(block)
        except Refused as e:
            store.refuse(first, block, str(e).split(" ", 1)[1], str(e))
            log(f"{store.name} {first}: refused, recorded as absent ({e})")
            return
        store.save(first, block, answer, url, absent, **more)
        time.sleep(pause)

    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(one, todo))
    records = store.records()
    log(f"{store.name}: {sum(r['asked'] for r in records)} asked, {sum(len(r['absent']) for r in records)} without answer, "
        f"{sum(r['state'] == 'refused' for r in records)} blocks refused")


# ---------------------------------------------------------------- UniProt and AlphaFold

def split(cell: Any) -> list[str]:
    return [x.strip() for x in cell.split(";") if x.strip()] if isinstance(cell, str) else []


def _model_table(kind: str) -> pd.DataFrame:
    path = C.MODEL_TABLES[kind]
    return C.read_table((C.release_dir() / path).read_bytes(), path)


def accessions() -> list[str]:
    """The 2,852 UniProt accessions of Human-GEM, sorted: the order of the blocks and of the campaign."""
    return sorted({a for cell in _model_table("gene")["geneUniProtID"] for a in split(cell)})


def uniprot_store() -> Store:
    return Store(raw_dir() / f"UniProt_{UNIPROT_RELEASE}" / "entries", "uniprot")


def fetch_uniprot(log: Callable[[str], None] = print) -> None:
    def ask(ids: list[str]):
        url = "https://rest.uniprot.org/uniprotkb/accessions"
        body, headers = get(f"{url}?accessions={','.join(ids)}&format=json&size=500")
        release = headers.get("X-UniProt-Release", "")
        if release != UNIPROT_RELEASE:
            raise RuntimeError(f"UniProt serves release {release}, and the plan fixes {UNIPROT_RELEASE}")
        found = json.loads(body)["results"]
        return found, url, set(ids) - {e["primaryAccession"] for e in found}, dict(release=release)

    in_blocks(uniprot_store(), accessions(), ask, log=log)


def alphafold_dir() -> Path:
    return raw_dir() / f"AlphaFold_{ALPHAFOLD_VERSION}"


def alphafold_file(accession: str) -> Path:
    return alphafold_dir() / f"AF-{accession}-F1-model_{ALPHAFOLD_VERSION}.cif.gz"


def fetch_model(accession: str) -> Path | None:
    """The model of one protein, downloaded if it is not on disk; None when AlphaFold DB has none."""
    path = alphafold_file(accession)
    if not path.exists():
        body, _ = get(MODELS + path.name.removesuffix(".gz"))
        if body is None:
            return None
        part = path.with_name(path.name + ".part")
        part.write_bytes(gzip.compress(body, 6, mtime=0))
        io.publish(part, path)
        time.sleep(0.7)
    return path


def fetch_alphafold(log: Callable[[str], None] = print) -> None:
    """One file per protein, and one record per block of 100 with the SHA-256 of each file. No model is not a failure: long
    proteins have none. One request at a time with a pause: with four at once the server answered 429 (too many requests)."""
    done = 0

    def ask(ids: list[str]):
        nonlocal done
        paths = {a: fetch_model(a) for a in ids}
        done += 1
        log(f"alphafold: {done} blocks in this run")
        return ({a: io.sha256(p) for a, p in paths.items() if p}, MODELS, [a for a, p in paths.items() if p is None],
                dict(version=ALPHAFOLD_VERSION))

    alphafold_dir().mkdir(parents=True, exist_ok=True)
    in_blocks(Store(alphafold_dir(), "models"), accessions(), ask, workers=1, log=log)


# ---------------------------------------------------------------- Rhea, MetaNetX, Reactome

def sparql(endpoint: str, query: str) -> Callable[[list[str]], tuple[Any, str, Iterable[str], dict[str, Any]]]:
    """Asks a query whose @@ stands for the identifiers of the block. The answer: one {variable: value} per row."""
    def ask(ids: list[str]):
        text = PREFIXES + query.replace("@@", " ".join(ids))
        body, _ = get(endpoint, urllib.parse.urlencode({"query": text}).encode(), {"Accept": "application/sparql-results+json"}, timeout=180)
        if body is None:
            raise ConnectionError(f"{endpoint} is not there")
        rows = [{k: v["value"] for k, v in b.items()} for b in json.loads(body)["results"]["bindings"]]
        return rows, endpoint, (), dict(query=query)
    return ask


def rhea_store() -> Store:
    return Store(raw_dir() / "Rhea", "reactions")


def fetch_rhea(log: Callable[[str], None] = print) -> None:
    table = _model_table("reaction")
    ids = {x for column in ("rxnRheaID", "rxnRheaMasterID") for cell in table[column] for x in split(cell)}
    in_blocks(rhea_store(), ("rh:" + x.removeprefix("RHEA:") for x in ids),
              sparql(RHEA, "SELECT ?r ?s ?l WHERE { VALUES ?r { @@ } ?r rh:status ?s ; rdfs:label ?l }"), log=log)


def metanetx_store(name: str) -> Store:
    return Store(raw_dir() / "MetaNetX", name)


def last(uri: str) -> str:
    return uri.split("/")[-1]


def replacements(name: str) -> tuple[set[str], dict[str, set[str]]]:
    """Identifiers of MetaNetX that exist, and those that were replaced and by what."""
    current, replaced = set(), collections.defaultdict(set)
    for block in metanetx_store(name).read():
        for row in block:
            if "r" in row:
                replaced[last(row["s"])].add(last(row["r"]))
            else:
                current.add(last(row["s"]))
    return current - set(replaced), dict(replaced)


def outside_names() -> dict[str, set[str]]:
    """{address of the identifier in MetaNetX: compounds of Human-GEM that carry it}."""
    out = collections.defaultdict(set)
    for row in _model_table("metabolite").to_dict("records"):
        for column, prefix in XREFS.items():
            for x in split(row[column]):
                if re.fullmatch(r"[\w\-.]+", x):
                    out[f"<https://identifiers.org/{prefix}{x}>"].add(row["metsNoComp"])
    return dict(out)


def fetch_metanetx(log: Callable[[str], None] = print) -> None:
    table = _model_table("metabolite")
    own = {x for cell in table["metMetaNetXID"] for x in split(cell)}
    in_blocks(metanetx_store("compounds"), ("c:" + x for x in own),
              sparql(METANETX, "SELECT ?s ?r WHERE { VALUES ?s { @@ } ?s rdfs:comment ?n . OPTIONAL {?s mnx:chemReplacedBy ?r} }"), log=log)
    in_blocks(metanetx_store("replaced"), ("c:" + x for x in own),
              sparql(METANETX, "SELECT ?s ?r WHERE { VALUES ?s { @@ } ?s mnx:chemReplacedBy ?r }"), log=log)
    in_blocks(metanetx_store("names"), outside_names(), sparql(METANETX, "SELECT ?x ?s WHERE { VALUES ?x { @@ } ?s mnx:chemXref ?x }"), log=log)
    reactions = {x for cell in _model_table("reaction")["rxnMetaNetXID"] for x in split(cell)}
    in_blocks(metanetx_store("reactions"), ("rr:" + x for x in reactions),
              sparql(METANETX, "SELECT ?s ?r WHERE { VALUES ?s { @@ } ?s a mnx:REAC . OPTIONAL {?s mnx:reacReplacedBy ?r} }"), log=log)
    _, replaced = replacements("replaced")
    need = {y for x in own for y in replaced.get(x, {x})} | {last(r["s"]) for block in metanetx_store("names").read() for r in block}
    in_blocks(metanetx_store("formulas"), ("c:" + x for x in need),
              sparql(METANETX, "SELECT ?s ?f ?z WHERE { VALUES ?s { @@ } OPTIONAL {?s mnx:formula ?f} OPTIONAL {?s mnx:charge ?z} }"), log=log)
    in_blocks(metanetx_store("chebi"), ("c:" + x for x in need),
              sparql(METANETX, "SELECT ?s ?x WHERE { VALUES ?s { @@ } ?s mnx:chemXref ?x . "
                               "FILTER(STRSTARTS(STR(?x),'https://identifiers.org/CHEBI:')) }"), log=log)
    in_blocks(metanetx_store("structures"), ("c:" + x for ids in _without_structure().values() for x in ids),
              sparql(METANETX, "SELECT ?s ?x WHERE { VALUES ?s { @@ } ?s mnx:smiles ?x }"), log=log)


def _without_structure() -> dict[str, list[str]]:
    """{compound without SMILES in Human-GEM: its MetaNetX identifiers, and those that replaced them}."""
    table = _model_table("metabolite")
    has = set(table.loc[table["metSmiles"].fillna("").ne(""), "metsNoComp"])
    _, replaced = replacements("replaced")
    out = collections.defaultdict(set)
    for compound, cell in zip(table["metsNoComp"], table["metMetaNetXID"]):
        if compound not in has:
            out[compound] |= {y for x in split(cell) for y in {x} | replaced.get(x, set())}
    return {c: sorted(ids) for c, ids in out.items() if ids}


def metanetx_smiles() -> dict[str, list[str]]:
    """{compound without SMILES in Human-GEM: SMILES of MetaNetX}; empty if they were not downloaded."""
    of = collections.defaultdict(set)
    for block in metanetx_store("structures").read():
        for row in block:
            of[last(row["s"])].add(row["x"])
    out = {c: sorted({s for x in ids for s in of.get(x, ())}) for c, ids in (_without_structure().items() if of else ())}
    return {c: smiles for c, smiles in out.items() if smiles}


def reactome_store() -> Store:
    return Store(raw_dir() / "Reactome", "events")


def fetch_reactome(log: Callable[[str], None] = print) -> None:
    url = "https://reactome.org/ContentService/data/query/ids"

    def ask(ids: list[str]):
        body, _ = get(url, ",".join(ids).encode(), {"Content-Type": "text/plain", "Accept": "application/json"})
        found = json.loads(body) if body else []
        return found, url, set(ids) - {e["stId"] for e in found}, {}

    ids = {x.split(".")[0] for cell in _model_table("reaction")["rxnREACTOMEID"] for x in split(cell)}
    in_blocks(reactome_store(), ids, ask, size=20, workers=1, log=log)


SETS = {"uniprot": fetch_uniprot, "reactome": fetch_reactome, "rhea": fetch_rhea, "metanetx": fetch_metanetx, "alphafold": fetch_alphafold}


def build(folder: Path, log: Callable[[str], None] = print, only: Sequence[str] = tuple(SETS)) -> None:
    """Ask for everything that is missing and write a table of the blocks: source, date, SHA-256, absent."""
    for name in only:
        SETS[name](log)
    folder.mkdir(parents=True, exist_ok=True)
    rows = []
    for store in (uniprot_store(), Store(alphafold_dir(), "models"), rhea_store(), reactome_store(),
                  *(metanetx_store(n) for n in ("compounds", "replaced", "names", "reactions", "formulas", "chebi", "structures"))):
        for r in store.records():
            rows.append(dict(source=store.folder.name, set=store.name, first=r["first"], state=r["state"], asked=r["asked"], absent=len(r["absent"]),
                             date=r["date"], sha256=r.get("sha256"), url=r["url"]))
    part = folder / "part-blocks.parquet"
    pd.DataFrame(rows).to_parquet(part, index=False)
    io.publish(part, folder / "blocks.parquet")
