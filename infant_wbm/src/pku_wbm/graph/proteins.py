"""Proteins: the entry of UniProt, the model of AlphaFold, the ProtT5 vector, and the measured structures of PAH.

    run_unit({"first": 0, "last": 100}, folder)      one block of the 2,852 accessions of Human-GEM, in alphabetical order
    load_part(parts_dir / "proteins")                all the blocks, for the bundle; None while one is missing

Everything is read from disk; download.py brings it. A model enters only if its residues are the sequence of the entry. A protein
without a model is an absence recorded by download.py, never a file that failed to arrive: that stops the block.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import numpy as np
import pandas as pd

from ..paths import raw_dir
from . import download as D

BACKBONE = ("N", "CA", "C", "O", "CB")
RESIDUES = "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL SEC PYL UNK".split()
LETTERS = "ARNDCQEGHILKMFPSTWYVUOX"
CROSS_REFERENCES = dict(go="GO", pfam="Pfam", interpro="InterPro", panther="PANTHER", prosite="PROSITE", pdb="PDB", emdb="EMDB",
                        alphafold="AlphaFoldDB", reactome="Reactome", mim="MIM", hgnc="HGNC", brenda="BRENDA", sabio_rk="SABIO-RK",
                        biocyc="BioCyc", chembl="ChEMBL", drugbank="DrugBank")
MEASURED = {"6N1K": "human PAH, resting tetramer", "6HYC": "human PAH with tetrahydrobiopterin (asymmetric unit: two half tetramers)"}


# ---------------------------------------------------------------- UniProt

def read_entries(ids: Sequence[str]) -> dict[str, dict[str, Any]]:
    """The entries of these accessions, from the downloaded blocks that hold them."""
    every, store, wanted = D.accessions(), D.uniprot_store(), set(ids)
    place = {a: i // D.BLOCK * D.BLOCK for i, a in enumerate(every)}
    out: dict[str, dict[str, Any]] = {}
    absent: set[str] = set()
    for first in sorted({place[a] for a in ids}):
        data, record = store.paths(first)
        absent |= set(json.loads(record.read_text(encoding="utf-8"))["absent"])
        out |= {e["primaryAccession"]: e for e in json.loads(gzip.decompress(data.read_bytes())) if e["primaryAccession"] in wanted}
    if lost := wanted - set(out) - absent:
        raise RuntimeError(f"entries of UniProt neither on disk nor recorded as absent: {sorted(lost)[:5]}")
    return out


def _join(items: Iterable[Any], separator: str = ";") -> str | None:
    return separator.join(dict.fromkeys(str(x) for x in items if x)) or None


def _ec_numbers(value: Any) -> Iterable[str]:
    if isinstance(value, dict):
        for k, v in value.items():
            yield from (x["value"] for x in v) if k == "ecNumbers" else _ec_numbers(v)
    elif isinstance(value, list):
        for v in value:
            yield from _ec_numbers(v)


def _texts(comment: Mapping[str, Any]) -> list[dict[str, Any]]:
    """The paragraphs of a comment. Diseases, cofactors and locations keep theirs under `note`."""
    return [*comment.get("texts", []), *comment.get("note", {}).get("texts", [])] if isinstance(comment.get("note", {}), dict) else comment.get("texts", [])


def comments(entry: Mapping[str, Any]) -> list[dict[str, Any]]:
    """One row per comment that says something in words: type, molecule (isoform or chain), text, PubMed identifiers."""
    out = []
    for c in entry.get("comments", []):
        kind, words = c["commentType"], [t["value"] for t in _texts(c)]
        if kind == "DISEASE" and "disease" in c:
            d = c["disease"]
            words.insert(0, f"{d['diseaseId']} ({d.get('acronym', '')}; {d.get('diseaseAccession', '')}): {d.get('description', '')}")
        elif kind == "CATALYTIC ACTIVITY":
            words.insert(0, c["reaction"]["name"])
        elif kind == "COFACTOR":
            words.insert(0, ", ".join(x["name"] for x in c.get("cofactors", [])))
        elif kind == "SUBCELLULAR LOCATION":
            words.insert(0, "; ".join(x["location"]["value"] for x in c.get("subcellularLocations", []) if "location" in x))
        elif kind == "BIOPHYSICOCHEMICAL PROPERTIES":
            words += [t["value"] for k in ("phDependence", "temperatureDependence", "redoxPotential") for t in c.get(k, {}).get("texts", [])]
            words += [t["value"] for t in c.get("kineticParameters", {}).get("note", {}).get("texts", [])]
        text = " ".join(w for w in words if w)
        if text:
            out.append(dict(protein=entry["primaryAccession"], type=kind, molecule=c.get("molecule"), text=text, pubmed=_join(sorted(_pubmed(c)))))
    return out


def _pubmed(value: Any) -> set[str]:
    if isinstance(value, dict):
        mine = {value["id"]} if value.get("source") == "PubMed" and "id" in value else set()
        return mine.union(*map(_pubmed, value.values()))
    return set().union(*map(_pubmed, value)) if isinstance(value, list) else set()


def record(entry: Mapping[str, Any]) -> dict[str, Any]:
    """The row of the table `protein` for one entry."""
    names, sequence, every = entry.get("proteinDescription", {}), entry["sequence"], entry.get("comments", [])
    of = lambda kind: [c for c in every if c["commentType"] == kind]
    words = lambda kind: _join((t["value"] for c in of(kind) for t in _texts(c)), " | ")
    links = lambda database: [x["id"] for x in entry.get("uniProtKBCrossReferences", []) if x["database"] == database]
    title = names.get("recommendedName") or (names.get("submissionNames") or [{}])[0]
    kinetics = of("BIOPHYSICOCHEMICAL PROPERTIES")
    features = [[f["type"], f["location"]["start"].get("value"), f["location"]["end"].get("value"),
                 f.get("ligand", {}).get("name") or f.get("description", "")] for f in entry.get("features", [])]
    return dict(
        id=entry["primaryAccession"], served=True, uniprot_id=entry.get("uniProtkbId"), reviewed="unreviewed" not in entry["entryType"],
        protein_existence=entry.get("proteinExistence"), annotation_score=entry.get("annotationScore"),
        secondary_accessions=_join(entry.get("secondaryAccessions", [])), protein_name=title.get("fullName", {}).get("value"),
        alt_names=_join(x.get("fullName", {}).get("value") for x in names.get("alternativeNames", [])),
        gene_symbol=(entry.get("genes") or [{}])[0].get("geneName", {}).get("value"), sequence=sequence["value"], length=sequence["length"],
        mass_da=sequence["molWeight"], seq_crc64=sequence["crc64"], seq_md5=sequence.get("md5"), ec=_join(sorted(set(_ec_numbers(names)))),
        function=words("FUNCTION"), catalytic_activity=_join((c["reaction"]["name"] for c in of("CATALYTIC ACTIVITY")), " | "),
        rhea=_join(sorted({x["id"] for c in of("CATALYTIC ACTIVITY") for x in c["reaction"].get("reactionCrossReferences", [])
                           if x["id"].startswith("RHEA:")})),
        cofactor_chebi=_join(sorted({x.get("cofactorCrossReference", {}).get("id", "") for c in of("COFACTOR") for x in c.get("cofactors", [])})),
        cofactor_name=_join(sorted({x["name"] for c in of("COFACTOR") for x in c.get("cofactors", [])})), subunit=words("SUBUNIT"),
        subcellular_location=_join((x["location"]["value"] for c in of("SUBCELLULAR LOCATION") for x in c.get("subcellularLocations", [])
                                    if "location" in x), " | "),
        pathway=words("PATHWAY"), activity_regulation=words("ACTIVITY REGULATION"),
        kinetics=json.dumps(kinetics, separators=(",", ":"), ensure_ascii=False) if kinetics else None,
        disease=_join((f"{c['disease']['diseaseId']} ({c['disease'].get('diseaseAccession', '')})" for c in of("DISEASE") if "disease" in c), " | "),
        keywords=_join(k["name"] for k in entry.get("keywords", [])), **{k: _join(links(v)) for k, v in CROSS_REFERENCES.items()},
        n_pdb=len(links("PDB")), features=json.dumps(features, separators=(",", ":"), ensure_ascii=False))


# ---------------------------------------------------------------- coordinates

def read_atoms(text: str) -> pd.DataFrame:
    """The atom table of an mmCIF file. Enough for AlphaFold and for the entries of PDB used here: no field holds a space."""
    start = text.index("loop_\n_atom_site.") + 6
    lines = text[start:text.index("\n#", start)].split("\n")
    names = [x.split(".", 1)[1].strip() for x in lines if x.startswith("_atom_site.")]
    rows = [x.split() for x in lines[len(names):] if x.startswith("ATOM")]
    if any(len(r) != len(names) for r in rows):
        raise ValueError("a row of atoms does not have one value per column")
    return pd.DataFrame(rows, columns=names)


def backbone(atoms: pd.DataFrame, place: np.ndarray, size: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(coordinates [size, 5, 3] of BACKBONE, value of the B column, code of RESIDUES). NaN where there is no atom (CB of glycine)."""
    xyz, b, aa = np.full((size, 5, 3), np.nan, np.float32), np.full(size, np.nan, np.float32), np.full(size, 22, np.uint8)
    which = atoms["label_atom_id"].map({n: i for i, n in enumerate(BACKBONE)})
    keep = which.notna().to_numpy()
    values = atoms.loc[keep, ["Cartn_x", "Cartn_y", "Cartn_z"]].to_numpy(dtype=np.float32)
    xyz[place[keep], which[keep].to_numpy(int)] = values
    b[place] = atoms["B_iso_or_equiv"].to_numpy(dtype=np.float32)
    code = {n: i for i, n in enumerate(RESIDUES)}
    aa[place] = atoms["label_comp_id"].map(code).fillna(22).to_numpy(np.uint8)
    return xyz, b, aa


def read_model(accession: str, sequence: str) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    """The AlphaFold model of a protein, or None if its residues are not those of the sequence."""
    atoms = read_atoms(gzip.decompress(D.alphafold_file(accession).read_bytes()).decode())
    place = atoms["label_seq_id"].to_numpy(dtype=int) - 1
    if place.max() + 1 != len(sequence):
        return None
    model = backbone(atoms, place, len(sequence))
    return model if "".join(LETTERS[i] for i in model[2]) == sequence else None


def measured_structures() -> tuple[dict[str, np.ndarray], pd.DataFrame]:
    """The chains of the measured structures of PAH, one after the other, and a table that says what each one is."""
    parts, rows = [], []
    for entry, title in MEASURED.items():
        path = raw_dir() / "PDB" / f"{entry}.cif"
        atoms = read_atoms(path.read_text())
        for chain, group in atoms[atoms["label_alt_id"].isin([".", "A"])].groupby("auth_asym_id", sort=True):
            number = group["auth_seq_id"].to_numpy(dtype=int)
            residues, place = np.unique(number, return_inverse=True)
            xyz, b, aa = backbone(group, place, len(residues))
            parts.append((xyz, b, aa, residues))
            rows.append(dict(entry=entry, chain=chain, protein="P00439", title=title, residues=len(residues), first=int(residues[0]),
                             last=int(residues[-1])))
    table = pd.DataFrame(rows)
    names = ("residue_xyz", "residue_b_factor", "residue_aa", "residue_number")
    out = {f"ragged/experimental/{n}": np.concatenate([p[i] for p in parts]) for i, n in enumerate(names)}
    out["ragged/experimental/residue_ptr"] = np.r_[0, np.cumsum(table["residues"])].astype(np.int64)
    return out, table


# ---------------------------------------------------------------- blocks

def run_unit(params: dict[str, Any], out_dir: Path, threads: int = 3) -> dict[str, Any]:
    """params: first, last (positions in the sorted accessions). Writes protein.parquet, comment.parquet and block.safetensors."""
    from safetensors.numpy import save_file

    from ..campaign import CheckFailed

    table, notes, tensors, checks = block(D.accessions()[params["first"]:params["last"]])
    failed = [k for k in ("broken_backbone",) if checks[k]]
    if failed:
        raise CheckFailed(failed, checks)
    table.to_parquet(out_dir / "protein.parquet", index=False, compression="zstd")
    notes.to_parquet(out_dir / "comment.parquet", index=False, compression="zstd")
    save_file(tensors, out_dir / "block.safetensors", metadata={"meta": json.dumps(params, sort_keys=True)})
    return {"files": ["protein.parquet", "comment.parquet", "block.safetensors"], "checks": checks}


def block(ids: Sequence[str]) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, np.ndarray], dict[str, Any]]:
    import h5py

    entries = read_entries(ids)
    no_model = {a for r in D.Store(D.alphafold_dir(), "models").records() for a in r["absent"]}
    rows, notes, models, other = [], [], [], []
    for a in ids:
        row = record(entries[a]) if a in entries else dict(id=a, served=False)
        model = None
        if a in entries:
            notes += comments(entries[a])
            if D.alphafold_file(a).exists():
                model = read_model(a, row["sequence"])
                other += [a] if model is None else []
            elif a not in no_model:
                raise RuntimeError(f"{a}: no model of AlphaFold on disk, and no record that there is none")
        models.append(model)
        rows.append(dict(row, has_structure=model is not None, plddt_mean=float(model[1].mean(dtype=np.float64)) if model else np.nan))
    size = [len(m[1]) if m else 0 for m in models]
    there = [m for m in models if m]
    empty = (np.zeros((0, 5, 3), np.float32), np.zeros(0, np.float32), np.zeros(0, np.uint8))
    tensors = {name: np.concatenate([m[i] for m in there]) if there else empty[i] for i, name in enumerate(("residue_xyz", "residue_plddt", "residue_aa"))}
    tensors["residue_ptr"] = np.r_[0, np.cumsum(size)].astype(np.int64)
    with h5py.File(raw_dir() / f"UniProt_{D.UNIPROT_RELEASE}" / "UP000005640_9606_per-protein.h5", "r") as f:
        vectors = [f[a][()].astype(np.float16) if a in f else np.full(1024, np.nan, np.float16) for a in ids]
    tensors["emb_prott5"] = np.stack(vectors)
    columns = list(record(next(iter(entries.values())))) + ["has_structure", "plddt_mean"]
    checks = dict(proteins=len(ids), entries=len(entries), not_served=sorted(set(ids) - set(entries)), models=len(there), other_sequence=other,
                  no_model=sorted(a for a, m in zip(ids, models) if m is None and a in entries and a not in other),
                  no_vector=[a for a, v in zip(ids, vectors) if np.isnan(v).any()], residues=int(sum(size)),
                  below_70=round(float((tensors["residue_plddt"] < 70).mean()), 4) if there else None,
                  broken_backbone=int(np.isnan(tensors["residue_xyz"][:, :4]).any((1, 2)).sum()), comments=len(notes))
    return (pd.DataFrame(rows, columns=columns), pd.DataFrame(notes, columns=["protein", "type", "molecule", "text", "pubmed"]), tensors, checks)


def load_part(folder: Path) -> Any:
    """The finished blocks as a part of the bundle; None while the set is not complete."""
    from safetensors.numpy import load_file

    blocks = [(pd.read_parquet(p.parent / "protein.parquet"), pd.read_parquet(p.parent / "comment.parquet"), load_file(p.parent / "block.safetensors"))
              for p in sorted(folder.glob("*/DONE.json"))]
    return to_part(blocks) if sum(len(b[0]) for b in blocks) == len(D.accessions()) else None


def to_part(blocks: Sequence[tuple[pd.DataFrame, pd.DataFrame, Mapping[str, np.ndarray]]]) -> Any:
    from .bundle import Part

    table = pd.concat([b[0] for b in blocks], ignore_index=True)
    join = lambda name: np.concatenate([b[2][name] for b in blocks])
    ptr = np.r_[0, np.cumsum(np.concatenate([np.diff(b[2]["residue_ptr"]) for b in blocks]))].astype(np.int64)
    loose, measured = measured_structures()
    return Part("proteins", nodes=[("protein", table)], arrays={("protein", "emb_prott5"): (table["id"].tolist(), join("emb_prott5"))},
                ragged={"residue": ("protein", table["id"].tolist(), ptr, {k: join(f"residue_{k}") for k in ("xyz", "plddt", "aa")})},
                tables=dict(protein_comment=pd.concat([b[1] for b in blocks], ignore_index=True), experimental_structure=measured), loose=loose,
                vocab=dict(residue_aa=RESIDUES, residue_xyz=BACKBONE),
                note=f"{int(table['served'].sum())} entries of UniProt, {int(table['has_structure'].sum())} models of AlphaFold")
