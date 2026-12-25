"""Structures of the compounds: protonation of the model, atoms, bonds, 3D coordinates and descriptors (RDKit).

    run_unit({"first": 0, "last": 100}, folder, threads=3)      one block of the 4,096 compounds, in the order of their identifiers
    load_part(parts_dir / "compounds")                          all the blocks, for the bundle; None while one is missing

A structure comes from the SMILES of Human-GEM. Its protons are moved only when the result has exactly the formula and the charge of
the model. Gaps are filled with acyl groups seen in the reactions of the model, then with MetaNetX, under the same condition; the rest
stays without structure. The coordinates are computed (ETKDGv3, then MMFF94s with dielectric constant 80), not measured.
Everything is bounded by attempts, never by seconds, so that a block gives the same files on a busy machine.
"""

from __future__ import annotations

import collections
import functools
import json
import multiprocessing as mp
import re
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, inchi
from rdkit.Chem import rdFingerprintGenerator, rdForceFieldHelpers as FF, rdMolDescriptors as RD
from rdkit.Chem.MolStandardize import rdMolStandardize

from .formula import parse_formula

RDLogger.DisableLog("rdApp.*")

SEED = 42
DIELECTRIC = 80.0            # without it, charged molecules fold on themselves
MAX_HEAVY = 200              # insulin (405) is a protein, not a small molecule: no 3D here
MAX_ATTEMPTS = 40            # of embedding, in each of the five ways of trying
GEOMETRY = ("none", "single atom at the origin", "ETKDGv3 and MMFF94s", "ETKDGv3 and UFF", "embedding only (unreliable)")
WHOLE = ("identical", "protons", "filled")   # exactly the formula and the charge of the model


def _patterns(rows: Iterable[tuple[str, str, float]]) -> list[tuple[str, Chem.Mol, float]]:
    return [(name, Chem.MolFromSmarts(smarts), pka) for name, smarts, pka in rows]


# (name, SMARTS with the proton site first, approximate pKa), strongest acid and strongest base first
ACIDS = _patterns([
    ("SO3H", "[OX2H1]S(=O)=O", -2), ("inorganic HA", "[F,Cl,Br,I;H1;D0]", -5), ("SeO4H", "[OX2H1][Se](=O)=O", 1.7),
    ("P-OH", "[OX2H1][PX4;!$(P[O-])]", 1.5), ("As-OH", "[OX2H1][As;!$([As][O-])]", 2.3),
    ("COOH", "[OX2H1]C(=O)[$(C=O),$(C[N+]),$(C[OX2])]", 2.8), ("COOH", "[OX2H1]C(=O)", 4.3), ("reductone", "[OX2H1]C(=C)C(=O)", 4.2),
    ("enol", "[OX2H1]C=CC=O", 5), ("HOO", "[OX2H1][O;D1]", 4.8), ("thioacid", "[SX2H1]C=O", 3.5), ("SeH", "[Se;H1,H2]", 4),
    ("urate NH", "[nX3H1]c(=O)[nX3H1]", 5.5), ("P-OH", "[OX2H1][PX4]", 6.5), ("SeO3H", "[OX2H1][Se]=O", 2.6), ("As-OH", "[OX2H1][As]", 7),
    ("H2S", "[SX2H2]", 7), ("NH+", "[N+;H1,H2,H3,H4]", 9.5), ("nH+", "[n+;H1]", 6), ("SH", "[SX2H1]", 8.5), ("phenol", "[OX2H1]c", 9.9),
    ("OH", "[OX2;H1,H2]", 14)])
BASES = _patterns([
    ("guanidine", "[NX2;H1,H0;!R;!$(N~[!#6;!#1])]=C([NX3])[NX3]", 12.5), ("amidine", "[NX2;H1,H0;!R]=C[NX3]", 11.5),
    ("amine", "[NX3;!$(N-C=[O,S,N]);!$(N-[a]);!$(N-[!#6;!#1]);!$(N-C=C)]", 9.8), ("O-", "[O-;!$([O-][C,S,P,N+,As]=O);!$([O-][P,As,S])]", 9.9),
    ("S-", "[S-,Se-]", 8.5), ("PO3--", "[O-]P[O-]", 6.5), ("imidazole", "[nX2]1c[nX3H1]cc1", 6.5), ("PO-", "[O-][PX4]", 1.5),
    ("COO-", "[O-]C=O", 4.3), ("aniline", "[NX3;H2]-a", 4.6), ("imine", "[NX2]=[CX3]", 7), ("ring N", "[nX2]", 5.2), ("any O-", "[O-]", 1)])
STRONG_ACIDS = [p for name, p, pka in ACIDS if pka <= 7 and name in ("SO3H", "P-OH", "COOH")]
STRONG_BASES = [p for _, p, _ in BASES[:3]]
METALS = {3, 11, 12, 19, 20, 25, 26, 27, 28, 29, 30, 42, 48, 56}

BY_HAND = {
    "MAM02441": ("[O-]/C=C/C=O", "enolate of malondialdehyde"),
    "MAM02357": ("C[C@@H]1O[C@H](O)[C@H](O[C@H]2OC(C(=O)[O-])=C[C@H](O)[C@H]2O)[C@H](O)[C@H]1O", "Na+ counterion removed")}
"""Two SMILES of the release that no rule can bring to the formula of the model."""

_ACYL = "[C:1](=[O:2])[O;-,H1:3]."
JOIN = {
    "cholesterol": _ACYL + "[OX2H1:4][CX4;R:5]>>[C:1](=[O:2])[O:4][C:5]", "CoA": _ACYL + "[SX2H1:4]>>[C:1](=[O:2])[S:4]",
    "glycine": _ACYL + "[NX4+,NX3;H2,H3:4][CH2:5][C:6](=[O:7])[O:8]>>[C:1](=[O:2])[NH;+0:4][C:5][C:6](=[O:7])[O:8]",
    "taurine": _ACYL + "[NX4+,NX3;H2,H3:4][CH2:5][CH2:6][S:7]>>[C:1](=[O:2])[NH;+0:4][C:5][C:6][S:7]",
    "L-carnitine": _ACYL + "[OX2H1:4][CX4:5]>>[C:1](=[O:2])[O:4][C:5]"}
"""How an acyl group joins each carrier."""
_JOIN = {name: AllChem.ReactionFromSmarts(s) for name, s in JOIN.items()}
_CUT = AllChem.ReactionFromSmarts("[C:1](=[O:2])[S:3][CH2][CH2][NH]C(=O)>>[C:1](=[O:2])[OH]")
_ACID = Chem.MolFromSmarts("[CX3](=O)[OX1-,OX2H1]")


# ---------------------------------------------------------------- protonation

def reprotonate(mol: Chem.Mol, change: int) -> Chem.Mol | None:
    """Take |change| protons from the strongest acids (change < 0) or give them to the strongest bases (change > 0)."""
    m, step = Chem.RWMol(mol), 1 if change > 0 else -1
    for _ in range(abs(int(change))):
        hits = next((h for _, p, _ in (ACIDS if change < 0 else BASES) if (h := m.GetSubstructMatches(p))), None)
        if hits is None:
            return None
        rank = list(Chem.CanonicalRankAtoms(m, breakTies=True))
        atom = m.GetAtomWithIdx(min(hits, key=lambda h: rank[h[0]])[0])
        hydrogens = atom.GetTotalNumHs()
        atom.SetFormalCharge(atom.GetFormalCharge() + step)
        atom.SetNumExplicitHs(max(0, hydrogens + step))
        atom.SetNoImplicit(True)
        try:
            Chem.SanitizeMol(m)
        except ValueError:
            return None
    return m.GetMol()


def zwitterion(mol: Chem.Mol) -> tuple[Chem.Mol, int]:
    """While a strong acid (pKa up to 7) and an amine or guanidine are both neutral, move one proton. Formula and charge stay."""
    if any(a.GetAtomicNum() in METALS for a in mol.GetAtoms()):
        return mol, 0
    for n in range(20):
        if not (any(mol.HasSubstructMatch(p) for p in STRONG_ACIDS) and any(mol.HasSubstructMatch(p) for p in STRONG_BASES)):
            return mol, n
        anion = reprotonate(mol, -1)
        moved = reprotonate(anion, 1) if anion is not None else None
        if moved is None:
            return mol, n
        mol = moved
    return mol, 20


def fit(smiles: str | None, formula: str | None, charge: int) -> tuple[Chem.Mol | None, str, str]:
    """(molecule in the protonation of the model, or as given; class; what was done)."""
    if not smiles:
        return None, "missing", ""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, "unparsable", ""
    for a in mol.GetAtoms():
        if a.GetAtomicNum():
            a.SetIsotope(0)      # the proton is written [1H+]
    moved = lambda n: f"zwitterion x{n}" if n else ""
    if any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
        z, n = zwitterion(mol)
        return z, "generic", moved(n)
    want = collections.Counter(parse_formula(formula)) if formula else collections.Counter()
    if not want or "R" in want or "X" in want:
        return mol, "model formula generic", ""
    have, q = _atoms(mol), Chem.GetFormalCharge(mol)
    if have == want and q == charge:
        z, n = zwitterion(mol)
        return z, "identical", moved(n)
    h_have, h_want = have.pop("H", 0), want.pop("H", 0)
    if have != want:
        return mol, "different", ""
    if h_have - h_want != q - charge:
        return mol, "hydrogens", ""
    want["H"] = h_want
    new = reprotonate(zwitterion(mol)[0], charge - q)
    if new is not None and Chem.GetFormalCharge(new) == charge and _atoms(new) == +want:
        return zwitterion(new)[0], "protons", f"{charge - q:+d} H+"
    return mol, "protons unresolved", ""


def _atoms(mol: Chem.Mol) -> collections.Counter:
    return collections.Counter(parse_formula(re.sub(r"[+-]\d*$", "", RD.CalcMolFormula(mol))))


# ---------------------------------------------------------------- the structure of every compound

class Structures:
    """The molecule of each compound, worked out when it is asked for: a gap needs only its neighbours in the reactions."""

    def __init__(self, compound: pd.DataFrame, reactions: Mapping[str, Sequence[set[str]]], outside: Mapping[str, Sequence[str]] | None = None):
        """compound: id, name, formula, charge, metSmiles. reactions: the compounds of every reaction of each compound."""
        self.row = {r["id"]: r for r in compound[["id", "name", "formula", "charge", "metSmiles"]].to_dict("records")}
        self.reactions, self.outside = reactions, outside or {}
        first = compound.drop_duplicates("name").set_index("name")["id"]
        self.carrier = {name: first[name] for name in JOIN}
        self.given = functools.cache(self._given)
        self.of = functools.cache(self._of)

    def _given(self, compound: str) -> tuple[Chem.Mol | None, str, str, str]:
        r = self.row[compound]
        smiles, why = BY_HAND.get(compound, (r["metSmiles"], ""))
        mol, kind, how = fit(smiles, r["formula"], int(r["charge"]))
        return mol, kind, why or how, "Human-GEM metSmiles" if smiles else ""

    def _of(self, compound: str) -> tuple[Chem.Mol | None, str, str, str]:
        """(molecule, class, what was done, source)."""
        found = self.given(compound)
        if found[0] is not None or self.row[compound]["metSmiles"]:
            return found
        return self._from_reactions(compound) or self._from_outside(compound) or found

    def _from_reactions(self, compound: str) -> tuple[Chem.Mol, str, str, str] | None:
        """Join the acyl group of a neighbour to cholesterol, CoA, glycine, taurine or carnitine. The answer must be unique."""
        formula = self.row[compound]["formula"]
        want = parse_formula(formula) if formula else {}
        if not want or {"R", "X", "Y"} & set(want):
            return None
        carbons = lambda c: parse_formula(self.row[c]["formula"] or "").get("C", 0)
        near = {b for members in self.reactions.get(compound, ()) if len(members) <= 14 for b in members if b != compound}
        answers: dict[str, tuple[Chem.Mol, str]] = {}
        for b in sorted(near):
            mol, kind, _, _ = self.given(b)
            if kind not in ("identical", "protons"):
                continue
            acyls = ([mol] if mol.HasSubstructMatch(_ACID) else []) + [Chem.MolFromSmiles(s) for s in _products(_CUT, (mol,))]
            for name, carrier in self.carrier.items():
                if b == carrier or carbons(compound) <= carbons(carrier):
                    continue
                for acyl in acyls:
                    for smiles in _products(_JOIN[name], (acyl, self.given(carrier)[0])):
                        new, kind, _ = fit(smiles, formula, int(self.row[compound]["charge"]))
                        if kind in ("identical", "protons"):
                            answers[Chem.MolToSmiles(new)] = (new, name)
        if len(answers) != 1:
            return None
        mol, name = next(iter(answers.values()))
        return mol, "filled", "acyl + " + name, "reactions of the model"

    def _from_outside(self, compound: str) -> tuple[Chem.Mol, str, str, str] | None:
        for smiles in self.outside.get(compound, ()):
            mol, kind, how = fit(smiles, self.row[compound]["formula"], int(self.row[compound]["charge"]))
            if kind in ("identical", "protons"):
                return mol, "filled", how, "MetaNetX"
        return None


def _products(reaction: Any, reagents: tuple[Chem.Mol, ...]) -> list[str]:
    out = set()
    for product in reaction.RunReactants(reagents):
        try:
            Chem.SanitizeMol(product[0])
            out.add(Chem.MolToSmiles(product[0]))
        except ValueError:
            pass
    return sorted(out)


def load_structures() -> Structures:
    """From the release on disk, and the SMILES of MetaNetX if they were downloaded."""
    from . import core as C, download as D

    core = C.build_core(C.read_sources())
    form = np.array(core.nodes["compound"]["id"], object)[core.edges[C.FORM_OF]["edge_index"][1]]
    members = collections.defaultdict(set)
    for key, metabolite in ((C.SUBSTRATE, 0), (C.PRODUCT, 1)):
        e = core.edges[key]["edge_index"]
        for m, r in zip(e[metabolite], e[1 - metabolite]):
            members[r].add(form[m])
    of = collections.defaultdict(list)
    for r in sorted(members):
        for c in members[r]:
            of[c].append(members[r])
    return Structures(core.nodes["compound"], of, D.metanetx_smiles())


# ---------------------------------------------------------------- 3D and descriptors of one molecule

def _stereo(mol: Chem.Mol) -> tuple[dict[int, str], dict[int, str]]:
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return ({a.GetIdx(): a.GetProp("_CIPCode") for a in mol.GetAtoms() if a.HasProp("_CIPCode")},
            {b.GetIdx(): str(b.GetStereo()) for b in mol.GetBonds() if str(b.GetStereo()) in ("STEREOE", "STEREOZ")})


def embed(mol: Chem.Mol) -> tuple[Chem.Mol, set[int], int, bool, bool | None]:
    """(molecule with hydrogens and one conformer, atoms that cap an R group, code of GEOMETRY, converged, stereochemistry kept).

    An R group is a methyl only while the coordinates are computed."""
    x = Chem.RWMol(mol)
    caps = [a.GetIdx() for a in x.GetAtoms() if a.GetAtomicNum() == 0]
    for i in caps:
        atom = x.GetAtomWithIdx(i)
        atom.SetAtomicNum(6)
        atom.SetIsotope(0)
        atom.SetFormalCharge(0)
        atom.SetNoImplicit(False)
    Chem.SanitizeMol(x)
    y = Chem.AddHs(x.GetMol())
    if y.GetNumAtoms() == 1:
        point = Chem.Conformer(1)
        point.Set3D(True)
        y.AddConformer(point)
        return y, set(caps), 1, True, None
    y.RemoveAllConformers()
    if mol.GetNumHeavyAtoms() > MAX_HEAVY or not _place(y):
        y.RemoveAllConformers()
        return y, set(caps), 0, False, None
    code, converged = _relax(y)
    before = _stereo(Chem.Mol(y))
    after = Chem.Mol(y)
    Chem.AssignStereochemistryFrom3D(after, replaceExistingTags=True)
    kept = all(a.get(i) == v for a, b in zip(_stereo(after), before) for i, v in b.items())
    return y, set(caps), code, converged, kept


def _place(mol: Chem.Mol) -> bool:
    for attempt in range(5):
        p = AllChem.ETKDGv3()
        p.randomSeed, p.numThreads, p.maxIterations = SEED + attempt, 1, MAX_ATTEMPTS
        p.useRandomCoords, p.useMacrocycleTorsions = attempt > 0, True
        if attempt >= 3:
            p.ignoreSmoothingFailures, p.useExpTorsionAnglePrefs = True, False
        try:
            if AllChem.EmbedMolecule(mol, p) >= 0:
                return True
        except (RuntimeError, ValueError):
            pass
    return False


def _relax(mol: Chem.Mol) -> tuple[int, bool]:
    if FF.MMFFHasAllMoleculeParams(mol):
        p = FF.MMFFGetMoleculeProperties(mol, "MMFF94s")
        p.SetMMFFDielectricConstant(DIELECTRIC)
        code, field = 2, FF.MMFFGetMoleculeForceField(mol, p)
    elif FF.UFFHasAllMoleculeParams(mol):
        code, field = 3, FF.UFFGetMoleculeForceField(mol)
    else:
        return 4, False
    field.Initialize()
    return code, any(field.Minimize(maxIts=500) == 0 for _ in range(10))


_HYBRID = {"SP": 1, "SP2": 2, "SP3": 3, "SP2D": 4, "SP3D": 5, "SP3D2": 6}
_CHIRAL = {"CHI_TETRAHEDRAL_CW": 1, "CHI_TETRAHEDRAL_CCW": 2}
_ORDER = {"SINGLE": 1, "DOUBLE": 2, "TRIPLE": 3, "AROMATIC": 4, "DATIVE": 5}
_CISTRANS = {"STEREOZ": 1, "STEREOE": 2, "STEREOCIS": 1, "STEREOTRANS": 2}
ATOM_COLUMNS = ("z", "formal_charge", "is_aromatic", "hybridisation", "chirality", "num_h", "is_cap")
BOND_COLUMNS = ("order", "stereo", "is_conjugated", "in_ring")
EMPTY = {"atom_feat": np.zeros((0, 7), np.int16), "atom_pos": np.zeros((0, 3), np.float32), "atom_partial_charge": np.zeros(0, np.float32),
         "bond_ends": np.zeros((0, 2), np.int32), "bond_feat": np.zeros((0, 4), np.int8)}


ROW = ("geometry", "converged", "stereo_kept", "smiles", "inchikey", "mw_structure", "exact_mass", "logp_neutral", "n_carbon_structure",
       "n_heavy_structure", "structure_charge", "tpsa", "hbd", "hba", "rotatable", "rings", "aromatic_rings", "fsp3", "stereo_centres",
       "stereo_undefined")


def describe_molecule(binary: bytes) -> tuple[dict[str, np.ndarray], np.ndarray, dict[str, Any]]:
    """(arrays of atoms and bonds, packed fingerprint, row of the table) of one molecule."""
    mol = Chem.Mol(binary)
    y, caps, code, converged, kept = embed(mol)
    left_out = {h.GetIdx() for i in caps for h in y.GetAtomWithIdx(i).GetNeighbors() if h.GetAtomicNum() == 1}
    keep = [i for i in range(y.GetNumAtoms()) if i not in left_out]
    new = {i: k for k, i in enumerate(keep)}
    charges = np.full(y.GetNumAtoms(), np.nan)
    if FF.MMFFHasAllMoleculeParams(y):
        p = FF.MMFFGetMoleculeProperties(y, "MMFF94s")
        charges = np.array([p.GetMMFFPartialCharge(i) for i in range(y.GetNumAtoms())])
    elif y.GetNumAtoms() == 1:
        charges = np.array([float(Chem.GetFormalCharge(y))])
    atoms = []
    for a in (y.GetAtomWithIdx(i) for i in keep):
        cap = a.GetIdx() in caps
        hydrogens = sum(b.GetAtomicNum() == 1 for b in a.GetNeighbors()) + a.GetTotalNumHs()
        atoms.append([0 if cap else a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsAromatic(), _HYBRID.get(str(a.GetHybridization()), 0),
                      _CHIRAL.get(str(a.GetChiralTag()), 0), 0 if cap else hydrogens, cap])
    bonds = [b for b in y.GetBonds() if b.GetBeginAtomIdx() in new and b.GetEndAtomIdx() in new]
    arrays = {
        "atom_feat": np.array(atoms, np.int16).reshape(-1, 7),
        "atom_pos": y.GetConformer().GetPositions()[keep].astype(np.float32) if code else np.full((len(keep), 3), np.nan, np.float32),
        "atom_partial_charge": charges[keep].astype(np.float32),
        "bond_ends": np.array([[new[b.GetBeginAtomIdx()], new[b.GetEndAtomIdx()]] for b in bonds], np.int32).reshape(-1, 2),
        "bond_feat": np.array([[_ORDER.get(str(b.GetBondType()), 0), _CISTRANS.get(str(b.GetStereo()), 0), b.GetIsConjugated(), b.IsInRing()]
                               for b in bonds], np.int8).reshape(-1, 4)}
    bits = _fingerprint().GetFingerprintAsNumPy(mol) > 0
    return arrays, np.packbits(bits), dict(geometry=code, converged=converged, stereo_kept=kept, **_descriptors(mol, bool(caps)))


@functools.cache
def _fingerprint() -> Any:
    return rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)


def _descriptors(mol: Chem.Mol, generic: bool) -> dict[str, Any]:
    """An R group has no mass and no lipophilicity: those three stay unknown. Phosphorus is not counted as a stereocentre."""
    try:
        neutral = rdMolStandardize.Uncharger(canonicalOrder=True).uncharge(mol)
    except (RuntimeError, ValueError):
        neutral = mol
    centres = [mark for i, mark in Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
               if mol.GetAtomWithIdx(i).GetAtomicNum() != 15]
    return dict(
        smiles=Chem.MolToSmiles(mol), inchikey=None if generic else inchi.MolToInchiKey(mol) or None,
        mw_structure=np.nan if generic else Descriptors.MolWt(mol), exact_mass=np.nan if generic else Descriptors.ExactMolWt(mol),
        logp_neutral=np.nan if generic else Crippen.MolLogP(neutral), n_carbon_structure=sum(a.GetAtomicNum() == 6 for a in mol.GetAtoms()),
        n_heavy_structure=mol.GetNumHeavyAtoms(), structure_charge=Chem.GetFormalCharge(mol), tpsa=RD.CalcTPSA(mol), hbd=RD.CalcNumHBD(mol),
        hba=RD.CalcNumHBA(mol), rotatable=RD.CalcNumRotatableBonds(mol), rings=RD.CalcNumRings(mol),
        aromatic_rings=RD.CalcNumAromaticRings(mol), fsp3=RD.CalcFractionCSP3(mol), stereo_centres=len(centres),
        stereo_undefined=sum(mark == "?" for mark in centres))


# ---------------------------------------------------------------- blocks

def run_unit(params: dict[str, Any], out_dir: Path, threads: int = 3) -> dict[str, Any]:
    """params: first, last (positions in the sorted identifiers). Writes block.parquet and block.safetensors."""
    from safetensors.numpy import save_file

    from ..campaign import CheckFailed

    structures = load_structures()
    table, tensors = block(structures, sorted(structures.row)[params["first"]:params["last"]], threads)
    checks = _check_block(table, tensors, structures)
    failed = [k for k in ("wrong_atoms", "bad_positions") if checks[k]]
    if failed:
        raise CheckFailed(failed, checks)
    table.to_parquet(out_dir / "block.parquet", index=False, compression="zstd")
    save_file(tensors, out_dir / "block.safetensors", metadata={"meta": json.dumps(dict(params, seed=SEED), sort_keys=True)})
    return {"files": ["block.parquet", "block.safetensors"], "checks": checks}


def block(structures: Structures, ids: Sequence[str], threads: int = 1) -> tuple[pd.DataFrame, dict[str, np.ndarray]]:
    """The table and the arrays of these compounds, in this order."""
    found = {c: structures.of(c) for c in ids}
    jobs = {Chem.MolToSmiles(m): m.ToBinary() for m, *_ in found.values() if m is not None}
    order = sorted(jobs, key=lambda s: (-len(jobs[s]), s))       # the long ones first, so that no process is left alone at the end
    if threads > 1 and len(order) > 1:
        with mp.get_context("spawn").Pool(threads) as pool:
            done = dict(zip(order, pool.map(describe_molecule, [jobs[s] for s in order], chunksize=1)))
    else:
        done = {s: describe_molecule(jobs[s]) for s in order}
    rows, parts, prints = [], {name: [] for name in EMPTY}, []
    for c, (mol, kind, how, source) in found.items():
        arrays, bits, row = done[Chem.MolToSmiles(mol)] if mol is not None else (EMPTY, np.zeros(256, np.uint8), {})
        rows.append(dict(id=c, structure_class=kind, structure_action=how or None, structure_source=source or None, **row))
        prints.append(bits)
        for name in EMPTY:
            parts[name].append(arrays[name])
    tensors = {name: np.concatenate(p) for name, p in parts.items()}
    tensors["morgan"] = np.stack(prints)
    for what in ("atom", "bond"):
        tensors[f"{what}_ptr"] = np.r_[0, np.cumsum([len(a) for a in parts[f"{what}_feat"]])].astype(np.int64)
    return pd.DataFrame(rows, columns=["id", "structure_class", "structure_action", "structure_source", *ROW]), tensors


def _check_block(table: pd.DataFrame, tensors: Mapping[str, np.ndarray], structures: Structures) -> dict[str, Any]:
    periodic = Chem.GetPeriodicTable()
    ptr, wrong, bad, long = tensors["atom_ptr"], [], [], []
    has = table["smiles"].notna()
    for i in np.flatnonzero(has):
        atom, pos = tensors["atom_feat"][ptr[i]:ptr[i + 1]], tensors["atom_pos"][ptr[i]:ptr[i + 1]]
        r = structures.row[table["id"][i]]
        if table["structure_class"][i] in WHOLE:
            count = collections.Counter(periodic.GetElementSymbol(int(z)) for z in atom[:, 0])
            if count != collections.Counter(parse_formula(r["formula"])) or atom[:, 1].sum() != r["charge"]:
                wrong.append(table["id"][i])
        if np.isfinite(pos).all() != (table["geometry"][i] > 0):
            bad.append(table["id"][i])
        elif table["geometry"][i] > 1:
            a, b = tensors["bond_ends"][tensors["bond_ptr"][i]:tensors["bond_ptr"][i + 1]].T
            if np.linalg.norm(pos[a] - pos[b], axis=1).max() > 2.5:
                long.append(table["id"][i])
    kinds = table["structure_class"].value_counts().to_dict()
    named = lambda column: table["id"][table[column].eq(False) & has].tolist()
    return dict(compounds=len(table), structures=int(has.sum()), with_3d=int((table["geometry"] > 0).sum()), classes=kinds,
                not_converged=named("converged"), stereo_lost=named("stereo_kept"), long_bonds=long, wrong_atoms=wrong, bad_positions=bad)


def load_part(folder: Path) -> Any:
    """The finished blocks as a part of the bundle; None while the set is not complete."""
    from safetensors.numpy import load_file

    from . import core as C

    blocks = [(pd.read_parquet(p.parent / "block.parquet"), load_file(p.parent / "block.safetensors")) for p in sorted(folder.glob("*/DONE.json"))]
    path = C.MODEL_TABLES["metabolite"]
    total = C.read_table((C.release_dir() / path).read_bytes(), path)["metsNoComp"].nunique()
    return to_part(blocks) if sum(len(table) for table, _ in blocks) == total else None


def to_part(blocks: Sequence[tuple[pd.DataFrame, Mapping[str, np.ndarray]]]) -> Any:
    from .bundle import Part

    table = pd.concat([t for t, _ in blocks], ignore_index=True)
    join = lambda name: np.concatenate([a[name] for _, a in blocks])
    ptr = lambda what: np.r_[0, np.cumsum(np.concatenate([np.diff(a[f"{what}_ptr"]) for _, a in blocks]))].astype(np.int64)
    ids, has = table["id"].tolist(), table["smiles"].notna().to_numpy()
    return Part("compounds", nodes=[("compound", table)],
                arrays={("compound", "morgan"): (table["id"][has].tolist(), join("morgan")[has])},
                ragged={"atom": ("compound", ids, ptr("atom"), {k: join(f"atom_{k}") for k in ("feat", "pos", "partial_charge")}),
                        "bond": ("compound", ids, ptr("bond"), {k: join(f"bond_{k}") for k in ("ends", "feat")})},
                vocab=dict(atom_feat=ATOM_COLUMNS, bond_feat=BOND_COLUMNS, geometry=GEOMETRY),
                note=f"{has.sum()} structures, {(table['geometry'] > 0).sum()} in 3D")


# ---------------------------------------------------------------- check of the bundle

def rebuild(atom: np.ndarray, pos: np.ndarray, ends: np.ndarray, bond: np.ndarray) -> Chem.Mol:
    """The molecule from the arrays alone, with the stereochemistry that its coordinates show."""
    kinds = {v: getattr(Chem.BondType, k) for k, v in _ORDER.items()}
    m = Chem.RWMol()
    for z, charge, aromatic, *_ in atom.tolist():
        a = Chem.Atom(z)
        a.SetFormalCharge(charge)
        a.SetIsAromatic(bool(aromatic))
        a.SetNoImplicit(True)
        m.AddAtom(a)
    for (a, b), (order, *_) in zip(ends.tolist(), bond.tolist()):
        m.AddBond(a, b, kinds.get(order, Chem.BondType.UNSPECIFIED))
        m.GetBondBetweenAtoms(a, b).SetIsAromatic(order == 4)
    shape = Chem.Conformer(len(atom))
    shape.Set3D(True)
    for i, xyz in enumerate(pos.tolist()):
        shape.SetAtomPosition(i, xyz)
    mol = m.GetMol()
    mol.AddConformer(shape)
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    return Chem.RemoveHs(mol)


def compare_structures(g: Any) -> tuple[bool, str]:
    """Every structure against the SMILES of its own row in Human-GEM, and the arrays against the stored SMILES: same skeleton, and
    the same configuration wherever the SMILES gives one. This is what finds two exchanged isomers."""
    table, s = g.table("compound"), g.structures
    ap, bp = s["ragged/compound/atom_ptr"], s["ragged/compound/bond_ptr"]
    kept = g.num["node/compound/stereo_kept"]
    source = wrong = compared = 0
    for i in np.flatnonzero(table["smiles"].notna()):
        stored = Chem.MolFromSmiles(table["smiles"][i])
        if table["structure_source"][i] == "Human-GEM metSmiles":
            smiles = BY_HAND.get(table["id"][i], (table["metSmiles"][i],))[0]
            mol = fit(smiles, table["formula"][i], int(g.num["node/compound/charge"][i]))[0]
            source += Chem.MolToSmiles(mol) != table["smiles"][i]
        a, b = slice(ap[i], ap[i + 1]), slice(bp[i], bp[i + 1])
        pos = s["ragged/compound/atom_pos"][a]
        if not np.isfinite(pos).all():
            continue
        compared += 1
        try:
            mol = rebuild(s["ragged/compound/atom_feat"][a], pos, s["ragged/compound/bond_ends"][b], s["ragged/compound/bond_feat"][b])
        except ValueError:
            wrong += 1
            continue
        same = mol.GetNumAtoms() == stored.GetNumAtoms() and mol.GetNumBonds() == stored.GetNumBonds()
        wrong += not (same and mol.HasSubstructMatch(stored, useChirality=bool(kept[i] == 1)))
    return source == 0 and wrong == 0, f"{compared} rebuilt from atoms and coordinates, {wrong} wrong; {source} differ from Human-GEM"
