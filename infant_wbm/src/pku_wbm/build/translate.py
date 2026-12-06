"""Human-GEM model v0: an infant whole-body model re-expressed in Human-GEM v2.1.1 terms.

The whole-body structure (organs, biofluids, diet, excretion, organ biomass, coupling, every bound) stays the one of
the Recon3D/Harvey infant model. What changes:

* metabolites: VMH IDs become Human-GEM IDs (`Liver_phe_L[c]` -> `Liver_MAM02724[c]`, `phe_L[bc]` -> `MAM02724[bc]`)
  through Human-GEM's own `metRecon3DID`/`metBiGGID` annotations; VMH metabolites that Human-GEM merges are merged;
  metabolites without a counterpart keep their VMH name;
* organ reactions with a Human-GEM counterpart (`rxnRecon3DID`/`rxnBiGGID`) take its gene rule (Ensembl) and, where
  the two stoichiometries differ, Human-GEM's stoichiometry (see `replace`); reaction IDs, orientation and bounds
  are kept, so the day-model builder, the coupling matrix and the analyses work unchanged;
* other gene rules are converted from Entrez to Ensembl IDs.

Each organ reaction gets a class (`rxnTranslation`):

    identical        same stoichiometry (also when Human-GEM writes it reversed or scaled)
    protons          differs only in H+; Human-GEM's stoichiometry is taken (replace = "protons" or "all")
    replaced         other differences; Human-GEM's stoichiometry is taken (replace = "all") if every metabolite
                     it needs exists in the organ
    kept             other differences, our stoichiometry kept (replace != "all", or a metabolite is absent)
    no counterpart   organ reaction without a Human-GEM ID
    emptied          converts two VMH metabolites that Human-GEM treats as one (nothing left after the merge)
    layer            organ exchange/transport to a biofluid, biomass and other whole-body reactions

`gate_gene` then closes a gene's reactions in the organs where the gene is not expressed (HPA consensus nTPM).
"""

from __future__ import annotations

import collections
import copy
import re
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp

from ..io.matlab import CbModel, to_str_list
from ..paths import raw_dir

ORGAN_COMPS = frozenset("cemrglxni")
PROTON = "MAM02039"
PAH_GENE = "ENSG00000171759"
_SPLIT = re.compile(r"[;,\s]+")
_MET = re.compile(r"^(.*)\[([^\]]+)\]$")

# Harvey organ -> HPA v26 consensus tissue (for expression gating)
HPA_TISSUE = {
    "Adipocytes": "adipose tissue", "Agland": "adrenal gland", "Brain": "cerebral cortex", "Breast": "breast",
    "Cervix": "cervix", "Colon": "colon", "Gall": "gallbladder", "Heart": "heart muscle", "Kidney": "kidney",
    "Liver": "liver", "Lung": "lung", "Muscle": "skeletal muscle", "Ovary": "ovary", "Pancreas": "pancreas",
    "Prostate": "prostate", "Pthyroidgland": "parathyroid gland", "Retina": "retina", "Scord": "spinal cord",
    "Skin": "skin", "Spleen": "spleen", "Stomach": "stomach", "Testis": "testis", "Thyroidgland": "thyroid gland",
    "Urinarybladder": "urinary bladder", "Uterus": "endometrium", "sIEC": "small intestine",
}


@dataclass
class HumanGEM:
    version: str
    rxns: list[str]
    mets: list[str]                       # MAMxxxxx + compartment letter
    S: sp.csc_matrix
    lb: np.ndarray
    ub: np.ndarray
    gr_rules: list[str]
    met2mam: dict[str, str]               # VMH/Recon3D metabolite ID (no compartment) -> MAM ID
    ambiguous_mets: dict[str, list[str]]  # VMH IDs annotated on several MAM IDs (the first is used)
    rxn2mar: dict[str, list[str]]         # VMH/Recon3D reaction ID -> MAR IDs
    entrez2ensg: dict[str, str]
    _cols: dict = field(default_factory=dict, repr=False)

    def __post_init__(self) -> None:
        self.rxn_index = {r: i for i, r in enumerate(self.rxns)}

    def column(self, mar: str) -> dict[tuple[str, str], float]:
        """{(MAM ID, compartment): coefficient} of one reaction."""
        if mar not in self._cols:
            j = self.rxn_index[mar]
            lo, hi = self.S.indptr[j], self.S.indptr[j + 1]
            self._cols[mar] = {(self.mets[i][:-1], self.mets[i][-1]): float(v)
                               for i, v in zip(self.S.indices[lo:hi], self.S.data[lo:hi])}
        return self._cols[mar]

    def mam(self, vmh: str) -> str | None:
        return self.met2mam.get(vmh)


def load_human_gem(root: Path | None = None) -> HumanGEM:
    root = Path(root) if root else raw_dir() / "Human-GEM"
    d = sio.loadmat(root / "model" / "Human-GEM.mat", squeeze_me=True, struct_as_record=False)
    h = d[[k for k in d if not k.startswith("__")][0]]
    rt = pd.read_csv(root / "model" / "reactions.tsv", sep="\t", dtype=str).fillna("")
    mt = pd.read_csv(root / "model" / "metabolites.tsv", sep="\t", dtype=str).fillna("")
    gt = pd.read_csv(root / "model" / "genes.tsv", sep="\t", dtype=str).fillna("")

    cand: dict[str, list[str]] = collections.defaultdict(list)
    for column, norm in (("metRecon3DID", lambda x: x), ("metBiGGID", lambda x: x.replace("__", "_"))):
        seen_here: dict[str, list[str]] = collections.defaultdict(list)
        for mam, ids in zip(mt.metsNoComp, mt[column]):
            for x in filter(None, _SPLIT.split(ids)):
                if mam not in seen_here[norm(x)]:
                    seen_here[norm(x)].append(mam)
        for vmh, mams in seen_here.items():  # the Recon3D annotation wins over the BiGG one
            if vmh not in cand:
                cand[vmh] = sorted(mams)
    rxn2mar: dict[str, list[str]] = collections.defaultdict(list)
    for mar, a, b in zip(rt.rxns, rt.rxnRecon3DID, rt.rxnBiGGID):
        for x in filter(None, _SPLIT.split(a + ";" + b)):
            if mar not in rxn2mar[x]:
                rxn2mar[x].append(mar)
    entrez = {}
    for ensg, ids in zip(gt.genes, gt.geneEntrezID):
        for x in filter(None, _SPLIT.split(ids)):
            entrez.setdefault(x, ensg)
    return HumanGEM(version=(root / "version.txt").read_text().strip(), rxns=to_str_list(h.rxns),
                    mets=to_str_list(h.mets), S=sp.csc_matrix(h.S), lb=np.asarray(h.lb, float).ravel(),
                    ub=np.asarray(h.ub, float).ravel(), gr_rules=to_str_list(h.grRules),
                    met2mam={k: v[0] for k, v in cand.items()},
                    ambiguous_mets={k: v for k, v in cand.items() if len(v) > 1}, rxn2mar=dict(rxn2mar),
                    entrez2ensg=entrez)


# ---------------------------------------------------------------- names

def organ_prefixes(mets: list[str], min_mets: int = 200) -> set[str]:
    """Organ names: prefixes (text before the first underscore) carried by many metabolites."""
    n = collections.Counter(x.split("_", 1)[0] for x in mets if "_" in x)
    return {p for p, k in n.items() if k > min_mets}


def split_met(met: str, organs: set[str]) -> tuple[str, str, str]:
    """(organ or "", metabolite ID, compartment or "")."""
    mm = _MET.match(met)
    base, comp = (mm.group(1), mm.group(2)) if mm else (met, "")
    organ, _, rest = base.partition("_")
    return (organ, rest, comp) if organ in organs and rest else ("", base, comp)


def translate_rule(rule: str, entrez2ensg: dict[str, str]) -> str:
    """Entrez tokens (5053.1) of a Recon3D gene rule as Ensembl IDs; unknown genes become entrez:<id>."""
    return re.sub(r"\b(\d+)\.\d+\b", lambda g: entrez2ensg.get(g.group(1), f"entrez:{g.group(1)}"), rule or "")


# ---------------------------------------------------------------- stoichiometry comparison

def _ratio(a: dict, b: dict, tol: float = 1e-9) -> float | None:
    """s with a = s·b, or None."""
    if a.keys() != b.keys() or not a:
        return None
    k0 = next(iter(a))
    s = a[k0] / b[k0]
    return s if all(abs(a[k] - s * b[k]) <= tol * max(1.0, abs(a[k])) for k in a) else None


def _relation(ours: dict, theirs: dict, protons: set) -> tuple[str, float]:
    """("identical" | "protons" | "different", s): ours ≈ s·theirs (for "different", s is the orientation ±1)."""
    s = _ratio(ours, theirs)
    if s is not None:
        return "identical", s
    a = {k: v for k, v in ours.items() if k not in protons}
    b = {k: v for k, v in theirs.items() if k not in protons}
    s = _ratio(a, b)
    if s is not None:
        return "protons", s
    dot = sum(v * b[k] for k, v in a.items() if k in b)
    return "different", (-1.0 if dot < 0 else 1.0)


_RANK = {"identical": 0, "protons": 1, "different": 2}


# ---------------------------------------------------------------- the translation

def translate_wbm(model: CbModel, hg: HumanGEM, replace: str = "protons",
                  organs: set[str] | None = None) -> tuple[CbModel, dict]:
    """The model in Human-GEM terms (see the module docstring) and a report of what changed.

    replace: "none" keeps every stoichiometry, "protons" (default) takes Human-GEM's where only H+ differs, "all"
    also where other metabolites or coefficients differ (if the organ has every metabolite Human-GEM's version
    needs). On the infant day models "protons" keeps the growth optimum and "all" makes the model infeasible, so
    finding which of those reactions can take Human-GEM's version is left to the second pass.
    organs: the organ prefixes (default: found from the metabolite names).
    """
    if replace not in ("none", "protons", "all"):
        raise ValueError(replace)
    organs = set(organs) if organs is not None else organ_prefixes(model.mets)
    parts = [split_met(x, organs) for x in model.mets]

    # --- metabolites: new names, merged rows
    new_names, first, group = [], [], np.empty(model.n_mets, int)
    index: dict[str, int] = {}
    for i, (organ, base, comp) in enumerate(parts):
        mam = hg.mam(base) if comp else None
        name = model.mets[i] if mam is None else (f"{organ}_{mam}[{comp}]" if organ else f"{mam}[{comp}]")
        if name not in index:
            index[name] = len(new_names)
            new_names.append(name)
            first.append(i)
        group[i] = index[name]
    n_new = len(new_names)
    merged = collections.Counter(group)
    merged_rows = {new_names[g]: [model.mets[i] for i in np.flatnonzero(group == g)] for g, k in merged.items() if k > 1}
    b, csense = np.asarray(model.b, float), np.asarray(model.csense)
    for name, olds in merged_rows.items():
        idx = [model.met_index[o] for o in olds]
        if np.any(b[idx] != 0) or len(set(csense[idx])) > 1:
            raise ValueError(f"cannot merge {olds}: rows differ in b or sense")
    P = sp.csr_matrix((np.ones(model.n_mets), (group, np.arange(model.n_mets))), shape=(n_new, model.n_mets))
    S = (P @ model.S.tocsc()).tocsc()
    S.sum_duplicates()
    S.eliminate_zeros()

    # --- reactions
    old_rules = model.str_field("grRules") or [""] * model.n_rxns
    rules = [translate_rule(r, hg.entrez2ensg) for r in old_rules]
    cls = ["layer"] * model.n_rxns
    mar_of = [""] * model.n_rxns
    new_cols: dict[int, dict[int, float]] = {}
    met_organ = np.array([p[0] for p in parts], dtype=object)[first]
    met_comp = np.array([p[2] for p in parts], dtype=object)[first]
    direction = [""] * model.n_rxns
    h_lb, h_ub = np.full(model.n_rxns, np.nan), np.full(model.n_rxns, np.nan)
    for j, rxn in enumerate(model.rxns):
        organ, _, base = rxn.partition("_")
        if organ not in organs or not base:
            continue
        lo, hi = S.indptr[j], S.indptr[j + 1]
        rows, vals = S.indices[lo:hi], S.data[lo:hi]
        if len(rows) == 0:
            cls[j] = "emptied"
            continue
        if any(met_organ[i] != organ or met_comp[i] not in ORGAN_COMPS for i in rows):
            continue
        if base not in hg.rxn2mar:
            cls[j] = "no counterpart"
            continue
        ours = {int(i): float(v) for i, v in zip(rows, vals)}
        protons = {index[n] for c in ORGAN_COMPS if (n := f"{organ}_{PROTON}[{c}]") in index}
        best = None
        for mar in hg.rxn2mar[base]:
            theirs, missing = {}, False
            for (mam, comp), v in hg.column(mar).items():
                i = index.get(f"{organ}_{mam}[{comp}]")
                if i is None:
                    missing = True
                    theirs[("absent", mam, comp)] = v
                else:
                    theirs[i] = theirs.get(i, 0.0) + v
            kind, s = _relation(ours, theirs, protons)
            if best is None or _RANK[kind] < _RANK[best[0]]:
                best = (kind, s, mar, theirs, missing)
        kind, s, mar, theirs, missing = best
        mar_of[j] = mar
        if hg.gr_rules[hg.rxn_index[mar]]:
            rules[j] = hg.gr_rules[hg.rxn_index[mar]]
        take = (kind == "protons" and replace in ("protons", "all")) or (kind == "different" and replace == "all")
        if kind == "identical":
            cls[j] = "identical"
        elif take and not missing:
            new_cols[j] = {i: s * v for i, v in theirs.items() if v != 0}
            cls[j] = "protons" if kind == "protons" else "replaced"
        else:
            cls[j] = "kept"
        # reversibility as Human-GEM states it, in our orientation
        k = hg.rxn_index[mar]
        h_lo, h_hi = (hg.lb[k], hg.ub[k]) if s > 0 else (-hg.ub[k], -hg.lb[k])
        h_lb[j], h_ub[j] = h_lo, h_hi
        ours_rev, theirs_rev = model.lb[j] < 0 < model.ub[j], h_lo < 0 < h_hi
        if ours_rev != theirs_rev:
            direction[j] = ("reversible here, irreversible in Human-GEM" if ours_rev else
                            "irreversible here, reversible in Human-GEM")
        elif not ours_rev and (model.ub[j] > 0) != (h_hi > 0) and (model.lb[j] < 0 or model.ub[j] > 0):
            direction[j] = "opposite irreversible direction"

    if new_cols:
        S = S.tolil()
        for j, col in new_cols.items():
            S[:, j] = 0
            for i, v in col.items():
                S[i, j] = v
        S = S.tocsc()
        S.eliminate_zeros()

    # --- the new model
    new = copy.copy(model)
    new.id = f"{model.id}_hgem"
    new.mets, new.S = new_names, S
    new.b, new.csense = b[first], csense[first]
    new.lb, new.ub, new.c = model.lb.copy(), model.ub.copy(), model.c.copy()
    new.fields = {}
    for key, value in model.fields.items():
        arr = np.asarray(value, dtype=object) if not isinstance(value, np.ndarray) else value
        if key in ("rules", "genes", "rxnGeneMat"):
            continue
        new.fields[key] = arr.ravel(order="F")[first] if arr.ndim >= 1 and arr.size == model.n_mets else value
    new.fields.update(grRules=np.array(rules, dtype=object), grRulesRecon3D=np.array(old_rules, dtype=object),
                      rxnHumanGEMID=np.array(mar_of, dtype=object), rxnTranslation=np.array(cls, dtype=object),
                      rxnDirection=np.array(direction, dtype=object), rxnHumanGEMlb=h_lb, rxnHumanGEMub=h_ub,
                      metVMHID=np.array([";".join(merged_rows.get(n, [model.mets[i]]))
                                         for n, i in zip(new_names, first)], dtype=object),
                      genes=np.array(sorted(set(re.findall(r"ENSG\d+", " ".join(rules)))), dtype=object))
    new.__post_init__()

    organ_rxn = [c != "layer" for c in cls]
    bases = {p[1] for p in parts if p[2]}
    report = dict(
        human_gem=hg.version, replace=replace, organs=sorted(organs),
        metabolites=dict(rows_before=model.n_mets, rows_after=n_new, merged_groups=len(merged_rows),
                         distinct_ids=len(bases), mapped_ids=sum(b_ in hg.met2mam for b_ in bases),
                         ambiguous_ids=sorted(b_ for b_ in bases if b_ in hg.ambiguous_mets),
                         rows_mapped=sum(1 for n in new_names if "MAM" in n)),
        reactions=dict(total=model.n_rxns, organ=int(sum(organ_rxn)), classes=dict(collections.Counter(cls)),
                       with_human_gem_id=sum(1 for x in mar_of if x), columns_replaced=len(new_cols),
                       direction_differences=dict(collections.Counter(d for d in direction if d))),
        genes=dict(rules=sum(1 for r in rules if r), ensembl=len(new.fields["genes"]),
                   unconverted_entrez=sorted(set(re.findall(r"entrez:(\d+)", " ".join(rules))))),
    )
    return new, report


# ---------------------------------------------------------------- Human-GEM directions

def reactions_with(model: CbModel, met_ids: set[str]) -> list[int]:
    """Indices of the reactions that involve any of these metabolite IDs (MAM or VMH, in any organ or biofluid)."""
    organs = organ_prefixes(model.mets)
    rows = [i for i, x in enumerate(model.mets) if split_met(x, organs)[1] in met_ids]
    return sorted(set(model.S.tocsr()[rows].indices.tolist()))


def apply_human_gem_directions(model: CbModel, only: list[int] | None = None) -> list[str]:
    """Make irreversible the reactions that are reversible here but irreversible in Human-GEM (a translated model;
    `only` restricts it to these reaction indices). Returns the names of the reactions changed."""
    direction = model.fields["rxnDirection"]
    h_lb, h_ub = model.fields["rxnHumanGEMlb"], model.fields["rxnHumanGEMub"]
    changed = []
    for j in (range(model.n_rxns) if only is None else only):
        if direction[j] != "reversible here, irreversible in Human-GEM":
            continue
        if h_lb[j] >= 0:
            model.lb[j] = 0.0
        else:
            model.ub[j] = 0.0
        changed.append(model.rxns[j])
    return changed


# ---------------------------------------------------------------- expression gating

def hpa_ntpm(gene: str, root: Path | None = None) -> dict[str, float]:
    """HPA v26 consensus tissue expression of one gene: {tissue: nTPM}."""
    path = (Path(root) if root else raw_dir() / "HPA_v26") / "rna_tissue_consensus.tsv.zip"
    with zipfile.ZipFile(path) as z:
        df = pd.read_csv(z.open(z.namelist()[0]), sep="\t")
    df = df[df["Gene"] == gene]
    return dict(zip(df["Tissue"], df["nTPM"].astype(float)))


def gate_gene(model: CbModel, gene: str, ntpm: dict[str, float], min_ntpm: float = 10.0) -> dict[str, list[str]]:
    """Close (lb = ub = 0) the reactions that need `gene` in organs where it is below `min_ntpm` (or unknown).
    Returns {"kept": [...], "closed": [...]} reaction names. Only rules that are the gene alone are gated."""
    rules = model.str_field("grRules")
    out: dict[str, list[str]] = {"kept": [], "closed": []}
    for j, rule in enumerate(rules):
        if rule.strip() != gene:
            continue
        organ = model.rxns[j].partition("_")[0]
        if ntpm.get(HPA_TISSUE.get(organ, ""), 0.0) >= min_ntpm:
            out["kept"].append(model.rxns[j])
        else:
            model.lb[j] = model.ub[j] = 0.0
            out["closed"].append(model.rxns[j])
    return out


__all__ = ["HumanGEM", "load_human_gem", "translate_wbm", "translate_rule", "apply_human_gem_directions",
           "reactions_with", "gate_gene", "hpa_ntpm", "PAH_GENE",
           "HPA_TISSUE"]
