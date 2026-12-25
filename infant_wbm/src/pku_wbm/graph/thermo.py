"""Energies of the compounds and the reactions, from the component contribution method (eQuilibrator 0.8.1).

    poc/.venv/bin/python scripts/build_results_graph.py --part thermo

Reads two data files of the eQuilibrator packages, which only .venv has: the reduced compound database (opened read-only) and the
fitted parameters. None of their code runs. The matching needs RDKit, which only poc/.venv has. Every compound is
matched by cross-reference, InChI, InChIKey, connectivity, name or, last, an isomer with nearly the same fingerprint; formula and
charge must agree. The energy of a reaction is written for the direction of the model, with the pH, the ionic strength and the
electric potential of each compartment. The bounds are not touched: these are attributes, not decisions.
"""

from __future__ import annotations

import collections
import functools
import importlib.util
import json
import math
import pickle
import re
import sqlite3
from pathlib import Path
from typing import Any, Callable, Iterable, Iterator, Mapping

import numpy as np
import pandas as pd

from .. import campaign_io as io
from ..paths import PROJECT_ROOT
from . import core as C

CONDITIONS = {"c": (7.2, .25, 0.), "e": (7.4, .25, 30.), "g": (6.6, .25, 0.), "i": (7.2, .25, 0.), "l": (5.0, .25, 19.), "m": (8.0, .25, -155.),
              "n": (7.2, .25, 0.), "r": (7.2, .25, 0.), "x": (7.0, .25, 0.)}
"""pH and ionic strength (mol/L) as in the scripts of Human-GEM; potential in mV relative to the cytosol (Park 2016 for e and m)."""

T = 298.15
RT = 8.31e-3 * T                       # kJ/mol
LN10 = math.log(10)
FARADAY = 96.485e-3                    # kJ/mol/mV
PMG = 3.0
CONCENTRATIONS = (1e-6, 1e-2)          # mol/L, for dG_min and dG_max
SPREAD = 1.96                          # standard errors added to that range
WATER, PROTON = "MAM02040", "MAM02039"
COUPLES = ({"FAD", "FADH2"}, {"FMN", "FMNH2"}, {"ubiquinone", "ubiquinol"})
"""Cofactors that stay bound to a protein or a membrane: the estimate treats them as free in water."""
Z = dict(H=1, C=6, N=7, O=8, F=9, Na=11, Mg=12, P=15, S=16, Cl=17, K=19, Ca=20, Mn=25, Fe=26, Co=27, Ni=28, Cu=29, Zn=30, Se=34, Br=35, Mo=42, I=53)
NAMESPACES = (("metMetaNetXID", "metanetx.chemical"), ("metKEGGID", "kegg"), ("metChEBIID", "chebi"), ("metHMDBID", "hmdb"),
              ("metLipidMapsID", "lipidmaps"), ("metBiGGID", "bigg.metabolite"), ("metSeedID", "seed"))
NOT_DECOMPOSABLE = "in database, not decomposable"
FILES = ("compound.parquet", "metabolite.parquet", "reaction.parquet", "arrays.npz")


def _package_file(package: str, name: str) -> Path:
    spec = importlib.util.find_spec(package)
    here = [Path(p) for p in spec.submodule_search_locations or ()] if spec else []
    for folder in (*here, *sorted((PROJECT_ROOT / ".venv" / "lib").glob(f"python*/site-packages/{package}"))):
        if (folder / name).exists():
            return folder / name
    raise RuntimeError(f"the data of {package} are not installed (see the README of the project)")


def atoms(formula: Any, *, generic: bool = False) -> collections.Counter | None:
    """Atoms of a formula; None if it has a group or an element that the method does not know. generic: count the groups as elements."""
    if not isinstance(formula, str) or not formula or (not generic and re.search(r"[^A-Za-z0-9]", formula)):
        return collections.Counter() if generic else None
    out = collections.Counter()
    for element, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        if element not in Z and not generic:
            return None
        out[element] += int(n or 1)
    return out


Neutral = tuple[tuple[str, int], ...]


def neutral(count: Mapping[str, int], charge: float) -> Neutral:
    """The formula without its charge, taken as protons: what two protonation states of one molecule share."""
    c = dict(count)
    c["H"] = c.get("H", 0) - charge
    return tuple(sorted((k, int(v)) for k, v in c.items() if v))


# ---------------------------------------------------------------- the data of eQuilibrator

class Equilibrator:
    """The database and the parameters, without the classes of the package.

    A compound is a vector x over the training compounds (Nc) and the groups (Ng). Energy: mu @ x. Error: |spread @ x|.
    unspanned @ x is the part that no measurement determines; it must cancel in a reaction."""

    def __init__(self) -> None:
        database = _package_file("equilibrator_cache_data", "mini_compounds.sqlite")
        self.db = sqlite3.connect(f"file:{database}?mode=ro&immutable=1", uri=True)
        self.registry = dict(self.db.execute("select namespace, id from registries"))
        z = np.load(_package_file("component_contribution", "data/cc_params.npz"), allow_pickle=True)
        named = lambda name: dict(zip(map(str, z[f"{name}_index"]), z[f"{name}_values"][:, 0]))
        size, mse, g = named("dimensions"), named("MSE"), int(named("dimensions")["Ng"])
        self.n_compounds, self.n_groups = int(size["Nc"]), g
        self.trained = {int(c): i for i, c in enumerate(z["train_G_index"])}
        G = z["train_G_values"].astype(float)
        self.mu = np.r_[z["dG0_cc"], z["dG0_gc"][:g]]
        reactant = np.hstack([z["inv_S"] @ z["P_R_rc"], np.zeros((z["inv_S"].shape[0], g))])
        group = np.hstack([z["inv_GS"] @ G.T @ z["P_N_rc"], z["inv_GS"][:, :g]])
        w, V = np.linalg.eigh(mse["rc"] * reactant.T @ reactant + mse["gc"] * group.T @ group)
        keep = w > 1e-9 * w.max()
        self.spread = (V[:, keep] * np.sqrt(w[keep])).T
        self.unspanned = np.linalg.qr(np.hstack([z["P_N_gc"] @ G.T, z["P_N_gc"][:, :g]]))[1]
        self.entry = functools.cache(self._entry)

    def find(self, namespace: str, accession: str) -> Iterator[int]:
        if namespace == "chebi" and not accession.startswith("CHEBI:"):
            accession = "CHEBI:" + accession
        names = [accession, "HMDB%05d" % int(re.sub(r"\D", "", accession))] if namespace == "hmdb" else [accession]
        for name in names:
            for (c,) in self.db.execute("select compound_id from compound_identifiers where accession=? and registry_id=?",
                                        (name, self.registry[namespace])):
                yield c

    def ids(self, condition: str, values: tuple) -> Iterator[int]:
        for (c,) in self.db.execute(f"select id from compounds where {condition}", values):
            yield c

    def _entry(self, compound: int) -> dict[str, Any]:
        bag, constants, groups = (pickle.loads(x) if x else None for x in self.db.execute(
            "select atom_bag, dissociation_constants, group_vector from compounds where id=?", (compound,)).fetchone())
        states = np.array(self.db.execute("select charge, number_protons, number_magnesiums, ddg_over_rt, is_major from compound_microspecies "
                                          "where compound_id=?", (compound,)).fetchall(), float).reshape(-1, 5)
        x, basis = np.zeros(self.n_compounds + self.n_groups), None
        if compound in self.trained:
            x[self.trained[compound]], basis = 1, "measured"
        elif groups:
            x[self.n_compounds:], basis = groups, "group"
        return dict(neutral=_bag(bag), pka=list(constants or []), states=states, x=x, basis=basis)


def _bag(bag: Mapping[str, int] | None) -> Neutral | None:
    """Neutral formula of an entry, whose charge is written as a number of electrons."""
    if not bag or "e-" not in bag or any(e not in Z and e != "e-" for e in bag):
        return None
    count = {k: v for k, v in bag.items() if k != "e-"}
    return neutral(count, sum(Z[k] * v for k, v in count.items()) - bag["e-"])


def transform(states: np.ndarray, pH: float, ionic: float) -> tuple[float, float, float, float]:
    """(Legendre transform in kJ/mol, mean bound protons, mean bound magnesium, mean charge) of the states of a compound."""
    alpha = 9.20483e-3 * T - 1.284668e-5 * T**2 + 4.95199e-8 * T**3
    debye = alpha / (1 / math.sqrt(ionic) + 1.6)
    z, h, mg, ddg = states[:, 0], states[:, 1], states[:, 2], states[:, 3]
    a = -(ddg + (h * RT * LN10 * pH + mg * (RT * LN10 * PMG + 455.3) - debye * (z * z - h - 4 * mg)) / RT)
    top = a.max()
    w = np.exp(a - top)
    total = w.sum()
    w = w / total
    return -RT * (top + math.log(total)), float(w @ h), float(w @ mg), float(w @ z)


# ---------------------------------------------------------------- which entry is each compound

def match(eq: Equilibrator, compound: pd.DataFrame, log: Callable[[str], None] = lambda s: None) -> dict[str, tuple[int | None, str, float]]:
    """{compound: (entry, how it was found or why not, similarity)}."""
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import rdFingerprintGenerator

    RDLogger.DisableLog("rdApp.*")
    names, by_name = {n.lower() for n in compound["name"]}, collections.defaultdict(set)
    for c, text in eq.db.execute("select compound_id, accession from compound_identifiers where registry_id=?", (eq.registry["synonyms"],)):
        for name in names.intersection(text.lower().split("|")):
            by_name[name].add(c)

    out: dict[str, tuple[int | None, str, float]] = {}
    open_cases: dict[Neutral, list[tuple[str, Any]]] = collections.defaultdict(list)
    for r in compound.to_dict("records"):
        count = atoms(r["formula"])
        if count is None:
            out[r["id"]] = (None, "generic formula", 0.)
            continue
        want, text = neutral(count, r["charge"]), lambda k: r[k] if isinstance(r[k], str) else ""
        mol = Chem.MolFromInchi(text("metInChI")) if text("metInChI") else Chem.MolFromSmiles(text("metSmiles")) if text("metSmiles") else None

        def candidates() -> Iterator[tuple[int, str]]:
            for column, namespace in NAMESPACES:
                for value in filter(None, map(str.strip, text(column).split(";"))):
                    yield from ((c, "xref:" + namespace) for c in eq.find(namespace, value))
            if text("metInChI"):
                yield from ((c, "inchi") for c in eq.ids("inchi=?", (text("metInChI"),)))
            if key := Chem.MolToInchiKey(mol) if mol is not None else "":
                yield from ((c, "inchikey") for c in eq.ids("inchi_key=?", (key,)))
                yield from ((c, "connectivity") for c in eq.ids("inchi_key>=? and inchi_key<?", (key[:14], key[:14] + "~")))
            yield from ((c, "name") for c in sorted(by_name.get(r["name"].lower(), ())))

        best: tuple[int | None, str, float] = (None, "no match", 0.)
        for c, how in candidates():
            if best[1] == NOT_DECOMPOSABLE and how in ("name", "connectivity"):
                continue        # quinonoid dihydrobiopterin is known and has no energy: never give it that of an isomer
            entry = eq.entry(c)
            if entry["neutral"] != want:
                best = (None, "formula differs", 0.)
            elif entry["basis"] and len(entry["states"]):
                best = (c, how, 1.)
                break
            else:
                best = (None, NOT_DECOMPOSABLE, 0.)
        out[r["id"]] = best
        if best[0] is None and mol is not None and best[1] != NOT_DECOMPOSABLE:
            open_cases[want].append((r["id"], mol))

    isomers = collections.defaultdict(list)
    for c, bag, text_, groups in eq.db.execute("select id, atom_bag, inchi, group_vector from compounds where atom_bag is not null "
                                               "and group_vector is not null and inchi is not null"):
        if pickle.loads(groups) and (n := _bag(pickle.loads(bag))) in open_cases:
            isomers[n].append((c, text_))
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    for n, cases in open_cases.items():
        prints = [(c, generator.GetFingerprint(m)) for c, m in ((c, Chem.MolFromInchi(s)) for c, s in isomers[n][:400]) if m is not None]
        for name, mol in cases:
            mine = generator.GetFingerprint(mol)
            near, c = max(((DataStructs.TanimotoSimilarity(mine, p), c) for c, p in prints), default=(0., None))
            if near >= 0.9 and len(eq.entry(c)["states"]) and eq.entry(c)["basis"]:
                out[name] = (c, "proxy", near)
    log(f"{sum(v[0] is not None for v in out.values())} of {len(out)} compounds matched")
    return out


# ---------------------------------------------------------------- energies

def energies(core: C.Core, eq: Equilibrator | None = None, log: Callable[[str], None] = lambda s: None) -> dict[str, Any]:
    """Tables `compound`, `metabolite` and `reaction` with one row per node, and the arrays that do not fit in a table."""
    eq = eq or Equilibrator()
    cpd, met, rxn = (core.nodes[k] for k in ("compound", "metabolite", "reaction"))
    found = match(eq, cpd, log)
    entry = {c: eq.entry(hit[0]) for c, hit in found.items() if hit[0] is not None}
    ids, row = cpd["id"].tolist(), {c: i for i, c in enumerate(cpd["id"])}
    X = np.array([entry[c]["x"] if c in entry else np.zeros(len(eq.mu)) for c in ids])
    mu, U, free = X @ eq.mu, X @ eq.spread.T, X @ eq.unspanned.T
    known = np.array([c in entry for c in ids])
    unless = lambda v: np.where(known, v, np.nan)
    major = np.array([next((s[0] for s in entry[c]["states"] if s[4] > 0), np.nan) if c in entry else np.nan for c in ids])
    compound = pd.DataFrame(dict(
        id=ids, eq_id=pd.array([found[c][0] for c in ids], dtype="Int64"), eq_match=[found[c][1] for c in ids],
        eq_similarity=unless([found[c][2] for c in ids]), thermo_basis=[entry[c]["basis"] if c in entry else None for c in ids],
        dGf0=unless(mu), dGf0_sd=unless(np.linalg.norm(U, axis=1)), dGf0_unspanned=unless(np.linalg.norm(free, axis=1)), z_major_pH7=major))

    of = core.edges[C.FORM_OF]["edge_index"][1]
    place = np.array(core.nodes["compartment"]["id"], object)[core.edges[C.LOCATED]["edge_index"][1]]
    count = [atoms(f, generic=True) for f in met["formula"]]
    hydrogen, charge = np.array([c["H"] for c in count], float), met["charge"].to_numpy(float)
    single = lambda i: np.array([[charge[i], hydrogen[i], 0, 0, 1.]])       # an unknown compound: only used where it cancels
    shift = np.array([transform(entry[ids[of[i]]]["states"] if known[of[i]] else single(i), *CONDITIONS[place[i]][:2]) for i in range(len(met))])
    here = known[of]
    metabolite = pd.DataFrame(dict(id=met["id"], dGf_prime=np.where(here, mu[of] + shift[:, 0], np.nan),
                                   **{f"mean_{n}": np.where(here, shift[:, k], np.nan) for k, n in ((1, "bound_H"), (2, "bound_Mg"), (3, "charge"))}))

    S = core.matrix().tocsc()
    names, conditions = met["id"].str[:-1].to_numpy(object), np.array([CONDITIONS[k] for k in place])
    generic = [atoms(f) is None for f in met["formula"]]
    label, letters = met["name"].tolist(), np.array(C.COMPARTMENTS)
    moved, rows = np.full((len(rxn), len(letters)), np.nan, np.float32), []
    for j, reaction in enumerate(rxn["id"]):
        at, v = S.indices[S.indptr[j]:S.indptr[j + 1]], S.data[S.indptr[j]:S.indptr[j + 1]]
        out: dict[str, Any] = dict(id=reaction, dG_flag_bound_cofactor=any(c <= {label[i] for i in at} for c in COUPLES))
        rows.append(out)
        chemical = names[at] != PROTON
        net = collections.Counter()
        for c, x in zip(names[at][chemical], v[chemical]):
            net[c] += x
        changed = [c for c, x in net.items() if abs(x) > 1e-9]
        out["dG_flag_proxy"] = any(found[c][1] == "proxy" for c in changed)
        several = len(set(place[at])) > 1
        balance = collections.Counter()
        for i, x in zip(at, v):
            for e, n in count[i].items():
                balance[e] += n * x
        limit = 1e-6 * max(1, abs(v).max())
        heavy = all(abs(x) < limit for e, x in balance.items() if e != "H")
        if len(at) < 2 or (not chemical.any() and not several):
            out["dG_skip_reason"] = "boundary"
        elif not heavy or abs(v @ charge[at] - balance["H"]) >= limit or (several and abs(balance["H"]) >= limit):
            out["dG_skip_reason"] = "not balanced"
        elif not all(known[row[c]] for c in changed):
            out["dG_skip_reason"] = "compound without energy"
        else:
            k, x = np.array([row[c] for c in net], int), np.array(list(net.values()), float)
            if len(k) and np.linalg.norm(x @ free[k]) > 1e-6:
                out["dG_skip_reason"] = "outside group contribution"
        if "dG_skip_reason" in out:
            continue
        proton = -RT * LN10 * (conditions[at, 0] * hydrogen[at] * v).sum() if several else 0.
        electric = FARADAY * (conditions[at, 2] * charge[at] * v).sum() if several else 0.
        energy = float(x @ mu[k]) + float(v[chemical] @ shift[at[chemical], 0]) + proton + electric
        error = float(np.linalg.norm(x @ U[k])) if len(k) else 0.
        solute = v[chemical & (names[at] != WATER)]
        low, high = map(math.log, CONCENTRATIONS)
        at_1mM, size = energy + RT * math.log(1e-3) * solute.sum(), abs(solute).sum()
        out.update(dG0_prime=energy, dGm_prime=at_1mM, dG_sd=error, dG_proton_term=proton, dG_electric_term=electric, log10_Keq=-energy / (RT * LN10),
                   ln_gamma=2 / size * at_1mM / RT if size else np.nan,
                   dG_min=energy + RT * np.where(solute > 0, solute * low, solute * high).sum() - SPREAD * error,
                   dG_max=energy + RT * np.where(solute > 0, solute * high, solute * low).sum() + SPREAD * error,
                   dG_basis="exact" if error < 1e-6 and not changed else
                   "group" if any(entry[c]["basis"] == "group" for c in changed) else "measured")
        moved[j] = [(charge[at] * v)[place[at] == c].sum() if several else 0. for c in letters]
    del generic
    columns = ["id", "dG0_prime", "dGm_prime", "dG_sd", "dG_min", "dG_max", "dG_proton_term", "dG_electric_term", "log10_Keq", "ln_gamma",
               "dG_flag_bound_cofactor", "dG_flag_proxy", "dG_basis", "dG_skip_reason"]
    lists = lambda f: [np.asarray(f(entry[c]), np.float32) if c in entry else None for c in ids]
    pka, states = lists(lambda e: e["pka"]), lists(lambda e: e["states"])
    size = lambda a: np.r_[0, np.cumsum([0 if x is None else len(x) for x in a])].astype(np.int64)
    arrays = dict(charge_moved=moved, cov_factor=U.astype(np.float32), pka_ptr=size(pka), pka=np.concatenate([x for x in pka if x is not None]),
                  microspecies_ptr=size(states), microspecies=np.concatenate([x for x in states if x is not None]),
                  conditions=np.array([CONDITIONS[c] for c in core.nodes["compartment"]["id"]], np.float32))
    return dict(compound=compound, metabolite=metabolite, reaction=pd.DataFrame(rows, columns=columns), arrays=arrays)


# ---------------------------------------------------------------- the part

def build(folder: Path, log: Callable[[str], None] = print) -> None:
    core = C.build_core(C.read_sources())
    out = energies(core, log=log)
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "DONE.json").unlink(missing_ok=True)
    for name in ("compound", "metabolite", "reaction"):
        part = folder / f"part-{name}.parquet"
        out[name].to_parquet(part, index=False, compression="zstd")
        io.publish(part, folder / f"{name}.parquet")
    part = folder / "part-arrays.npz"
    np.savez(part, **out["arrays"])
    io.publish(part, folder / "arrays.npz")
    r = out["reaction"]
    done = dict(compounds=int(out["compound"]["dGf0"].notna().sum()), reactions=int(r["dG0_prime"].notna().sum()),
                with_flags=int((r["dG0_prime"].notna() & (r["dG_flag_bound_cofactor"] | r["dG_flag_proxy"])).sum()),
                skipped=r["dG_skip_reason"].value_counts().to_dict(), sha256={f: io.sha256(folder / f) for f in FILES})
    io.write_json(folder / "DONE.json", done)
    log(json.dumps({k: v for k, v in done.items() if k != "sha256"}))


def load_part(folder: Path) -> Any:
    if not (folder / "DONE.json").exists():
        return None
    out: dict[str, Any] = {name: pd.read_parquet(folder / f"{name}.parquet") for name in ("compound", "metabolite", "reaction")}
    with np.load(folder / "arrays.npz") as z:
        out["arrays"] = {k: z[k] for k in z.files}
    return to_part(out)


def to_part(out: Mapping[str, Any]) -> Any:
    from .bundle import Part

    table, a = {k: out[k] for k in ("compound", "metabolite", "reaction")}, out["arrays"]
    ids = table["compound"]["id"].tolist()
    return Part("thermo", nodes=list(table.items()),
                arrays={("reaction", "charge_moved"): (table["reaction"]["id"].tolist(), a["charge_moved"]),
                        ("compartment", "conditions"): (list(C.COMPARTMENTS), a["conditions"])},
                ragged={k: ("compound", ids, a[f"{k}_ptr"], {"": a[k]}) for k in ("pka", "microspecies")},
                loose={"ragged/compound/dGf_cov_factor": ("compound", ids, a["cov_factor"])},
                as_table=("eq_id",), vocab=dict(microspecies=("charge", "H", "Mg", "ddG/RT", "is_major"), conditions=("pH", "ionic strength", "potential")),
                note=f"{table['compound']['dGf0'].notna().sum()} compounds and {table['reaction']['dG0_prime'].notna().sum()} reactions with energy")
