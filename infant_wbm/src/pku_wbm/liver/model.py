"""Human-GEM as distributed, corrected, and with the reactions and totals that the liver needs.

Every step takes and returns a `campaign_io.Network`; nothing is changed in place. `stage` ("v0", "v1", "v2") is the instance
that is being built: rows of the tables that came later than that stage are left out, so an old instance can be rebuilt.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..campaign_io import Network
from ..io.matlab import load_mat_model
from ..paths import CONFIG_DIR, raw_dir

STAGES = ("v0", "v1", "v2")
CORRECTIONS = CONFIG_DIR / "human_gem_corrections.csv"
MODELS = {"2.2.0": ("gem22", "Human-GEM-2.2.0"), "2.1.1": ("gem211", "Human-GEM")}  # version: network name, folder in raw_dir()
CORRECTION_COLUMNS = ("id", "kind", "reason", "source", "old_lb", "old_ub", "new_lb", "new_ub")

ATP_SYNTHASE, ATP_HYDROLYSIS = "MAR06916", "MAR03964"
ATP_SHARE = 0.45  # of the ATP made by the synthase that maintenance takes at least

TAG_PER_VLDL = 10385.0  # triacylglycerol molecules per particle in Human-GEM

# Amino acids whose exchanges add up to LIV_AA, by exchange reaction.
AMINO_ACIDS = {
    "alanine": "MAR09061", "phenylalanine": "MAR09043", "tyrosine": "MAR09064", "arginine": "MAR09066",
    "histidine": "MAR09038", "lysine": "MAR09041", "methionine": "MAR09042", "tryptophan": "MAR09045",
    "glycine": "MAR09067", "serine": "MAR09069", "threonine": "MAR09044", "aspartate": "MAR09070",
    "glutamate": "MAR09071", "asparagine": "MAR09062", "glutamine": "MAR09063", "isoleucine": "MAR09039",
    "leucine": "MAR09040", "proline": "MAR09068", "valine": "MAR09046", "cysteine": "MAR09065", "cystine": "MAR09363",
    "citrulline": "MAR09201", "ornithine": "MAR09087", "taurine": "MAR09418",
}


# ---------------------------------------------------------------- the distributed model

def load_model(version: str = "2.2.0") -> Network:
    """The distributed model, read from raw_dir()."""
    name, folder = MODELS[version]
    m = load_mat_model(raw_dir() / folder / "model" / "Human-GEM.mat")
    S = sp.csc_matrix(m.S, dtype=float)
    S.sort_indices()
    compartments = m.str_field("comps")
    rows = pd.DataFrame({"id": m.mets, "kind": "metabolite", "name": m.str_field("metNames"),
                         "compartment": [compartments[int(c) - 1] for c in np.ravel(m.fields["metComps"])]})
    lb, ub = np.asarray(m.lb, dtype=float), np.asarray(m.ub, dtype=float)
    reactions = pd.DataFrame({
        "id": m.rxns, "name": m.str_field("rxnNames"), "equation": [equation(S, j, m.mets) for j in range(S.shape[1])],
        "lb_model": lb, "ub_model": ub, "lb": lb, "ub": ub, "added": False, "exchange": np.diff(S.indptr) == 1,
        "gene_rule": m.str_field("grRules")})
    return Network(name, S, reactions, rows, pd.DataFrame(columns=list(CORRECTION_COLUMNS)))


def equation(S: sp.csc_matrix, j: int, names: list[str]) -> str:
    """Column j as text, "2 A + B => C": terms sorted by name; the arrow only separates the sides."""
    a, b = S.indptr[j], S.indptr[j + 1]
    terms = sorted((names[i], x) for i, x in zip(S.indices[a:b], S.data[a:b]))
    side = lambda left: " + ".join(n if abs(x) == 1 else f"{abs(x):.15g} {n}" for n, x in terms if (x < 0) == left)
    return f"{side(True)} => {side(False)}".strip()


def metabolite_index(network: Network) -> dict[tuple[str, str], int]:
    """(name, compartment) -> row of S."""
    return {key: i for i, key in enumerate(zip(network.rows["name"], network.rows["compartment"]))}


def exchange_column(network: Network, name: str) -> int:
    """Column of the exchange of an extracellular metabolite."""
    S, row = network.S, metabolite_index(network)[name, "e"]
    columns = np.flatnonzero(network.reactions["exchange"])
    found = columns[S.indices[S.indptr[columns]] == row]
    if len(found) != 1:
        raise ValueError(f"{name}[e] has {len(found)} exchange reactions")
    return int(found[0])


# ---------------------------------------------------------------- corrections

def read_corrections(stage: str = STAGES[-1]) -> pd.DataFrame:
    """config/human_gem_corrections.csv up to a stage. An empty bound keeps the one of the model."""
    table = pd.read_csv(CORRECTIONS, dtype=str, keep_default_na=False)
    table = table[table["since"].map(STAGES.index) <= STAGES.index(stage)]
    for bound in ("lb", "ub"):
        table[bound] = pd.to_numeric(table[bound])
    return table.reset_index(drop=True)


def corrected(model: Network, stage: str = STAGES[-1]) -> Network:
    """The model with config/human_gem_corrections.csv applied; every equation is compared before its bounds change."""
    version = next(v for v, (name, _) in MODELS.items() if name == model.name)
    reactions = model.reactions.copy()
    lb, ub = reactions["lb"].to_numpy(copy=True), reactions["ub"].to_numpy(copy=True)
    log = []
    for row in read_corrections(stage).itertuples():
        if version not in row.versions.split():
            continue
        if row.id not in model.index:
            raise ValueError(f"{row.id} is not in Human-GEM {version}")
        j = model.index[row.id]
        if reactions["equation"].iat[j] != row.equation:
            raise ValueError(f"{row.id} is written differently in Human-GEM {version}: {reactions['equation'].iat[j]}; "
                             f"the table expects {row.equation}")
        old = lb[j], ub[j]
        new = old[0] if np.isnan(row.lb) else row.lb, old[1] if np.isnan(row.ub) else row.ub
        if new == old:
            raise ValueError(f"the correction of {row.id} changes nothing in Human-GEM {version}")
        lb[j], ub[j] = new
        log.append((row.id, row.kind, row.reason, row.source, *old, *new))
    return replace(model, reactions=reactions.assign(lb=lb, ub=ub),
                   corrections=pd.DataFrame(log, columns=list(CORRECTION_COLUMNS)))


def energy_directions(network: Network) -> dict[str, tuple[int, float, float]]:
    """Reversible reactions of 2.2.0 that its own energies make one-way: id -> (direction, energy, its sd), kJ/mol.

    The sign must hold for every reactant between 1 uM and 10 mM (H2O and H+ apart), with two sd of margin and an sd of
    10 at most; reactions on the release's list of unreliable estimates are never touched. This is how the rows of kind
    "energy" of the corrections table were chosen.
    """
    folder = raw_dir() / "Human-GEM-2.2.0" / "data" / "thermodynamics"
    table = pd.read_csv(folder / "reactionDeltaG.tsv", sep="\t").rename(columns=lambda c: c.replace("_kJ_per_mol", ""))
    unreliable = set(pd.read_csv(folder / "reversibilityExceptions.tsv", sep="\t")["reaction"])
    table = table[(table["type"] == "single") & (table["sd"] <= 10) & ~table["reaction"].isin(unreliable)
                  & table["reaction"].isin(network.index)]
    lb, ub, names = network.reactions["lb"].to_numpy(), network.reactions["ub"].to_numpy(), network.rows["name"].to_numpy()
    ends, S, found = 2.579 * np.log([1e-3, 10.0]), network.S, {}  # RT ln(mM), 37 C
    for row in table.itertuples():
        j = network.index[row.reaction]
        if not lb[j] < 0 < ub[j]:
            continue
        a, b = S.indptr[j], S.indptr[j + 1]
        x = S.data[a:b][~np.isin(names[S.indices[a:b]], ("H2O", "H+"))]
        shift = np.outer(x, ends)
        if row.dGm + shift.max(axis=1).sum() + 2 * row.sd < 0:
            found[row.reaction] = (1, row.dGm, row.sd)
        elif row.dGm + shift.min(axis=1).sum() - 2 * row.sd > 0:
            found[row.reaction] = (-1, row.dGm, row.sd)
    return found


# ---------------------------------------------------------------- the liver

def liver(model: Network, stage: str = STAGES[-1]) -> Network:
    """campaign_io.Network with LIV_PYGL, LIV_VTAG and the four totals, named liver22 or liver211.

    From v1 on, VLDL has a second source, the fat that the liver already stores: LIV_VSTORE. One fatty acid of each
    triacylglycerol is split off and put back (ATP -> AMP + PPi). The store is not a compound of the model; the total
    LIV_VNET >= 0 keeps it below the triacylglycerol that leaves in VLDL, so it can never be fuel.
    """
    at, col = metabolite_index(model), model.index
    m = lambda name, compartment="c": at[name, compartment]
    exchange = lambda name: exchange_column(model, name)
    added = _Additions(model)
    added.reaction("LIV_PYGL", "glycogen phosphorylase (generic glycogen)",
                   {m("glycogen"): -1, m("Pi"): -1, m("glucose-1-phosphate"): 1})
    added.reaction("LIV_VTAG", "VLDL triacylglycerol from plasma NEFA (ACSL, GPAT, AGPAT, LPIN, DGAT, MTTP lumped)",
                   {m("NEFA blood pool in", "e"): -3, m("sn-glycerol-3-phosphate"): -1, m("ATP"): -3, m("H2O"): -1,
                    m("TAG-VLDL pool", "r"): 1, m("Pi"): 1, m("AMP"): 3, m("PPi"): 3, m("H+"): 3})
    if stage != "v0":
        store = added.reaction(
            "LIV_VSTORE", "VLDL triacylglycerol from the fat stored in the liver (one fatty acid re-esterified)",
            {m("ATP"): -1, m("H2O"): -1, m("TAG-VLDL pool", "r"): 1, m("AMP"): 1, m("PPi"): 1, m("H+"): 1})
        added.total("LIV_VNET", "VLDL triacylglycerol that did not come from the liver store",
                    {exchange("VLDL"): TAG_PER_VLDL, store: -1.0})
    added.total("LIV_AA", "total amino acid uptake", {col[r]: -1.0 for r in AMINO_ACIDS.values()})
    added.total("LIV_KB", "total ketone output",
                {exchange("acetoacetate"): 1.0, exchange("(R)-3-hydroxybutanoate"): 1.0})
    added.total("LIV_GNG", "gluconeogenesis = glucose output - glycogen used",
                {exchange("glucose"): 1.0, exchange("glycogen"): 1.0})
    added.total("LIV_ATPM", f"maintenance ATP above {100 * ATP_SHARE:g} % of the ATP synthase",
                {col[ATP_HYDROLYSIS]: 1.0, col[ATP_SYNTHASE]: -ATP_SHARE})
    return added.network(model.name.replace("gem", "liver"))


class _Additions:
    """Columns and rows to append to a network. A total T of fluxes is the row sum(c v) - T = 0 with the column T."""

    def __init__(self, model: Network):
        self.model, (self.m, self.n) = model, model.S.shape
        self.entries: list[tuple[int, int, float]] = []
        self.reactions: list[tuple[str, str]] = []
        self.totals: list[tuple[str, str]] = []

    def reaction(self, rid: str, name: str, coefficients: dict[int, float]) -> int:
        """Add a column and return its number."""
        j = self.n + len(self.reactions)
        self.entries += [(i, j, float(x)) for i, x in coefficients.items()]
        self.reactions.append((rid, name))
        return j

    def total(self, rid: str, name: str, fluxes: dict[int, float]) -> None:
        i = self.m + len(self.totals)
        self.entries += [(i, j, float(x)) for j, x in fluxes.items()]
        self.totals.append((rid, name))
        self.reaction(rid, name, {i: -1.0})

    def network(self, name: str) -> Network:
        model, old = self.model, self.model.S.tocoo()
        i, j, x = (np.array(c) for c in zip(*self.entries))
        shape = self.m + len(self.totals), self.n + len(self.reactions)
        S = sp.csc_matrix((np.r_[old.data, x], (np.r_[old.row, i], np.r_[old.col, j])), shape=shape)
        S.sort_indices()
        rows = pd.concat([model.rows, pd.DataFrame(
            [(rid, "total", label, "total") for rid, label in self.totals], columns=model.rows.columns)], ignore_index=True)
        names = rows["id"].tolist()
        extra = pd.DataFrame([(rid, label, equation(S, self.n + k, names), 0.0, 0.0, 0.0, 1000.0, True, False, "")
                              for k, (rid, label) in enumerate(self.reactions)], columns=model.reactions.columns)
        return Network(name, S, pd.concat([model.reactions, extra], ignore_index=True), rows, model.corrections)
