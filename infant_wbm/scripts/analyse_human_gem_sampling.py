"""Tables of the Human-GEM sampling, made only from finished runs.

    python scripts/analyse_human_gem_sampling.py contrast     # PKU minus healthy, across virtual people: size and sign, no p-values
    python scripts/analyse_human_gem_sampling.py prediction   # each measured flux, sampled with its own measurement left out
    python scripts/analyse_human_gem_sampling.py replicates   # the same case with other seeds
    python scripts/analyse_human_gem_sampling.py sensitivity  # each variant against the average person
    python scripts/analyse_human_gem_sampling.py classifier   # healthy or PKU: accuracy by draw and by person (poc/.venv: scikit-learn)
    python scripts/analyse_human_gem_sampling.py all

Each table goes to results_dir()/human_gem_sampling/<version>/analysis/ whole, and to the plan's folder tables/ in short form.
Draws are not people: every comparison between conditions uses one number per person, and p-values between draws are never computed.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pku_wbm import campaign_io as io  # noqa: E402
from pku_wbm.campaign import PLAN, read_json  # noqa: E402

TINY = 1e-6  # mmol/gDW/h: smaller mean fluxes are not compared
WATCH = {"MAR08539": "PAH", "MAR06725": "Phe transamination", "MAR09043": "Phe exchange", "MAR09064": "Tyr exchange",
         "MAR03925": "QDPR (NADH)", "MAR04523": "QDPR (NADPH)", "MAR06772": "HPD", "MAR11438": "phenylpyruvate export",
         "MAR10440": "phenyllactate export", "MAR06916": "ATP synthase", "MAR09048": "O2 exchange", "MAR09034": "glucose exchange"}


def finished(version: str, run: str) -> bool:
    return (io.run_dir(version, run) / "DONE.json").exists()


def summary(version: str, run: str) -> pd.DataFrame:
    if not finished(version, run):
        raise FileNotFoundError(f"run {run} of {version} is not finished")
    return pd.read_parquet(io.run_dir(version, run) / "summary.parquet").set_index("id")


def people(version: str) -> list[str]:
    cases = io.load_cases(version)
    found = sorted(cases.loc[cases["person"].str.fullmatch(r"p\d+"), "person"].unique())
    return [p for p in found if all(finished(version, f"{p}_{c}_s1") for c in ("healthy", "pku"))]


def save(version: str, name: str, table: pd.DataFrame, short: pd.DataFrame | None = None) -> pd.DataFrame:
    folder = io.base_dir() / version / "analysis"
    folder.mkdir(parents=True, exist_ok=True)
    (PLAN / "tables").mkdir(exist_ok=True)
    table.to_csv(folder / f"{name}.csv", index=False)
    (table if short is None else short).to_csv(PLAN / "tables" / f"{name}.csv", index=False, float_format="%.4g", lineterminator="\n")
    return table


# ---------------------------------------------------------------- PKU against healthy

def paired(healthy: np.ndarray, pku: np.ndarray) -> dict[str, np.ndarray]:
    """People x reactions, one mean flux each. effect: mean difference in units of its spread between people."""
    d = pku - healthy
    sd = d.std(0, ddof=1)
    mean = d.mean(0)
    sign = np.sign(np.where(np.abs(d) > TINY * 1e-3, d, 0.0))
    return dict(healthy=healthy.mean(0), pku=pku.mean(0), difference=mean, difference_sd=sd,
                effect=np.divide(mean, sd, out=np.full(len(mean), np.nan), where=sd > 0),
                people_up=(sign > 0).sum(0), people_down=(sign < 0).sum(0))


def contrast(version: str) -> pd.DataFrame:
    who = people(version)
    if len(who) < 3:
        raise SystemExit(f"contrast needs people with both conditions; {len(who)} are finished")
    means = {c: np.stack([summary(version, f"{p}_{c}_s1")["mean"].to_numpy() for p in who]) for c in ("healthy", "pku")}
    ids = summary(version, f"{who[0]}_healthy_s1").index
    network = io.load_network(version, io.load_cases(version).set_index("case").loc[f"{who[0]}_healthy", "network"])
    inputs = io.load_inputs(version)
    table = pd.DataFrame(dict(id=ids, **paired(means["healthy"], means["pku"])))
    table.insert(1, "name", network.reactions["name"].to_numpy())
    table.insert(2, "equation", network.reactions["equation"].to_numpy())
    table["is_input"] = table["id"].isin(inputs.loc[inputs["case"].isin([f"{p}_{c}" for p in who for c in means]), "reaction"])
    table["ratio"] = np.where((table["healthy"].abs() > TINY) & (np.sign(table["healthy"]) == np.sign(table["pku"])), table["pku"] / table["healthy"].replace(0, np.nan), np.nan)
    table["people"] = len(who)
    table = table[(table["healthy"].abs() > TINY) | (table["pku"].abs() > TINY)]
    table = table.sort_values("effect", key=np.abs, ascending=False)
    consistent = table[(table[["people_up", "people_down"]].max(axis=1) == len(who)) & (table["difference"].abs() > TINY)]
    watched = table[table["id"].isin(WATCH)]
    short = pd.concat([watched, consistent.head(150)]).drop_duplicates("id")
    short = short.assign(name=short["id"].map(WATCH).fillna(short["name"]), equation=short["equation"].str.slice(0, 160))
    return save(version, "contrast_pku_healthy", table, short)


# ---------------------------------------------------------------- a measured flux against its own prediction

def prediction(version: str) -> pd.DataFrame:
    cases = io.load_cases(version)
    measured = io.load_inputs(version).query("case == 'avg_healthy'").set_index("reaction")
    rows = []
    for case in sorted(c for c in cases["case"] if c.startswith("loo_")):
        flux, run = case.removeprefix("loo_"), f"{case}_s1"
        if not finished(version, run):
            rows.append(dict(reaction=flux, state="not finished"))
            continue
        s, c = summary(version, run).loc[flux], io.load_case(version, case)
        j, m = c.network.index[flux], measured.loc[flux]
        rows.append(dict(reaction=flux, name=c.network.reactions["name"][j], measured=m["mean"], measured_sd=m["sd"], sampled_mean=s["mean"],
                         q05=s["q05"], median=s["q50"], q95=s["q95"], lower_bound=c.lb[j], upper_bound=c.ub[j],
                         z=(s["q50"] - m["mean"]) / m["sd"], covers=bool(s["q05"] <= m["mean"] <= s["q95"]),
                         interval_over_measured=(s["q95"] - s["q05"]) / abs(m["mean"]), state="done"))
    return save(version, "prediction_left_out", pd.DataFrame(rows))


# ---------------------------------------------------------------- seeds and variants

def compare(version: str, a: str, b: str, other: str | None = None) -> dict[str, float]:
    """Standardised differences of the means of run a and run b (of instance `other`), over reactions that both sample."""
    x, y = summary(version, a), summary(other or version, b)
    k = x.index.intersection(y.index)
    x, y = x.loc[k], y.loc[k]
    ok = x["ess"].notna() & y["ess"].notna() & ((x["mean"].abs() > TINY) | (y["mean"].abs() > TINY))
    x, y = x[ok], y[ok]
    z = (x["mean"] - y["mean"]) / np.sqrt(x["sd"] ** 2 / x["ess"] + y["sd"] ** 2 / y["ess"])
    shift = (y["mean"] - x["mean"]).abs() / x["sd"].clip(lower=1e-12)
    tenth = (y["mean"] - x["mean"]).abs() > .1 * np.maximum(x["mean"].abs(), y["mean"].abs())
    return dict(run=b, against=a, reactions=int(ok.sum()), z_rms=float(np.sqrt((z ** 2).mean())), z_max=float(z.abs().max()),
                shift_median=float(shift.median()), shift_p95=float(shift.quantile(.95)), shift_over_half_sd=int((shift > .5).sum()),
                changed_by_a_tenth=float(tenth.mean()),
                **{f"{n}": float(y["mean"].get(r, np.nan)) for r, n in WATCH.items()})


def replicates(version: str) -> pd.DataFrame:
    rows = [compare(version, f"avg_{c}_s{a}", f"avg_{c}_s{b}") for c in ("healthy", "mild", "pku") for a, b in ((1, 2), (1, 3), (2, 3))
            if finished(version, f"avg_{c}_s{a}") and finished(version, f"avg_{c}_s{b}")]
    return save(version, "replicates", pd.DataFrame(rows))


SIZES = ((TINY, 1e-4, "small"), (1e-4, 1e-3, "medium"), (1e-3, np.inf, "large"))  # mean flux in the base run, mmol/gDW/h


def by_size(x: pd.Series, y: pd.Series) -> dict[str, float]:
    """How the mean fluxes y relate to x, for small, medium and large fluxes: number, median ratio, share that differs by over 10 %."""
    k = x.index.intersection(y.index)
    x, y, out = x.loc[k], y.loc[k], {}
    same = (y.abs() > TINY) & (np.sign(x) == np.sign(y))
    for lo, hi, name in SIZES:
        ratio = (y / x)[same & (x.abs() >= lo) & (x.abs() < hi)]
        out |= {f"{name}_n": len(ratio), f"{name}_ratio": float(ratio.median()), f"{name}_differ": float(((ratio - 1).abs() > .1).mean())}
    return out


def sensitivity(version: str) -> pd.DataFrame:
    rows, sizes = [], []
    for case in ("budget_healthy", "budget_pku", "nogenes_healthy", "nogenes_pku", "wide_healthy", "wide_pku", "altpku_pku", "gem211_healthy"):
        base = f"avg_{case.rsplit('_', 1)[1]}_s1"
        if finished(version, f"{case}_s1") and finished(version, base):
            rows.append(compare(version, base, f"{case}_s1"))
            sizes.append(dict(run=f"{case}_s1") | by_size(summary(version, base)["mean"], summary(version, f"{case}_s1")["mean"]))
    for run in ("avg_healthy_s1", "avg_pku_s1"):  # the instance before the second pass of curation
        if version != "v0" and finished(version, run) and finished("v0", run):
            rows.append(compare(version, run, run, "v0") | dict(run=f"v0_{run.split('_')[1]}_s1"))
            sizes.append(dict(run=f"v0_{run.split('_')[1]}_s1") | by_size(summary(version, run)["mean"], summary("v0", run)["mean"]))
    save(version, "sensitivity_by_size", pd.DataFrame(sizes))
    return save(version, "sensitivity", pd.DataFrame(rows))


# ---------------------------------------------------------------- can a classifier tell PKU from healthy?

def coupled(X: np.ndarray, person: np.ndarray, inputs: np.ndarray) -> np.ndarray:
    """Share of the variance of each flux that the inputs explain linearly inside one person; median over people."""
    out = []
    for k in np.unique(person):
        Z = X[person == k] - X[person == k].mean(0)
        basis = Z[:, inputs] / np.maximum(Z[:, inputs].std(0), 1e-15)
        U, s, _ = np.linalg.svd(basis, full_matrices=False)
        U = U[:, s > 1e-8 * s[0]]
        n = (Z ** 2).sum(0)
        out.append(np.where(n > 0, ((U.T @ Z) ** 2).sum(0) / np.maximum(n, 1e-300), 0.0))
    return np.median(out, 0)


def classifier(version: str, draws: int = 100, seed: int = 0) -> pd.DataFrame:
    from sklearn.linear_model import RidgeClassifier

    who = people(version)
    if len(who) < 5:
        raise SystemExit(f"classifier needs at least 5 people; {len(who)} are finished")
    network = io.load_network(version, io.load_cases(version).set_index("case").loc[f"{who[0]}_healthy", "network"])
    n, rng = len(network.reactions), np.random.default_rng(seed)
    X, y, g = [], [], []
    for k, p in enumerate(who):
        for label, c in enumerate(("healthy", "pku")):
            v = io.read_run(io.run_dir(version, f"{p}_{c}_s1"), dense=n)["v"]
            X.append(v[np.sort(rng.choice(len(v), draws, replace=False))].astype(np.float64))
            y += [label] * draws
            g += [k] * draws
    X, y, g = np.concatenate(X), np.array(y), np.array(g)
    lb, ub = (np.stack([np.stack([getattr(io.load_case(version, f"{p}_{c}"), side) for c in ("healthy", "pku")]) for p in who]) for side in ("lb", "ub"))
    window = ((np.ptp(lb, 1) > 1e-9) | (np.ptp(ub, 1) > 1e-9)).any(0) | (np.ptp(lb, 0) > 1e-9).any(0) | (np.ptp(ub, 0) > 1e-9).any(0)
    moves = X.std(0) > 1e-9
    r2 = np.zeros(n)
    r2[moves] = coupled(X[:, moves], g, np.flatnonzero(window[moves]))
    sets = {"all reactions": moves, "PAH alone": np.arange(n) == network.index["MAR08539"], "without the inputs": moves & ~window}
    sets |= {f"also without fluxes that the inputs explain, R2 >= {t}": moves & ~window & (r2 < t) for t in (.9, .5, .1)}
    rows = []
    for name, k in sets.items():
        def accuracy(train: np.ndarray, test: np.ndarray) -> float:
            m, s = X[train][:, k].mean(0), np.maximum(X[train][:, k].std(0), 1e-9)
            z = lambda i: np.clip((X[i][:, k] - m) / s, -10, 10)
            return float(RidgeClassifier(alpha=100.0, solver="cholesky").fit(z(train), y[train]).score(z(test), y[test]))
        half = rng.permutation(len(y))
        fold = np.arange(len(who)) % 5
        by_person = [accuracy(np.flatnonzero(fold[g] != f), np.flatnonzero(fold[g] == f)) for f in range(5)]
        rows.append(dict(reactions_used=name, n=int(k.sum()), accuracy_by_draw=accuracy(half[len(y) // 2:], half[:len(y) // 2]),
                         accuracy_by_person=float(np.mean(by_person)), worst_fold=float(min(by_person)), people=len(who), draws_per_run=draws))
        print(rows[-1], flush=True)
    return save(version, "classifier", pd.DataFrame(rows))


# ---------------------------------------------------------------- what moves the split of the two phenyl acids?

def split(version: str, draws: int = 2560, threads: int = 3) -> pd.DataFrame:
    """Phenylpyruvate and phenyllactate output of the average PKU liver when the changes since v0 are taken back.

    The instances differ in the corrections of the second pass, in the fat store of the liver, and in the VLDL output that the liver
    can reach, which is an input. Short runs: enough for a mean, not for the convergence limits of the campaign."""
    from pku_wbm.sampling.polytope import prepare
    from pku_wbm.sampling.sparse_chr import sample

    new, old = io.load_case(version, "avg_pku"), io.load_case("v0", "avg_pku")
    to, frm = new.network.index, old.network.index
    inputs = set(io.load_inputs(version).query("case == 'avg_pku'")["reaction"])
    shared = [r for r in new.ids if r in frm]
    changes = {"corrections": [r for r in shared if r not in inputs], "VLDL": [r for r in shared if r in inputs]}
    rows = []
    for name, back, store in (("nothing", (), True), ("the corrections of the second pass", ("corrections",), True), ("the VLDL output", ("VLDL",), True),
                              ("the VLDL output and the fat store", ("VLDL",), False), ("everything", ("corrections", "VLDL"), False)):
        lb, ub = new.lb.copy(), new.ub.copy()
        for r in (r for part in back for r in changes[part]):
            lb[to[r]], ub[to[r]] = old.lb[frm[r]], old.ub[frm[r]]
        if not store:
            lb[to["LIV_VSTORE"]] = ub[to["LIV_VSTORE"]] = 0.0
        got = sample(prepare(new.S, lb, ub, new.ids), draws=draws, threads=threads, longer=0)
        pyruvate, lactate = (np.abs(got.v[to[r]]) * 1000 for r in ("MAR11438", "MAR10440"))
        rows.append(dict(taken_back=name, phenylpyruvate=float(pyruvate.mean()), phenyllactate=float(lactate.mean()),
                         total=float((pyruvate + lactate).mean()), ess_min=got.checks["ess_min"], rhat_max=got.checks["rhat_max"], draws=draws))
        print(rows[-1], flush=True)
    return save(version, "phenyl_acid_split", pd.DataFrame(rows))


# ---------------------------------------------------------------- tests of the network, without samples

def acceptance(version: str, processes: int = 3) -> pd.DataFrame:
    from pku_wbm.liver import acceptance as A
    from pku_wbm.liver.model import corrected, liver, load_model

    raw = load_model()
    model = corrected(raw, version)
    network = liver(model, version)
    rows = []
    for label, net in (("release", raw), ("corrected", model), ("liver", network)):
        found = A.impossible_conversions(net)
        rows.append(dict(test="impossible conversions still possible", network=label, count=sum(t > 1e-6 for t in found.values()), of=len(found)))
    for which, protons in (("Essential", True), ("Full", True), ("Full", False)):
        passed, total, _ = A.functions(model, which, protons, processes)
        rows.append(dict(test=f"{which.lower()} functions kept, H+ {'free' if protons else 'closed'}", network="corrected", count=passed, of=total))
    lost = A.inborn_errors(network, version, processes)
    save(version, "inborn_errors", pd.DataFrame([dict(error=e, loses=bool(x), functions_lost="; ".join(x)) for e, x in lost.items()]))
    return save(version, "acceptance", pd.DataFrame(rows))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parts = dict(contrast=contrast, prediction=prediction, replicates=replicates, sensitivity=sensitivity, acceptance=acceptance, split=split, classifier=classifier)
    ap.add_argument("part", choices=[*parts, "all"])
    ap.add_argument("--version", default="v1")
    a = ap.parse_args()
    for name in (parts if a.part == "all" else [a.part]):
        table = parts[name](a.version)
        print(f"{name}: {len(table)} rows")
    done = [read_json(p) for p in (io.base_dir() / a.version / "runs").glob("*/DONE.json")]
    print(json.dumps(dict(version=a.version, finished_runs=len(done), codes=sorted({d["code_sha"][:12] for d in done if "code_sha" in d}))))
    return 0


if __name__ == "__main__":  # the test of the functions starts processes that import this file
    sys.exit(main())
