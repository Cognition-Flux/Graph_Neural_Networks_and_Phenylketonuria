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
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pku_wbm import campaign_io as io  # noqa: E402
from pku_wbm.campaign import PLAN, read_json  # noqa: E402
from pku_wbm.paths import PROJECT_ROOT, raw_dir  # noqa: E402

CURRENT = yaml.safe_load((PROJECT_ROOT / "config" / "human_gem_campaign.yaml").read_text())["sampling"]["instance"]  # the instance of the campaign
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


# ---------------------------------------------------------------- how far does the change reach?

def changed(version: str, a: str, b: str, least: float = .1, noise: float = 5.0) -> pd.Series:
    """+1 or -1 for each reaction whose mean flux grows or shrinks from run a to run b by at least `least` of the larger one and by more
    than `noise` standard errors; 0 for the rest. The size counts, not the sign of the flux; a turn of direction counts as growth."""
    x, y = summary(version, a), summary(version, b)
    d, larger = y["mean"] - x["mean"], np.maximum(x["mean"].abs(), y["mean"].abs())
    error = np.sqrt(x["sd"].fillna(0) ** 2 / x["ess"].fillna(np.inf) + y["sd"].fillna(0) ** 2 / y["ess"].fillna(np.inf))
    ok = (d.abs() >= least * larger) & (d.abs() > noise * error) & (larger > TINY)
    grows = (y["mean"].abs() > x["mean"].abs()) | (np.sign(x["mean"]) * np.sign(y["mean"]) < 0)
    return pd.Series(np.where(ok, np.where(grows, 1, -1), 0), index=x.index)


def subsystems() -> dict[str, str]:
    """Reaction -> pathway, as Human-GEM 2.2.0 gives it."""
    text = (raw_dir() / "Human-GEM-2.2.0" / "model" / "Human-GEM.yml").read_text()
    return dict(re.findall(r"- id: (MAR\d+)\b.*?- subsystem:\s*\n\s*- (.+?)\n", text, flags=re.S))


def reach(version: str) -> pd.DataFrame:
    """Which fluxes PKU changes by 10 % or more: in the average person with three seeds, and in how many virtual people."""
    who = people(version)
    network = io.load_network(version, "liver22")
    cases = [(f"avg_healthy", "avg_pku"), *((f"{p}_healthy", f"{p}_pku") for p in who)]
    differ = np.zeros(len(network.reactions), bool)  # bounds that are not the same in both conditions of a person
    for h, k in cases:
        x, y = io.load_case(version, h), io.load_case(version, k)
        differ |= (np.abs(x.lb - y.lb) > 1e-12) | (np.abs(x.ub - y.ub) > 1e-12)
    average = np.stack([changed(version, f"avg_healthy_s{k}", f"avg_pku_s{k}") for k in (1, 2, 3)])
    noise = {f"{c}_{a}{b}": int(changed(version, f"avg_{c}_s{a}", f"avg_{c}_s{b}").ne(0).sum()) for c in ("healthy", "pku") for a, b in ((1, 2), (1, 3), (2, 3))}
    each = np.stack([changed(version, f"{p}_healthy_s1", f"{p}_pku_s1") for p in who])
    h, k = (summary(version, f"avg_{c}_s1")["mean"].to_numpy() for c in ("healthy", "pku"))
    table = pd.DataFrame(dict(id=network.reactions["id"].to_numpy(), name=network.reactions["name"].to_numpy(), subsystem=network.reactions["id"].map(subsystems()).fillna("added here").to_numpy(),
                              bounds_differ=differ, healthy=h, pku=k, average=np.where((average == average[0]).all(0), average[0], 0),
                              people_grow=(each > 0).sum(0), people_shrink=(each < 0).sum(0), people=len(who)))
    table = table[(table["average"] != 0) | (table[["people_grow", "people_shrink"]].max(axis=1) > 0)]
    save(version, "reach_noise", pd.DataFrame([dict(pair=a, reactions=b) for a, b in noise.items()]))
    table = table.sort_values(["average", "people_grow", "people_shrink"], key=np.abs, ascending=False)
    return save(version, "reach", table, table[table["average"] != 0])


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
    for case in ("budget_healthy", "budget_pku", "nogenes_healthy", "nogenes_pku", "wide_healthy", "wide_pku", "altpku_pku", "tyrpku_pku", "gem211_healthy"):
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


def ranges(version: str) -> pd.DataFrame:
    """Two ranges by linear programming, for windows of k published standard deviations around the measured means: the PAH flux that the
    HepG2 rates force, and the most VLDL that the average healthy liver can give off."""
    from pku_wbm.liver import hepg2, linalg

    rows = []
    c = io.load_case(version, "hepg2_healthy")
    rates = hepg2.read_rates(c.network)
    J, sd = np.array([c.network.index[r] for r in rates.index]), (rates["high"] - rates["low"]).to_numpy() / 2 / 1.96
    best, pah = rates["best"].to_numpy(), c.network.index["MAR08539"]
    for k in (0.0, 1.0, 2.0):  # 0: the frozen windows of the runs
        lb, ub = c.lb.copy(), c.ub.copy()
        if k:
            lb, ub = hepg2.interval_bounds(c.network, rates)
            lb[J], ub[J] = best - k * sd, best + k * sd
        lo, hi = hepg2.forced_range(c.network.S, lb, ub, pah)
        rows.append(dict(what="PAH in HepG2", window_sd=k, low=lo, high=hi))
    c = io.load_case(version, "avg_healthy")
    t = io.load_inputs(version).query("case == 'avg_healthy' and reaction != 'MAR09049'")
    J, vldl = np.array([c.network.index[r] for r in t["reaction"]]), c.network.index["MAR09049"]
    limits = _table_limits(version)
    B, _, scale = linalg.equilibrate(c.S)
    cost = np.zeros(c.S.shape[1])
    cost[vldl] = -1.0
    for k in (0.1, 0.25, 0.5, 1.0):
        lb, ub = c.lb.copy(), c.ub.copy()
        for j, r, m, sd in zip(J, t["reaction"], t["mean"], t["sd"]):
            lo, hi = limits[r]
            v = t.set_index("reaction").loc[r, "value"]
            lb[j], ub[j] = max(lo, min(m - k * sd, v)), min(hi, max(m + k * sd, v))
        lb[vldl], ub[vldl] = 0.0, 1000.0
        status, x = linalg.solve(B, cost, lb / scale, ub / scale, 0.0, 0.0, solver="ipm", time_limit=60.0)
        rows.append(dict(what="VLDL output of the average healthy liver", window_sd=k, low=0.0, high=float(x[vldl] * scale[vldl]) if status == "Optimal" else np.nan))
    return save(version, "ranges", pd.DataFrame(rows))


def _table_limits(version: str) -> dict[str, tuple[float, float]]:
    from pku_wbm.liver.bounds import read_bounds

    t = read_bounds("healthy", version)
    return {r: (x["min"], x["max"]) for r, x in t.iterrows()}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parts = dict(contrast=contrast, reach=reach, prediction=prediction, replicates=replicates, sensitivity=sensitivity, acceptance=acceptance, ranges=ranges, split=split, classifier=classifier)
    ap.add_argument("part", choices=[*parts, "all"])
    ap.add_argument("--version", default=CURRENT)
    a = ap.parse_args()
    for name in (parts if a.part == "all" else [a.part]):
        table = parts[name](a.version)
        print(f"{name}: {len(table)} rows")
    done = [read_json(p) for p in (io.base_dir() / a.version / "runs").glob("*/DONE.json")]
    print(json.dumps(dict(version=a.version, finished_runs=len(done), codes=sorted({d["code_sha"][:12] for d in done if "code_sha" in d}))))
    return 0


if __name__ == "__main__":  # the test of the functions starts processes that import this file
    sys.exit(main())
