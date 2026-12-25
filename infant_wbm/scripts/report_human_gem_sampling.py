"""Write the report of the Human-GEM sampling: the text of report_human_gem_sampling.md with the numbers of the saved results.

    .venv/bin/python scripts/report_human_gem_sampling.py --version v1 [--check]

The text calls the functions of `Numbers` between double braces. What has not run yet says so instead of a number.
--check writes nothing and fails when the report on disk differs from what the saved results give.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from analyse_human_gem_sampling import CURRENT, people, summary  # noqa: E402
from pku_wbm import campaign_io as io  # noqa: E402
from pku_wbm.paths import PROJECT_ROOT  # noqa: E402

TEXT = Path(__file__).with_suffix(".md")
REPORT = PROJECT_ROOT / "reports" / "Sampling Human-GEM - healthy and PKU liver.md"
DICTIONARY = REPORT.with_name("Sampling Human-GEM - data dictionary of the graph.md")
PENDING = "*Not run yet.*"
ROWS = [  # label, reactions whose absolute fluxes are added, where the difference between healthy and PKU comes from
    ("Phe → Tyr (PAH)", ("MAR08539",), "input"), ("Phe → phenylpyruvate (transamination)", ("MAR06725",), "input"), ("Tyr uptake", ("MAR09064",), "input"),
    ("Phe uptake", ("MAR09043",), "input when healthy; in PKU, follows from PAH and the transamination"), ("BH4 recycling (QDPR, with NADH and with NADPH)", ("MAR03925", "MAR04523"), "equals PAH"),
    ("Tyr breakdown (HPD)", ("MAR06772",), "follows from Tyr uptake and PAH"), ("Phenylpyruvate + phenyllactate output", ("MAR11438", "MAR10440"), "follows from the transamination"),
    ("O₂ uptake", ("MAR09048",), "input, the same in both"), ("Glucose output", ("MAR09034",), "input, the same in both"), ("ATP synthase", ("MAR06916",), "result")]


def table(head: list[str], rows: list[list[Any]]) -> str:
    return "\n".join("| " + " | ".join(re.sub(r"\|([^|]+)\|", r"abs(\1)", str(c)).replace("|", "/") for c in r) + " |" for r in [head, ["---"] * len(head), *rows])


def num(x: float, digits: int = 3) -> str:
    """Three significant figures without exponents: 1,234; 12.3; 0.0123."""
    if not np.isfinite(x):
        return "–"
    if x == 0:
        return "0"
    places = max(0, digits - 1 - int(np.floor(np.log10(abs(x)))))
    return f"{round(x, places):,.{places}f}" if places else f"{round(x, digits - 1 - int(np.floor(np.log10(abs(x))))):,.0f}"


class Numbers:
    def __init__(self, version: str):
        self.V = version
        self.cases = io.load_cases(version).set_index("case")
        self.inputs = io.load_inputs(version)
        self.done = {p.parent.name: json.loads(p.read_text()) for p in sorted((io.base_dir() / version / "runs").glob("*/DONE.json"))}

    # ---- helpers
    def check(self, run: str) -> dict[str, Any]:
        return self.done[run]["checks"]

    def median(self, reaction: str, run: str) -> float:
        return abs(float(summary(self.V, run).loc[reaction, "q50"]))

    def saved(self, name: str) -> pd.DataFrame | None:
        path = io.base_dir() / self.V / "analysis" / f"{name}.csv"
        return pd.read_csv(path) if path.exists() else None

    # ---- text
    def status(self) -> str:
        want = len(self.cases) + 6  # three seeds of the three average cases, one of every other
        return f"{len(self.done)} finished runs." if len(self.done) >= want else f"Draft with {len(self.done)} finished runs; the full campaign has {want}."

    def draws(self) -> str:
        return f"{self.check('avg_healthy_s1')['draws']:,}"

    def moving(self) -> str:
        return f"{round(self.check('avg_healthy_s1')['reactions'], -2):,}"

    def seconds(self) -> str:
        t = [d["seconds"] for d in self.done.values()]
        return f"about {np.median(t):.0f} s"

    def percent(self, label: str) -> str:
        return f"{self.share(label):.0f} %"

    def times(self, label: str) -> str:
        return f"{self.share(label) / 100:.0f}"

    def graph_runs(self) -> int:
        return len([r for r in self.done if not r.startswith(("loo_", "gem211"))])

    def differences_text(self) -> str:
        """What the frozen bounds of healthy and PKU do not share, in the average and in every virtual person."""
        names = {"MAR08539": "the flux of PAH", "MAR06725": "the transamination of phenylalanine", "MAR09064": "tyrosine uptake", "MAR09043": "phenylalanine uptake, held near its measured mean only in the healthy liver, with a wide range in PKU",
                 "MAR10439": "the ceiling of phenylacetate uptake", "MAR09391": "the ceiling of phenylacetylglutamine output"}
        found: dict[str, int] = {}
        who = ["avg", *sorted(self.cases.loc[self.cases["person"].str.fullmatch(r"p\d+"), "person"].unique())]
        for p in who:
            x, y = (io.load_case(self.V, f"{p}_{c}") for c in ("healthy", "pku"))
            for i in np.flatnonzero((np.abs(x.lb - y.lb) > 1e-12) | (np.abs(x.ub - y.ub) > 1e-12)):
                found[x.ids[i]] = found.get(x.ids[i], 0) + 1
        other = sorted(set(found) - set(names))
        text = f"**PKU.** The bounds of healthy and classic PKU differ in {len(found)} reactions, in the average person and in the {len(who) - 1} virtual ones: " + "; ".join(n for r, n in names.items() if r in found) + ". "
        return text + (f"They also differ in {', '.join(other)}." if other else "The two ceilings follow the concentration of phenylacetate in plasma. Every other bound is the same number in both conditions, so any other difference between them comes from these.")

    def added(self, run: str, reactions: tuple[str, ...]) -> np.ndarray:
        """Sum of the absolute fluxes of some reactions, per draw, umol/gDW/h."""
        got, ids = io.read_run(io.run_dir(self.V, run)), summary(self.V, run).index
        return 1000 * sum(np.abs(got["v"][:, np.flatnonzero(got["rxn"] == ids.get_loc(r))[0]]) for r in reactions)

    def middle(self, run: str, label: str) -> float:
        return float(np.median(self.added(run, next(r for n, r, _ in ROWS if n.startswith(label)))))

    def share(self, label: str, run: str = "avg_pku_s1") -> float:
        return 100 * self.middle(run, label) / self.middle("avg_healthy_s1", label)

    def causes_text(self) -> str:
        """Why the fluxes of the Phe and Tyr routes change, with the balances behind it."""
        names = ("Phe → Tyr", "Phe → phenylpyruvate", "Phe uptake", "Tyr uptake", "Tyr breakdown", "BH4", "Phenylpyruvate +")
        h, p = ({n: self.middle(f"avg_{c}_s1", n) for n in names} for c in ("healthy", "pku"))
        fall, uptake, pah = (h[n] - p[n] for n in ("Tyr breakdown", "Tyr uptake", "Phe → Tyr"))
        rest = h["Phe uptake"] - h["Phe → Tyr"] - h["Phe → phenylpyruvate"]
        apart = max(float(np.abs(self.added(f"avg_{c}_s1", ("MAR03925", "MAR04523")) - self.added(f"avg_{c}_s1", ("MAR08539",))).max()) for c in ("healthy", "pku"))
        text = (f"**The routes of phenylalanine and tyrosine restate the inputs.** The balances leave them no choice. Every turn of PAH oxidises one BH4, so BH4 recycling equals PAH in every draw (largest difference {apart:.0e}). "
                f"Phenylalanine uptake is PAH plus the transamination plus {num(rest)} for protein. The two acids carry away almost all that the transamination makes ({num(h['Phenylpyruvate +'])} of {num(h['Phe → phenylpyruvate'])} in the healthy liver). Tyrosine breakdown falls by {num(fall)}: "
                f"{num(uptake)} ({100 * uptake / fall:.0f} %) because less tyrosine enters, and {num(pah)} ({100 * pah / fall:.0f} %) because PAH makes less.")
        if "tyrpku_pku_s1" in self.done:
            text += (f" The lower tyrosine uptake in PKU is our judgement: the healthy uptake times the ratio of tyrosine in plasma. With the healthy uptake instead, tyrosine breakdown in PKU stays at "
                     f"{self.share('Tyr breakdown', 'tyrpku_pku_s1'):.0f} % of the healthy flux instead of {self.share('Tyr breakdown'):.0f} %.")
        return text

    ROUTES = {"MAR05074", "MAR05099", "MAR02299", "MAR06768", "MAR06772", "MAR06774", "MAR06776", "MAR06778", "MAR06780", "MAR06781", "MAR08538", "MAR03925", "MAR04523", "MAR09936", "MAR09960",
              "MAR10440", "MAR11438", "MAR11442", "MAR05536", "MAR06726", "MAR11440", "MAR11780"}  # transport and reactions of Phe, Tyr, their acids and BH4

    def reach_text(self) -> str:
        t, noise = self.saved("reach"), self.saved("reach_noise")
        if t is None:
            return PENDING
        n, q = int(t["people"].iloc[0]), t[~t["bounds_differ"]]
        q = q.assign(most=q[["people_grow", "people_shrink"]].max(axis=1), least=q[["people_grow", "people_shrink"]].min(axis=1))
        a, everybody = q[q["average"] != 0], q[q["most"] == n]
        out = a[~a["id"].isin(self.ROUTES)]
        half = out[(out["most"] >= n / 2) & (out["least"] <= 1)].sort_values("most", ascending=False)
        text = (f"**Does the change reach further?** We count a flux as changed when its mean differs by 10 % or more and by more than five standard errors. In the average person, {len(a)} reactions whose bounds are the same in "
                f"both conditions change so with each of the three seeds; between two seeds of one condition, {noise['reactions'].min()} to {noise['reactions'].max()} do. {len(a) - len(out)} of the {len(a)} carry phenylalanine, tyrosine, their acids or BH4. "
                f"The other {len(out)} are carriers and side routes. ")
        if len(half):
            text += (f"Of these, {len(half)} change in one direction in at least half of the people: "
                     + "; ".join(f"{x['name'][:1].lower() + x['name'][1:]} ({x['id']}, {'more' if x['people_grow'] > x['people_shrink'] else 'less'} in {x['most']})" for _, x in half.iterrows())
                     + ". They are hints at most, because the bounds leave the choice of carrier and of side route open. ")
        inside = everybody["id"].isin(self.ROUTES).all()
        each = q[["people_grow", "people_shrink"]].to_numpy().sum() / n
        text += f"Within a single person more fluxes change, {each:,.0f} on average, but mostly in directions that vary from person to person. "
        return text + (f"In all {n} people, {len(everybody)} reactions change in the same direction" + (", and every one of them is on the routes of phenylalanine, tyrosine and BH4." if inside else
                       f"; {', '.join(everybody.loc[~everybody['id'].isin(self.ROUTES), 'id'])} lie outside the routes of phenylalanine, tyrosine and BH4.") + self.earlier_text())

    def earlier_text(self) -> str:
        """What the first round of the campaign, with windows searched separately for each condition, would have said."""
        path = io.base_dir() / "v1" / "analysis" / "reach.csv"
        if self.V != "v2" or not path.exists():
            return ""
        per = lambda t: float((t[~t["bounds_differ"]][["people_grow", "people_shrink"]].sum(axis=1)).sum() / t["people"].iloc[0])
        old, new = pd.read_csv(path), self.saved("reach")
        count = lambda t: int((~t["bounds_differ"] & (t["average"] != 0)).sum())
        return (f"\n\n**A fault that the review of this report found.** In an earlier round (instance `v1`) we searched the nearest feasible state separately for each condition. Windows that healthy and PKU should share, such as those of VLDL and "
                f"oxygen, moved apart, and the comparison mixed PKU with that shift: {count(old)} reactions changed in the average person instead of {count(new)}, and {per(old):,.0f} per virtual person instead of {per(new):,.0f}. "
                "All results here come from the corrected instance.")

    def altpku_text(self) -> str:
        if "altpku_pku_s1" not in self.done:
            return ""
        x = {(n, r): self.share(n, r) for n in ("Phe → Tyr", "BH4", "Tyr breakdown") for r in ("avg_pku_s1", "altpku_pku_s1")}
        return (f"**The PAH flux in PKU is uncertain.** Two articles disagree about what is left of PAH in classic PKU. With the one we use, PAH and BH4 recycling keep {x['Phe → Tyr', 'avg_pku_s1']:.0f} % of the healthy flux and tyrosine "
                f"breakdown {x['Tyr breakdown', 'avg_pku_s1']:.0f} %; with the other, {x['Phe → Tyr', 'altpku_pku_s1']:.0f} % and {x['Tyr breakdown', 'altpku_pku_s1']:.0f} %. "
                f"Half of our value, the middle of the first range if the whole of it is reduced to the share of the liver, needs no run: by the balances BH4 recycling would halve too, and tyrosine breakdown would lose another "
                f"{num(self.middle('avg_pku_s1', 'Phe → Tyr') / 2, 2)} µmol/gDW/h.")

    def capped_balance(self) -> str:
        worst = [self.check(r)["stored_balance"] for r in ("budget_healthy_s1", "budget_pku_s1") if r in self.done]
        return f"{max(worst):.0e}" if worst else "–"

    def left_out_close(self) -> str:
        t = self.saved("prediction_left_out")
        return "–" if t is None or "z" not in t else f"{(t['z'].abs() <= 2).sum()} of {len(t)}"

    def acids_wide(self) -> str:
        w, b = (np.mean(self.added(f"{c}_pku_s1", ("MAR11438", "MAR10440"))) for c in ("wide", "avg"))
        return f"{100 * (w / b - 1):+.0f} %".replace("-", "−")

    def network_table(self) -> str:
        c, k, body = self.cases.loc["avg_healthy"], self.check("avg_healthy_s1"), io.load_case(self.V, "avg_healthy")
        n, shut = body.network, int(((body.lb == 0) & (body.ub == 0)).sum())
        zero, total = c["blocked"] + k["always_zero"], n.S.shape[1]
        return table(["", "Healthy average liver"], [
            ["Metabolites and totals × reactions", f"{n.S.shape[0]:,} × {total:,}"], ["Reactions with corrected bounds", len(n.corrections)],
            ["Closed by a bound: exchanges, corrections, and " + f"{c['closed_by_genes']:,} by genes", f"{shut - c['blocked']:,}"], ["Held at zero by the balances", f"{zero:,}"],
            ["Can only turn in loops, zero after their removal", f"{total - shut - k['always_zero'] - k['reactions']:,}"],
            ["Reactions that move", f"{k['reactions']:,}"], ["Dimension of the space of states", f"{k['dimension']:,}"]])

    def corrections(self) -> pd.DataFrame:
        t = pd.read_csv(PROJECT_ROOT / "config" / "human_gem_corrections.csv")
        return t[t["versions"].str.contains("2.2.0") & ((t["since"] == "v0") | (self.V != "v0"))]

    def corrections_text(self) -> str:
        return f"We change the bounds of {len(self.corrections())} reactions of the release."

    def acceptance_text(self) -> str:
        t = self.saved("acceptance")
        if t is None:
            return PENDING
        n = {(x["test"], x["network"]): (x["count"], x["of"]) for _, x in t.iterrows()}
        free, closed = n["full functions kept, H+ free", "corrected"], n["full functions kept, H+ closed", "corrected"]
        essential, was, now = n["essential functions kept, H+ free", "corrected"], n["impossible conversions still possible", "release"], n["impossible conversions still possible", "corrected"]
        return (f"With all exchanges closed, the release allows {was[0]} of {was[1]} conversions that should be impossible, such as NADH to NADPH for free or ATP from nothing; the corrected network allows {now[0]}. "
                f"It keeps {essential[0]} of the {essential[1]} essential functions and {free[0]} of the {free[1]} functions of the full list of the authors. The full list needs free exchange of H⁺; without it "
                f"{closed[1] - closed[0]} fail, only because protons do not balance.")

    def corrections_table(self) -> str:
        why = dict(authors="Removed by the authors on their development branch after 2.2.0", test="Closes an impossible conversion or a false route, found with a test",
                   energy="Direction fixed by the energy of the reaction: 13 with the energies that the model publishes, and MAR08987 with our own estimate", judgement="Judgement, with its reason in the table")
        n = self.corrections()["kind"].value_counts()
        return table(["Kind", "Reactions", "Reason"], [[k, n[k], w] for k, w in why.items() if k in n])

    def inputs_table(self) -> str:
        t = self.inputs[self.inputs["case"].isin(["avg_healthy", "avg_pku"])]
        net = io.load_network(self.V, self.cases.loc["avg_healthy", "network"])
        names = pd.read_csv(PROJECT_ROOT / "config" / "liver_fasting_bounds.csv").drop_duplicates("reaction").set_index("reaction")["name"]
        rows = []
        for r, g in t.groupby("reaction", sort=False):
            g = g.set_index("case")
            same = len(g) == 2 and np.allclose(*g[["mean", "sd"]].to_numpy(float))
            for case, x in (g.iloc[:1] if same else g).iterrows():
                who = "both" if same else case.removeprefix("avg_").replace("pku", "PKU")
                rows.append([f"{names.get(r, net.reactions['name'][net.index[r]])} ({r})", who, f"{num(1000 * x['mean'])} ± {num(1000 * x['sd'], 2)}", f"{x['z']:+.2f}".replace("-0.00", "0").replace("+0.00", "0"), x["status"]])
        return table(["Flux", "Condition", "Published mean ± SD, µmol/gDW/h (uptake negative)", "Moved, SD", "Kind"], rows)

    def moved_people_text(self) -> str:
        t = self.inputs[self.inputs["case"].str.fullmatch(r"p\d+_(healthy|pku)")]
        if t.empty:
            return ""
        far, cases = t[t["z"].abs() > .5], t["case"].nunique()
        count = lambda r: far[far["reaction"] == r]["case"].nunique()
        healthy, top = t["case"].str.endswith("healthy"), t.loc[t["z"].abs().idxmax()]
        names = pd.read_csv(PROJECT_ROOT / "config" / "liver_fasting_bounds.csv").drop_duplicates("reaction").set_index("reaction")["name"]
        return (f"Independent draws do not always fit together. In {far['case'].nunique()} of the {cases} combinations at least one flux had to move by more than half a standard deviation from its draw: "
                f"VLDL in {count('MAR09049')}, and phenylalanine uptake in {count('MAR09043')} of the {t[healthy]['case'].nunique()} healthy ones. The largest move is {abs(top['z']):.1f} standard deviations "
                f"({names.get(top['reaction'], top['reaction'])}, {top['case'].replace('_', ', ').replace('pku', 'PKU')}).")

    def hepg2_text(self) -> str:
        t = self.saved("ranges")
        if t is None:
            return PENDING
        x = t[t["what"] == "PAH in HepG2"].set_index("window_sd")[["low", "high"]] * 1000
        return (f"The measured growth and 23 measured exchanges of HepG2 cells force PAH to work, although the model is told nothing about PAH: with every rate free within two standard deviations of its measured value, PAH must carry "
                f"between {x.loc[2, 'low']:.1f} and {x.loc[2, 'high']:.1f} µmol/gDW/h, and never zero. The two HepG2 runs use windows of 0.04 standard deviations around the nearest feasible rates, which narrow it to {x.loc[0, 'low']:.1f} to "
                f"{x.loc[0, 'high']:.1f}; that precision is ours and not of the data. In the PKU cell (`hepg2_pku`) PAH may carry 3 % of the middle of that range at most.")

    def vldl_text(self) -> str:
        t = self.saved("ranges")
        if t is None:
            return ""
        x = t[t["what"].str.startswith("VLDL")].set_index("window_sd")["high"] * 1000
        m = self.inputs.set_index(["case", "reaction"]).loc[("avg_healthy", "MAR09049")]
        return (f"In the average person the secretion of VLDL lies {abs(m['z']):.1f} standard deviations below the published mean ({num(1000 * m['mean'], 2)} µmol/gDW/h). With the other measured fluxes within 0.1 standard deviations of their means, at most "
                f"{num(x[.1], 2)} is possible; within 0.5, {num(x[.5], 2)}. So the published value is possible. It is low here because the search for the nearest state puts the misfit on the least certain flux.")

    def store_share(self) -> str:
        m = summary(self.V, "avg_healthy_s1")["mean"]
        return f"{100 * m['LIV_VSTORE'] / (m['LIV_VSTORE'] + m['LIV_VTAG']):.0f} %" if "LIV_VSTORE" in m else "none"

    def bounds_rows(self) -> int:
        return len(pd.read_csv(PROJECT_ROOT / "config" / "liver_fasting_bounds.csv"))

    def loops_text(self) -> str:
        k = self.check("avg_healthy_s1")
        return (f"{k['loop_reactions']:,} reactions of the healthy liver can turn in closed circles without any net conversion, which thermodynamics forbids and the "
                "uniform law would fill with flux up to the bounds.")

    def checks_table(self) -> str:
        runs = [r for r in ("avg_healthy_s1", "avg_mild_s1", "avg_pku_s1") if r in self.done]
        k = [self.check(r) for r in runs]
        f = lambda key, form: [form.format(x[key]) for x in k]
        return table(["Check", "Limit", *(self.cases.loc[r.removesuffix("_s1"), "condition"].replace("pku", "classic PKU") for r in runs)], [
            ["Largest R̂ of any sampled flux", "< 1.01", *f("rhat_max", "{:.4f}")], ["Effective draws of the slowest flux", "≥ 400", *f("ess_min", "{:,.0f}")],
            ["Largest R̂ of 13 sums over all free fluxes", "< 1.01", *f("collective_rhat_max", "{:.4f}")], ["Effective draws of those sums", "≥ 400", *f("collective_ess_min", "{:,.0f}")],
            ["Largest R̂ after removing loops", "< 1.01", *f("loops_rhat_max", "{:.4f}")], ["Effective draws after removing loops", "≥ 400", *f("loops_ess_min", "{:,.0f}")],
            ["Centre starts against vertex starts, RMS of z", "< 1.25", *f("start_rms", "{:.3f}")], ["The same, largest z", "< 6", *f("start_max", "{:.2f}")],
            ["Place of the draw in its stretch, mean", "0.5 ± 0.003", *(f"{x['chord']['mean']:.4f}" for x in k)], ["The same, spread", "1 ± 0.015", *(f"{x['chord']['spread']:.4f}" for x in k)],
            ["Largest error of the balance S v = 0", "≤ 1e-6", *f("loops_balance", "{:.0e}")], ["Bounds crossed by more than the tolerance", "0", *f("loops_violation", "{:g}")],
            ["Fluxes that never moved", "0", *f("stopped", "{}")]])

    def convergence_text(self) -> str:
        r, e = max(self.check(x)["rhat_max"] for x in self.done), min(self.check(x)["ess_min"] for x in self.done)
        again = sum(len(self.check(x).get("history", [])) > 1 for x in self.done)
        return (f"Over the {len(self.done)} finished runs, the largest R̂ is {r:.4f} and the slowest flux has {e:,.0f} effective draws; "
                f"{again or 'none'} of them needed more steps than planned.")

    def replicates_text(self) -> str:
        t = self.saved("replicates")
        return "" if t is None else (f"**Three seeds.** The {len(t)} pairs of runs of the same person and condition with different seeds differ as independent samples should: "
                                     f"RMS of the standardised differences between {t['z_rms'].min():.2f} and {t['z_rms'].max():.2f} (1 is expected).")

    def phe_table(self) -> str:
        cases = ("healthy", "mild", "pku")

        def cell(x: np.ndarray) -> str:
            mid, lo, hi = np.quantile(x, [.5, .05, .95])
            return f"{num(mid)} ({num(lo)}–{num(hi)})"
        rows = []
        for name, reactions, origin in ROWS:
            x = {c: self.added(f"avg_{c}_s1", reactions) for c in cases}
            rows.append([f"{name} ({' + '.join(reactions)})", *(cell(x[c]) for c in cases), num(np.median(x["pku"]) / np.median(x["healthy"]), 2), origin])
        return table(["Flux", "Healthy", "Mild PKU", "Classic PKU", "Classic / healthy", "Where the difference comes from"], rows)

    def splits_text(self) -> str:
        """The two pairs of routes whose shares the bounds leave open."""
        q = lambda r: " to ".join(num(x) for x in np.quantile(self.added("avg_pku_s1", (r,)), [.05, .95]))
        return (f"In classic PKU the output of phenylpyruvate alone goes from {q('MAR11438')} (5th to 95th percentile), that of phenyllactate from {q('MAR10440')}, and BH4 recycling with NADH alone from {q('MAR03925')}. "
                "The bounds fix the sums and leave the shares open, so the tables give sums.")

    def people_pairs(self, reactions: tuple[str, ...]) -> np.ndarray:
        """Mean flux per person: people x (healthy, PKU), umol/gDW/h."""
        return np.array([[1000 * sum(abs(summary(self.V, f"{p}_{c}_s1").loc[r, "mean"]) for r in reactions) for c in ("healthy", "pku")] for p in people(self.V)])

    def people_text(self) -> str:
        who = people(self.V)
        if len(who) < 3:
            return PENDING
        x = self.people_pairs(("MAR09064",))
        paired, apart = (x[:, 1] - x[:, 0]).mean() / (x[:, 1] - x[:, 0]).std(ddof=1), (x[:, 1] - x[:, 0]).mean() / np.sqrt(x.var(0, ddof=1).sum())
        return (f"Each of the {len(who)} virtual people was sampled healthy and with classic PKU. The effect is the mean difference between PKU and healthy divided by its spread between people. It is large because we gave both conditions of a "
                f"person the same place in the published spread; for tyrosine uptake it is {paired:.1f}, and it would be about {apart:.1f} if the two were independent.".replace("-", "−"))

    def people_table(self) -> str:
        if len(people(self.V)) < 3:
            return ""
        rows = []
        for name, reactions, origin in ROWS:
            x = self.people_pairs(reactions)
            d = x[:, 1] - x[:, 0]
            rows.append([f"{name}", num(x[:, 0].mean()), num(x[:, 1].mean()), num(x[:, 1].mean() / x[:, 0].mean(), 2), f"{d.mean() / d.std(ddof=1):+.1f}", f"{(d > 0).sum()} / {(d < 0).sum()}", origin])
        return table(["Flux", "Healthy, µmol/gDW/h", "Classic PKU", "PKU / healthy", "Effect, SD", "People up / down", "Where the difference comes from"], rows)

    def prediction_text(self) -> str:
        t = self.saved("prediction_left_out")
        if t is None or not (t["state"] == "done").all():
            return PENDING
        near, m = (t["z"].abs() <= 2).sum(), t.set_index("reaction")
        ratio = lambda r: m.loc[r, "median"] / m.loc[r, "measured"]
        return (f"For each of the {len(t)} fluxes that we hold near a published value we removed its window and its measured range, kept only its physical ceiling, and sampled again. The sampled median lies within two published standard "
                f"deviations of the measured mean in {near} of {len(t)}, and the measured mean lies between the 5th and the 95th percentile in {t['covers'].sum()}. PAH is among the close ones: {num(1000 * m.loc['MAR08539', 'median'])} "
                f"against a measured {num(1000 * m.loc['MAR08539', 'measured'])} ± {num(1000 * m.loc['MAR08539', 'measured_sd'], 2)} µmol/gDW/h. But that is not independent evidence: phenylalanine uptake equals PAH plus the transamination plus protein synthesis, so "
                f"the other two stay fixed and give back the third; all three are among the close ones, and the transamination is our judgement and not a measurement. Others are far off: urea falls to {100 * ratio('MAR09438'):.0f} % of its measured flux, and glycerol "
                f"uptake rises to {ratio('MAR09085'):.0f} times.\n\n"
                "**So the sampler does not predict what nobody measured.** The measured values are possible in the model, because the main runs hold them. But the uniform law puts a flux where the body of states has most room, "
                "not where a liver keeps it. The narrow ranges show how the draws concentrate in thousands of dimensions; they are neither the range of what is possible nor an error bar. A flux is as good as the measurements "
                "that tie it: tyrosine breakdown is tied by the balance of two inputs, while a flux far from every input shows only what the bounds allow.")

    def prediction_table(self) -> str:
        t = self.saved("prediction_left_out")
        if t is None or not (t["state"] == "done").all():
            return ""
        plain = pd.read_csv(PROJECT_ROOT / "config" / "liver_fasting_bounds.csv").drop_duplicates("reaction").set_index("reaction")["name"]
        return table(["Flux left out", "Published mean ± SD, µmol/gDW/h", "Sampled median (5–95 %)", "Median off by, SD"], [
            [f"{plain.get(x['reaction'], x['name'])} ({x['reaction']})", f"{num(1000 * x['measured'])} ± {num(1000 * x['measured_sd'], 2)}", f"{num(1000 * x['median'])} ({num(1000 * x['q05'])} to {num(1000 * x['q95'])})", f"{x['z']:+.1f}"] for _, x in t.sort_values("z", key=np.abs).iterrows()])

    def inborn_text(self) -> str:
        t = self.saved("inborn_errors")
        if t is None:
            return PENDING
        lost, kept = t[t["loses"].astype(bool)], t[~t["loses"].astype(bool)]
        extra = " Two of them (PC and HMGCS2) were won by closing detours that the first count exposed, so they are a repair and not a prediction." if self.V != "v0" else ""
        return (f"Without the enzyme, a faithful fasting liver must lose a function that was measured in people. The model does in {len(lost)} of {len(t)} errors: {', '.join(lost['error'])}. "
                f"It does not in {len(kept)}: {', '.join(kept['error'])}.{extra}")

    def sensitivity_text(self) -> str:
        return PENDING if self.saved("sensitivity") is None else ("Each variant changes one choice and is compared with the matching average run. The columns give the mean flux in µmol/gDW/h, and "
                                                                  "the share of reactions whose mean differs by more than 10 %. Two seeds of the same case differ that much in "
                                                                  f"{100 * self.saved('replicates')['changed_by_a_tenth'].mean():.0f} % of the reactions, all of them noise.")

    VARIANTS = dict(budget="Cap on the total flux (250 mmol/gDW/h) instead of removing loops", nogenes="No reaction closed by genes", wide="Window of ±0.5 SD instead of ±0.1",
                altpku="The other published PAH flux in PKU", tyrpku="Tyrosine uptake in PKU as in the healthy liver", gem211="Human-GEM 2.1.1", v0="Before the second pass of curation (v0)")

    def variant(self, run: str) -> str:
        """What a run of the sensitivity group changes, and in whom unless the change itself says so."""
        name, condition = run.split("_")[:2]
        return self.VARIANTS[name] + ("" if "in PKU" in self.VARIANTS[name] else f", {condition.replace('pku', 'PKU')}")

    def size_table(self) -> str:
        t = self.saved("sensitivity_by_size")
        if t is None:
            return ""
        cell = lambda x, k: f"× {x[f'{k}_ratio']:.2f} ({100 * x[f'{k}_differ']:.0f} %)"
        n = t.iloc[0]
        head = [f"{name} ({n[f'{k}_n']:,.0f})" for k, name in (("small", "Under 0.1 µmol/gDW/h"), ("medium", "0.1 to 1"), ("large", "Over 1"))]
        return table(["Variant", *head], [[self.variant(x['run']), *(cell(x, k) for k in ("small", "medium", "large"))] for _, x in t.iterrows()])

    def wide_factor(self) -> str:
        t = self.saved("sensitivity_by_size")
        return "–" if t is None else f"{t.set_index('run').loc['wide_healthy_s1', 'small_ratio']:.1f}"

    def small_share(self) -> str:
        t = self.saved("sensitivity_by_size")
        if t is None:
            return "–"
        x = t.set_index("run").loc["wide_healthy_s1"]
        return f"{100 * x['small_n'] / (x['small_n'] + x['medium_n'] + x['large_n']):.0f} %"

    def split_note(self) -> str:
        t = self.saved("phenyl_acid_split")
        return "" if t is None else f"short runs of {t['draws'].iloc[0]:,} draws with R̂ up to {t['rhat_max'].max():.3f}, enough for a mean but outside the limits of the campaign"

    def split_table(self) -> str:
        t = self.saved("phenyl_acid_split")
        return "" if t is None else table(["Taken back to v0", "Phenylpyruvate", "Phenyllactate", "Sum"], [
            [x["taken_back"], num(x["phenylpyruvate"], 2), num(x["phenyllactate"], 2), num(x["total"])] for _, x in t.iterrows()])

    def sensitivity_table(self) -> str:
        t = self.saved("sensitivity")
        if t is None:
            return ""
        columns = {"Tyr breakdown": ["HPD"], "BH4 recycling": ["QDPR (NADH)", "QDPR (NADPH)"], "Phenylpyruvate output": ["phenylpyruvate export"], "Phenyllactate output": ["phenyllactate export"],
                   "Both acids": ["phenylpyruvate export", "phenyllactate export"]}
        ids = {"HPD": "MAR06772", "QDPR (NADH)": "MAR03925", "QDPR (NADPH)": "MAR04523", "phenylpyruvate export": "MAR11438", "phenyllactate export": "MAR10440"}
        base = {c: summary(self.V, f"avg_{c}_s1")["mean"] for c in ("healthy", "pku")}
        rows = [[f"Base, {c}", "", *(num(1000 * sum(abs(base[c][ids[k]]) for k in ks)) for ks in columns.values())] for c in base]
        rows += [[self.variant(x['run']), f"{100 * x['changed_by_a_tenth']:.0f} %", *(num(1000 * sum(abs(x[k]) for k in ks)) for ks in columns.values())] for _, x in t.iterrows()]
        return table(["Variant", "Reactions that differ", *columns], [[re.sub(r"\bpku\b", "PKU", str(c)) for c in r] for r in rows])

    def graph_text(self) -> str:
        path = io.base_dir() / self.V / "graph" / "check.json"
        if not path.exists():
            return PENDING
        c = json.loads(path.read_text())
        ok, absent = sum(x["ok"] is True for x in c.values()), [k for k, x in c.items() if x["ok"] is None]
        wrong = [k for k, x in c.items() if x["ok"] is False]
        text = (f"The folder `humangem-liver-pku-graph-{self.V}` holds the whole release, the instance and the draws of the runs of sections 5, 6 and 8 as plain safetensors and Parquet files, plus a view for PyTorch Geometric. "
                f"{ok} of its {len(c)} checks pass")
        return text + (f", {len(absent)} wait for parts that are not built yet" if absent else "") + (f", and {len(wrong)} fail: {'; '.join(wrong)}" if wrong else "") + ". Everything is joined by identifier, never by position."

    def graph_table(self) -> str:
        path = io.base_dir() / self.V / "graph" / "check.json"
        if not path.exists():
            return ""
        return table(["Check", "Result", "Measured"], [[k, {True: "pass", False: "**fail**", None: "part not built"}[x["ok"]], x["note"].replace("[]", "").strip()] for k, x in json.loads(path.read_text()).items()])

    def graph_folder(self) -> Path:
        return io.base_dir() / self.V / "graph" / f"humangem-liver-pku-graph-{self.V}"

    def graph_nodes(self) -> str:
        path = self.graph_folder() / "schema.json"
        if not path.exists():
            return ""
        from safetensors import safe_open

        names = [a["name"].split("/")[1] for a in json.loads(path.read_text())["attributes"] if a["name"].startswith("num_nodes/")]
        with safe_open(self.graph_folder() / "graph.safetensors", "np") as f:
            counts = {n: int(np.ravel(f.get_tensor(f"num_nodes/{n}"))[0]) for n in names}
        runs = pd.read_parquet(self.graph_folder() / "tables" / "run.parquet")
        size = sum(p.stat().st_size for p in self.graph_folder().rglob("*") if p.is_file()) / 1e9
        return table(["Node type", "Nodes"], [[k, f"{v:,}"] for k, v in counts.items()]) + f"\n\nIt carries {len(runs)} runs and takes {size:.0f} GB."

    def figure(self, name: str, alt: str, caption: str) -> str:
        path = PROJECT_ROOT / "docs" / "figures" / f"human_gem_sampling_{name}.png"
        return f"![{alt}](../docs/figures/{path.name})\n\n*{caption}*" if path.exists() else ""

    def learning_text(self) -> str:
        c, f, out = self.saved("classifier"), self.saved("flux_completion"), []
        if c is not None:
            strict = c.iloc[-1]
            out.append("**Draws are not people.** A linear classifier tells PKU from healthy. The share of right answers depends on which fluxes it sees and on how the data are split:\n\n" + table(
                ["Fluxes it sees", "Number", "Draws split at random", "People it has not seen", "Worst fifth of the people"],
                [[x["reactions_used"].replace("R2 >= ", "R² ≥ "), f"{x['n']:,}", *(f"{100 * x[k]:.0f} %" for k in ("accuracy_by_draw", "accuracy_by_person", "worst_fold"))] for _, x in c.iterrows()])
                + f"\n\nPAH alone is enough, and PAH is an input. Leaving the inputs out changes little, because many fluxes follow from them. Without every flux that the inputs explain to 10 % or more, "
                f"{strict['n']:,} fluxes are left and {100 * strict['accuracy_by_person']:.0f} % of the answers are right for unseen people (50 % is chance), against {100 * strict['accuracy_by_draw']:.0f} % when draws of the same "
                "person fall on both sides. So a high score here is not a discovery. Split by person; the graph carries the split.")
        if f is not None:
            g = f.groupby(["hidden", "shuffled_edges"])[["least squares", "network", "network + balance"]].mean()
            row = lambda h: [f"{100 * h:.0f} %", *(f"{v:.3f}" for v in g.loc[(h, False)]), *(f"{v:.3f}" for v in g.loc[(h, True)].iloc[1:])]
            t = f[~f["shuffled_edges"]].assign(ratio=lambda x: x["network + balance"] / x["least squares"], better=lambda x: x["network + balance"] < x["least squares"])
            few, many = (t[t["hidden"] == h] for h in (t["hidden"].min(), t["hidden"].max()))
            both = f.pivot(index=["hidden", "seed"], columns="shuffled_edges", values="network + balance")
            beaten, pairs = int((both[True] < both[False]).sum()), len(both)
            out.append(f"**A small graph network adds little to the algebra.** We hid part of the fluxes of people it had not seen and asked for them back. The mean squared error, in units of the variance in training, is below. Answering the mean of training gives {f['training mean'].min():.2f} to {f['training mean'].max():.2f}.\n\n" + table(
                ["Hidden", "Least change that restores the balance", "Network", "Network, then balance", "Network, edges shuffled", "Edges shuffled, then balance"], [row(h) for h in sorted(f["hidden"].unique())])
                + f"\n\nThe values are means of {f['seed'].nunique()} seeds, after a minute of training each. Alone, the network does worse than one step of linear algebra. Followed by that step, its error is "
                f"{few['ratio'].mean():.2f} times that of the step alone with {100 * few['hidden'].iloc[0]:.0f} % hidden, and {many['ratio'].mean():.2f} times with {100 * many['hidden'].iloc[0]:.0f} % hidden (lower in {many['better'].sum()} of {len(many)} seeds). "
                f"The true edges help the network when it works alone. After that step they add nothing: with shuffled edges the error is lower in {beaten} of {pairs} comparisons, "
                f"and {(g.loc[(many['hidden'].iloc[0], True), 'network + balance'] / g.loc[(many['hidden'].iloc[0], True), 'least squares']):.2f} times that of the step alone with {100 * many['hidden'].iloc[0]:.0f} % hidden. "
                "A model that learns from this graph should be compared with that step, and with shuffled edges, not only with the mean.")
        return "\n\n".join(out)


def render(version: str) -> str:
    numbers = Numbers(version)
    text = re.sub(r"\{\{ (.+?) \}\}", lambda m: str(eval(m[1], {k: getattr(numbers, k) for k in dir(numbers) if not k.startswith("_")})), TEXT.read_text())
    return re.sub(r"\n{3,}", "\n\n", text)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", default=CURRENT)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    text = render(a.version)
    if a.check:
        same = REPORT.exists() and REPORT.read_text() == text
        print("the report agrees with the saved results" if same else "the report differs from the saved results")
        return int(not same)
    REPORT.write_text(text)
    print(REPORT)
    if (card := Numbers(a.version).graph_folder() / "README.md").exists():  # the card of the graph is its data dictionary
        DICTIONARY.write_text(card.read_text())
        print(DICTIONARY)
    return 0


if __name__ == "__main__":
    sys.exit(main())
