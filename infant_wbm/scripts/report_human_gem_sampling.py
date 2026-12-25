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
from analyse_human_gem_sampling import finished, people, summary  # noqa: E402
from pku_wbm import campaign_io as io  # noqa: E402
from pku_wbm.paths import PROJECT_ROOT  # noqa: E402

TEXT = Path(__file__).with_suffix(".md")
REPORT = PROJECT_ROOT / "reports" / "Sampling Human-GEM - healthy and PKU liver.md"
DICTIONARY = REPORT.with_name("Sampling Human-GEM - data dictionary of the graph.md")
PENDING = "*Not run yet.*"
FLUXES = [("MAR08539", "Phe → Tyr (PAH)"), ("MAR06725", "Phe → phenylpyruvate (transamination)"), ("MAR09043", "Phe uptake"), ("MAR09064", "Tyr uptake"),
          ("MAR06772", "Tyr breakdown (HPD)"), ("MAR03925", "BH4 recycling, NADH (QDPR)"), ("MAR04523", "BH4 recycling, NADPH (QDPR)"),
          ("MAR11438", "Phenylpyruvate output"), ("MAR10440", "Phenyllactate output"), ("MAR09048", "O₂ uptake"), ("MAR09034", "Glucose output"),
          ("MAR06916", "ATP synthase")]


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

    def kind(self, reaction: str, cases: tuple[str, str] = ("avg_healthy", "avg_pku")) -> str:
        has = [not self.inputs[(self.inputs["reaction"] == reaction) & (self.inputs["case"] == c)].empty for c in cases]
        return "input" if all(has) else "input when healthy, result in PKU" if has[0] else "input in PKU" if has[1] else "**result**"

    # ---- text
    def status(self) -> str:
        want = 59 + 23
        return f"{len(self.done)} finished runs." if len(self.done) >= want else f"Draft with {len(self.done)} finished runs; the full campaign has {want}."

    def draws(self) -> str:
        return f"{self.check('avg_healthy_s1')['draws']:,}"

    def moving(self) -> str:
        return f"{round(self.check('avg_healthy_s1')['reactions'], -2):,}"

    def seconds(self) -> str:
        t = [d["seconds"] for d in self.done.values()]
        return f"about {np.median(t):.0f} s"

    def percent(self, r: str) -> str:
        return f"{100 * self.median(r, 'avg_pku_s1') / self.median(r, 'avg_healthy_s1'):.0f} %"

    def times(self, r: str) -> str:
        return f"{self.median(r, 'avg_pku_s1') / self.median(r, 'avg_healthy_s1'):.0f}"

    def ketoacids(self, run: str) -> np.ndarray:
        """Phenylpyruvate plus phenyllactate given off, per draw, umol/gDW/h."""
        got = io.read_run(io.run_dir(self.V, run))
        ids = summary(self.V, run).index
        return 1000 * sum(np.abs(got["v"][:, np.flatnonzero(got["rxn"] == ids.get_loc(r))[0]]) for r in ("MAR11438", "MAR10440"))

    def altpku_ratios(self) -> dict[str, float] | None:
        """PKU / healthy with the PAH flux of the other article, and with ours."""
        if not {"avg_healthy_s1", "avg_pku_s1", "altpku_pku_s1"} <= set(self.done):
            return None
        h, p, a = (summary(self.V, r)["mean"] for r in ("avg_healthy_s1", "avg_pku_s1", "altpku_pku_s1"))
        return {f"{r}_{k}": 100 * float(x[r] / h[r]) for r in ("MAR08539", "MAR03925", "MAR06772") for k, x in (("ours", p), ("other", a))}

    def altpku_short(self) -> str:
        x = self.altpku_ratios()
        return "" if x is None else (f"The size of both falls depends on the PAH flux that one takes: with the higher value of another article, BH4 recycling falls to {x['MAR03925_other']:.0f} % "
                                     f"and tyrosine breakdown to {x['MAR06772_other']:.0f} %.")

    def altpku_text(self) -> str:
        x = self.altpku_ratios()
        return "" if x is None else (f"**The fall of BH4 recycling is as sure as the PAH flux.** Two articles measured PAH in classic PKU and disagree. With the one we use, PAH keeps {x['MAR08539_ours']:.0f} % of its healthy "
                                     f"flux and BH4 recycling {x['MAR03925_ours']:.0f} %; with the other, {x['MAR08539_other']:.0f} % and {x['MAR03925_other']:.0f} %. Tyrosine breakdown depends less on it, "
                                     f"{x['MAR06772_ours']:.0f} % against {x['MAR06772_other']:.0f} %, because most of the tyrosine comes from blood.")

    def capped_balance(self) -> str:
        worst = [self.check(r)["stored_balance"] for r in ("budget_healthy_s1", "budget_pku_s1") if r in self.done]
        return f"{max(worst):.0e}" if worst else "–"

    def left_out_close(self) -> str:
        t = self.saved("prediction_left_out")
        return "–" if t is None or "z" not in t else f"{(t['z'].abs() <= 2).sum()} of {len(t)}"

    def times_ketoacids(self) -> str:
        return f"{np.median(self.ketoacids('avg_pku_s1')) / np.median(self.ketoacids('avg_healthy_s1')):.0f}"

    def network_table(self) -> str:
        c = self.cases.loc["avg_healthy"]
        n = io.load_network(self.V, c["network"])
        k = self.check("avg_healthy_s1")
        return table(["", "Healthy average liver"], [
            ["Metabolites and totals × reactions", f"{n.S.shape[0]:,} × {n.S.shape[1]:,}"], ["Corrected bounds", len(n.corrections)],
            ["Reactions closed by genes", f"{c['closed_by_genes']:,}"], ["Reactions that cannot carry flux", f"{c['blocked']:,}"],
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
                   energy="Direction fixed by the reaction energies that the model publishes", judgement="Judgement, with its reason in the table")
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

    def moved(self, reaction: str) -> str:
        z = self.inputs.set_index(["case", "reaction"]).loc[("avg_healthy", reaction), "z"]
        return f"{abs(z):.1f}"

    def moved_people_text(self) -> str:
        t = self.inputs[self.inputs["case"].str.fullmatch(r"p\d+_(healthy|pku)")]
        if t.empty:
            return ""
        far, cases = t[t["z"].abs() > .5], t["case"].nunique()
        count = lambda r: far[far["reaction"] == r]["case"].nunique()
        healthy = t["case"].str.endswith("healthy")
        return (f"Independent draws do not always fit together. In {far['case'].nunique()} of the {cases} combinations at least one flux had to move by more than half a standard deviation from its draw: "
                f"VLDL in {count('MAR09049')}, and phenylalanine uptake in {count('MAR09043')} of the {t[healthy]['case'].nunique()} healthy ones.")

    def hepg2_range(self) -> str:
        if "hepg2_healthy" not in self.cases.index:
            return "5.2 and 5.8"
        lo, hi = json.loads(self.cases.loc["hepg2_healthy", "options"])["pah_range"]
        return f"{1000 * lo:.2f} and {1000 * hi:.2f}"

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
        s = {c: summary(self.V, f"avg_{c}_s1") for c in ("healthy", "pku")}

        def cell(x: pd.Series) -> str:
            lo, mid, hi = sorted(1000 * abs(x[q]) for q in ("q05", "q50", "q95"))
            return f"{num(mid)} ({num(lo)}–{num(hi)})"
        rows = [[f"{n} ({r})", cell(s["healthy"].loc[r]), cell(s["pku"].loc[r]), num(abs(s["pku"].loc[r, "q50"] / s["healthy"].loc[r, "q50"]), 2), self.kind(r)] for r, n in FLUXES]
        q = [np.quantile(self.ketoacids(f"avg_{c}_s1"), [.5, .05, .95]) for c in s]
        rows.insert([r for r, _ in FLUXES].index("MAR10440") + 1, ["Phenylpyruvate + phenyllactate output", *(f"{num(m)} ({num(lo)}–{num(hi)})" for m, lo, hi in q), num(q[1][0] / q[0][0], 2), "**result**"])
        return table(["Flux", "Healthy", "Classic PKU", "PKU / healthy", "Kind"], rows)

    def people_text(self) -> str:
        t = self.saved("contrast_pku_healthy")
        if t is None:
            return PENDING
        n = len(people(self.V))
        same = t[(t[["people_up", "people_down"]].max(axis=1) == n) & ~t["is_input"]]
        big = self.saved("consistent_changes")
        local = "" if big is None else (f"Only {len(big)} of them, in {big['group'].nunique()} groups of coupled reactions, change by 10 % or more, and all belong to the routes of phenylalanine, "
                                        "tyrosine and BH4: in this model PKU stays local. ")
        return (f"Each of the {n} virtual people was sampled healthy and with classic PKU. {len(same):,} reactions that are not inputs change in the same direction in everybody. {local}"
                "The effect is the mean difference between PKU and healthy divided by its spread between people.")

    def people_table(self) -> str:
        t = self.saved("contrast_pku_healthy")
        if t is None:
            return ""
        t = t.set_index("id")
        return table(["Flux", "Healthy, µmol/gDW/h", "PKU", "PKU / healthy", "Effect, SD", "People up / down", "Kind"], [
            [f"{n} ({r})", num(1000 * abs(x["healthy"])), num(1000 * abs(x["pku"])), num(x["ratio"], 2), f"{x['effect'] * np.sign(x['healthy']):+.1f}",
             f"{x['people_up']} / {x['people_down']}" if x["healthy"] > 0 else f"{x['people_down']} / {x['people_up']}", self.kind(r, ("p00_healthy", "p00_pku"))]
            for r, n in FLUXES for x in [t.loc[r]]])

    def prediction_text(self) -> str:
        t = self.saved("prediction_left_out")
        if t is None or not (t["state"] == "done").all():
            return PENDING
        near, m = (t["z"].abs() <= 2).sum(), t.set_index("reaction")
        ratio = lambda r: m.loc[r, "median"] / m.loc[r, "measured"]
        return (f"For each of {len(t)} measured fluxes we removed its window and its measured range, kept only its physical ceiling, and sampled again. The sampled median lies within two published standard "
                f"deviations of the measured mean in {near} of {len(t)}, and the measured mean lies between the 5th and the 95th percentile in {t['covers'].sum()}. PAH is among the close ones: {num(1000 * m.loc['MAR08539', 'median'])} "
                f"against a measured {num(1000 * m.loc['MAR08539', 'measured'])} ± {num(1000 * m.loc['MAR08539', 'measured_sd'], 2)} µmol/gDW/h. Others are far off: urea falls to {100 * ratio('MAR09438'):.0f} % of its measured flux, and glycerol "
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
                    altpku="The other published PAH flux in PKU", gem211="Human-GEM 2.1.1", v0="Before the second pass of curation (v0)")

    def size_table(self) -> str:
        t = self.saved("sensitivity_by_size")
        if t is None:
            return ""
        cell = lambda x, k: f"× {x[f'{k}_ratio']:.2f} ({100 * x[f'{k}_differ']:.0f} %)"
        n = t.iloc[0]
        head = [f"{name} ({n[f'{k}_n']:,.0f})" for k, name in (("small", "Under 0.1 µmol/gDW/h"), ("medium", "0.1 to 1"), ("large", "Over 1"))]
        return table(["Variant", *head], [[f"{self.VARIANTS[x['run'].split('_')[0]]}, {x['run'].split('_')[1].replace('pku', 'PKU')}", *(cell(x, k) for k in ("small", "medium", "large"))] for _, x in t.iterrows()])

    def wide_factor(self) -> str:
        t = self.saved("sensitivity_by_size")
        return "–" if t is None else f"{t.set_index('run').loc['wide_healthy_s1', 'small_ratio']:.1f}"

    def small_share(self) -> str:
        t = self.saved("sensitivity_by_size")
        if t is None:
            return "–"
        x = t.set_index("run").loc["wide_healthy_s1"]
        return f"{100 * x['small_n'] / (x['small_n'] + x['medium_n'] + x['large_n']):.0f} %"

    def split_table(self) -> str:
        t = self.saved("phenyl_acid_split")
        return "" if t is None else table(["Taken back from v1 to v0", "Phenylpyruvate", "Phenyllactate", "Sum"], [
            [x["taken_back"], num(x["phenylpyruvate"], 2), num(x["phenyllactate"], 2), num(x["total"])] for _, x in t.iterrows()])

    def sensitivity_table(self) -> str:
        t = self.saved("sensitivity")
        if t is None:
            return ""
        shown = ["HPD", "QDPR (NADH)", "phenylpyruvate export", "phenyllactate export"]
        rows = [[f"Base, {c}", "", *(num(1000 * abs(summary(self.V, f"avg_{c}_s1").loc[r, 'mean'])) for r in ("MAR06772", "MAR03925", "MAR11438", "MAR10440"))] for c in ("healthy", "pku")]
        rows += [[f"{self.VARIANTS[x['run'].split('_')[0]]}, {x['run'].split('_')[1]}", f"{100 * x['changed_by_a_tenth']:.0f} %", *(num(1000 * abs(x[k])) for k in shown)] for _, x in t.iterrows()]
        return table(["Variant", "Reactions that differ", "Tyr breakdown", "BH4 recycling, NADH", "Phenylpyruvate output", "Phenyllactate output"], [[str(c).replace("pku", "PKU") for c in r] for r in rows])

    def graph_text(self) -> str:
        path = io.base_dir() / self.V / "graph" / "check.json"
        if not path.exists():
            return PENDING
        c = json.loads(path.read_text())
        ok, absent = sum(x["ok"] is True for x in c.values()), [k for k, x in c.items() if x["ok"] is None]
        wrong = [k for k, x in c.items() if x["ok"] is False]
        text = (f"The folder `humangem-liver-pku-graph-{self.V}` holds the whole release, the instance and all draws as plain safetensors and Parquet files, plus a view for PyTorch Geometric. "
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
            out.append("**A small graph network adds little to the algebra.** We hid part of the fluxes of people it had not seen and asked for them back. The mean squared error (1 is about the error of answering the mean of training) is:\n\n" + table(
                ["Hidden", "Least change that restores the balance", "Network", "Network, then balance", "Network, edges shuffled", "Edges shuffled, then balance"], [row(h) for h in sorted(f["hidden"].unique())])
                + f"\n\nThe values are means of {f['seed'].nunique()} seeds, after a minute of training each. Alone, the network does worse than one step of linear algebra. Followed by that step, its error is "
                f"{few['ratio'].mean():.2f} times that of the step alone with {100 * few['hidden'].iloc[0]:.0f} % hidden, and {many['ratio'].mean():.2f} times with {100 * many['hidden'].iloc[0]:.0f} % hidden (lower in {many['better'].sum()} of {len(many)} seeds). "
                f"With shuffled edges the last figure is {(g.loc[(many['hidden'].iloc[0], True), 'network + balance'] / g.loc[(many['hidden'].iloc[0], True), 'least squares']):.2f}. "
                "A model that learns from this graph should be compared with that step, and with shuffled edges, not only with the mean.")
        return "\n\n".join(out)


def render(version: str) -> str:
    numbers = Numbers(version)
    text = re.sub(r"\{\{ (.+?) \}\}", lambda m: str(eval(m[1], {k: getattr(numbers, k) for k in dir(numbers) if not k.startswith("_")})), TEXT.read_text())
    return re.sub(r"\n{3,}", "\n\n", text)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", default="v1")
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
