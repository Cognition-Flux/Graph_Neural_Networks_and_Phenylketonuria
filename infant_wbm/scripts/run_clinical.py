"""Pass 1, step 2: the clinical layer. Fits the whole-body Phe/Tyr model, checks it against held-out clinical
numbers, and writes the tolerance tables, blood-Phe trajectories, Monte Carlo bands and the genotype panel.

Fitted (4 parameters, both sexes together):
  vmax_pah            healthy blood Phe inside the normal range (days 1-6 and 1-6 months)
  k_tyr               healthy blood Tyr inside the normal range (same windows)
  vmax_ta, v_dist     untreated PAH-null newborn: 240 µmol/L on day 2 reaches about 1200 µmol/L on day 7, with priors
Held out (never used in the fit): classic-PKU Phe tolerance at 0-3 months, at 12 months and in mg/day; blood Phe
of a PAH-null infant after the standard 72-hour Phe load; the duration of the neonatal Phe wash-out; time inside the
120-360 µmol/L target under dose titration.

Phenotype classes follow the loading test they were defined with: 180 mg Phe/kg/day for 72 hours at 6 months, blood
Phe above 1200 µmol/L classic, 600-1200 mild, below 600 MHP. Genotypes use the in-vitro allele activities as they are;
a scan of gamma (activity**gamma) against the APV classes is reported as a check.

Inputs: config/clinical_constants.csv, WHO weight-for-age tables, the parsed BIOPKU tables (scripts/parse_biopku.py).
Usage: uv run python scripts/run_clinical.py [--draws 300] [--seed 1] [--sex female]
Writes $PKU_WBM_DATA/results/clinical/{summary.json, tolerance.tsv, genotype_panel.tsv, fig_*.png}.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pku_wbm.analysis import genotype as gt  # noqa: E402
from pku_wbm.analysis.dynamics import (PHE_MW, Growth, Params, PheTyrModel, milk_diet, prescribed_diet,  # noqa: E402
                                       titrate)
from pku_wbm.paths import CONFIG_DIR, results_dir  # noqa: E402

SEXES = ("female", "male")
FITTED = ("vmax_pah", "k_tyr", "vmax_ta", "v_dist")
AGES = (30, 90, 180)            # 1, 3 and 6 months
R_GRID = (0.0, 0.02, 0.05, 0.10, 0.20)
DIAGNOSIS_DAY = 7.0             # treatment starts (newborn-screening result)
PASS_REL = 0.30                 # a held-out number passes within ±30 % of its target (wash-out: mean ± 1 SD)
MC_SD = dict(vmax_pah=0.2, k_tyr=0.2, vmax_ta=0.5, v_dist=0.2, k_urine=0.5, l0=0.5, protein_gain=0.1,
             phe_protein=0.05, tyr_protein=0.05)  # log-normal spreads around the fitted values


def log(msg: str) -> None:
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def constants() -> dict[str, float]:
    out = {}
    with (CONFIG_DIR / "clinical_constants.csv").open() as f:
        for row in csv.DictReader(f):
            try:
                out[row["key"]] = float(row["value"])
            except ValueError:
                pass
    return out


def gmean(a: float, b: float) -> float:
    return float(np.sqrt(a * b))


def window(t, y, a, b) -> float:
    return float(np.mean(y[(t >= a) & (t <= b)]))


# ---------------------------------------------------------------- fit

def residuals(theta, base: Params, growth: dict, k: dict) -> np.ndarray:
    p = replace(base, **dict(zip(FITTED, np.exp(theta))))
    res = []
    for sex in SEXES:
        t, phe, tyr = PheTyrModel(p, growth[sex], 1.0).simulate(milk_diet(p), 0, 180)
        for y, name in ((phe, "phe"), (tyr, "tyr")):
            for (a, b), tag in (((1, 6), "0_6d"), ((30, 180), "1mo_1y")):
                lo, hi = k[f"normal_{name}_lo_{tag}"], k[f"normal_{name}_hi_{tag}"]
                res.append(np.log(window(t, y, a, b) / gmean(lo, hi)) / (np.log(hi / lo) / 4))  # range = ±2 sd
        t2, phe0, _ = PheTyrModel(p, growth[sex], 0.0).simulate(
            milk_diet(p), 2, 7, [k["untreated_phe_day2"], float(np.interp(2, t, tyr))])
        res.append(np.log(phe0[-1] / k["untreated_phe_day7"]) / k["untreated_rise_sd_log"])
    res.append(np.log(p.v_dist / base.v_dist) / k["v_dist_prior_sd_log"])
    res.append(np.log(p.vmax_ta / base.vmax_ta) / k["vmax_ta_prior_sd_log"])
    return np.array(res)


def fit(base: Params, growth: dict, k: dict) -> tuple[Params, dict]:
    x0 = np.log([getattr(base, f) for f in FITTED])
    sol = least_squares(residuals, x0, args=(base, growth, k), x_scale=1.0, diff_step=1e-3)
    p = replace(base, **dict(zip(FITTED, np.exp(sol.x))))
    return p, dict(start={f: getattr(base, f) for f in FITTED}, fitted={f: getattr(p, f) for f in FITTED},
                   cost=float(sol.cost), residuals=[round(float(r), 3) for r in sol.fun], n_evals=int(sol.nfev))


# ---------------------------------------------------------------- derived quantities

def milk_mg_per_kg(p: Params, g: Growth, t: float) -> float:
    return float(milk_diet(p).phe(t)) * PHE_MW / 1000.0 / float(g.w(t))


def load_phe(p: Params, g: Growth, r: float, k: dict) -> float:
    """Blood Phe at the end of the standard loading test: `load_test_mg_kg` of Phe per kg and day for
    `load_test_days` days at `load_test_age`, starting from a treated level (`load_test_start_phe`)."""
    a = k["load_test_age"]
    _, phe, _ = PheTyrModel(p, g, r).simulate(prescribed_diet(p, g, k["load_test_mg_kg"]), a, a + k["load_test_days"],
                                              [k["load_test_start_phe"], p.tyr_birth], step=0.5)
    return float(phe[-1])


def r_for_load(p: Params, g: Growth, phe: float, k: dict) -> float:
    """Residual activity whose loading-test blood Phe is `phe` (0 if even r = 0 stays below it)."""
    if load_phe(p, g, 0.0, k) <= phe:
        return 0.0
    return float(brentq(lambda r: load_phe(p, g, r, k) - phe, 0.0, 1.0, xtol=1e-6))


def washout(p: Params, g: Growth, r: float, below: float, start: float = DIAGNOSIS_DAY,
            phe_at_start: float | None = None) -> dict:
    """Untreated on breast milk until `start`, then Phe-free feeds: days until blood Phe is below `below`.
    `phe_at_start` replaces the model's own level at `start` (to compare at a given blood Phe)."""
    m = PheTyrModel(p, g, r)
    t, phe, tyr = m.simulate(milk_diet(p), 0, start)
    c0 = float(phe[-1]) if phe_at_start is None else phe_at_start
    t2, phe2, _ = m.simulate(prescribed_diet(p, g, 0.0), start, start + 30, [c0, tyr[-1]], step=0.02)
    hit = np.nonzero(phe2 < below)[0]
    return dict(phe_at_start=c0, days=float(t2[hit[0]] - start) if len(hit) else float("inf"),
                fall_first_day=float(c0 - np.interp(start + 1, t2, phe2)))


def treated(p: Params, g: Growth, r: float, k: dict, end: float = 180.0):
    """Untreated to the diagnosis day, then wash-out and dose titration to the target range."""
    m = PheTyrModel(p, g, r)
    t, phe, tyr = m.simulate(milk_diet(p), 0, DIAGNOSIS_DAY)
    t2, phe2, tyr2, checks = titrate(m, DIAGNOSIS_DAY, end, [phe[-1], tyr[-1]], first_dose=k["titration_first_dose"],
                                     low=k["target_phe_lo"], high=k["target_phe_hi"])
    on_dose = [c for c in checks if c[2] > 0]
    after = t2 >= (on_dose[0][0] if on_dose else end)
    in_range = (phe2[after] >= k["target_phe_lo"]) & (phe2[after] <= k["target_phe_hi"])
    stats = dict(washout_days_to_target_hi=float(next(c[0] for c in checks if c[1] < k["target_phe_hi"]) - DIAGNOSIS_DAY),
                 time_in_target=float(in_range.mean()),
                 checks_in_target=float(np.mean([k["target_phe_lo"] <= c[1] <= k["target_phe_hi"] for c in on_dose])),
                 mean_dose_0_3mo=float(np.mean([c[2] for c in on_dose if c[0] <= 90])),
                 mean_dose_3_6mo=float(np.mean([c[2] for c in on_dose if c[0] > 90])))
    return np.concatenate([t, t2]), np.concatenate([phe, phe2]), np.concatenate([tyr, tyr2]), stats


def held_out(p: Params, growth: dict, k: dict) -> list[dict]:
    def row(name, value, target, lo, hi, unit, note=""):
        return dict(check=name, model=round(float(value), 2), target=target, accept=[round(lo, 2), round(hi, 2)],
                    unit=unit, passed=bool(lo <= value <= hi), note=note)

    def rel(target):
        return target * (1 - PASS_REL), target * (1 + PASS_REL)

    classic = {s: PheTyrModel(p, growth[s], 0.0) for s in SEXES}
    hi = k["target_phe_hi"]
    tol_0_3 = np.mean([classic[s].tolerance(a, hi) for s in SEXES for a in range(1, 91)])
    tol_12 = np.mean([classic[s].tolerance(365, hi) for s in SEXES])
    tol_mg = np.mean([classic[s].tolerance(180, hi) * growth[s].w(180) for s in SEXES])
    wash = {s: washout(p, growth[s], 0.0, k["target_phe_lo"]) for s in SEXES}
    r_mild = np.mean([r_for_load(p, growth[s], 900.0, k) for s in SEXES])
    load_null = np.mean([load_phe(p, growth[s], 0.0, k) for s in SEXES])
    wash_mild = {s: washout(p, growth[s], r_mild, k["target_phe_lo"]) for s in SEXES}
    att = {s: treated(p, growth[s], 0.0, k)[3] for s in SEXES}
    sd = k["washout_days_classic_sd"]
    matched = {c0: washout(p, growth["female"], 0.0, k["target_phe_lo"], 10.0, c0) for c0 in (1200.0, 1800.0, 2400.0)}
    matched_note = "; ".join(f"from {c0:g}: {w['days']:.1f} d" for c0, w in matched.items())
    return [
        row("classic-PKU Phe tolerance, mean of days 1-90", tol_0_3, k["tolerance_classic_0_3mo"],
            *rel(k["tolerance_classic_0_3mo"]), "mg/kg/day", "blood Phe held at 360 µmol/L"),
        row("classic-PKU Phe tolerance at 12 months", tol_12, k["tolerance_classic_12mo"],
            *rel(k["tolerance_classic_12mo"]), "mg/kg/day"),
        row("classic-PKU Phe tolerance at 6 months", tol_mg, k["tolerance_classic_mg_day"],
            *rel(k["tolerance_classic_mg_day"]), "mg/day", "target: about 200 mg/day through the first 6 years"),
        row("PAH-null blood Phe after the 72-h load of 180 mg/kg/day", load_null,
            f"{k['load_classic_lo']:g}-{k['load_classic_hi']:g}", k["load_classic_lo"], k["load_classic_hi"], "µmol/L",
            "classical PKU on the standardized load (Blaskovics 1974)"),
        row("wash-out on Phe-free feeds, classic", np.mean([w["days"] for w in wash.values()]),
            k["washout_days_classic"], k["washout_days_classic"] - sd, k["washout_days_classic"] + sd, "days",
            f"from day {DIAGNOSIS_DAY:g} ({np.mean([w['phe_at_start'] for w in wash.values()]):.0f} µmol/L) to below "
            f"{k['target_phe_lo']:g} µmol/L; first-day fall {np.mean([w['fall_first_day'] for w in wash.values()]):.0f} "
            f"µmol/L; started on day 10 at a set level, {matched_note}"),
        row("wash-out on Phe-free feeds, mild", np.mean([w["days"] for w in wash_mild.values()]),
            k["washout_days_mild"], k["washout_days_mild"] - sd, k["washout_days_mild"] + sd, "days",
            f"r = {r_mild:.3f} (900 µmol/L in the loading test); from "
            f"{np.mean([w['phe_at_start'] for w in wash_mild.values()]):.0f} µmol/L"),
        row("time inside 120-360 µmol/L under dose titration, classic",
            np.mean([a["time_in_target"] for a in att.values()]), 0.8, 0.8, 1.0, "fraction of days",
            "target: most of the time; 0.8 is our own bar"),
    ]


# ---------------------------------------------------------------- genotype

def genotype_results(p: Params, growth: dict, activity: dict, apv: dict, k: dict) -> dict:
    g = growth["female"]
    cuts = {"classic": r_for_load(p, g, gt.PHE_CLASSIC, k), "mild": r_for_load(p, g, gt.PHE_MILD, k)}

    def klass(r: float) -> str:
        return "classic" if r < cuts["classic"] else "mild" if r < cuts["mild"] else "MHP"

    # calibration set: variants with an in-vitro activity and an APV, as variant/null (how APVs were assigned)
    both = sorted(v for v in activity if v in apv)
    truth = [gt.classify_gpv(apv[v]) for v in both]

    def accuracy(gamma: float) -> dict:
        pred = [klass(min(activity[v], 1.0) ** gamma / 2.0) for v in both]
        out = {c: float(np.mean([pr == c for pr, tr in zip(pred, truth) if tr == c])) for c in gt.CLASSES}
        out["all"] = float(np.mean([pr == tr for pr, tr in zip(pred, truth)]))
        return out

    gammas = np.round(np.arange(1.0, 6.01, 0.05), 2)
    scores = [np.mean([accuracy(x)[c] for c in gt.CLASSES]) for x in gammas]  # mean per-class accuracy
    best = float(gammas[int(np.argmax(scores))])

    # r read off the phenotype scale instead: GPV 0, 2.7, 6.6 and 10 at r = 0, the classic/mild cut, the mild/MHP
    # cut and the r whose loading-test Phe is 300 µmol/L (half the MHP ceiling)
    gpv_knots = ([0.0, gt.GPV_CLASSIC_MAX, gt.GPV_MILD_MAX, 10.0],
                 [0.0, cuts["classic"], cuts["mild"], r_for_load(p, g, 300.0, k)])
    panel = []
    for a1, a2 in gt.PANEL:
        r1 = gt.residual_activity(a1, a2, activity, 1.0)
        gpv = gt.gpv(a1, a2, apv)
        if r1 is None or gpv is None:
            continue
        rp = float(np.interp(gpv, *gpv_knots))

        def tol(r):
            return {f"day_{a}": round(PheTyrModel(p, g, r).tolerance(a), 1) for a in AGES}

        panel.append(dict(genotype=f"{a1} / {a2}", gpv=gpv, gpv_class=gt.classify_gpv(gpv),
                          r_in_vitro=round(r1, 4), r_from_gpv=round(rp, 4), model_class_in_vitro=klass(r1),
                          load_test_phe_in_vitro=round(load_phe(p, g, r1, k), 0),
                          load_test_phe_from_gpv=round(load_phe(p, g, rp, k), 0),
                          tolerance_in_vitro=tol(r1), tolerance_from_gpv=tol(rp),
                          needs_diet_from_gpv={f"day_{a}": bool(x < milk_mg_per_kg(p, g, a))
                                               for a, x in zip(AGES, tol(rp).values())}))
    return dict(r_cutoffs_loading_test=cuts, n_calibration_variants=len(both),
                class_counts={c: truth.count(c) for c in gt.CLASSES}, accuracy_in_vitro_as_is=accuracy(1.0),
                best_gamma=best, accuracy_best_gamma=accuracy(best), panel=panel)


# ---------------------------------------------------------------- Monte Carlo

def draw(p: Params, k: dict, rng) -> Params:
    changes = {f: getattr(p, f) * float(np.exp(rng.normal(0.0, sd))) for f, sd in MC_SD.items()}
    changes.update(absorbed=float(rng.uniform(0.85, 0.95)), milk_phe=float(rng.uniform(k["milk_phe_lo"], k["milk_phe_hi"])),
                   milk_early_boost=float(rng.uniform(0.4, 1.0)))
    return replace(p, **changes)


def monte_carlo(p: Params, g: Growth, k: dict, n: int, seed: int) -> dict:
    rng = np.random.default_rng(seed)
    ages = np.arange(1, 181)
    out = {"healthy_phe": [], "classic_phe": [], "healthy_tyr": [], "classic_tyr": [], "classic_tolerance": []}
    for _ in range(n):
        q = draw(p, k, rng)
        for name, r in (("healthy", 1.0), ("classic", 0.0)):
            t, phe, tyr = PheTyrModel(q, g, r).simulate(milk_diet(q), 0, 180, step=0.5)
            out[f"{name}_phe"].append(phe), out[f"{name}_tyr"].append(tyr)
        out["classic_tolerance"].append([PheTyrModel(q, g, 0.0).tolerance(a, k["target_phe_hi"]) for a in ages])
    bands = {name: np.percentile(np.array(v), [5, 50, 95], axis=0) for name, v in out.items()}
    bands["t"], bands["ages"] = t, ages
    return bands


# ---------------------------------------------------------------- figures

INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]                      # categorical slots 1-4, fixed order
BLUES = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0e3d7e"]  # one hue, light to dark (ordered r)


def _axes(ax, xlabel, ylabel):
    ax.set_xlabel(xlabel, color=MUTED), ax.set_ylabel(ylabel, color=MUTED)
    ax.grid(True, color=GRID, linewidth=0.8), ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GRID)
    ax.tick_params(colors=MUTED, length=0)


def _end_labels(ax, items, x, min_gap, log_scale=False):
    """Direct labels at the right end of each line, nudged apart (ink, not the series colour)."""
    f = np.log10 if log_scale else (lambda v: v)
    placed = []
    for y, text in sorted(items):
        pos = f(y) if not placed else max(f(y), placed[-1] + min_gap)
        placed.append(pos)
        ax.annotate(text, (x, 10 ** pos if log_scale else pos), xytext=(6, 0), textcoords="offset points",
                    va="center", fontsize=9, color=INK, annotation_clip=False)


def figures(out: Path, p: Params, g: Growth, k: dict, mc: dict, traj: dict, geno: dict, sex: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.titlecolor": INK, "axes.titleweight": "bold",
                         "axes.titlelocation": "left", "figure.dpi": 150, "savefig.bbox": "tight"})
    lo, hi = k["target_phe_lo"], k["target_phe_hi"]

    # 1. blood Phe and Tyr over the first 180 days (two panels, one axis each)
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(8.2, 8.4), sharex=True, gridspec_kw=dict(height_ratios=[1.5, 1]))
    names = list(traj)
    for ax, key in ((a1, "phe"), (a2, "tyr")):
        for name, color in zip(names, SERIES):
            band = mc.get(f"{name.split()[0].lower()}_{key}") if name in ("Healthy", "Classic PKU, untreated") else None
            if band is not None:
                ax.fill_between(mc["t"], band[0], band[2], color=color, alpha=0.15, linewidth=0)
            ax.plot(traj[name]["t"], traj[name][key], color=color, linewidth=2, label=name)
    a1.axhspan(lo, hi, color="#000000", alpha=0.06, linewidth=0)
    a1.text(178, lo * 1.04, f"treatment target {lo:g}-{hi:g} µmol/L", ha="right", va="bottom", fontsize=9, color=MUTED)
    a1.set_yscale("log"), a1.set_ylim(20, 5000)
    a1.set_yticks([30, 60, 120, 360, 600, 1200, 2400], labels=["30", "60", "120", "360", "600", "1200", "2400"])
    a1.minorticks_off()
    _axes(a1, "", "blood Phe, µmol/L (log scale)"), _axes(a2, "age, days", "blood Tyr, µmol/L")
    a1.set_title(f"Blood phenylalanine in the first six months ({sex} infant, breast milk)")
    a2.set_title("Blood tyrosine")
    _end_labels(a1, [(traj[n]["phe"][-1], n) for n in names], 180, 0.075, log_scale=True)
    _end_labels(a2, [(traj[n]["tyr"][-1], n) for n in names], 180, 9)
    a1.legend(loc="upper left", frameon=False, fontsize=9, ncols=2, labelcolor=INK)
    a2.set_xlim(0, 180), a2.set_ylim(0, None)
    fig.text(0.01, -0.02, "Model simulation. Bands: 5th-95th percentile of the Monte Carlo draws over the uncertain "
             "parameters.\nTreated and untreated classic PKU share one tyrosine curve: the same Tyr intake and no "
             "PAH flux.", fontsize=8.5, color=MUTED)
    fig.savefig(out / "fig_blood_phe_tyr.png"), plt.close(fig)

    # 2. Phe tolerance by age and residual activity
    fig, ax = plt.subplots(figsize=(8.2, 5.2))
    ages = mc["ages"]
    ax.fill_between(ages, mc["classic_tolerance"][0], mc["classic_tolerance"][2], color=BLUES[0], alpha=0.25, linewidth=0)
    ends = []
    for r, color in zip(R_GRID, BLUES):
        tol = [PheTyrModel(p, g, r).tolerance(a, hi) for a in ages]
        ax.plot(ages, tol, color=color, linewidth=2, label=f"{100 * r:g} %")
        ends.append((tol[-1], f"{100 * r:g} %"))
    milk = [milk_mg_per_kg(p, g, a) for a in ages]
    ax.plot(ages, milk, color=MUTED, linewidth=1.5, linestyle=(0, (4, 3)), label="Phe in full breast milk")
    ax.plot([1, 90], [k["tolerance_classic_0_3mo"]] * 2, color=INK, linewidth=1.5, marker="|", markersize=9,
            label="guideline, classic PKU, 0-3 months")
    ax.set_ylim(0, 200), ax.set_xlim(0, 180)
    _axes(ax, "age, days", "Phe intake that keeps blood Phe at 360 µmol/L, mg/kg/day")
    ax.set_title(f"Phenylalanine tolerance by residual PAH activity ({sex} infant)")
    _end_labels(ax, ends, 180, 7)
    ax.legend(loc="upper right", frameon=False, fontsize=9, title="residual PAH activity", title_fontsize=9,
              labelcolor=INK, ncols=2)
    fig.text(0.01, -0.02, "Model. Band: 5th-95th percentile for 0 % activity. Above the dashed line no Phe "
             "restriction is needed.", fontsize=8.5, color=MUTED)
    fig.savefig(out / "fig_phe_tolerance.png"), plt.close(fig)

    # 3. genotype panel: tolerance at 3 months, coloured by the GPV class
    rows = geno["panel"]
    fig, ax = plt.subplots(figsize=(8.2, 0.62 * len(rows) + 1.8))
    y = np.arange(len(rows))[::-1].astype(float)
    cap = 300.0
    for key, label, color, dy in (("tolerance_from_gpv", "from the phenotype value of the genotype (GPV)", SERIES[0], 0.19),
                                  ("tolerance_in_vitro", "from the in-vitro activity of the two alleles", SERIES[1], -0.19)):
        raw = [r[key]["day_90"] for r in rows]
        ax.barh(y + dy, np.minimum(raw, cap), height=0.34, color=color, edgecolor="white", linewidth=1.5, label=label)
        for yi, v in zip(y + dy, raw):
            ax.text(min(v, cap) + 1.5, yi, f"{v:.0f}" if v <= cap else f"{v:.0f} (off scale)", va="center",
                    fontsize=8.5, color=INK)
    ax.set_yticks(y, labels=[f"{r['genotype']}\n{r['gpv_class']}, GPV {r['gpv']:g}" for r in rows], color=INK,
                  fontsize=8.5)
    m90 = milk_mg_per_kg(p, g, 90)
    ax.axvline(m90, color=MUTED, linewidth=1.5, linestyle=(0, (4, 3)))
    ax.text(m90 + 3, len(rows) - 0.42, "Phe in full breast milk", fontsize=9, color=MUTED, va="bottom")
    _axes(ax, "Phe tolerance at 3 months, mg/kg/day (blood Phe held at 360 µmol/L)", "")
    ax.grid(axis="y", visible=False), ax.set_xlim(0, cap + 10), ax.set_ylim(-0.7, len(rows) + 1.1)
    ax.set_title(f"Phe tolerance by PAH genotype, two estimates ({sex} infant)")
    ax.legend(loc="upper right", frameon=False, fontsize=9, labelcolor=INK)
    fig.text(0.01, -0.01, "Model. Bars to the right of the dashed line mean no Phe restriction on breast milk.",
             fontsize=8.5, color=MUTED)
    fig.savefig(out / "fig_genotype_tolerance.png"), plt.close(fig)


# ---------------------------------------------------------------- main

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--draws", type=int, default=300, help="Monte Carlo draws")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--sex", default="female", choices=SEXES, help="sex shown in the figures")
    args = ap.parse_args()
    out = results_dir() / "clinical"
    out.mkdir(parents=True, exist_ok=True)
    k = constants()
    base = Params.from_csv()
    growth = {s: Growth.who(s) for s in SEXES}

    p, fit_info = fit(base, growth, k)
    log(f"fitted: {fit_info['fitted']} (cost {fit_info['cost']:.3f}, {fit_info['n_evals']} evaluations)")
    checks = held_out(p, growth, k)
    for c in checks:
        log(f"  {'PASS' if c['passed'] else 'FAIL'}  {c['check']}: {c['model']} {c['unit']} "
            f"(target {c['target']}, accept {c['accept']}) {c['note']}")

    g = growth[args.sex]
    r_mild = r_for_load(p, g, 900.0, k)   # middle of the mild range in the loading test
    r_mhp = r_for_load(p, g, 400.0, k)    # inside the MHP range
    phenotypes = {"classic (r = 0)": 0.0, f"mild (r = {r_mild:.3f})": r_mild, f"MHP (r = {r_mhp:.3f})": r_mhp}
    tolerance = []
    for sex in SEXES:
        for name, r in list(phenotypes.items()) + [(f"r = {x:g}", x) for x in R_GRID[1:]]:
            m = PheTyrModel(p, growth[sex], r)
            tolerance.append(dict(sex=sex, phenotype=name, r=round(r, 4),
                                  **{f"day_{a}": round(m.tolerance(a, k["target_phe_hi"]), 1) for a in AGES}))
        tolerance.append(dict(sex=sex, phenotype="Phe in full breast milk", r="",
                              **{f"day_{a}": round(milk_mg_per_kg(p, growth[sex], a), 1) for a in AGES}))
    with (out / "tolerance.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(tolerance[0]), delimiter="\t")
        w.writeheader(), w.writerows(tolerance)

    traj = {}
    for name, r in (("Healthy", 1.0), ("Classic PKU, untreated", 0.0), ("Mild PKU, untreated", r_mild)):
        t, phe, tyr = PheTyrModel(p, g, r).simulate(milk_diet(p), 0, 180)
        traj[name] = dict(t=t, phe=phe, tyr=tyr)
    t, phe, tyr, treat_stats = treated(p, g, 0.0, k)
    traj["Classic PKU, treated"] = dict(t=t, phe=phe, tyr=tyr)
    at = lambda name, key, day: round(float(np.interp(day, traj[name]["t"], traj[name][key])), 1)  # noqa: E731
    points = {n: {key: {f"day_{d}": at(n, key, d) for d in (1, 2, 7, 14, 30, 90, 180)} for key in ("phe", "tyr")}
              for n in traj}

    activity, apv = gt.load_tables()
    geno = genotype_results(p, growth, activity, apv, k)
    log(f"genotype: r cut-offs {geno['r_cutoffs_loading_test']}; class accuracy with in-vitro activity as is "
        f"{geno['accuracy_in_vitro_as_is']}; best gamma {geno['best_gamma']}: {geno['accuracy_best_gamma']}")
    with (out / "genotype_panel.tsv").open("w", newline="") as f:
        flat = [{**{a: b for a, b in r.items() if not isinstance(b, dict)},
                 **{f"{a}_{d}": x for a, b in r.items() if isinstance(b, dict) for d, x in b.items()}}
                for r in geno["panel"]]
        w = csv.DictWriter(f, fieldnames=list(flat[0]), delimiter="\t")
        w.writeheader(), w.writerows(flat)

    t0 = time.time()
    mc = monte_carlo(p, g, k, args.draws, args.seed)
    log(f"Monte Carlo: {args.draws} draws in {time.time() - t0:.0f}s")
    band = lambda name, day, grid: [round(float(np.interp(day, grid, mc[name][i])), 1) for i in range(3)]  # noqa: E731
    bands = dict(percentiles=[5, 50, 95],
                 classic_tolerance={f"day_{a}": band("classic_tolerance", a, mc["ages"]) for a in AGES},
                 classic_phe={f"day_{d}": band("classic_phe", d, mc["t"]) for d in (7, 30, 90, 180)},
                 healthy_phe={f"day_{d}": band("healthy_phe", d, mc["t"]) for d in (7, 30, 90, 180)})

    figures(out, p, g, k, mc, traj, geno, args.sex)
    carrier = PheTyrModel(p, g, 0.5).simulate(milk_diet(p), 0, 90)[1][-1] / at("Healthy", "phe", 90)
    summary = dict(parameters=asdict(p), fit=fit_info, held_out=checks, figure_sex=args.sex,
                   phenotype_r={n: round(r, 4) for n, r in phenotypes.items()}, tolerance_mg_kg_day=tolerance,
                   trajectories=points, treated_classic=treat_stats, carrier_to_healthy_phe_ratio_day_90=round(carrier, 2),
                   genotype=geno, monte_carlo=dict(draws=args.draws, seed=args.seed, log_sd=MC_SD, **bands))
    (out / "summary.json").write_text(json.dumps(summary, indent=1, default=float))
    log(f"wrote {out}/summary.json, tolerance.tsv, genotype_panel.tsv and 3 figures")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
