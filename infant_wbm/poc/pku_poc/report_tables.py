"""Markdown tables for the results report, read straight from the run's outputs (no number is typed by hand).

    uv run --no-sync python -m pku_poc.report_tables RUN > tables.md
"""

from __future__ import annotations

import glob
import json
import sys
from pathlib import Path

import numpy as np


def _j(p: Path):
    return json.loads(p.read_text()) if p.exists() else None


def _f(x, nd: int = 3) -> str:
    if x is None:
        return "–"
    try:
        x = float(x)
    except (TypeError, ValueError):
        return str(x)
    return "–" if not np.isfinite(x) else f"{x:.{nd}f}"


def _ci(c) -> str:
    return f"[{_f(c[0])}, {_f(c[1])}]" if c else "–"


LABEL = {
    "regimes/scratch": "StoichNet from scratch (3 seeds)", "regimes/premid": "StoichNet pre- + mid-trained (3 seeds)",
    "regimes/pre_s0": "StoichNet pre-trained (1 seed)", "regimes/mid_s0": "StoichNet mid-trained only (1 seed)",
    "labeling/distance_s0": "StoichNet + distance labeling (exploratory)",
    "controls/rewired_s0": "control: rewired graph, seed 0", "controls/rewired_s1": "control: rewired graph, seed 1",
    "controls/shuffled_s0": "control: shuffled labels", "controls/style2022_s0": "control: 2022-style graph",
    "controls/standard_exam_s0": "standard exam run",
    "baselines/no_effect": "no effect", "baselines/train_mean": "training mean", "baselines/subsystem_mean": "subsystem mean",
    "baselines/ridge": "ridge (refit train+val)", "baselines/rf": "random forest (refit train+val)",
    "baselines/hgb": "gradient boosting (refit train+val)", "baselines/lp_informed_tree": "LP-informed tree (informative)",
    "baselines_trainonly/ridge": "ridge (train only)", "baselines_trainonly/rf": "random forest (train only)",
    "baselines_trainonly/hgb": "gradient boosting (train only)",
}


def predictor_table(res: dict) -> str:
    """Residual skill and response AP per predictor and set; network groups averaged over seeds."""
    M = res["metrics"]
    groups = {"regimes/scratch": [k for k in M if k.startswith("regimes/scratch_s")],
              "regimes/premid": [k for k in M if k.startswith("regimes/premid_s")]}
    rows = list(groups) + [k for k in ("regimes/pre_s0", "regimes/mid_s0", "labeling/distance_s0") if k in M]
    rows += [k for k in M if k.startswith("families/")]
    rows += [k for k in LABEL if k.startswith(("controls/", "baselines/", "baselines_trainonly/")) and k in M]
    out = ["| Predictor | Test B skill | Test B AP | Test C skill | Test C AP | dissimilar skill | validation skill |",
           "|---|---|---|---|---|---|---|"]
    for r in rows:
        members = groups.get(r, [r])
        if not members:
            continue

        def avg(s: str, m: str) -> float:
            return float(np.mean([M[x][s][m] for x in members]))
        name = LABEL.get(r, r.replace("families/", "family: ").replace("_best", ""))
        out.append(f"| {name} | {_f(avg('test_b', 'residual_skill'))} | {_f(avg('test_b', 'response_ap'))} | "
                   f"{_f(avg('test_c', 'residual_skill'))} | {_f(avg('test_c', 'response_ap'))} | "
                   f"{_f(avg('dissimilar', 'residual_skill'))} | {_f(avg('val', 'residual_skill'))} |")
    return "\n".join(out)


def hypothesis_table(res: dict) -> str:
    out = ["| Criterion | Result | Evidence |", "|---|---|---|"]
    c0 = res["C0"]
    out.append(f"| C0 calibration | {'pass' if c0['pass'] else 'FAIL'} | oracle skill {_f(c0['oracle']['test_b']['skill'])}, "
               f"AP {_f(c0['oracle']['test_b']['ap'])}; training-mean skill {_f(c0['train_mean_skill'])} |")
    for h, key in (("H1 network beats cheap predictors (Test B)", "H1"),):
        r = res[key]["test_b"]
        out.append(f"| {h} | {'pass' if res[key]['pass'] else 'fail'} | skill: best regime − best comparator 95 % CI "
                   f"{_ci(r['residual_skill']['diff_ci'])}; AP: {_ci(r['response_ap']['diff_ci'])} |")
    if "H1_sensitivity_trainonly" in res:
        r = res["H1_sensitivity_trainonly"]["test_b"]
        out.append(f"| H1 sensitivity: train-only trees (reported) | {'above' if r['residual_skill']['pass'] else 'not above'} | "
                   f"skill CI {_ci(r['residual_skill']['diff_ci'])}; AP CI {_ci(r['response_ap']['diff_ci'])} |")
    h2 = res["H2"]
    out.append(f"| H2 wiring matters | {'pass' if h2['pass'] else 'fail'} | skill CI {_ci(h2['residual_skill']['diff_ci'])}; "
               f"AP CI {_ci(h2['response_ap']['diff_ci'])}; every seed beats each control: {h2['every_seed_beats_each_control']} |")
    h3 = res["H3"]
    out.append(f"| H3 strict PKU exam | {'pass' if h3['pass'] else 'fail'} | seeds passing: {h3['seeds_passed']} of 3 |")
    h4 = res["H4"]
    out.append(f"| H4 pre + mid beats scratch | {'pass' if h4['pass'] else 'fail'} | skill CI {_ci(h4['diff_ci'])} |")
    h5 = res["H5"]
    out.append(f"| H5 explanations confirmed by the solver | {'pass' if h5['pass'] else 'fail'} | truth-row AUROC median "
               f"{_f(h5['truth_row_auroc_median'])}, Spearman {_f(h5['truth_row_spearman_median'])}; best method "
               f"{h5['best_method']} {_f(h5['method_auroc_median'].get(h5['best_method']))}; Jaccard {_f(h5['top30_jaccard'])} |")
    t1 = res["T1"]
    out.append(f"| T1 Human-GEM transfer (k = 30) | {t1.get('pass')} | "
               f"{'CI ' + _ci(t1['k30']['diff_ci']) if t1.get('k30') else t1.get('note', '')} |")
    out.append(f"| C6 triage | {'pass' if res['C6']['pass'] else 'fail'} | recall {_f(res['triage']['best']['recall'])} vs oracle "
               f"{_f(res['triage']['best']['oracle'])}; best tree {res['C6']['best_tree']} |")
    return "\n".join(out)


def exam_table(res: dict) -> str:
    out = ["| Predictor | passed | top-5 hits (of 5, in top 10) | PAH own-signature rank | Phe family ok (of 6) | items |",
           "|---|---|---|---|---|---|"]
    for name, ex in res["H3"]["exams"].items():
        items = ", ".join(f"{k}={'y' if v else 'n'}" for k, v in ex["items"].items())
        out.append(f"| {LABEL.get(name, name)} | {ex['passed']} | {ex['hits']} | {_f(ex['own_rank'], 0)} | "
                   f"{ex.get('family_ok', '–')} | {items} |")
    return "\n".join(out)


def search_table(run: Path) -> str:
    d1 = _j(run / "gpu" / "d1" / "summary.json") or {}
    out = ["| Family | best validation skill (3-min trial) | trials complete / total | best settings |", "|---|---|---|---|"]
    for fam, v in sorted(d1.items(), key=lambda x: -x[1]["value"]):
        p = {k: (round(x, 5) if isinstance(x, float) else x) for k, x in v["params"].items()}
        out.append(f"| {fam} | {_f(v['value'])} | {v['n_complete']} / {v['n_total']} | {p} |")
    d2 = _j(run / "gpu" / "d2" / "summary.json")
    if d2:
        out.append(f"\nD2 (fine-tuning the pre- + mid-trained backbone): best validation skill {_f(d2['value'])}, settings "
                   f"{ {k: (round(x, 5) if isinstance(x, float) else x) for k, x in d2['params'].items()} }")
    return "\n".join(out)


def runs_table(run: Path) -> str:
    out = ["| Run | validation skill | steps | minutes | inconclusive |", "|---|---|---|---|---|"]
    for p in sorted(glob.glob(str(run / "gpu" / "*" / "*" / "record.json"))):
        r = json.loads(Path(p).read_text())
        out.append(f"| {r['stage']}/{r['name']} | {_f(r['best_val'])} | {r['steps']} | {r['seconds'] / 60:.1f} | {r.get('inconclusive')} |")
    return "\n".join(out)


def interpret_lines(run: Path) -> str:
    rep = _j(run / "gpu" / "interpret" / "report.json")
    if not rep:
        return "interpretability not run"
    pairs = rep["explain"]["pairs"]
    n_pos = [p["n_pos"] for p in pairs]
    lines = [f"- explanation pairs: {len(pairs)}; exact responders among near candidates per pair: median {np.median(n_pos):.0f}, "
             f"pairs with none: {sum(1 for x in n_pos if x == 0)}"]
    meth = {}
    for p in pairs:
        for m, v in p["methods"].items():
            meth.setdefault(m, []).append(v["auroc"])
    for m in sorted(meth, key=lambda m: -np.nanmedian(meth[m]) if np.isfinite(np.nanmedian(meth[m])) else 0):
        lines.append(f"  - {m}: median AUROC {_f(np.nanmedian(meth[m]))} over {int(np.isfinite(meth[m]).sum())} pairs")
    sg = rep["sparsegate"]
    lines.append(f"- self-explaining gates: validation skill {_f(sg['best_val'])}, gate AUROC median {_f(sg.get('gate_auroc_median'))}, "
                 f"open fraction {_f(sg.get('open_fraction'))}")
    pr = rep["probes"]
    for k in ("best", "twin", "untrained"):
        lines.append(f"- probes ({k}): flux-range R² by layer max {_f(np.nanmax(pr[k]['fva_range_r2']))}, knockout R² max "
                     f"{_f(np.nanmax(pr[k]['ko_effect_r2']))}, blocked AUROC {_f(np.nanmax(pr[k]['blocked_auroc']) if np.size(pr[k]['blocked_auroc']) else None)}")
    L = rep["logit_lens"]
    lines.append(f"- logit lens: validation skill by layer {[round(x, 3) for x in L['val_skill']]}; PAH Phe-family shift read out "
                 f"{[round(x, 3) for x in L['pah_family_shift']]} (exact {_f(L['true_pah_family_shift'])})")
    P = rep["patching"]
    G = np.array(P["grid"])
    lines.append(f"- patching: largest share of the predicted PKU shift removed {_f(np.nanmax(G))} "
                 f"({P['classes'][int(np.nanargmax(G) % G.shape[1])] if G.size else '–'})")
    S = rep["sae"]
    lines.append(f"- sparse autoencoder: {S['live']} live of {S['n_features']} features, reconstruction R² {_f(S['recon_r2'])}")
    for k, v in rep["cka"].items():
        arr = np.array(v, float)
        lines.append(f"- CKA {k}: mean diagonal {_f(np.nanmean(np.diag(arr)) if arr.ndim == 2 else np.nanmean(arr))}")
    return "\n".join(lines)


def main() -> None:
    run = Path(sys.argv[1])
    res = _j(run / "gpu" / "evaluate" / "results.json")
    print("## Search\n\n" + search_table(run) + "\n\n## Runs\n\n" + runs_table(run))
    if res:
        print("\n## Hypotheses\n\n" + hypothesis_table(res) + f"\n\nVerdict: {res['verdict']}\n")
        print("## Predictors\n\n" + predictor_table(res) + "\n\n## Strict PKU exam\n\n" + exam_table(res))
    pt = _j(run / "gpu" / "posttrain" / "report.json")
    if pt:
        print(f"\n## Post-training\n\n- monotonicity violations {_f(pt['violation_before'], 4)} -> {_f(pt['violation_after'], 4)}; "
              f"consistency run validation skill {_f(pt['consistency_val'])}")
        for s_, cur in pt["verifier"].items():
            print(f"- verifier ({s_}): " + ", ".join(f"{c['lps']} LP values -> {_f(c['val'])}" for c in cur))
        d = pt["distillation"]
        print(f"- distillation: fidelity R² {d['fidelity_r2']}, {d['nonzero']} non-zero features")
    print("\n## Interpretability\n\n" + interpret_lines(run))


if __name__ == "__main__":
    main()
