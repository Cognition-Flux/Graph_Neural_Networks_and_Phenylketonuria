"""Locked evaluation: metrics per set, paired bootstrap against comparators, the PKU exams and the verdict.

Test and exam numbers are produced only by ``evaluate(..., unlock=True)``, which refuses to run until FROZEN.json
(final checkpoints with hashes and every decision taken) exists in the run directory.
"""

from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path
from typing import Any

import numpy as np

from . import metrics as M
from .data import Atlas


class Locked(RuntimeError):
    pass


def freeze(run: Path, entries: dict[str, Any]) -> None:
    files = {}
    for name, path in entries.get("predictions", {}).items():
        files[name] = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    (run / "FROZEN.json").write_text(json.dumps({"frozen": time.strftime("%Y-%m-%d %H:%M:%S"), **entries,
                                                 "sha256": files}, indent=1, default=str))


def require_frozen(run: Path) -> dict[str, Any]:
    f = run / "FROZEN.json"
    if not f.exists():
        raise Locked("test and exam metrics are locked until FROZEN.json exists")
    return json.loads(f.read_text())


def residual_of(atlas: Atlas, h: np.ndarray, d: np.ndarray) -> np.ndarray:
    return atlas.E(d - h)


def set_metrics(atlas: Atlas, rows: list[int], h: np.ndarray, d: np.ndarray, twins: np.ndarray,
                prov_D: np.ndarray | None = None, thr: float = 0.05) -> dict[str, float]:
    E_true = atlas.E()[rows]
    Eh = residual_of(atlas, h, d)[rows]
    out = {"n": len(rows), "residual_skill": M.residual_skill(E_true, Eh),
           "weighted_skill": M.residual_skill(E_true, Eh, w0=0.05), "response_ap": M.response_ap(E_true, Eh, thr),
           "positive_rate": M.positive_rate(E_true, thr), "sign_acc": M.sign_accuracy(E_true, Eh, thr),
           "r2_h": M.r2(atlas.h[rows], h[rows]), "r2_d": M.r2(atlas.d[rows], d[rows])}
    a_true, a_hat = atlas.alpha()[rows], atlas.alpha(d - h)[rows]
    from scipy.stats import spearmanr
    out["alpha_spearman"] = float(spearmanr(a_true, a_hat).statistic) if len(rows) > 3 else np.nan
    labelled = np.flatnonzero(np.isfinite(atlas.E()).all(axis=1))
    ranks = M.signature_ranks(Eh, rows, np.where(np.isfinite(atlas.E()), atlas.E(), 0), twins)
    ranks = ranks[np.isfinite(ranks)]
    out["sig_median_rank"] = float(np.median(ranks)) if len(ranks) else np.nan
    out["sig_top5"] = float(np.mean(ranks <= 5)) if len(ranks) else np.nan
    if prov_D is not None:
        unc = (prov_D[rows] != 2)
        tri = M.triage(atlas.d[rows], d[rows], unc)
        out.update(triage_recall=tri["recall"], triage_oracle=tri["oracle"])
    return out


def compare(E_true: np.ndarray, rows: list[int], E_preds: dict[str, list[np.ndarray]], target: str,
            comparators: list[str], metric: str, n_boot: int, seed: int, thr: float = 0.05) -> dict[str, Any]:
    """Paired bootstrap over defects: target (metric averaged over its seeds) minus the best comparator per resample.
    E_preds: name -> list (over seeds) of predicted residual matrices (a ranking score works for 'response_ap')."""

    def value(name: str, r: np.ndarray) -> float:
        f = M.residual_skill if metric == "residual_skill" else (lambda a, b: M.response_ap(a, b, thr))
        return float(np.mean([f(E_true[r], Eh[r]) for Eh in E_preds[name]]))

    rows = np.asarray(rows)
    rng = np.random.default_rng(seed)
    diffs, best = [], []
    for _ in range(n_boot):
        r = rows[rng.integers(0, len(rows), len(rows))]
        comp = {c: value(c, r) for c in comparators}
        bn = max(comp, key=comp.get)
        diffs.append(value(target, r) - comp[bn])
        best.append(bn)
    lo, hi = M.ci(np.array(diffs))
    point = {c: value(c, rows) for c in [target] + comparators}
    return {"metric": metric, "point": point, "diff_ci": [lo, hi], "pass": bool(lo > 0),
            "best_comparator_freq": {k: best.count(k) / n_boot for k in set(best)}}


def pku_exam(atlas: Atlas, h: np.ndarray, d: np.ndarray, named: dict[str, int], cfg: dict[str, Any],
             twins: np.ndarray, train_rows: list[int]) -> dict[str, Any]:
    mk, cr = cfg["markers"], cfg["criteria"]
    col = {m: a for a, m in enumerate(atlas.marker_mets)}
    E_true = atlas.E()
    Eh = residual_of(atlas, h, d)
    sh = d - h
    p = named["PAH"]
    true_top = np.argsort(-np.abs(np.nan_to_num(E_true[p])))[: cr["H3_top_k"]["true_top"]]
    pred_top = np.argsort(-np.abs(Eh[p]))[: cr["H3_top_k"]["predicted_top"]]
    hits = len(set(true_top) & set(pred_top))
    rank = M.signature_ranks(Eh[[p]], [p], np.where(np.isfinite(E_true), E_true, 0), twins)[0]
    fam = [col[m] for m in mk["pku_family"] if m in col]
    fam_ok = int(np.sum((sh[p, fam] >= cr["H3_family_shift_min"]) | (Eh[p, fam] > cr["H3_family_residual_min"])))
    tyr_ok = bool(sh[p, col[mk["tyr"]]] < cr["H3_tyr_shift_max"] and sh[p, col[mk["hpp"]]] < cr["H3_tyr_shift_max"])
    nn = M.nearest(Eh[p], Eh, cr["H3_neighbours"], exclude=[p])
    neigh_ok = bool({named["QDPR"], named["PCBD1"]} & set(nn))
    items = {"c_top_hits": hits >= cr["H3_top_k"]["min_hits"], "d_own_rank": bool(rank <= cr["H3_own_rank_max"]),
             "a_family": fam_ok >= 5, "b_tyr_hpp": tyr_ok, "e_neighbours": neigh_ok}
    passed = items["c_top_hits"] and items["d_own_rank"] and sum([items["a_family"], items["b_tyr_hpp"], items["e_neighbours"]]) >= 2
    Etr = np.nan_to_num(E_true[train_rows])
    cos = Etr @ np.nan_to_num(E_true[p]) / (np.linalg.norm(Etr, axis=1) * np.linalg.norm(np.nan_to_num(E_true[p])) + 1e-12)
    return {"items": items, "passed": bool(passed), "hits": hits, "own_rank": float(rank), "family_ok": fam_ok,
            "pred_top": [atlas.marker_mets[a] for a in pred_top], "true_top": [atlas.marker_mets[a] for a in true_top],
            "neighbours": nn, "nearest_train_cosine": float(cos.max()) if len(cos) else np.nan,
            "nearest_train": int(np.asarray(train_rows)[int(np.argmax(cos))]) if len(cos) else None,
            "qdpr_bh2_shift": float(sh[named["QDPR"], col[mk["bh2"]]]),
            "bh4_defect_arm": {g: float(d[named[g], col[mk["bh4"]]]) for g in ("GCH1", "PTS", "SPR")},
            "pah_family_shift": {atlas.marker_mets[a]: float(sh[p, a]) for a in fam}}
