"""Leakage-safe splits of a defect atlas, the generic/specific decomposition, and the leakage audit.

Units are groups: defects linked by a shared reaction or by identical labels (max |delta| <= tol on the (h, d)
vector) always travel together. Sets, in the order they are carved out:

  exam        groups touching the exam subsystems (PKU: phenylalanine and tetrahydrobiopterin metabolism)
  quarantine  groups whose shift has cosine >= q to an exam anchor (look-alikes that would leak the exam)
  test_c      whole held-out subsystems, added in a seeded order until the set holds lo..hi defects
  test_b      a fraction of the remaining groups
  val         a further fraction
  train       the rest

The standard exam (a second regime) holds out only the named genes' groups; every other exam and quarantine group
goes to training.
"""

from __future__ import annotations

from collections import Counter
from typing import Any, Sequence

import numpy as np


class UnionFind:
    def __init__(self, n: int):
        self.p = list(range(n))

    def find(self, x: int) -> int:
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a: int, b: int) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[max(ra, rb)] = min(ra, rb)


def normalise(H: np.ndarray, D: np.ndarray, W: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
    """h = H/W, d = D/W clipped to [-1, 1]; returns the number of clipped entries (expected 0)."""
    h, d = H / W, D / W
    over = (h > 1 + 1e-6) | (d > 1 + 1e-6)
    if over.any():
        raise ValueError(f"{int(over.sum())} normalised values above 1: an arm exceeds the wild type")
    clipped = int(((h < -1) | (d < -1)).sum())
    return np.clip(h, -1, 1), np.clip(d, -1, 1), clipped


def decompose(s: np.ndarray, train: Sequence[int]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Generic profile c (training mean), drain alpha_g = s_g.c / c.c and residual E = s - alpha c for every row."""
    c = np.nanmean(s[list(train)], axis=0)
    cc = float(c @ c)
    alpha = np.nan_to_num(s) @ c / cc if cc > 0 else np.zeros(len(s))
    E = s - np.outer(alpha, c)
    return c, alpha, E


def groups(defects: Sequence[dict], labels: np.ndarray, tol: float) -> np.ndarray:
    """Group id per defect: union over shared reactions and over identical label vectors.

    Identical labels are found by leader clustering (a defect joins a label class only if it is within tol of the
    class's first member), so near-identical labels cannot chain into a large class; tolerance-based union-find did
    chain 78 saturated-drain defects whose labels differ by up to 0.012."""
    n = len(defects)
    uf = UnionFind(n)
    owner: dict[int, int] = {}
    for i, d in enumerate(defects):
        for r in d["rxns"]:
            if r in owner:
                uf.union(i, owner[r])
            else:
                owner[r] = i
    leaders: list[int] = []
    for i in np.flatnonzero(np.all(np.isfinite(labels), axis=1)):
        for L in leaders:
            if np.max(np.abs(labels[i] - labels[L])) <= tol:
                uf.union(int(i), int(L))
                break
        else:
            leaders.append(int(i))
    return np.array([uf.find(i) for i in range(n)])


def label_leaders(labels: np.ndarray, tol: float) -> np.ndarray:
    """Index of each defect's identical-label class leader (itself when unique). Training and aggregate metrics use
    leaders only, so a label repeated by many defects (e.g. 67 defects whose forcing saturates the whole nutrient
    budget) counts once."""
    lead = np.arange(len(labels))
    leaders: list[int] = []
    for i in np.flatnonzero(np.all(np.isfinite(labels), axis=1)):
        for L in leaders:
            if np.max(np.abs(labels[i] - labels[L])) <= tol:
                lead[i] = L
                break
        else:
            leaders.append(int(i))
    return lead


def majority_subsystem(d: dict, rxn_subsystems: Sequence[str]) -> str:
    return Counter(rxn_subsystems[r] for r in d["rxns"]).most_common(1)[0][0]


def _cos(A: np.ndarray, b: np.ndarray) -> np.ndarray:
    return A @ b / (np.linalg.norm(A, axis=1) * np.linalg.norm(b) + 1e-12)


def make_splits(defects: Sequence[dict], rxn_subsystems: Sequence[str], h: np.ndarray, d: np.ndarray,
                cfg: dict[str, Any], named: dict[str, str]) -> dict[str, Any]:
    sp, ex = cfg["splits"], cfg["exam"]
    rng = np.random.default_rng(cfg["seed"])
    n = len(defects)
    s = d - h
    labelled = np.all(np.isfinite(np.c_[h, d]), axis=1)
    g = groups(defects, np.c_[h, d], sp["identical_label_tol"])
    members: dict[int, list[int]] = {}
    for i, gi in enumerate(g):
        members.setdefault(int(gi), []).append(i)
    assign = np.full(n, "", object)
    assign[~labelled] = "unlabelled"

    def take(gid: int, name: str) -> None:
        for i in members[gid]:
            if assign[i] == "":
                assign[i] = name

    exam_subs = set(ex["subsystems"])
    for i, dd in enumerate(defects):
        if labelled[i] and exam_subs & {rxn_subsystems[r] for r in dd["rxns"]}:
            take(int(g[i]), "exam")
    # quarantine: look-alikes of the exam anchors on the gene-specific residual (generic profile fitted on the
    # non-exam defects). A median-centred raw shift quarantined 123 defects through its shared median component.
    anchor_idx = {name: next(i for i, dd in enumerate(defects) if named[name] in dd["genes"]) for name in ex["quarantine_anchors"]}
    rest = np.flatnonzero((assign == "") & labelled)
    _, _, E_rest = decompose(s, rest)
    Sc = np.nan_to_num(E_rest)
    quarantine_why: dict[int, dict[str, float]] = {}
    for name, ai in anchor_idx.items():
        cs = _cos(Sc[rest], Sc[ai])
        for i, c in zip(rest, cs):
            if c >= ex["quarantine_cosine"]:
                quarantine_why.setdefault(int(i), {})[name] = round(float(c), 3)
    for i in quarantine_why:
        take(int(g[i]), "quarantine")
    # test C: whole subsystems by the group's majority subsystem
    free_groups = sorted({int(g[i]) for i in np.flatnonzero(assign == "")})
    gsub = {gid: Counter(majority_subsystem(defects[i], rxn_subsystems) for i in members[gid]).most_common(1)[0][0]
            for gid in free_groups}
    counts = Counter()
    for gid in free_groups:
        counts[gsub[gid]] += len(members[gid])
    excl = set(sp["test_c_exclude_subsystems"])
    cands = sorted(k for k, v in counts.items() if v >= sp["test_c_min_defects_per_subsystem"] and k not in excl
                   and not k.startswith("Transport"))
    lo, hi = sp["test_c_target"]
    chosen, size = [], 0
    for k in rng.permutation(cands).tolist():
        if size >= lo:
            break
        if size + counts[k] <= hi:
            chosen.append(k)
            size += counts[k]
    for gid in free_groups:
        if gsub[gid] in chosen:
            take(gid, "test_c")
    # test B, validation, training over the remaining groups
    left = [gid for gid in free_groups if gsub[gid] not in chosen]
    left = rng.permutation(left).tolist()
    nb, nv = round(sp["test_b_frac"] * len(left)), round(sp["val_frac"] * len(left))
    for gid in left[:nb]:
        take(gid, "test_b")
    for gid in left[nb:nb + nv]:
        take(gid, "val")
    for gid in left[nb + nv:]:
        take(gid, "train")
    sets = {k: np.flatnonzero(assign == k).tolist() for k in ("train", "val", "test_b", "test_c", "exam", "quarantine", "unlabelled")}
    # standard exam: only the named genes' groups are held out
    named_idx = {name: next(i for i, dd in enumerate(defects) if gene in dd["genes"]) for name, gene in named.items()}
    held = {i for ni in named_idx.values() for i in members[int(g[ni])]}
    std_train = sorted(set(sets["train"]) | ((set(sets["exam"]) | set(sets["quarantine"])) - held))
    c, alpha, E = decompose(s, sets["train"])
    leader = label_leaders(np.c_[h, d], sp["identical_label_tol"])
    out = {"sets": sets, "group": g.tolist(), "label_leader": leader.tolist(), "test_c_subsystems": chosen, "quarantine_why": quarantine_why,
           "named": named_idx, "standard_exam": {"train": std_train, "exam": sorted(held)},
           "c": c.tolist(), "alpha": alpha.tolist(), "anchors": anchor_idx}
    out["audit"] = audit(defects, out, np.c_[h, d], sp["identical_label_tol"])
    out["nearest_train"] = nearest_train(E, sets["train"], [i for k in ("val", "test_b", "test_c", "exam") for i in sets[k]])
    return out


def audit(defects: Sequence[dict], split: dict[str, Any], labels: np.ndarray, tol: float) -> dict[str, Any]:
    """Raise if any reaction or identical label vector crosses from training to another set."""
    sets = split["sets"]
    train_rx = {r for i in sets["train"] for r in defects[i]["rxns"]}
    problems = []
    for k in ("val", "test_b", "test_c", "exam", "quarantine"):
        shared = [i for i in sets[k] if train_rx & set(defects[i]["rxns"])]
        if shared:
            problems.append(f"{k}: {len(shared)} defects share a reaction with training")
        T = labels[sets["train"]]
        for i in sets[k]:
            if np.isfinite(labels[i]).all() and len(T) and np.min(np.max(np.abs(T - labels[i]), axis=1)) <= tol:
                problems.append(f"{k}: defect {i} has a training twin")
    if problems:
        raise AssertionError("leakage audit failed: " + "; ".join(problems[:10]))
    return {"passed": True, "checked_sets": ["val", "test_b", "test_c", "exam", "quarantine"]}


def nearest_train(E: np.ndarray, train: Sequence[int], others: Sequence[int]) -> dict[int, float]:
    T = np.nan_to_num(E[list(train)])
    Tn = T / (np.linalg.norm(T, axis=1, keepdims=True) + 1e-12)
    out = {}
    for i in others:
        e = np.nan_to_num(E[i])
        out[int(i)] = float(np.max(Tn @ (e / (np.linalg.norm(e) + 1e-12)))) if np.linalg.norm(e) > 1e-9 else 0.0
    return out


def humangem_splits(defects: Sequence[dict], h: np.ndarray, d: np.ndarray, cfg: dict[str, Any],
                    named: dict[str, str]) -> dict[str, Any]:
    """Human-GEM: exam = the named genes' groups; a test set; nested few-shot pools from the rest."""
    hg = cfg["splits"]["humangem"]
    rng = np.random.default_rng(cfg["seed"] + 1)
    labelled = np.all(np.isfinite(np.c_[h, d]), axis=1)
    g = groups(defects, np.c_[h, d], cfg["splits"]["identical_label_tol"])
    members: dict[int, list[int]] = {}
    for i, gi in enumerate(g):
        if labelled[i]:
            members.setdefault(int(gi), []).append(i)
    exam_g = {int(g[i]) for i, dd in enumerate(defects) if labelled[i] and set(named.values()) & set(dd["genes"])}
    rest = rng.permutation([gid for gid in members if gid not in exam_g]).tolist()
    test, pool = [], []
    for gid in rest:
        (test if len(test) < hg["test"] else pool).extend(members[gid])
    return {"exam": sorted(i for gid in exam_g for i in members[gid]), "test": sorted(test), "pool_order": pool,
            "few_shot": {str(k): pool[:k] for k in hg["few_shot_k"]},
            "named": {name: next((i for i, dd in enumerate(defects) if gene in dd["genes"]), None) for name, gene in named.items()}}
