"""Quick whole-body probe (a first look, not a study): is there room for a graph network at whole-body scale?

    uv run --no-sync python quick_wbm.py prep       # panel.json: genes, reactions in both models, markers
    uv run --no-sync python quick_wbm.py zeroshot   # single-cell-trained networks on the whole-body graph
    uv run --no-sync python quick_wbm.py score      # tables, figures, QUICK_NOTE.md

Exact whole-body values come from `scripts/wbm_quick_screen.py`. Outputs: $PKU_WBM_DATA/poc/wbm_quick_2026-12-07/.
"""

from __future__ import annotations

import json
import os
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np  # noqa: E402

DATA = Path(os.environ.get("PKU_WBM_DATA", "~/data/pku_infant_wbm")).expanduser()
RUN = DATA / "poc" / "programme_2026-12-06"
OUT = DATA / "poc" / "wbm_quick_2026-12-07"
STORED = DATA / "raw" / "dataverse" / "SGQUEH_female_infant_WBMs" / "female_day_1.mat"

# priority order; PAH first as the control with known whole-body values. QDPR and ARG2 were in the plan but fail the
# like-for-like rule (half of their whole-body reactions are not in the single-cell defect); GCH1 and MCCC1 replace them.
PANEL = [("PAH", "5053"), ("HPD", "3242"), ("ASS1", "445"), ("IVD", "3712"), ("OTC", "5009"), ("GCDH", "2639"),
         ("OAT", "4942"), ("PCBD1", "5092"), ("GCH1", "2643"), ("MCCC1", "56922"), ("ACADM", "34")]
CORE = ["phe_L", "tyr_L", "phpyr", "dhbpt", "arg_L", "ivcrn"]
EXTRA = ["hgentis", "orn"]


def log(msg: str) -> None:
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def strip_organ(name: str) -> str:
    from pku_poc.graph import organ_of
    o = organ_of(name)
    return name[len(o) + 1:] if o else name


# ---------------------------------------------------------------- prep

def prep() -> None:
    from pku_poc.data import load_atlas
    from pku_wbm.analysis import iem
    from pku_wbm.io.matlab import load_mat_model
    OUT.mkdir(parents=True, exist_ok=True)
    at = load_atlas(RUN)
    wb = load_mat_model(STORED)
    gr = wb.str_field("grRules")
    mets = set(wb.mets)
    where = {i: k for k, v in at.sets.items() for i in v}
    gene_idx: dict[str, int] = {}
    for i, d in enumerate(at.defects):
        for g in d["genes"]:
            gene_idx.setdefault(str(g), i)
    shared = []
    for e, i in gene_idx.items():
        rx = iem.get_rxns_from_gene(gr, f"{e}.1", 1)
        if not rx:
            continue
        base = {strip_organ(wb.rxns[j]) for j in rx}
        sc = set(at.defects[i]["rxn_ids"])
        shared.append(dict(entrez=e, atlas_idx=i, split=where.get(i, "unused"), wb_rxns=[int(j) for j in rx],
                           n_organs=len({wb.rxns[j].split("_")[0] for j in rx}), base=sorted(base),
                           jaccard=round(len(base & sc) / len(base | sc), 3), like=base == sc,
                           z_sc=float(at.defects[i]["z"])))
    by_e = {g["entrez"]: g for g in shared}
    like = [g for g in shared if g["like"]]
    log(f"shared genes with whole-body reactions: {len(shared)}; like for like: {len(like)}")
    markers = []
    for name in CORE + EXTRA:
        sc_name, bc = f"{name}_e", f"{name}[bc]"
        ok = sc_name in at.marker_mets and bc in mets
        markers.append(dict(name=name, sc_marker=at.marker_mets.index(sc_name) if sc_name in at.marker_mets else -1,
                            met=bc, core=name in CORE, ok=bool(ok)))
        log(f"marker {name:8s} single-cell {'yes' if sc_name in at.marker_mets else 'NO'}  blood {'yes' if bc in mets else 'NO'}")
    genes = []
    for name, e in PANEL:
        g = by_e.get(e)
        if g is None:
            log(f"panel {name}: no whole-body reactions, dropped")
            continue
        log(f"panel {name:6s} {e:5s} whole-body rxns {len(g['wb_rxns']):3d} in {g['n_organs']:2d} organs; single-cell "
            f"{at.defects[g['atlas_idx']]['rxn_ids']}; jaccard {g['jaccard']}; like {g['like']}; split {g['split']}")
        genes.append(dict(name=name, **g))
    used = [g for g in genes if g["like"]]
    dropped = [g["name"] for g in genes if not g["like"]]
    if dropped:
        log(f"dropped (not like for like): {dropped}")
    mk = [m for m in markers if m["ok"]]
    cols = [m["sc_marker"] for m in mk]
    idx = [g["atlas_idx"] for g in like]
    # single-cell wild-type flux through each defect's reactions, per marker (the LP-informed feature of the POC)
    with np.load(RUN / "wt_solutions.npz") as f:
        v_wt, wt_markers = f["V"], f["markers"]
    assert np.array_equal(wt_markers, at.markers), "wild-type solutions are not in the atlas marker order"
    flow = np.array([[float(np.abs(v_wt[c, at.defects[i]["rxns"]]).sum()) for c in cols] for i in idx])
    np.savez(OUT / "single_cell.npz", entrez=np.array([g["entrez"] for g in like]), atlas_idx=np.array(idx),
             h=at.h[np.ix_(idx, cols)], d=at.d[np.ix_(idx, cols)], markers=np.array([m["name"] for m in mk]),
             flow=flow)
    (OUT / "panel.json").write_text(json.dumps(dict(
        genes=used, markers=[m["met"] for m in mk if m["core"]], extra_markers=[m["met"] for m in mk if not m["core"]],
        marker_info=mk, shared=like, n_shared_any=len(shared)), indent=1))
    log(f"wrote {OUT / 'panel.json'}: {len(used)} panel genes, {sum(m['core'] for m in mk)} core + "
        f"{sum(not m['core'] for m in mk)} extra markers, {len(like)} like-for-like genes")


# ---------------------------------------------------------------- shared readers

EARLIER = DATA / "results" / "p1" / "iem" / "pku2_female_built.json"   # PAH x {Phe, Tyr}, same model and setup


def earlier_pah() -> dict[tuple, float]:
    """Exact PAH values of the earlier whole-body run: {(H|K, marker): value}."""
    if not EARLIER.exists():
        return {}
    out = {}
    for x in json.loads(EARLIER.read_text())["runs"][0]["lps"]:
        if x["status"] == "optimal" and x["label"].startswith("max DM_"):
            out[("H" if x["arm"] == "healthy" else "K", x["label"][len("max DM_"):])] = float(x["objective"])
    return out


def read_labels() -> dict[tuple, dict]:
    """Main lane plus the side lane (a solved value wins over a time limit)."""
    done: dict[tuple, dict] = {}
    for p in (OUT / "wbm_labels.jsonl", OUT / "side" / "wbm_labels.jsonl", OUT / "side2" / "wbm_labels.jsonl"):
        if p.exists():
            for line in p.read_text().splitlines():
                r = json.loads(line)
                k = tuple(r["key"])
                if k not in done or done[k]["status"] != "optimal":
                    done[k] = r
    for (kind, met), v in earlier_pah().items():  # reuse PAH x Tyr when its wild-type maximum is known
        if met == "phe_L[bc]":
            continue  # Phe is solved again here: it is the check against the earlier run
        if done.get(("W", met), {}).get("status") == "optimal" and done.get((kind, "5053", met), {}).get("status") != "optimal":
            done[(kind, "5053", met)] = dict(key=[kind, "5053", met], status="optimal", value=v, seconds=0.0, earlier=True)
    return done


def read_flux() -> dict[str, np.ndarray]:
    flux: dict[str, np.ndarray] = {}
    for p in (OUT / "wt_flux.npz", OUT / "side" / "wt_flux.npz", OUT / "side2" / "wt_flux.npz"):
        if p.exists():
            with np.load(p) as f:
                flux.update({k: f[k] for k in f.files})
    return flux


def wb_model():
    """The model the solver lane uses: the built female day-1 model after the timepoint setup."""
    from pku_wbm.analysis import iem
    from pku_wbm.build.day_model import infant_wbm
    from pku_wbm.io.matlab import load_mat_model
    m = infant_wbm(load_mat_model(DATA / "raw" / "infant-WBM-paper" / "models" / "babyGirl.mat"), "female", 1)
    m, _ = iem.timepoint_setup(m, "female", 1, solver="highs", tyr_lb=-1.5, growth="skip")
    return m


def wb_graph(markers: list[str], w: list[float]):
    """Whole-body graph with one blood-demand reaction per marker, flagged as the marker nodes."""
    import scipy.sparse as sp
    from pku_poc.data import _nums
    from pku_poc.graph import build_graph
    mod = wb_model()
    S = mod.S.tocsc()
    k = len(markers)
    row_of = {x: i for i, x in enumerate(mod.mets)}
    dm = sp.csc_matrix((-np.ones(k), ([row_of[x] for x in markers], np.arange(k))), shape=(S.shape[0], k))
    S2 = sp.hstack([S, dm], format="csc")
    lb = np.r_[np.where(mod.lb <= -1e5, -np.inf, mod.lb).astype(float), np.zeros(k)]
    ub = np.r_[np.where(mod.ub >= 1e5, np.inf, mod.ub).astype(float), np.full(k, np.inf)]
    ex = np.flatnonzero(np.diff(S2.indptr) == 1)
    n = mod.n_rxns
    ec = list(mod.str_field("rxnECNumbers") or [""] * n) + [""] * k
    subs = list(mod.str_field("subSystems") or [""] * n) + [""] * k
    g = build_graph("wholebody", S2, list(mod.rxns) + [f"DM_{x}" for x in markers], mod.mets, lb, ub,
                    mod.rxn("Whole_body_objective_rxn"), ex, mod.str_field("metFormulas") or [""] * mod.n_mets,
                    _nums(mod.fields.get("metCharges"), mod.n_mets), ec, list(range(n, n + k)), w, subs)
    return g


# ---------------------------------------------------------------- zero-shot on the whole-body graph

NETS = ["premid_s0", "premid_s1", "premid_s2", "scratch_s0", "untrained"]


def zeroshot(wide_seconds: float = 240.0) -> None:
    import torch
    import torch.nn as nn
    from pku_poc import programme as PG
    from pku_poc.train.common import predict_atlas, torch_graph
    from pku_wbm.screen.stages import load_cfg
    panel = json.loads((OUT / "panel.json").read_text())
    markers = panel["markers"] + panel["extra_markers"]
    done = read_labels()
    w = [float(done.get(("W", x), {}).get("value") or 1.0) for x in markers]
    log(f"W from the solver lane: {dict(zip(markers, [round(v, 3) for v in w]))}")
    t = time.time()
    g = wb_graph(markers, w)
    log(f"whole-body graph: {g.n_mets + g.n_rxns:,} nodes, {g.S.nnz:,} incidences ({time.time() - t:.0f}s)")
    ctx = PG.Ctx(run=RUN, cfg=load_cfg(RUN / "config.yaml"), steps=0, log_path=OUT / "gpu.log")
    tg = torch_graph(g, device=PG.DEVICE)
    out_idx = torch.as_tensor(g.markers, device=PG.DEVICE)
    shared = panel["shared"]
    panel_e = [x["entrez"] for x in panel["genes"]]
    rng = np.random.default_rng(0)
    rest = [x["entrez"] for x in shared if x["entrez"] not in panel_e]
    rng.shuffle(rest)
    order = panel_e + rest
    by_e = {x["entrez"]: x for x in shared}
    defects = [dict(rxns=by_e[e]["wb_rxns"], z=float(done.get(("Z", e), {}).get("value") or 1.0), s=1.0)
               for e in order]
    n_panel = len(panel_e)

    def load(name: str):
        if name == "untrained":
            sd = torch.load(RUN / "gpu" / "regimes" / "premid_s0" / "model.pt", map_location=PG.DEVICE)
            torch.manual_seed(0)
            m = PG.make_model(ctx, sd["family"], sd["hp"])
        else:
            m = PG.load_trained(ctx, RUN / "gpu" / "regimes" / name)
        m.bias = nn.Parameter(m.bias.detach().mean(0, keepdim=True).expand(len(markers), 2).clone())
        return m

    res: dict[str, np.ndarray] = {}
    info: dict = {}
    for name in NETS:
        m = load(name)
        torch.cuda.reset_peak_memory_stats()
        t = time.time()
        h, d = predict_atlas(m, tg, defects, list(range(n_panel)), out_idx, PG.DEVICE, batch=1)
        torch.cuda.synchronize()
        per = (time.time() - t) / n_panel
        n_wide = n_panel
        if wide_seconds > 0:  # the wide set: disease arm of as many like-for-like genes as fit in the time
            n_more = int(min(len(order) - n_panel, max(0, wide_seconds / per)))
            if n_more:
                h2, d2 = predict_atlas(m, tg, defects, list(range(n_panel, n_panel + n_more)), out_idx, PG.DEVICE,
                                       batch=1)
                h, d = np.r_[h, h2], np.r_[d, d2]
                n_wide = n_panel + n_more
        res[f"h_{name}"], res[f"d_{name}"] = h, d
        info[name] = dict(seconds_per_defect=round(per, 3), genes=int(n_wide),
                          peak_gb=round(torch.cuda.max_memory_allocated() / 2 ** 30, 2))
        log(f"{name}: {per:.2f}s per defect (both arms), {n_wide} genes, peak {info[name]['peak_gb']} GB")
        del m
        torch.cuda.empty_cache()
    np.savez(OUT / "zeroshot.npz", entrez=np.array(order), markers=np.array(markers), w_used=np.array(w), **res)
    (OUT / "zeroshot.json").write_text(json.dumps(dict(nets=info, nodes=int(g.n_mets + g.n_rxns),
                                                       incidences=int(g.S.nnz)), indent=1))


def trainstep() -> None:
    """What a fine-tuning step costs on the whole-body graph (random targets, nothing is saved)."""
    import torch
    import torch.nn as nn
    from pku_poc import programme as PG
    from pku_poc.train.common import conditions, defect_specs, torch_graph
    from pku_wbm.screen.stages import load_cfg
    panel = json.loads((OUT / "panel.json").read_text())
    markers = panel["markers"] + panel["extra_markers"]
    g = wb_graph(markers, [1.0] * len(markers))
    ctx = PG.Ctx(run=RUN, cfg=load_cfg(RUN / "config.yaml"), steps=0, log_path=OUT / "gpu.log")
    tg = torch_graph(g, device=PG.DEVICE)
    out_idx = torch.as_tensor(g.markers, device=PG.DEVICE)
    defects = [dict(rxns=x["wb_rxns"], z=1.0, s=1.0) for x in panel["genes"]]
    m = PG.load_trained(ctx, RUN / "gpu" / "regimes" / "premid_s0")
    m.bias = nn.Parameter(torch.zeros(len(markers), 2, device=PG.DEVICE))
    opt = torch.optim.AdamW(m.parameters(), lr=1e-5)
    rng = np.random.default_rng(0)
    res = {}
    for b in (1, 2, 4, 8):
        try:
            torch.cuda.empty_cache()
            torch.cuda.reset_peak_memory_stats()
            times = []
            for _ in range(4):
                idx = rng.choice(len(defects), b, replace=False)
                cond = conditions(defect_specs(defects, idx), tg["n_rxn"], PG.DEVICE)
                target = torch.rand(len(markers), 2 * b, device=PG.DEVICE)
                t = time.time()
                with torch.autocast(device_type="cuda", dtype=torch.bfloat16):
                    y = m(tg, cond, out_idx).float()
                loss = ((y - target) ** 2).mean()
                opt.zero_grad()
                loss.backward()
                opt.step()
                torch.cuda.synchronize()
                times.append(time.time() - t)
            res[b] = dict(seconds=round(float(np.median(times[1:])), 2),
                          peak_gb=round(torch.cuda.max_memory_allocated() / 2 ** 30, 2))
            log(f"training step with {b} defect(s) (both arms): {res[b]['seconds']}s, peak {res[b]['peak_gb']} GB")
        except torch.cuda.OutOfMemoryError:
            log(f"training step with {b} defects: out of memory")
            res[b] = None
            break
    (OUT / "trainstep.json").write_text(json.dumps(res, indent=1))


def exact_panel(done: dict, panel: dict, markers: list[str]):
    """Normalised exact whole-body arms of the panel: (genes with a z, h, d), NaN where a pair is not solved."""
    usable = [g for g in panel["genes"] if done.get(("Z", g["entrez"]), {}).get("status") == "optimal"]

    def val(kind, e, x):
        r = done.get((kind, e, x))
        return r["value"] if r and r["status"] == "optimal" and r["value"] is not None else np.nan

    w = np.array([done[("W", x)]["value"] if done.get(("W", x), {}).get("status") == "optimal" else np.nan
                  for x in markers])
    h = np.array([[val("H", g["entrez"], x) for x in markers] for g in usable]) / w
    d = np.array([[val("K", g["entrez"], x) for x in markers] for g in usable]) / w
    return usable, h, d


def fewshot(steps: int = 120, n_train: int = 6, splits: int = 3) -> None:
    """Anecdote: fine-tune on a few whole-body genes, test on the others (the POC needed about 100 defects)."""
    import torch
    import torch.nn as nn
    from pku_poc import programme as PG
    from pku_poc.train.common import conditions, defect_specs, predict_atlas, torch_graph
    from pku_wbm.screen.stages import load_cfg
    panel = json.loads((OUT / "panel.json").read_text())
    markers = panel["markers"] + panel["extra_markers"]
    done = read_labels()
    usable, h, d = exact_panel(done, panel, markers)
    s = d - h
    keep = [i for i in range(len(usable)) if np.isfinite(s[i]).any()]
    usable, h, d, s = [usable[i] for i in keep], h[keep], d[keep], s[keep]
    if len(usable) < n_train + 2:
        log(f"few-shot: only {len(usable)} genes with exact pairs, skipped")
        return
    w = [float(done.get(("W", x), {}).get("value") or 1.0) for x in markers]
    g = wb_graph(markers, w)
    ctx = PG.Ctx(run=RUN, cfg=load_cfg(RUN / "config.yaml"), steps=0, log_path=OUT / "gpu.log")
    tg = torch_graph(g, device=PG.DEVICE)
    out_idx = torch.as_tensor(g.markers, device=PG.DEVICE)
    defects = [dict(rxns=x["wb_rxns"], z=float(done[("Z", x["entrez"])]["value"]), s=1.0) for x in usable]
    sc = np.load(OUT / "single_cell.npz")
    row = {e: i for i, e in enumerate(sc["entrez"])}
    cols = [list(sc["markers"]).index(x.replace("[bc]", "")) for x in markers]
    s_sc = (sc["d"] - sc["h"])[np.ix_([row[x["entrez"]] for x in usable], cols)]
    rng = np.random.default_rng(0)
    res = []
    for k in range(splits):
        perm = rng.permutation(len(usable))
        tr, te = perm[:n_train], perm[n_train:]
        m = PG.load_trained(ctx, RUN / "gpu" / "regimes" / "premid_s0")
        ybar = np.stack([np.nanmean(h[tr], 0), np.nanmean(d[tr], 0)], 1)
        ybar = np.where(np.isfinite(ybar), ybar, 1.0)
        m.bias = nn.Parameter(torch.zeros(len(markers), 2, device=PG.DEVICE))
        m.init_bias(torch.as_tensor(ybar, device=PG.DEVICE, dtype=torch.float32))
        mte = np.isfinite(s[te])

        def metrics(pred_s: np.ndarray) -> dict:
            base = np.nanmean(s[tr], 0)[None].repeat(len(te), 0)
            sse = float(((pred_s[te] - s[te])[mte] ** 2).sum())
            sse0 = float(((np.nan_to_num(base) - s[te])[mte] ** 2).sum())
            return dict(skill=1 - sse / sse0 if sse0 > 0 else float("nan"), spearman=_spearman(pred_s[te][mte], s[te][mte]))

        hh, dd = predict_atlas(m, tg, defects, list(range(len(usable))), out_idx, PG.DEVICE, batch=1)
        before = metrics(dd - hh)
        opt = torch.optim.AdamW(m.parameters(), lr=1e-4, weight_decay=1e-4)
        t0 = time.time()
        for step in range(steps):
            i = int(tr[step % len(tr)])
            cond = conditions(defect_specs(defects, [i]), tg["n_rxn"], PG.DEVICE)
            target = torch.as_tensor(np.stack([h[i], d[i]], 1), device=PG.DEVICE, dtype=torch.float32)
            mask = torch.isfinite(target)
            with torch.autocast(device_type="cuda", dtype=torch.bfloat16):
                y = m(tg, cond, out_idx).float()
            loss = (((y - torch.nan_to_num(target)) ** 2) * mask).sum() / mask.sum().clamp(min=1)
            opt.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(m.parameters(), 1.0)
            opt.step()
        secs = time.time() - t0
        hh, dd = predict_atlas(m, tg, defects, list(range(len(usable))), out_idx, PG.DEVICE, batch=1)
        after = metrics(dd - hh)
        res.append(dict(split=k, train=[usable[i]["name"] for i in tr], test=[usable[i]["name"] for i in te],
                        before=before, after=after, single_cell=metrics(s_sc), seconds=round(secs, 1),
                        final_loss=float(loss)))
        log(f"few-shot split {k}: test {res[-1]['test']}; skill before {before['skill']:.2f}, after {after['skill']:.2f}, "
            f"single-cell table {res[-1]['single_cell']['skill']:.2f}; {steps} steps in {secs:.0f}s")
        del m
        torch.cuda.empty_cache()
    (OUT / "fewshot.json").write_text(json.dumps(dict(steps=steps, n_train=n_train, splits=res), indent=1, default=float))


# ---------------------------------------------------------------- score

def _auroc(score, label) -> float:
    from sklearn.metrics import roc_auc_score
    score, label = np.asarray(score, float), np.asarray(label, bool)
    ok = np.isfinite(score)
    if ok.sum() < 4 or label[ok].all() or not label[ok].any():
        return float("nan")
    return float(roc_auc_score(label[ok], score[ok]))


def _spearman(a, b) -> float:
    from scipy.stats import spearmanr
    a, b = np.asarray(a, float), np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 4 or np.ptp(a[ok]) == 0 or np.ptp(b[ok]) == 0:
        return float("nan")
    return float(spearmanr(a[ok], b[ok])[0])


def score(thr: float = 0.05) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    panel = json.loads((OUT / "panel.json").read_text())
    meta = json.loads((OUT / "screen_meta.json").read_text()) if (OUT / "screen_meta.json").exists() else {}
    done = read_labels()
    genes = panel["genes"]
    markers = [x for x in panel["markers"] + panel["extra_markers"] if done.get(("W", x), {}).get("status") == "optimal"]
    names = [x.replace("[bc]", "") for x in markers]
    W = np.array([done[("W", x)]["value"] for x in markers])
    usable = [g for g in genes if done.get(("Z", g["entrez"]), {}).get("status") == "optimal"]
    dropped = [g["name"] for g in genes if g not in usable]

    def val(kind, e, x):
        r = done.get((kind, e, x))
        return r["value"] if r and r["status"] == "optimal" and r["value"] is not None else np.nan

    Hx = np.array([[val("H", g["entrez"], x) for x in markers] for g in usable])
    Kx = np.array([[val("K", g["entrez"], x) for x in markers] for g in usable])
    h_wb, d_wb = Hx / W, Kx / W
    s_wb = d_wb - h_wb
    complete = np.isfinite(s_wb)
    sc = np.load(OUT / "single_cell.npz")
    sc_row = {e: i for i, e in enumerate(sc["entrez"])}
    sc_col = [list(sc["markers"]).index(n) for n in names]
    rows = [sc_row[g["entrez"]] for g in usable]
    h_sc, d_sc = sc["h"][np.ix_(rows, sc_col)], sc["d"][np.ix_(rows, sc_col)]
    s_sc = d_sc - h_sc

    # ---- Q1 cost
    lp_dim = meta.get("lp", [169595, 85681])
    solve_min = meta.get("seconds", 0) / 60
    lines = ["# Quick whole-body probe: first numbers", "",
             f"Run folder: `{OUT}`. Female day-1 infant whole-body model, LP {lp_dim[0]:,} x {lp_dim[1]:,}, HiGHS dual "
             f"simplex, {meta.get('workers', 6)} processes"
             + (f", {solve_min:.0f} min of solving" if solve_min else ", solver still running") +
             f". A first look, not a study: {len(usable)} genes, {len(markers)} markers, one model.", ""]
    kinds = {"W": "wild type, per marker", "Z": "z, per gene", "H": "healthy arm", "K": "disease arm"}
    lines += ["## Q1. What does the exact whole-body screen cost?", "",
              "| LP type | solved | median s | mean s | max s | hit the 300 s limit | settled without an LP |", "|---|---|---|---|---|---|---|"]
    solved_secs = []
    for k, label in kinds.items():
        rs = [r for key, r in done.items() if key[0] == k]
        lp = [r for r in rs if not r.get("shortcut") and not r.get("earlier")]
        okk = [r["seconds"] for r in lp if r["status"] == "optimal"]
        solved_secs += okk
        lines.append(f"| {label} | {len(okk)} | {np.median(okk) if okk else float('nan'):.0f} | "
                     f"{np.mean(okk) if okk else float('nan'):.0f} | {max(okk) if okk else float('nan'):.0f} | "
                     f"{sum(r['status'] != 'optimal' for r in lp)} | {sum(bool(r.get('shortcut')) for r in rs)} |")
    mean_s = float(np.mean(solved_secs)) if solved_secs else float("nan")
    checks = [(key, r) for key, r in done.items() if key[0] == "Kcheck"]
    chk = [abs(r["value"] - done[("W", key[2])]["value"]) / max(1.0, abs(done[("W", key[2])]["value"]))
           for key, r in checks if r["status"] == "optimal"]
    # the free shortcut over every like-for-like gene
    cert = None
    flux = read_flux()
    if flux:
        mk = [x for x in markers if x in flux]
        cert = np.array([[float(np.abs(flux[x][np.asarray(sg["wb_rxns"], int)]).max()) <= 1e-9 for x in mk]
                         for sg in panel["shared"]])
        cert_e = [sg["entrez"] for sg in panel["shared"]]
    workers = meta.get("workers", 6)
    lines += ["", f"- Mean time of a solved LP: **{mean_s:.0f} s**."]
    kd = [r for key, r in done.items() if key[0] == "K"]
    if kd:
        lines.append(f"- Disease-arm pairs of the panel settled by the free exact shortcut: "
                     f"**{sum(bool(r.get('shortcut')) for r in kd)} of {len(kd)}**.")
    if chk:
        lines.append(f"- Shortcut check: {len(chk)} settled pairs were also solved; largest relative difference "
                     f"{max(chk):.1e}.")
    if cert is not None:
        c = float(cert.mean())
        n = len(cert_e)
        lines.append(f"- Over all {n} like-for-like genes x {cert.shape[1]} markers: **{100 * c:.0f} %** of disease-arm "
                     f"pairs need no LP (per marker: " + ", ".join(f"{x.replace('[bc]', '')} {100 * v:.0f} %" for x, v in zip(mk, cert.mean(0))) + ").")
        for m_, tag in ((cert.shape[1], f"{cert.shape[1]} markers"), (104, "104 markers")):
            lps = m_ + n + n * m_ + (1 - c) * n * m_
            lines.append(f"- Exact screen of {n} genes x {tag}: about {lps:,.0f} LPs, "
                         f"**{lps * mean_s / workers / 3600:,.1f} h** on this machine; without the shortcut "
                         f"{(m_ + n + 2 * n * m_) * mean_s / workers / 3600:,.1f} h.")
    zs = json.loads((OUT / "zeroshot.json").read_text()) if (OUT / "zeroshot.json").exists() else None
    if zs:
        per = zs["nets"]["premid_s0"]["seconds_per_defect"]
        lines.append(f"- The network on the whole-body graph ({zs['nodes']:,} nodes): **{per:.2f} s per defect** for "
                     f"every marker and both arms, {zs['nets']['premid_s0']['peak_gb']} GB; "
                     f"{len(panel['shared'])} genes in {len(panel['shared']) * per / 60:.1f} min.")

    ep = earlier_pah()
    zp = done.get(("Z", "5053"), {}).get("value")
    lines += ["", "## Checks against the earlier whole-body run (PAH)", ""]
    if zp is not None:
        lines.append(f"- z: {zp:.6f} now, 8.936010 earlier.")
    for kind, label in (("H", "healthy"), ("K", "disease")):
        r = done.get((kind, "5053", "phe_L[bc]"))
        if r and r["status"] == "optimal" and not r.get("earlier") and (kind, "phe_L[bc]") in ep:
            lines.append(f"- Phe, {label} arm: {r['value']:.6f} now, {ep[(kind, 'phe_L[bc]')]:.6f} earlier"
                         + (" (settled by the shortcut)." if r.get("shortcut") else "."))
    if any(r.get("earlier") for r in done.values()):
        lines.append("- PAH x Tyr is taken from the earlier run (same model and setup), not solved again.")

    # ---- Q2 carry-over
    resp_wb = np.abs(s_wb) >= thr
    resp_sc = np.abs(s_sc) >= thr
    both = complete & resp_wb & resp_sc
    sign = float((np.sign(s_wb[both]) == np.sign(s_sc[both])).mean()) if both.any() else float("nan")
    lines += ["", "## Q2. Does the single-cell exact table predict the whole-body exact result?", "",
              f"Shift = disease − healthy, each divided by the wild-type maximum; a pair responds when |shift| ≥ {thr}.",
              "",
              f"- Pairs with both arms solved: **{int(complete.sum())}** ({len(usable)} genes x {len(markers)} markers).",
              f"- Responding pairs: whole body **{int((resp_wb & complete).sum())}**, single cell "
              f"**{int((resp_sc & complete).sum())}**, both **{int(both.sum())}**.",
              f"- Same sign where both respond: **{100 * sign:.0f} %**." if both.any() else "- No pair responds in both.",
              f"- Rank correlation of the shifts: **{_spearman(s_sc[complete], s_wb[complete]):.2f}** "
              f"(healthy arm {_spearman(h_sc[complete], h_wb[complete]):.2f}, disease arm "
              f"{_spearman(d_sc[complete], d_wb[complete]):.2f}).",
              f"- Single-cell |shift| as a detector of whole-body responders: AUROC "
              f"**{_auroc(np.abs(s_sc[complete]), resp_wb[complete]):.2f}**.", "",
              "Whole-body shift / single-cell shift per pair (blank: not solved):", "",
              "| Gene | " + " | ".join(names) + " |", "|---|" + "---|" * len(names)]
    for i, g in enumerate(usable):
        lines.append(f"| {g['name']} | " + " | ".join(
            f"{s_wb[i, j]:+.2f} / {s_sc[i, j]:+.2f}" if complete[i, j] else "" for j in range(len(names))) + " |")
    if dropped:
        lines += ["", f"Genes left out (no usable z within the limit): {', '.join(dropped)}."]

    # ---- Q3 network
    q3 = {}
    zshot = None
    if (OUT / "zeroshot.npz").exists():
        zshot = np.load(OUT / "zeroshot.npz")
        zr = {e: i for i, e in enumerate(zshot["entrez"])}
        zc = [list(zshot["markers"]).index(x) for x in markers]
        pr = [zr[g["entrez"]] for g in usable]
        for name in NETS:
            hh, dd = zshot[f"h_{name}"][np.ix_(pr, zc)], zshot[f"d_{name}"][np.ix_(pr, zc)]
            ss = dd - hh
            q3[name] = dict(spearman=_spearman(ss[complete], s_wb[complete]),
                            auroc=_auroc(np.abs(ss[complete]), resp_wb[complete]),
                            sign=float((np.sign(ss[complete & resp_wb]) == np.sign(s_wb[complete & resp_wb])).mean())
                            if (complete & resp_wb).any() else float("nan"), s=ss)
        pm = [q3[n] for n in NETS if n.startswith("premid")]
        q3["premid (3 seeds)"] = {k: float(np.nanmean([p[k] for p in pm])) for k in ("spearman", "auroc", "sign")}
        rng = np.random.default_rng(0)
        perm = []
        mean_s_hat = np.mean([p["s"] for p in pm], axis=0)
        for _ in range(2000):
            p = rng.permutation(len(usable))
            valid = complete & complete[p]
            perm.append(_spearman(mean_s_hat[valid], s_wb[p][valid]))
        perm = np.array(perm)
        perm = perm[np.isfinite(perm)]
        chance95 = float(np.quantile(perm, 0.95)) if len(perm) else float("nan")
    refs = {"single-cell exact table": dict(spearman=_spearman(s_sc[complete], s_wb[complete]),
                                            auroc=_auroc(np.abs(s_sc[complete]), resp_wb[complete]), sign=sign)}
    if cert is not None:
        fl = np.array([[float(np.abs(flux[x][np.asarray(g["wb_rxns"], int)]).max()) for x in markers] for g in usable])
        refs["wild-type flux through the gene"] = dict(spearman=float("nan"), auroc=_auroc(fl[complete], resp_wb[complete]),
                                                       sign=float("nan"))
    lines += ["", "## Q3. Does the single-cell-trained network say anything at whole-body scale, unchanged?", "",
              "Against the exact whole-body shifts of the solved pairs.", "",
              "| Predictor | Rank correlation | AUROC for responders | Sign right on responders |", "|---|---|---|---|"]
    show = [("pre- + mid-trained network (3 seeds)", q3.get("premid (3 seeds)")), ("network from scratch", q3.get("scratch_s0")),
            ("untrained network", q3.get("untrained"))] + list(refs.items())
    for label, v in show:
        if v:
            lines.append(f"| {label} | {v['spearman']:.2f} | {v['auroc']:.2f} | "
                         + (f"{100 * v['sign']:.0f} %" if np.isfinite(v["sign"]) else "") + " |")
    if q3:
        lines += ["", f"Chance reference: with the genes shuffled, 95 % of rank correlations fall below **{chance95:.2f}**."]
    wide = {}
    if zshot is not None and cert is not None:
        ce = {e: i for i, e in enumerate(cert_e)}
        zm = [list(zshot["markers"]).index(x) for x in mk]
        for name in NETS:
            dd = zshot[f"d_{name}"]
            ee = list(zshot["entrez"])[: len(dd)]
            lab = np.array([~cert[ce[e]] for e in ee])
            wide[name] = (_auroc((-dd[:, zm]).ravel(), lab.ravel()), len(ee))
        pmw = [wide[n] for n in NETS if n.startswith("premid")]
        wide["premid"] = (float(np.nanmean([v[0] for v in pmw])), min(v[1] for v in pmw))
        sr = [sc_row[e] for e in cert_e]
        sm = [list(sc["markers"]).index(x.replace("[bc]", "")) for x in mk]
        wide["single-cell table"] = (_auroc((-sc["d"][np.ix_(sr, sm)]).ravel(), (~cert).ravel()), len(cert_e))
        fl_sc = sc["flow"][np.ix_(sr, sm)]
        wide["single-cell flux"] = (_auroc(fl_sc.ravel(), (~cert).ravel()), len(cert_e))
        used_sc, used_wb = fl_sc > 1e-9, ~cert
        lines += ["", "Wider check, disease arm only: can a predictor tell the pairs the shortcut proves unaffected from "
                  "the rest?", "", "| Predictor | AUROC | Genes |", "|---|---|---|"]
        for label, key in (("pre- + mid-trained network (3 seeds)", "premid"), ("network from scratch", "scratch_s0"),
                           ("untrained network", "untrained"),
                           ("single-cell exact table (disease arm)", "single-cell table"),
                           ("single-cell wild-type flux through the gene", "single-cell flux")):
            lines.append(f"| {label} | {wide[key][0]:.2f} | {wide[key][1]} |")
        fl_wb = np.array([[float(np.abs(flux[x][np.asarray(sg["wb_rxns"], int)]).sum()) for x in mk]
                          for sg in panel["shared"]])
        rho_flow = _spearman(fl_sc.ravel(), fl_wb.ravel())
        lines += ["", f"Rank correlation between the single-cell and the whole-body wild-type flux through the gene, over "
                  f"{fl_wb.size} pairs: **{rho_flow:.2f}**."]
        lines += ["", f"The wild-type route passes through the gene in {100 * used_wb.mean():.0f} % of pairs at whole-body "
                  f"scale and {100 * used_sc.mean():.0f} % in the single cell; the two agree on "
                  f"**{100 * (used_sc == used_wb).mean():.0f} %** of pairs "
                  f"(whole-body pairs also used in the single cell: {100 * used_sc[used_wb].mean() if used_wb.any() else float('nan'):.0f} %)."]

    lines += ["", "## Limits", "",
              "- One model (female, day 1), a handful of genes and markers; no held-out design; no confidence intervals.",
              "- Marker values are maximal blood demands (capacities), not concentrations.",
              "- The network was not trained on any whole-body value; its marker biases are the mean of the single-cell ones."]
    (OUT / "QUICK_NOTE.md").write_text("\n".join(lines) + "\n")

    # ---- figures
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150})
    ink, blue, grey = "#222222", "#2a6fb0", "#9aa0a6"
    fig, ax = plt.subplots(1, 2, figsize=(7.6, 2.9), gridspec_kw={"width_ratios": [1.15, 1]})
    rng_j = np.random.default_rng(0)
    for i, k in enumerate(kinds):
        rs = [r for key, r in done.items() if key[0] == k and not r.get("shortcut") and not r.get("earlier")]
        ok_s = [r["seconds"] for r in rs if r["status"] == "optimal"]
        cut_s = [r["seconds"] for r in rs if r["status"] != "optimal"]
        if ok_s:
            ax[0].scatter(i + rng_j.uniform(-0.18, 0.18, len(ok_s)), ok_s, s=12, color=blue, linewidths=0,
                          label="solved" if i == 0 else None)
            ax[0].hlines(np.median(ok_s), i - 0.28, i + 0.28, color=ink, lw=1.2)
        if cut_s:
            ax[0].scatter(i + rng_j.uniform(-0.18, 0.18, len(cut_s)), cut_s, s=14, facecolors="none", edgecolors=ink,
                          linewidths=0.8, label="stopped at the time limit" if "cut" not in ax[0].__dict__ else None)
            ax[0].__dict__["cut"] = True
    ax[0].set_xticks(range(len(kinds)), ["wild type\n(per marker)", "z\n(per gene)", "healthy\narm", "disease\narm"])
    ax[0].set_xlim(-0.5, len(kinds) - 0.5)
    ax[0].set_ylim(0, 600)
    ax[0].set_ylabel("seconds per LP")
    ax[0].set_title("Each whole-body LP (line: median of the solved ones)", loc="left", fontsize=8)
    ax[0].legend(frameon=False, fontsize=7, loc="upper left", ncol=2)
    bars = []
    if cert is not None:
        bars.append((f"all {len(cert_e)} genes", float(cert.mean())))
    if kd:
        bars.append(("panel genes", sum(bool(r.get("shortcut")) for r in kd) / len(kd)))
    for i, (lab, c) in enumerate(bars):
        ax[1].barh(i, 100 * c, color=blue, height=0.5, label="settled without an LP" if i == 0 else None)
        ax[1].barh(i, 100 * (1 - c), left=100 * c + 0.6, color=grey, height=0.5, label="LP needed" if i == 0 else None)
        if c > 0.08:
            ax[1].text(100 * c / 2, i, f"{100 * c:.0f} %", ha="center", va="center", color="white")
        ax[1].text(100 * c + 100 * (1 - c) / 2, i, f"{100 * (1 - c):.0f} %", ha="center", va="center", color=ink)
    ax[1].set_yticks(range(len(bars)), [b[0] for b in bars])
    ax[1].set_ylim(-0.6, len(bars) - 0.1)
    ax[1].invert_yaxis()
    ax[1].set_xlabel("disease-arm pairs (%)")
    ax[1].set_title("The free exact shortcut", loc="left", fontsize=8)
    ax[1].legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, 1.02), ncol=2)
    fig.tight_layout()
    fig.savefig(OUT / "fig_cost.png", dpi=300)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(3.8, 3.5))
    pal = ["#2a6fb0", "#d1495b", "#3a9d6b", "#e0a030", "#7b5ea7", "#4db6c6", "#8c6d4f", "#5f6b7a"]
    for j, n_ in enumerate(names):
        okj = complete[:, j]
        ax.scatter(s_sc[okj, j], s_wb[okj, j], s=26, color=pal[j % 8], label=n_, edgecolors="white", linewidths=0.6)
    both_vals = np.abs(np.r_[s_sc[complete], s_wb[complete]])
    lim = 1.08 * max(1e-3, float(np.nanmax(both_vals)) if both_vals.size else 1.0)
    ax.plot([-lim, lim], [-lim, lim], color=grey, lw=0.8, zorder=0)
    ax.axhline(0, color=grey, lw=0.5, zorder=0)
    ax.axvline(0, color=grey, lw=0.5, zorder=0)
    spots: dict[tuple, list[str]] = {}
    for i, g in enumerate(usable):
        for j in range(len(names)):
            if complete[i, j] and max(abs(s_sc[i, j]), abs(s_wb[i, j])) >= thr:
                spots.setdefault((round(float(s_sc[i, j]), 1), round(float(s_wb[i, j]), 1)), []).append((g["name"], i, j))
    for members in spots.values():
        genes_here = list(dict.fromkeys(m_[0] for m_ in members))
        _, i, j = members[0]
        right = s_sc[i, j] > 0.4
        ax.annotate(", ".join(genes_here), (s_sc[i, j], s_wb[i, j]), xytext=(-5 if right else 5, -9 if right else 4),
                    textcoords="offset points", fontsize=6, color=ink, ha="right" if right else "left")
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel("single-cell exact shift")
    ax.set_ylabel("whole-body exact shift")
    ax.set_title(f"Same gene, same marker ({int(complete.sum())} pairs)", loc="left", fontsize=8)
    ax.legend(frameon=False, fontsize=6, title="marker", title_fontsize=6, loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "fig_carryover.png", dpi=300)
    plt.close(fig)

    if q3:
        labels = ["single-cell exact table", "pre- + mid-trained network", "network from scratch", "untrained network"]
        vals = [refs["single-cell exact table"]["spearman"], q3["premid (3 seeds)"]["spearman"], q3["scratch_s0"]["spearman"],
                q3["untrained"]["spearman"]]
        fig, ax = plt.subplots(figsize=(4.8, 2.4))
        ypos = np.arange(4)
        ax.barh(ypos, np.nan_to_num(vals), color=[grey, blue, blue, blue], height=0.55)
        for i, v in enumerate(vals):
            x0 = v if np.isfinite(v) else 0.0
            ax.text(max(x0, 0.0) + 0.03, i, f"{v:.2f}" if np.isfinite(v) else "n/a", va="center", ha="left", color=ink)
        seeds = [q3[n]["spearman"] for n in NETS if n.startswith("premid")]
        ax.scatter(seeds, [1] * len(seeds), color=ink, s=8, zorder=3)
        if np.isfinite(chance95):
            ax.axvline(chance95, color=ink, lw=0.8, ls="--")
            ax.text(chance95 - 0.02, 3.4, "chance, 95 %", ha="right", va="center", fontsize=6)
        ax.axvline(0, color=ink, lw=0.6)
        ax.set_yticks(ypos, labels)
        ax.invert_yaxis()
        ax.set_xlim(-1.05, 1.05)
        ax.set_xlabel("rank correlation with the exact whole-body shifts")
        ax.set_title(f"Unchanged predictors, {int(complete.sum())} whole-body pairs (dots: seeds)", loc="left", fontsize=8)
        fig.tight_layout()
        fig.savefig(OUT / "fig_network.png", dpi=300)
        plt.close(fig)
    print("\n".join(lines))


if __name__ == "__main__":
    if sys.argv[1] == "zeroshot":
        zeroshot(float(sys.argv[2]) if len(sys.argv) > 2 else 240.0)
    else:
        {"prep": prep, "score": score, "trainstep": trainstep, "fewshot": fewshot}[sys.argv[1]]()
