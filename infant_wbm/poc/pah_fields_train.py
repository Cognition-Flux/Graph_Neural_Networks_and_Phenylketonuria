"""Field network for pah_fields.py: the pre- + mid-trained StoichNet backbone with a per-reaction head, fine-tuned on
the whole-body graph to predict exact deviation fields; whole organs and one PAH dose are held out."""

from __future__ import annotations

import json
import pickle
import re
import time

import numpy as np
import scipy.sparse as sp

from pah_fields import DIETS, HELD_DOSE, OUT, QUICK, RESP, RUN, log, tf  # noqa: F401

SOURCE_KEEP = ("Thyroidgland", "Stomach")        # organs that carry the reference PAH flux stay in training
DIET = "open"


# ---------------------------------------------------------------- data

def load_fields(diet: str = DIET, sub: str = "fields") -> list[dict]:
    out = []
    for p in sorted((OUT / sub).glob(f"*_{diet}.npz")):
        z = np.load(p, allow_pickle=True)
        out.append(dict(name=p.stem, gene=str(z["gene"]), r=float(z["r"]), diet=str(z["diet"]),
                        delta=z["delta"].astype(float), R=z["rxns_closed"].astype(int)))
    return out


def reference():
    z = np.load(OUT / "reference.npz", allow_pickle=True)
    return z["v_ref"], [str(x) for x in z["rxns"]], np.array([str(x) for x in z["organ"]])


def organ_split(organs: np.ndarray, seed: int = 0) -> list[str]:
    """Held-out organs: a fixed quarter of the organs, never the two that carry the reference PAH flux."""
    names = sorted({o for o in organs if o and o not in SOURCE_KEEP})
    rng = np.random.default_rng(seed)
    return sorted(rng.choice(names, size=len(names) // 4, replace=False).tolist())


def wb_graph():
    from pku_poc.data import _nums
    from pku_poc.graph import build_graph
    with open(OUT / "cb_model.pkl", "rb") as fh:
        cb = pickle.load(fh)
    S = cb.S.tocsc()
    n = cb.n_rxns
    lb = np.where(cb.lb <= -1e5, -np.inf, cb.lb).astype(float)
    ub = np.where(cb.ub >= 1e5, np.inf, cb.ub).astype(float)
    ex = np.flatnonzero(np.diff(S.indptr) == 1)
    g = build_graph("wholebody", S, list(cb.rxns), cb.mets, lb, ub, cb.rxn("Whole_body_objective_rxn"), ex,
                    cb.str_field("metFormulas") or [""] * cb.n_mets, _nums(cb.fields.get("metCharges"), cb.n_mets),
                    list(cb.str_field("rxnECNumbers") or [""] * n), [0], [1.0],
                    list(cb.str_field("subSystems") or [""] * n))
    return g, cb


def hop_distance(S: sp.csc_matrix, R: np.ndarray, hub_deg: int = 60, max_hops: int = 30) -> np.ndarray:
    """Reaction-to-reaction hops from the set R through shared metabolites; metabolites used by more than `hub_deg`
    reactions (water, protons, ATP in each organ) do not carry a hop."""
    B = (S != 0).astype(np.float32).tocsr()
    deg = np.asarray(B.sum(1)).ravel()
    B = B[deg <= hub_deg]
    BT = B.T.tocsr()
    n = S.shape[1]
    dist = np.full(n, max_hops + 1, int)
    front = np.zeros(n, np.float32)
    front[R] = 1
    dist[R] = 0
    for h in range(1, max_hops + 1):
        nxt = (BT @ (B @ front)) > 0
        new = nxt & (dist > max_hops)
        if not new.any():
            break
        dist[new] = h
        front = new.astype(np.float32)
    return dist


def metrics(pred: np.ndarray, y: np.ndarray, delta: np.ndarray, mask: np.ndarray) -> dict:
    from scipy.stats import spearmanr
    from sklearn.metrics import roc_auc_score
    p, t, d = pred[mask], y[mask], delta[mask]
    resp = np.abs(d) >= RESP
    out = dict(n=int(mask.sum()), n_resp=int(resp.sum()),
               skill=float(1 - ((p - t) ** 2).sum() / max((t ** 2).sum(), 1e-30)),
               spearman_abs=float(spearmanr(np.abs(p), np.abs(t)).statistic))
    out["auroc"] = float(roc_auc_score(resp, np.abs(p))) if 0 < resp.sum() < len(resp) else float("nan")
    out["sign"] = float((np.sign(p[resp]) == np.sign(t[resp])).mean()) if resp.any() else float("nan")
    return out


def copy_baseline(y: np.ndarray, base_id: np.ndarray, train_mask: np.ndarray) -> np.ndarray:
    """The same reaction in the training organs: mean of its transformed deviation there (0 when there is none)."""
    s = np.zeros(base_id.max() + 1)
    c = np.zeros(base_id.max() + 1)
    np.add.at(s, base_id[train_mask], y[train_mask])
    np.add.at(c, base_id[train_mask], 1)
    return (s / np.maximum(c, 1))[base_id]


# ---------------------------------------------------------------- model

def make_net(n_extra: int):
    import torch
    import torch.nn as nn
    from pku_poc import programme as PG
    from pku_poc.models.stoichnet import mlp
    from pku_wbm.screen.stages import load_cfg
    ctx = PG.Ctx(run=RUN, cfg=load_cfg(RUN / "config.yaml"), steps=0, log_path=OUT / "gpu.log")
    base = PG.load_trained(ctx, RUN / "gpu" / "regimes" / "premid_s0")

    class FieldNet(nn.Module):
        def __init__(self):
            super().__init__()
            self.base = base
            d = base.width
            self.xenc = mlp(n_extra, d)
            nn.init.zeros_(self.xenc[-1].weight)
            nn.init.zeros_(self.xenc[-1].bias)
            self.head = mlp(d, 1, hidden=d)
            nn.init.zeros_(self.head[-1].weight)       # the untrained field is zero everywhere (skill 0)
            nn.init.zeros_(self.head[-1].bias)

        def forward(self, graph, cond, extra, patch=None, hidden=False):
            b = self.base
            hr, hm = b.encode(graph, cond)
            hr = hr + self.xenc(extra)
            B = cond.in_r.shape[1]
            g = b.g0[None].expand(B, -1)
            rc = cond.in_r.sum(0).clamp(min=1)
            q = b.q0[None] + (hr * cond.in_r[..., None]).sum(0) / rc[:, None]
            hs = [hr]
            for li, layer in enumerate(b.layers):
                hr, hm, g, q = layer(hr, hm, g, q, graph["ops"], cond.in_r, rc)
                if patch is not None:
                    hr, hm = patch(li, hr, hm)
                if hidden:
                    hs.append(hr)
            y = self.head(hr).squeeze(-1)
            return (y, hs) if hidden else y

    return FieldNet().to(PG.DEVICE), PG.DEVICE


def make_cond(fields: list[dict], n: int, device, v_ref: np.ndarray, static: np.ndarray):
    """Condition and extra reaction features of a batch of fields. Extra channels: the reference flux, the room to
    move down and up at the reference (from the QP's bounds), the forced change on R, 1 - r on R."""
    import torch
    from pku_poc.models.stoichnet import Cond
    B = len(fields)
    gate = torch.ones(n, B, device=device)
    in_r = torch.zeros(n, B, device=device)
    extra = torch.as_tensor(static, device=device)[:, None, :].repeat(1, B, 1)
    add = torch.zeros(n, B, 2, device=device)
    for b, f in enumerate(fields):
        R = torch.as_tensor(f["R"], device=device)
        in_r[R, b] = 1.0
        gate[R, b] = f["r"]
        add[R, b, 0] = torch.as_tensor(tf(-(1 - f["r"]) * v_ref[f["R"]]), device=device)
        add[R, b, 1] = 1.0 - f["r"]
    r = torch.as_tensor([f["r"] for f in fields], device=device, dtype=torch.float32)
    cond = Cond(gate=gate, in_r=in_r, forced=torch.zeros(B, device=device), level=r,
                orient=torch.ones(B, device=device), arm=torch.ones(B, device=device, dtype=torch.long))
    return cond, torch.cat([extra, add], -1)


def static_features(v_ref: np.ndarray) -> np.ndarray:
    with open(OUT / "qp_template.pkl", "rb") as fh:
        qp = pickle.load(fh)
    cols = {r: i for i, r in enumerate(reference()[1])}
    dlb = qp.col_lb.copy()
    for nm, new_lb in DIETS[DIET].items():
        dlb[cols[nm]] = min(new_lb - v_ref[cols[nm]], 0.0)
    down = np.log1p(np.minimum(-dlb, 1e3)) / 7
    up = np.log1p(np.minimum(qp.col_ub, 1e3)) / 7
    ref = np.sign(v_ref) * np.log1p(np.abs(v_ref)) / 7
    return np.c_[ref, down, up].astype(np.float32)


# ---------------------------------------------------------------- train

def train(minutes: float = 22.0, seed: float = 0, lr: float = 2e-4, w_resp: float = 4.0, rand: float = 0.0) -> None:
    """rand > 0: hold out that fraction of reactions at random (every organ seen) instead of whole organs."""
    import torch
    from pku_poc.train.common import torch_graph
    t_all = time.time()
    torch.manual_seed(int(seed))
    rng = np.random.default_rng(int(seed))
    v_ref, rxns, organs = reference()
    fields = load_fields()
    log(f"{len(fields)} fields: {[f['name'] for f in fields]}")
    g, _ = wb_graph()
    n = g.n_rxns
    assert n == len(v_ref)
    sfx = "_rand" if rand > 0 else ""
    if rand > 0:
        held_organs = []
        test_org = np.random.default_rng(1).random(n) < rand
        log(f"held out at random: {int(test_org.sum()):,} of {n:,} reactions; held-out dose r = {HELD_DOSE}")
    else:
        held_organs = organ_split(organs)
        test_org = np.isin(organs, held_organs)
        log(f"held-out organs: {held_organs} ({int(test_org.sum()):,} of {n:,} reactions); held-out dose r = {HELD_DOSE}")
    stripped = np.array([r[len(o) + 1:] if o else r for r, o in zip(rxns, organs)])
    _, base_id = np.unique(stripped, return_inverse=True)
    static = static_features(v_ref)
    net, device = make_net(static.shape[1] + 2)
    tg = torch_graph(g, device=device)
    Y = np.stack([tf(f["delta"]) for f in fields], 1)                      # (n, F)
    free = np.ones((n, len(fields)), bool)
    for k, f in enumerate(fields):
        free[f["R"], k] = False                                            # the boundary condition is not a target
    is_train_field = np.array([not (f["gene"] == "PAH" and abs(f["r"] - HELD_DOSE) < 1e-9) for f in fields])
    tr_fields = np.flatnonzero(is_train_field)
    train_mask = free & ~test_org[:, None]
    Yt = torch.as_tensor(Y, device=device)
    Wt = torch.as_tensor(train_mask.astype(np.float32) *
                         (1.0 + w_resp * (np.abs(np.stack([f["delta"] for f in fields], 1)) >= RESP)), device=device)
    params = [{"params": [p for k, p in net.named_parameters() if not k.startswith("base.")], "lr": lr},
              {"params": net.base.parameters(), "lr": lr / 4}]
    opt = torch.optim.AdamW(params, weight_decay=1e-4)
    k_pah0 = next(k for k, f in enumerate(fields) if f["gene"] == "PAH" and f["r"] == 0.0)
    k_held = next((k for k, f in enumerate(fields) if not is_train_field[k]), None)

    @torch.no_grad()
    def predict(idx: list[int]) -> np.ndarray:
        net.eval()
        out = []
        for k in idx:
            cond, extra = make_cond([fields[k]], n, device, v_ref, static)
            with torch.autocast(device_type="cuda", dtype=torch.bfloat16):
                out.append(net(tg, cond, extra).float()[:, 0].cpu().numpy())
        net.train()
        return np.stack(out, 1)

    hist = []
    budget = minutes * 60
    t0 = time.time()
    step = 0
    warm = 100
    while time.time() - t0 < budget:
        frac = (time.time() - t0) / budget
        scale = min(1.0, (step + 1) / warm) * (0.5 * (1 + np.cos(np.pi * frac)) * 0.95 + 0.05)
        for gi, pg in enumerate(opt.param_groups):
            pg["lr"] = (lr if gi == 0 else lr / 4) * scale
        idx = rng.choice(tr_fields, size=2, replace=False)
        cond, extra = make_cond([fields[k] for k in idx], n, device, v_ref, static)
        with torch.autocast(device_type="cuda", dtype=torch.bfloat16):
            y = net(tg, cond, extra).float()
        w = Wt[:, idx]
        loss = (((y - Yt[:, idx]) ** 2) * w).sum() / w.sum()
        opt.zero_grad()
        loss.backward()
        torch.nn.utils.clip_grad_norm_(net.parameters(), 1.0)
        opt.step()
        step += 1
        if step == 1 or step % 150 == 0:
            p = predict([k_pah0])[:, 0]
            m_te = metrics(p, Y[:, k_pah0], fields[k_pah0]["delta"], free[:, k_pah0] & test_org)
            m_tr = metrics(p, Y[:, k_pah0], fields[k_pah0]["delta"], train_mask[:, k_pah0])
            hist.append(dict(step=step, seconds=round(time.time() - t0, 1), loss=float(loss),
                             held_skill=m_te["skill"], held_auroc=m_te["auroc"], train_skill=m_tr["skill"]))
            log(f"step {step:5d} {time.time() - t0:6.0f}s loss {float(loss):.5f}  PAH r=0: train-organ skill "
                f"{m_tr['skill']:.3f}, held-out-organ skill {m_te['skill']:.3f}, AUROC {m_te['auroc']:.3f}, "
                f"peak {torch.cuda.max_memory_allocated() / 2 ** 30:.1f} GB")
    log(f"training: {step} steps in {(time.time() - t0) / 60:.1f} min")
    torch.save({"net": net.state_dict(), "held_organs": held_organs, "fields": [f["name"] for f in fields]},
               OUT / f"fieldnet{sfx}.pt")
    P = predict(list(range(len(fields))))
    np.savez_compressed(OUT / f"pred{sfx}.npz", pred=P.astype(np.float32), names=np.array([f["name"] for f in fields]),
                        test_org=test_org, train_field=is_train_field)
    (OUT / f"train_history{sfx}.json").write_text(json.dumps(hist))

    # ---- scores against plain baselines
    res: dict = dict(held_organs=held_organs, steps=step, fields={})
    for k, f in enumerate(fields):
        m_test = free[:, k] & test_org
        dist = hop_distance(g.S, f["R"])
        tr = train_mask[:, k]
        prof = np.zeros(dist.max() + 1)
        cnt = np.zeros(dist.max() + 1)
        np.add.at(prof, dist[tr], np.abs(Y[tr, k]))
        np.add.at(cnt, dist[tr], 1)
        prof = prof / np.maximum(cnt, 1)
        row = dict(train_field=bool(is_train_field[k]),
                   network=metrics(P[:, k], Y[:, k], f["delta"], m_test),
                   copy=metrics(copy_baseline(Y[:, k], base_id, tr), Y[:, k], f["delta"], m_test),
                   hops=metrics(prof[dist], Y[:, k], f["delta"], m_test),
                   network_train_organs=metrics(P[:, k], Y[:, k], f["delta"], tr))
        if not is_train_field[k]:
            pah = sorted([(fields[j]["r"], j) for j in tr_fields if fields[j]["gene"] == "PAH"])
            lo = max((x for x in pah if x[0] < f["r"]), default=None)
            hi = min((x for x in pah if x[0] > f["r"]), default=None)
            if lo and hi:
                a = (f["r"] - lo[0]) / (hi[0] - lo[0])
                interp = tf((1 - a) * fields[lo[1]]["delta"] + a * fields[hi[1]]["delta"])
                row["dose_interpolation_all"] = metrics(interp, Y[:, k], f["delta"], free[:, k])
            row["network_all"] = metrics(P[:, k], Y[:, k], f["delta"], free[:, k])
        res["fields"][f["name"]] = row
        log(f"{f['name']:18s} held-out organs: network skill {row['network']['skill']:.3f} "
            f"(AUROC {row['network']['auroc']:.3f}, sign {row['network']['sign']:.2f}) | same reaction elsewhere "
            f"{row['copy']['skill']:.3f} (AUROC {row['copy']['auroc']:.3f}, sign {row['copy']['sign']:.2f}) | "
            f"hops AUROC {row['hops']['auroc']:.3f}")
    (OUT / f"scores{sfx}.json").write_text(json.dumps(res, indent=1))

    # ---- inside the trained network: where and when the PAH signal arrives, and which blood pools carry it
    try:
        if not sfx:
            interpret(net, tg, fields, k_pah0, n, device, v_ref, static, rxns, organs, g)
    except Exception as e:  # noqa: BLE001
        log(f"interpretation failed: {e!r}")
    log(f"train lane done in {(time.time() - t_all) / 60:.1f} min")


def blood_exchanges(rxns: list[str], organs: np.ndarray) -> dict[str, list[int]]:
    """Organ-to-blood exchange reactions per metabolite: '<Organ>_EX_<met>(e)_[bc]'."""
    pat = re.compile(r"^[A-Za-z0-9]+_EX_(.+)\(e\)_\[bc\]$")
    out: dict[str, list[int]] = {}
    for i, (r, o) in enumerate(zip(rxns, organs)):
        if o:
            m = pat.match(r)
            if m:
                out.setdefault(m.group(1), []).append(i)
    return out


def interpret(net, tg, fields, k, n, device, v_ref, static, rxns, organs, g, n_carriers: int = 40) -> None:
    import torch
    f = fields[k]
    healthy = dict(f, r=1.0)
    with torch.no_grad(), torch.autocast(device_type="cuda", dtype=torch.bfloat16):
        cond, extra = make_cond([f, healthy], n, device, v_ref, static)
        y, hs = net(tg, cond, extra, hidden=True)
    y = y.float()
    # layer by layer: how far each organ's state has moved from the healthy run
    org_names = sorted({o for o in organs if o})
    org_idx = {o: torch.as_tensor(np.flatnonzero(organs == o), device=device) for o in org_names}
    wave = np.array([[float((h[org_idx[o], 0].float() - h[org_idx[o], 1].float()).norm(dim=-1).mean())
                      for o in org_names] for h in hs])
    # carriers: hold one blood pool at its healthy state in every layer; how much of the far field is lost?
    ex = blood_exchanges(rxns, organs)
    met_row = {m: i for i, m in enumerate(g.mets)}
    exact = {m: float(np.abs(f["delta"][idx]).sum()) for m, idx in ex.items() if f"{m}[bc]" in met_row}
    ranked = sorted(exact, key=lambda m: -exact[m])
    rng = np.random.default_rng(0)
    rest = [m for m in ranked[n_carriers:] if exact[m] > 0]
    probe = ranked[:n_carriers] + list(rng.choice(rest, size=min(n_carriers, len(rest)), replace=False))
    src = {str(organs[j]) for j in f["R"] if abs(v_ref[j]) > 1e-6}
    far = torch.as_tensor(np.flatnonzero(~np.isin(organs, list(src)) & (organs != "")), device=device)
    base_far = y[far, 0] - y[far, 1]
    e0 = float((base_far ** 2).sum())
    with torch.no_grad(), torch.autocast(device_type="cuda", dtype=torch.bfloat16):
        cond_h, extra_h = make_cond([healthy], n, device, v_ref, static)
        hm_ref = []

        def grab(li, hr, hm):
            hm_ref.append(hm[:, 0].clone())
            return hr, hm
        net(tg, cond_h, extra_h, patch=grab)
        cond_d, extra_d = make_cond([f], n, device, v_ref, static)
        effect = {}
        for m in probe:
            row = met_row[f"{m}[bc]"]

            def hold(li, hr, hm, row=row):
                hm = hm.clone()
                hm[row, 0] = hm_ref[li][row]
                return hr, hm
            yp = net(tg, cond_d, extra_d, patch=hold).float()
            d = yp[far, 0] - y[far, 1]
            effect[m] = float(((d - base_far) ** 2).sum() / max(e0, 1e-30))
    np.savez(OUT / "interpret.npz", wave=wave, organs=np.array(org_names), probe=np.array(probe),
             exact=np.array([exact[m] for m in probe]), effect=np.array([effect[m] for m in probe]),
             source_organs=np.array(sorted(src)))
    from scipy.stats import spearmanr
    rho = spearmanr([exact[m] for m in probe], [effect[m] for m in probe]).statistic
    top = sorted(probe, key=lambda m: -effect[m])[:10]
    log(f"carriers: rank correlation between the network's ablation effect and the exact blood-exchange change "
        f"over {len(probe)} blood pools: {rho:.2f}; network's top 10: {top}; exact top 10: {ranked[:10]}")


def unseen() -> None:
    """Genes the network never trained on (solved while it trained): its field against plain guesses, every organ."""
    import torch
    from pku_poc.train.common import torch_graph
    v_ref, rxns, organs = reference()
    train_fields = load_fields()
    new = load_fields(sub="fields_unseen")
    g, _ = wb_graph()
    n = g.n_rxns
    static = static_features(v_ref)
    net, device = make_net(static.shape[1] + 2)
    net.load_state_dict(torch.load(OUT / "fieldnet.pt", map_location=device)["net"])
    net.eval()
    tg = torch_graph(g, device=device)
    Ytr = np.stack([tf(f["delta"]) for f in train_fields], 1)
    generic = Ytr.mean(1)                                   # the mean field of the training defects
    generic_abs = np.abs(Ytr).mean(1)
    res = {}
    preds = {}
    for f in new:
        free = np.ones(n, bool)
        free[f["R"]] = False
        y = tf(f["delta"])
        cond, extra = make_cond([f], n, device, v_ref, static)
        with torch.no_grad(), torch.autocast(device_type="cuda", dtype=torch.bfloat16):
            p = net(tg, cond, extra).float()[:, 0].cpu().numpy()
        dist = hop_distance(g.S, f["R"])
        res[f["name"]] = dict(network=metrics(p, y, f["delta"], free), mean_field=metrics(generic, y, f["delta"], free),
                              mean_abs_field=metrics(generic_abs, y, f["delta"], free),
                              hops=metrics(1.0 / (1.0 + dist), y, f["delta"], free),
                              l2=float(np.linalg.norm(f["delta"])))
        preds[f["name"]] = p.astype(np.float32)
        r = res[f["name"]]
        log(f"{f['name']:16s} unseen gene: network skill {r['network']['skill']:.3f}, AUROC {r['network']['auroc']:.3f}, "
            f"sign {r['network']['sign']:.2f} | mean training field skill {r['mean_field']['skill']:.3f}, AUROC "
            f"{r['mean_abs_field']['auroc']:.3f}, sign {r['mean_field']['sign']:.2f} | hops AUROC {r['hops']['auroc']:.3f}")
    (OUT / "scores_unseen.json").write_text(json.dumps(res, indent=1))
    np.savez_compressed(OUT / "pred_unseen.npz", **preds)


def analyse() -> None:
    from pah_fields_report import report
    report()
