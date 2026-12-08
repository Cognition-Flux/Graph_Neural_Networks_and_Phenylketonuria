"""Showcase run (quick and dirty): data and images whose only job is to show the scale and intricacy of the human
metabolic network and of the graph network that reads it. Everything drawn is real data from the models and runs.

    uv run --no-sync python showcase.py compute   # GPU: activations of the trained network on the whole-body graph
    uv run --no-sync python showcase.py umap      # CPU: 2-D map of the 146,098 learned node representations
    uv run --no-sync python showcase.py render [names...]   # the images

Cache: $PKU_WBM_DATA/poc/showcase_2026-12-07/. Images: infant_wbm/poc/figures/showcase/ (git-ignored).
"""

from __future__ import annotations

import json
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np  # noqa: E402

import quick_wbm as Q  # noqa: E402

CACHE = Q.DATA / "poc" / "showcase_2026-12-07"
FIG = Path(__file__).resolve().parent / "figures" / "showcase"
RUN = Q.RUN


def log(msg: str) -> None:
    print(time.strftime("%H:%M:%S"), msg, flush=True)


# ---------------------------------------------------------------- compute

def compute() -> None:
    import torch
    import torch.nn as nn
    from pku_poc import programme as PG
    from pku_poc.train.common import conditions, torch_graph
    from pku_wbm.screen.stages import load_cfg
    CACHE.mkdir(parents=True, exist_ok=True)
    panel = json.loads((Q.OUT / "panel.json").read_text())
    markers = panel["markers"] + panel["extra_markers"]
    done = Q.read_labels()
    w = [float(done.get(("W", x), {}).get("value") or 1.0) for x in markers]
    g = Q.wb_graph(markers, w)
    n_r0 = g.n_rxns - len(markers)                      # the model's own reactions (the wheel layout covers these)
    ctx = PG.Ctx(run=RUN, cfg=load_cfg(RUN / "config.yaml"), steps=0, log_path=CACHE / "gpu.log")
    tg = torch_graph(g, device=PG.DEVICE)
    out_idx = torch.as_tensor(g.markers, device=PG.DEVICE)
    m = PG.load_trained(ctx, RUN / "gpu" / "regimes" / "premid_s0")
    m.bias = nn.Parameter(m.bias.detach().mean(0, keepdim=True).expand(len(markers), 2).clone())
    m.eval()
    none = dict(rxns=[], arm=0, level=0.0, s=1.0)

    @torch.no_grad()
    def run(specs):
        cond = conditions(specs, tg["n_rxn"], PG.DEVICE)
        with torch.autocast(device_type="cuda", dtype=torch.bfloat16):
            _, hidden, hm = m(tg, cond, out_idx, return_hidden=True)
        return [h.float() for h in hidden], hm.float()

    def resid_norm(a, b):
        """Per node: norm of (a − b) after removing the shift every node shares (the broadcast condition token)."""
        d = a - b
        d = d - d.median(0, keepdim=True).values
        return d.norm(dim=-1)

    genes = {x["name"]: x for x in panel["genes"]}
    # 1. the PAH defect through the 12 layers
    pah = genes["PAH"]
    z = float(done[("Z", "5053")]["value"])
    hidden, hm = run([none, dict(rxns=pah["wb_rxns"], arm=0, level=float(np.log1p(0.75 * z) / 12), s=1.0),
                      dict(rxns=pah["wb_rxns"], arm=1, level=0.0, s=1.0)])
    wave = torch.stack([resid_norm(h[:, 2], h[:, 0]) for h in hidden]).cpu().numpy()[:, :n_r0]
    wave_raw = torch.stack([(h[:, 2] - h[:, 0]).norm(dim=-1) for h in hidden]).cpu().numpy()[:, :n_r0]
    np.savez(CACHE / "wave_pah.npz", wave=wave.astype(np.float32), raw=wave_raw.astype(np.float32),
             met=resid_norm(hm[:, 2], hm[:, 0]).cpu().numpy().astype(np.float32), rxns=np.array(pah["wb_rxns"]))
    log(f"PAH wave: {wave.shape}; per-layer 99.9th percentile {np.quantile(wave, 0.999, axis=1).round(3).tolist()}")
    # 2. what the network holds for the unperturbed body: every layer, every reaction; final metabolite states
    acts = torch.stack([h[:, 0] for h in hidden]).cpu().numpy()[:, :n_r0]            # (13, n_rxn, 64)
    np.save(CACHE / "acts_unperturbed.npy", acts.astype(np.float16))
    np.savez(CACHE / "embed.npz", hr=acts[-1].astype(np.float32), hm=hm[:, 0].cpu().numpy().astype(np.float32))
    del hidden, hm
    # 3. the reach of every like-for-like defect at the last layer
    shared = panel["shared"]
    reach = np.zeros((len(shared), n_r0), np.float16)
    t = time.time()
    for k in range(0, len(shared), 3):
        part = shared[k:k + 3]
        hidden, _ = run([none] + [dict(rxns=x["wb_rxns"], arm=1, level=0.0, s=1.0) for x in part])
        for q in range(len(part)):
            reach[k + q] = resid_norm(hidden[-1][:, q + 1], hidden[-1][:, 0]).cpu().numpy()[:n_r0].astype(np.float16)
        del hidden
    np.save(CACHE / "reach.npy", reach)
    (CACHE / "reach_genes.json").write_text(json.dumps([dict(entrez=x["entrez"], atlas_idx=x["atlas_idx"], base=x["base"],
                                                              n_rxn=len(x["wb_rxns"])) for x in shared]))
    log(f"reach of {len(shared)} defects in {time.time() - t:.0f}s")
    (CACHE / "meta.json").write_text(json.dumps(dict(n_rxn=int(n_r0), n_met=int(g.n_mets), incidences=int(g.S.nnz),
                                                     params=int(sum(p.numel() for p in m.parameters())), layers=12, width=64)))


def umap_embed() -> None:
    import umap
    e = np.load(CACHE / "embed.npz")
    x = np.r_[e["hr"], e["hm"]]
    x = (x - x.mean(0)) / (x.std(0) + 1e-6)
    t = time.time()
    xy = umap.UMAP(n_neighbors=25, min_dist=0.02, metric="cosine", random_state=0, low_memory=True, n_epochs=200,
                   verbose=False).fit_transform(x)
    np.save(CACHE / "umap.npy", xy.astype(np.float32))
    log(f"UMAP of {len(x):,} nodes in {time.time() - t:.0f}s")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "compute":
        compute()
    elif cmd == "umap":
        umap_embed()
    else:
        import showcase_render as R
        R.main(sys.argv[2:])
