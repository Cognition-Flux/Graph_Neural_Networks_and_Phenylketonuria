"""Fill in hidden fluxes: a small heterogeneous graph network against least squares, on people that training has not seen.

    poc/.venv/bin/python scripts/flux_completion_network.py --version v1 [--seconds 60] [--hidden 0.5 0.9] [--seeds 0 1 2]

People p00 to p13 and the average person train, p17 to p19 test (the split written into the results graph; p14 to p16 are left for
choosing settings, which this comparison does not do). Fluxes are standardised with the training people. The score is the mean squared
error of the hidden fluxes, so 1 is about the error of always answering the training mean.

Methods: the training mean; the least change from the mean that restores S v = 0 (least squares); the network; the network followed by
the same balance step; and the network with shuffled edges, which shows whether it uses the metabolic map.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
import torch.nn.functional as F
from torch import nn
from torch_geometric.nn import GraphConv, HeteroConv

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from analyse_human_gem_sampling import CURRENT, finished, save  # noqa: E402
from pku_wbm import campaign_io as io  # noqa: E402

CLIP = 10.0
TRAIN, TEST = [f"p{k:02d}" for k in range(14)], [f"p{k:02d}" for k in range(17, 20)]
R, M = "reaction", "metabolite"


class Fill(nn.Module):
    """Reactions pass to metabolites and back, six times; the output starts at zero, which is the training mean."""

    def __init__(self, n_reactions: int, n_metabolites: int, hidden: int = 32, layers: int = 6, embed: int = 16):
        super().__init__()
        self.reaction, self.metabolite = nn.Embedding(n_reactions, embed), nn.Embedding(n_metabolites, hidden)
        self.enter = nn.Sequential(nn.Linear(embed + 2, hidden), nn.GELU(), nn.Linear(hidden, hidden))
        conv = lambda: GraphConv((hidden, hidden), hidden, aggr="add")
        self.up = nn.ModuleList(HeteroConv({(R, "consumes", M): conv(), (R, "produces", M): conv()}) for _ in range(layers))
        self.down = nn.ModuleList(HeteroConv({(M, "substrate_of", R): conv(), (M, "product_of", R): conv()}) for _ in range(layers))
        self.norm_m = nn.ModuleList(nn.LayerNorm(hidden) for _ in range(layers))
        self.norm_r = nn.ModuleList(nn.LayerNorm(hidden) for _ in range(layers))
        self.leave = nn.Sequential(nn.Linear(hidden + embed, hidden), nn.GELU(), nn.Linear(hidden, 1))
        nn.init.zeros_(self.leave[-1].weight)
        nn.init.zeros_(self.leave[-1].bias)

    def forward(self, x, seen, edges, weights):  # x, seen: draws x reactions
        e = self.reaction.weight.expand(len(x), -1, -1)
        r, m = self.enter(torch.cat([(x * seen)[..., None], seen[..., None], e], -1)), self.metabolite.weight.expand(len(x), -1, -1)
        for up, down, nm, nr in zip(self.up, self.down, self.norm_m, self.norm_r):
            m = nm(m + F.gelu(up({R: r, M: m}, edges, edge_weight_dict=weights)[M]))
            r = nr(r + F.gelu(down({R: r, M: m}, edges, edge_weight_dict=weights)[R]))
        return self.leave(torch.cat([r, e], -1))[..., 0]


def load(version: str, runs: list[str], n: int, draws: int, seed: int) -> np.ndarray:
    rng, out = np.random.default_rng(seed), []
    for run in runs:
        v = io.read_run(io.run_dir(version, run), dense=n)["v"]
        out.append(v[np.sort(rng.choice(len(v), min(draws, len(v)), replace=False))])
    return np.concatenate(out).astype(np.float64)


def experiment(S, train, test, hidden=.5, seconds=60.0, batch=16, masks=2, seed=0, rate=3e-3, shuffle=False, device="cuda") -> dict:
    torch.manual_seed(seed)
    mean, sd = train.mean(0), train.std(0)
    used = np.flatnonzero(sd > 1e-8)
    z = lambda x: (x[:, used] - mean[used]) / sd[used]
    D, T = torch.as_tensor(z(train), device=device, dtype=torch.float32), torch.as_tensor(z(test), device=device, dtype=torch.float64)
    Z = sp.csr_matrix(S[:, used] @ sp.diags(sd[used]))
    size = np.sqrt(np.asarray(Z.multiply(Z).sum(1)).ravel())
    rows = np.flatnonzero(size > 0)
    Z = sp.coo_matrix(sp.diags(1 / size[rows]) @ Z[rows])
    row = np.random.default_rng(seed).permutation(Z.row) if shuffle else Z.row
    i, j = (torch.as_tensor(q.astype(np.int64), device=device) for q in (row, Z.col))
    w, neg = torch.as_tensor(Z.data.astype(np.float32), device=device), torch.as_tensor(Z.data < 0, device=device)
    edges = {(R, "consumes", M): torch.stack([j[neg], i[neg]]), (R, "produces", M): torch.stack([j[~neg], i[~neg]]),
             (M, "substrate_of", R): torch.stack([i[neg], j[neg]]), (M, "product_of", R): torch.stack([i[~neg], j[~neg]])}
    weights = {k: w[neg] if k[1] in ("consumes", "substrate_of") else w[~neg] for k in edges}
    net = Fill(len(used), len(rows)).to(device)
    opt = torch.optim.AdamW(net.parameters(), rate, weight_decay=1e-4)
    start, step = time.time(), 0
    while (spent := time.time() - start) < seconds:
        for g in opt.param_groups:
            g["lr"] = rate * min(1, (step + 1) / 100) * max(.03, .5 * (1 + np.cos(np.pi * spent / seconds)))
        x = D[torch.randint(len(D), (batch,), device=device)]
        seen = (torch.rand_like(x) > hidden).float()
        with torch.autocast(device, dtype=torch.bfloat16):
            p = net(x, seen, edges, weights)
        loss = (F.smooth_l1_loss(p.float(), x.clamp(-CLIP, CLIP), reduction="none") * (1 - seen)).sum() / (1 - seen).sum()
        opt.zero_grad()
        loss.backward()
        nn.utils.clip_grad_norm_(net.parameters(), 1.0)
        opt.step()
        step += 1
    net.eval()
    dense, score = torch.as_tensor(Z.toarray(), device=device, dtype=torch.float64), {}
    # S v = 0 holds for v, so for the standardised x it reads  Z x = -(scaled S mean), the same right-hand side for every draw
    hide = torch.Generator(device).manual_seed(1000 + seed)  # the same fluxes are hidden with true and with shuffled edges
    for _ in range(masks):
        seen = torch.rand(len(used), device=device, generator=hide) > hidden
        A, rhs = dense[:, ~seen], T @ dense.T - T[:, seen] @ dense[:, seen].T
        e, U = torch.linalg.eigh(A @ A.T)
        k = e > 1e-10 * e[-1]
        U, e = U[:, k], e[k]

        def balance(y):  # the least change of the hidden fluxes, in standard deviations, that restores S v = 0
            x = ((y @ U) / e) @ U.T @ A
            for _ in range(2):
                x = x + (((y - x @ A.T) @ U) / e) @ U.T @ A
            return x

        with torch.no_grad(), torch.autocast(device, dtype=torch.bfloat16):
            guess = torch.cat([net(a.float(), seen.float().expand(len(a), -1), edges, weights) for a in T.split(16)]).double()[:, ~seen]
        truth = T[:, ~seen].clamp(-CLIP, CLIP)
        for name, p in {"training mean": 0 * guess, "least squares": balance(rhs), "network": guess,
                        "network + balance": guess + balance(rhs - guess @ A.T)}.items():
            score.setdefault(name, []).append(float(((p.clamp(-CLIP, CLIP) - truth) ** 2).mean()))
    return dict(steps=step, parameters=sum(p.numel() for p in net.parameters()), fluxes=len(used), **{k: float(np.mean(v)) for k, v in score.items()})


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", default=CURRENT)
    ap.add_argument("--seconds", type=float, default=60)
    ap.add_argument("--hidden", type=float, nargs="+", default=[.5, .9])
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
    ap.add_argument("--draws", type=int, default=1000, help="draws per run")
    ap.add_argument("--train", nargs="+", help="runs to train on, instead of the split by person")
    ap.add_argument("--test", nargs="+")
    a = ap.parse_args()
    runs = lambda who: [f"{p}_{c}_s1" for p in who for c in ("healthy", "pku")]
    train, test = a.train or runs([*TRAIN, "avg"]), a.test or runs(TEST)
    if missing := [r for r in train + test if not finished(a.version, r)]:
        raise SystemExit(f"not finished: {missing}")
    network = io.load_network(a.version, "liver22")
    n = len(network.reactions)
    X, Y = load(a.version, train, n, a.draws, 0), load(a.version, test, n, 200, 1)
    rows = []
    for hidden in a.hidden:
        for seed in a.seeds:
            for shuffle in (False, True):
                rows.append(dict(hidden=hidden, seed=seed, shuffled_edges=shuffle, train_runs=len(train), test_runs=len(test),
                                 **experiment(network.S, X, Y, hidden, a.seconds, seed=seed, shuffle=shuffle)))
                print(rows[-1], flush=True)
    if a.train or a.test:
        print("not saved: the runs were given by hand")
    else:
        save(a.version, "flux_completion", pd.DataFrame(rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
