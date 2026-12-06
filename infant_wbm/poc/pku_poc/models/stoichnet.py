"""StoichNet: message passing on the signed bipartite LP graph, batched over perturbation conditions.

Tensors are laid out (nodes, batch, width) so one sparse product serves every condition of a batch. Each layer:

    reactions   <- substrates and products (two channels, coefficient-weighted operators)
    metabolites <- consumers and producers (two channels)
    global node <- mean of reactions and metabolites            (per condition, optional)
    gene node   <- mean over the perturbed reaction set R        (per condition, optional)
    linear global attention over all nodes (SGFormer-style)      (optional: the "transformer" family)

Condition channels on reactions: gate t (1 open, 0 closed), in-R, arm (forced / closed), forced level, orientation.
The head reads output reactions (markers, growth) and returns y = 1 - softplus(u) <= 1, the LP invariant that every
perturbed maximum is at most the wild type's.
"""

from __future__ import annotations

from dataclasses import dataclass

import torch
import torch.nn as nn
import torch.nn.functional as F

N_COND = 6


@dataclass
class Cond:
    """Per-batch condition tensors (n_rxn x B unless noted)."""

    gate: torch.Tensor        # 1 open, 0 closed (differentiable for attributions)
    in_r: torch.Tensor        # 1 on the perturbed reaction set R
    forced: torch.Tensor      # (B,) 1 when the arm forces R, 0 when it closes R
    level: torch.Tensor       # (B,) log1p(rhs) / 12 for forced arms
    orient: torch.Tensor      # (B,) orientation s of R
    arm: torch.Tensor         # (B,) long: 0 forced arm, 1 closed arm
    extra: torch.Tensor | None = None   # (n_rxn, B, k) optional per-condition reaction features (distance labeling)

    def channels(self) -> torch.Tensor:
        n, B = self.in_r.shape
        f = self.forced[None, :].expand(n, B)
        ch = torch.stack([self.gate, self.in_r, self.in_r * f, self.in_r * (1 - f),
                          self.in_r * self.level[None, :], self.in_r * self.orient[None, :]], dim=-1)
        return ch if self.extra is None else torch.cat([ch, self.extra], -1)


def spmm(A: torch.Tensor, X: torch.Tensor) -> torch.Tensor:
    """(p x q) sparse @ (q, B, k) -> (p, B, k), in float32 (sparse kernels do not take bf16)."""
    q, B, k = X.shape
    with torch.autocast(device_type=X.device.type, enabled=False):
        Y = torch.sparse.mm(A, X.reshape(q, B * k).float())
    return Y.reshape(A.shape[0], B, k)


def mlp(i: int, o: int, hidden: int | None = None, dropout: float = 0.0) -> nn.Sequential:
    h = hidden or o
    return nn.Sequential(nn.Linear(i, h), nn.GELU(), nn.Dropout(dropout), nn.Linear(h, o))


class LinearAttention(nn.Module):
    """Softmax-free global attention, linear in the number of nodes; one attention per condition."""

    def __init__(self, d: int, heads: int = 4):
        super().__init__()
        self.h = heads
        self.qkv = nn.Linear(d, 3 * d)
        self.o = nn.Linear(d, d)
        self.norm = nn.LayerNorm(d)

    def forward(self, x: torch.Tensor) -> torch.Tensor:          # x: (N, B, d)
        N, B, d = x.shape
        q, k, v = self.qkv(self.norm(x)).chunk(3, -1)
        q = F.elu(q.view(N, B, self.h, -1)) + 1
        k = F.elu(k.view(N, B, self.h, -1)) + 1
        v = v.view(N, B, self.h, -1)
        kv = torch.einsum("nbhd,nbhe->bhde", k, v) / N
        z = 1.0 / (torch.einsum("nbhd,bhd->nbh", q, k.mean(0)) + 1e-6)
        out = torch.einsum("nbhd,bhde,nbh->nbhe", q, kv, z).reshape(N, B, d)
        return x + self.o(out)


class StoichLayer(nn.Module):
    def __init__(self, d: int, dropout: float, global_node: bool, gene_node: bool, attention: bool):
        super().__init__()
        self.nr, self.nm = nn.LayerNorm(d), nn.LayerNorm(d)
        self.fm, self.fr = nn.Linear(d, 2 * d), nn.Linear(d, 2 * d)
        extra = (d if global_node else 0)
        self.ur = mlp(3 * d + extra + (d if gene_node else 0), d, dropout=dropout)
        self.um = mlp(3 * d + extra, d, dropout=dropout)
        self.gn, self.qn = global_node, gene_node
        if global_node:
            self.ug = mlp(3 * d, d)
        if gene_node:
            self.uq = mlp(2 * d, d)
        if global_node and gene_node:
            self.q2g = nn.Linear(d, d)
            nn.init.zeros_(self.q2g.weight)
            nn.init.zeros_(self.q2g.bias)
        self.att = LinearAttention(d) if attention else None
        self.drop = nn.Dropout(dropout)

    def forward(self, hr, hm, g, q, ops, in_r, r_count):
        n, B, d = hr.shape
        a_sub, a_prod = self.fm(self.nm(hm)).chunk(2, -1)
        parts = [self.nr(hr), spmm(ops["rxn_from_substrates"], a_sub), spmm(ops["rxn_from_products"], a_prod)]
        if self.gn:
            parts.append(g[None].expand(n, B, d))
        if self.qn:
            parts.append(q[None] * in_r[..., None])
        hr = hr + self.drop(self.ur(torch.cat(parts, -1)))
        b_cons, b_prod = self.fr(self.nr(hr)).chunk(2, -1)
        parts = [self.nm(hm), spmm(ops["met_from_consumers"], b_cons), spmm(ops["met_from_producers"], b_prod)]
        if self.gn:
            parts.append(g[None].expand(hm.shape[0], B, d))
        hm = hm + self.drop(self.um(torch.cat(parts, -1)))
        if self.gn:
            g = g + self.ug(torch.cat([g, hr.mean(0), hm.mean(0)], -1)) + (self.q2g(q) if self.qn else 0)
        if self.qn:
            pooled = (hr * in_r[..., None]).sum(0) / r_count[:, None]
            q = q + self.uq(torch.cat([q, pooled], -1))
        if self.att is not None:
            x = self.att(torch.cat([hr, hm], 0))
            hr, hm = x[:n], x[n:]
        return hr, hm, g, q


class StoichNet(nn.Module):
    family = "stoichnet"

    def __init__(self, f_r: int, f_m: int, n_out: int, width: int = 64, layers: int = 12, dropout: float = 0.0,
                 global_node: bool = True, gene_node: bool = True, attention: bool = False, jk: str = "none",
                 n_extra: int = 0):
        super().__init__()
        d = width
        self.enc_r = mlp(f_r + N_COND + n_extra, d)
        self.enc_m = mlp(f_m, d)
        self.layers = nn.ModuleList(StoichLayer(d, dropout, global_node, gene_node, attention) for _ in range(layers))
        self.g0 = nn.Parameter(torch.zeros(d))
        self.q0 = nn.Parameter(torch.zeros(d))
        self.tok = mlp(d, d)
        nn.init.zeros_(self.tok[-1].weight)
        nn.init.zeros_(self.tok[-1].bias)
        self.jk = jk
        head_in = d * (layers + 1) if jk == "cat" else d
        self.head = mlp(head_in, 1, hidden=d)
        self.bias = nn.Parameter(torch.zeros(n_out, 2))      # per (output, arm); set by init_bias
        self.width = d

    def init_bias(self, ybar: torch.Tensor) -> None:
        """ybar: (n_out, 2) training means; makes the untrained prediction equal to them."""
        t = torch.clamp(1 - ybar, min=1e-3)
        with torch.no_grad():
            self.bias.copy_(torch.log(torch.expm1(t)))

    def encode(self, graph, cond: Cond):
        n, B = cond.in_r.shape
        xr = torch.cat([graph["Xr"][:, None, :].expand(n, B, -1), cond.channels()], -1)
        hr = self.enc_r(xr)
        hm = self.enc_m(graph["Xm"])[:, None, :].expand(-1, B, -1)
        return condition_token(self, hr, hm, cond)

    def forward(self, graph, cond: Cond, out_idx: torch.Tensor, return_hidden: bool = False, patch=None):
        hr, hm = self.encode(graph, cond)
        B = cond.in_r.shape[1]
        g = self.g0[None].expand(B, -1)
        r_count = cond.in_r.sum(0).clamp(min=1)
        q = self.q0[None] + (hr * cond.in_r[..., None]).sum(0) / r_count[:, None]
        hidden = [hr]
        for li, layer in enumerate(self.layers):
            hr, hm, g, q = layer(hr, hm, g, q, graph["ops"], cond.in_r, r_count)
            if patch is not None:
                hr, hm = patch(li, hr, hm)
            hidden.append(hr)
        z = self._readout(hidden, out_idx)
        u = self.head(z).squeeze(-1) + _bias(self.bias, cond.arm)      # (K, B)
        y = 1 - F.softplus(u)
        if return_hidden:
            return y, hidden, hm
        return y

    def _readout(self, hidden, out_idx):
        if self.jk == "cat":
            return torch.cat([h[out_idx] for h in hidden], -1)
        if self.jk == "max":
            return torch.stack([h[out_idx] for h in hidden], 0).max(0).values
        return hidden[-1][out_idx]


def condition_token(model, hr: torch.Tensor, hm: torch.Tensor, cond: Cond):
    """Add the pooled encoding of the perturbed reaction set to every node, so that markers far from R hear about the
    perturbation from the first layer (zero for an unperturbed condition; zero-initialised output layer)."""
    has_r = (cond.in_r.sum(0) > 0).float()
    pooled = (hr * cond.in_r[..., None]).sum(0) / cond.in_r.sum(0).clamp(min=1)[:, None]
    tok = model.tok(pooled) * has_r[:, None]
    return hr + tok[None], hm + tok[None]


def _bias(bias: torch.Tensor, arm: torch.Tensor) -> torch.Tensor:
    """(n_out, 2) bias and (B,) arm ids -> (n_out, B)."""
    return bias[:, arm]
