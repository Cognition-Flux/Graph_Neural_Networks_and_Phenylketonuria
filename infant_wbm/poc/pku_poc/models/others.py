"""Alternative inductive biases with the backbone's features, condition channels, head and bias.

    gine        GINEConv on the homogeneous graph (reactions + metabolites, both edge directions, edge features
                [sign, log1p|coef|, direction, 1]); B conditions as disjoint copies
    gatv2       GATv2Conv with the same edges (attention maps kept for "is attention explanation?")
    hypergraph  HypergraphConv: metabolites are nodes, reactions are hyperedges carrying their own state
    deepsets    no message passing: pooled features of R + output-node features (the no-graph network)
"""

from __future__ import annotations

import torch
import torch.nn as nn
import torch.nn.functional as F

from .stoichnet import N_COND, Cond, _bias, condition_token, mlp, spmm


class _Base(nn.Module):
    def __init__(self, f_r: int, f_m: int, n_out: int, width: int):
        super().__init__()
        self.enc_r = mlp(f_r + N_COND, width)
        self.enc_m = mlp(f_m, width)
        self.head = mlp(width, 1, hidden=width)
        self.bias = nn.Parameter(torch.zeros(n_out, 2))
        self.width = width
        self.tok = mlp(width, width)
        nn.init.zeros_(self.tok[-1].weight)
        nn.init.zeros_(self.tok[-1].bias)

    def init_bias(self, ybar: torch.Tensor) -> None:
        t = torch.clamp(1 - ybar, min=1e-3)
        with torch.no_grad():
            self.bias.copy_(torch.log(torch.expm1(t)))

    def encode(self, graph, cond: Cond):
        n, B = cond.in_r.shape
        hr = self.enc_r(torch.cat([graph["Xr"][:, None, :].expand(n, B, -1), cond.channels()], -1))
        hm = self.enc_m(graph["Xm"])[:, None, :].expand(-1, B, -1)
        return condition_token(self, hr, hm, cond)

    def out(self, hr_out: torch.Tensor, cond: Cond) -> torch.Tensor:
        return 1 - F.softplus(self.head(hr_out).squeeze(-1) + _bias(self.bias, cond.arm))


def _copies(graph, B: int, key: str, build):
    cache = graph.setdefault("_cache", {})
    if (key, B) not in cache:
        cache[(key, B)] = build(B)
    return cache[(key, B)]


class PygNet(_Base):
    def __init__(self, family: str, f_r: int, f_m: int, n_out: int, width: int = 64, layers: int = 8,
                 dropout: float = 0.0, heads: int = 4):
        super().__init__(f_r, f_m, n_out, width)
        from torch_geometric.nn import GATv2Conv, GINEConv
        self.family = family
        d = width
        if family == "gine":
            self.convs = nn.ModuleList(GINEConv(mlp(d, d), edge_dim=4, train_eps=True) for _ in range(layers))
        elif family == "gatv2":
            self.convs = nn.ModuleList(GATv2Conv(d, d // heads, heads=heads, edge_dim=4, add_self_loops=False)
                                       for _ in range(layers))
        else:
            raise ValueError(family)
        self.norms = nn.ModuleList(nn.LayerNorm(d) for _ in range(layers))
        self.drop = nn.Dropout(dropout)
        self.attention: list = []

    def forward(self, graph, cond: Cond, out_idx: torch.Tensor, keep_attention: bool = False):
        hr, hm = self.encode(graph, cond)
        n, B, d = hr.shape
        m = hm.shape[0]
        N = n + m
        ei, ea = _copies(graph, B, "homog", lambda b: _homog_edges(graph, b))
        x = torch.cat([hr, hm], 0).permute(1, 0, 2).reshape(B * N, d)
        self.attention = []
        for conv, norm in zip(self.convs, self.norms):
            if self.family == "gatv2" and keep_attention:
                y, (aei, att) = conv(norm(x), ei, ea, return_attention_weights=True)
                self.attention.append((aei, att.mean(-1)))
            else:
                y = conv(norm(x), ei, ea)
            x = x + self.drop(F.gelu(y))
        hr = x.view(B, N, d)[:, :n].permute(1, 0, 2)
        return self.out(hr[out_idx], cond)


def _homog_edges(graph, B: int):
    """Edges met->rxn and rxn->met for B disjoint copies, with features [sign, log1p|coef|, direction, 1]."""
    S = graph["S_coo"]
    n, m = graph["n_rxn"], graph["n_met"]
    N = n + m
    rows, cols, vals = S["row"], S["col"], S["val"]          # metabolite, reaction, coefficient
    src = torch.cat([rows + n, cols])                        # met -> rxn, rxn -> met (metabolites offset by n)
    dst = torch.cat([cols, rows + n])
    e = torch.stack([torch.sign(vals), torch.log1p(vals.abs()), torch.zeros_like(vals), torch.ones_like(vals)], -1)
    e2 = e.clone()
    e2[:, 2] = 1
    ea = torch.cat([e, e2], 0)
    off = (torch.arange(B, device=src.device) * N)[:, None]
    ei = torch.stack([(src[None] + off).reshape(-1), (dst[None] + off).reshape(-1)]).long()
    return ei, ea.repeat(B, 1)


class HyperNet(_Base):
    family = "hypergraph"

    def __init__(self, f_r: int, f_m: int, n_out: int, width: int = 64, layers: int = 8, dropout: float = 0.0):
        super().__init__(f_r, f_m, n_out, width)
        from torch_geometric.nn import HypergraphConv
        d = width
        self.convs = nn.ModuleList(HypergraphConv(d, d, use_attention=True, heads=1, concat=False) for _ in range(layers))
        self.upd = nn.ModuleList(mlp(2 * d, d) for _ in range(layers))
        # HypergraphConv uses hyperedge states only inside its attention weights; reaction states must also reach
        # metabolites as message content, or perturbations on reactions never propagate
        self.e2n = nn.ModuleList(nn.Linear(2 * d, d) for _ in range(layers))
        self.nm = nn.ModuleList(nn.LayerNorm(d) for _ in range(layers))
        self.nr = nn.ModuleList(nn.LayerNorm(d) for _ in range(layers))
        self.drop = nn.Dropout(dropout)

    def forward(self, graph, cond: Cond, out_idx: torch.Tensor):
        hr, hm = self.encode(graph, cond)
        n, B, d = hr.shape
        m = hm.shape[0]
        hidx = _copies(graph, B, "hyper", lambda b: _hyper_index(graph, b))
        for conv, upd, nm, nr, e2n in zip(self.convs, self.upd, self.nm, self.nr, self.e2n):
            xm = hm.permute(1, 0, 2).reshape(B * m, d)
            he = nr(hr).permute(1, 0, 2).reshape(B * n, d)
            ym = conv(nm(xm), hidx, hyperedge_attr=he, num_edges=B * n).view(B, m, d).permute(1, 0, 2)
            hrn = nr(hr)
            from_r = e2n(torch.cat([spmm(graph["ops"]["met_from_consumers"], hrn), spmm(graph["ops"]["met_from_producers"], hrn)], -1))
            hm = hm + self.drop(F.gelu(ym + from_r))
            pooled = spmm(graph["ops"]["rxn_from_substrates"], hm) + spmm(graph["ops"]["rxn_from_products"], hm)
            hr = hr + self.drop(upd(torch.cat([nr(hr), pooled], -1)))
        return self.out(hr[out_idx], cond)


def _hyper_index(graph, B: int):
    S = graph["S_coo"]
    n, m = graph["n_rxn"], graph["n_met"]
    rows, cols = S["row"], S["col"]
    node = torch.cat([rows + b * m for b in range(B)])
    edge = torch.cat([cols + b * n for b in range(B)])
    return torch.stack([node, edge]).long()            # CPU scatter needs int64 indices


class DeepSets(_Base):
    """No graph: f(pooled R features, condition scalars, output-node features)."""

    family = "deepsets"

    def __init__(self, f_r: int, f_m: int, n_out: int, width: int = 64, layers: int = 2, dropout: float = 0.0):
        super().__init__(f_r, f_m, n_out, width)
        d = width
        self.phi = mlp(f_r + N_COND, d)
        self.rho = mlp(d + 3, d)
        self.psi = mlp(d + f_r + f_m, 1, hidden=d, dropout=dropout)

    def forward(self, graph, cond: Cond, out_idx: torch.Tensor):
        n, B = cond.in_r.shape
        xr = torch.cat([graph["Xr"][:, None, :].expand(n, B, -1), cond.channels()], -1)
        pooled = (self.phi(xr) * cond.in_r[..., None]).sum(0) / cond.in_r.sum(0).clamp(min=1)[:, None]
        r = self.rho(torch.cat([pooled, cond.forced[:, None], cond.level[:, None], cond.orient[:, None]], -1))
        fo = torch.cat([graph["Xr"][out_idx], graph["Xm"][graph["out_met"][out_idx]]], -1)
        K = len(out_idx)
        z = torch.cat([r[None].expand(K, B, -1), fo[:, None].expand(K, B, -1)], -1)
        return 1 - F.softplus(self.psi(z).squeeze(-1) + _bias(self.bias, cond.arm))


def build_model(family: str, f_r: int, f_m: int, n_out: int, **hp) -> nn.Module:
    from .stoichnet import StoichNet
    width, layers, dropout = hp.get("width", 64), hp.get("layers", 12), hp.get("dropout", 0.0)
    if family == "stoichnet":
        return StoichNet(f_r, f_m, n_out, width, layers, dropout, hp.get("global_node", True), hp.get("gene_node", True),
                         attention=False, jk=hp.get("jk", "none"), n_extra=hp.get("n_extra", 0))
    if family == "transformer":
        return StoichNet(f_r, f_m, n_out, width, layers, dropout, hp.get("global_node", True), hp.get("gene_node", True),
                         attention=True, jk=hp.get("jk", "none"))
    if family in ("gine", "gatv2"):
        return PygNet(family, f_r, f_m, n_out, width, layers, dropout)
    if family == "hypergraph":
        return HyperNet(f_r, f_m, n_out, width, layers, dropout)
    if family == "deepsets":
        return DeepSets(f_r, f_m, n_out, width, dropout=dropout)
    raise ValueError(family)
