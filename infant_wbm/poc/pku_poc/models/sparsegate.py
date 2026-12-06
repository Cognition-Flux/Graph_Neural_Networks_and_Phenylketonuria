"""Self-explaining StoichNet: instance-wise hard-concrete gates on reactions (GSAT-style, L0-penalised).

A small network reads each reaction's encoded state (including the condition channels) and emits a gate logit;
a hard-concrete sample z_r in [0, 1] multiplies every message the reaction sends to metabolites, in every layer.
With the L0 penalty most gates close, so the open set is the model's own explanation of which reactions carry the
information for this condition. Its gates are scored against the LP's closure effects like any post-hoc method.
"""

from __future__ import annotations

import math

import torch
import torch.nn as nn
import torch.nn.functional as F

from .stoichnet import Cond, StoichNet, _bias, mlp, spmm

BETA, GAMMA, ZETA = 2 / 3, -0.1, 1.1


class SparseGateNet(StoichNet):
    family = "sparsegate"

    def __init__(self, *a, **kw):
        super().__init__(*a, **kw)
        self.gate_net = mlp(self.width, 1)
        self.last_open: torch.Tensor | None = None
        self.last_gates: torch.Tensor | None = None

    def gates(self, hr: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        logit = self.gate_net(hr).squeeze(-1)                          # (n, B)
        if self.training:
            u = torch.rand_like(logit).clamp(1e-6, 1 - 1e-6)
            s = torch.sigmoid((torch.log(u) - torch.log(1 - u) + logit) / BETA)
        else:
            s = torch.sigmoid(logit)
        z = (s * (ZETA - GAMMA) + GAMMA).clamp(0, 1)
        p_open = torch.sigmoid(logit - BETA * math.log(-GAMMA / ZETA))
        return z, p_open

    def forward(self, graph, cond: Cond, out_idx: torch.Tensor, return_hidden: bool = False, patch=None):
        hr, hm = self.encode(graph, cond)
        z, p_open = self.gates(hr)
        self.last_open, self.last_gates = p_open, z
        B = cond.in_r.shape[1]
        g = self.g0[None].expand(B, -1)
        r_count = cond.in_r.sum(0).clamp(min=1)
        q = self.q0[None] + (hr * cond.in_r[..., None]).sum(0) / r_count[:, None]
        ops = graph["ops"]
        for L in self.layers:
            n, _, d = hr.shape
            a_sub, a_prod = L.fm(L.nm(hm)).chunk(2, -1)
            parts = [L.nr(hr), spmm(ops["rxn_from_substrates"], a_sub), spmm(ops["rxn_from_products"], a_prod)]
            if L.gn:
                parts.append(g[None].expand(n, B, d))
            if L.qn:
                parts.append(q[None] * cond.in_r[..., None])
            hr = hr + L.drop(L.ur(torch.cat(parts, -1)))
            b_cons, b_prod = L.fr(L.nr(hr)).chunk(2, -1)
            b_cons, b_prod = b_cons * z[..., None], b_prod * z[..., None]
            parts = [L.nm(hm), spmm(ops["met_from_consumers"], b_cons), spmm(ops["met_from_producers"], b_prod)]
            if L.gn:
                parts.append(g[None].expand(hm.shape[0], B, d))
            hm = hm + L.drop(L.um(torch.cat(parts, -1)))
            if L.gn:
                g = g + L.ug(torch.cat([g, hr.mean(0), hm.mean(0)], -1)) + (L.q2g(q) if L.qn else 0)
            if L.qn:
                q = q + L.uq(torch.cat([q, (hr * cond.in_r[..., None]).sum(0) / r_count[:, None]], -1))
        u = self.head(hr[out_idx]).squeeze(-1) + _bias(self.bias, cond.arm)
        return 1 - F.softplus(u)
