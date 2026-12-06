"""Model-family tests on a small random LP graph (CPU and, if present, GPU)."""

import numpy as np
import pytest
import scipy.sparse as sp
import torch

from pku_poc.graph import GraphData, incidence
from pku_poc.models.others import build_model
from pku_poc.train.common import conditions, defect_specs, to_sparse

FAMILIES = ["stoichnet", "transformer", "gine", "gatv2", "hypergraph", "deepsets"]
DEV = "cuda" if torch.cuda.is_available() else "cpu"


def toy_graph(seed=0, m=14, n=22):
    rng = np.random.default_rng(seed)
    rows, cols, vals = [], [], []
    for j in range(n):
        k = rng.integers(1, 4)
        for i in rng.choice(m, size=k, replace=False):
            rows.append(i); cols.append(j); vals.append(float(rng.choice([-2, -1, 1, 2])))
    S = sp.csc_matrix((vals, (rows, cols)), shape=(m, n))
    g = GraphData(kind="toy", S=S, rxns=[f"r{j}" for j in range(n)], mets=[f"m{i}" for i in range(m)],
                  Xr=rng.normal(size=(n, 23)).astype(np.float32), Xm=rng.normal(size=(m, 23)).astype(np.float32),
                  xr_names=[], xm_names=[], biomass=n - 1, markers=np.array([0, 1, 2]), marker_W=np.ones(3),
                  rxn_subsystem=[""] * n, met_comp=["c"] * m)
    return g


def tgraph(g, fmt="csr", perm_r=None, perm_m=None):
    S = g.S
    Xr, Xm = g.Xr, g.Xm
    if perm_r is not None:
        S = S[:, perm_r][perm_m, :]
        Xr, Xm = Xr[perm_r], Xm[perm_m]
    mats = incidence(sp.csc_matrix(S))
    C = sp.coo_matrix(S)
    first = np.zeros(S.shape[1], np.int64)
    first[C.col[::-1]] = C.row[::-1]
    return {"Xr": torch.as_tensor(Xr, device=DEV), "Xm": torch.as_tensor(Xm, device=DEV),
            "ops": {k: to_sparse(A, DEV, fmt) for k, A in mats.items()},
            "S_coo": {"row": torch.as_tensor(C.row, device=DEV), "col": torch.as_tensor(C.col, device=DEV),
                      "val": torch.as_tensor(C.data, dtype=torch.float32, device=DEV)},
            "n_rxn": S.shape[1], "n_met": S.shape[0], "out_met": torch.as_tensor(first, device=DEV)}


DEFECTS = [{"rxns": [3, 4], "z": 2.0, "s": 1.0}, {"rxns": [7], "z": 1.0, "s": -1.0}, {"rxns": [10, 11, 12], "z": 5.0, "s": 1.0}]


@pytest.mark.parametrize("family", FAMILIES)
def test_shapes_bound_and_bias(family):
    g = toy_graph()
    gt = tgraph(g)
    torch.manual_seed(0)
    model = build_model(family, 23, 23, 3, width=16, layers=2).to(DEV)
    ybar = torch.tensor([[0.3, 0.9], [0.5, 0.95], [0.8, 1.0]], device=DEV)
    model.init_bias(ybar)
    for p in getattr(model, "psi", model.head)[-1].parameters():   # zero the output layer: prediction = bias
        torch.nn.init.zeros_(p)
    cond = conditions(defect_specs(DEFECTS, [0, 1, 2]), g.n_rxns, DEV)
    y = model(gt, cond, torch.tensor([0, 1, 2], device=DEV))
    assert y.shape == (3, 6) and torch.all(y <= 1)
    expected = ybar[:, cond.arm.cpu()].clamp(max=1 - 1e-3)
    assert torch.allclose(y, expected.to(DEV), atol=2e-3)


def test_gate_closure_equals_the_defect_arm_encoding():
    g = toy_graph()
    gt = tgraph(g)
    model = build_model("stoichnet", 23, 23, 3, width=16, layers=2).to(DEV).eval()
    spec = defect_specs(DEFECTS, [0])[1]                  # defect arm of defect 0
    c1 = conditions([spec], g.n_rxns, DEV)
    assert torch.all(c1.gate[[3, 4], 0] == 0) and torch.all(c1.in_r[[3, 4], 0] == 1)
    c2 = conditions([{**spec, "extra_closed": [9]}], g.n_rxns, DEV)
    assert c2.gate[9, 0] == 0 and c1.gate[9, 0] == 1


@pytest.mark.parametrize("family", ["stoichnet", "transformer", "gine", "hypergraph", "deepsets"])
def test_equivariance_under_relabelling(family):
    g = toy_graph()
    rng = np.random.default_rng(1)
    pr, pm = rng.permutation(g.n_rxns), rng.permutation(g.n_mets)
    inv_r = np.argsort(pr)
    torch.manual_seed(0)
    model = build_model(family, 23, 23, 3, width=16, layers=2).to(DEV).eval()
    a = model(tgraph(g), conditions(defect_specs(DEFECTS, [0, 2]), g.n_rxns, DEV), torch.tensor([0, 1, 2], device=DEV))
    D2 = [{**d, "rxns": [int(inv_r[r]) for r in d["rxns"]]} for d in DEFECTS]
    out2 = torch.tensor([int(inv_r[j]) for j in (0, 1, 2)], device=DEV)
    b = model(tgraph(g, perm_r=pr, perm_m=pm), conditions(defect_specs(D2, [0, 2]), g.n_rxns, DEV), out2)
    assert torch.allclose(a, b, atol=1e-4)


def test_csr_and_coo_agree_in_value_and_gradient():
    g = toy_graph()
    torch.manual_seed(0)
    model = build_model("stoichnet", 23, 23, 3, width=16, layers=3).to(DEV)
    cond = conditions(defect_specs(DEFECTS, [0, 1]), g.n_rxns, DEV)
    out = torch.tensor([0, 1, 2], device=DEV)
    ys, grads = [], []
    for fmt in ("csr", "coo"):
        model.zero_grad()
        y = model(tgraph(g, fmt), cond, out)
        y.sum().backward()
        ys.append(y.detach())
        grads.append(torch.cat([p.grad.flatten() for p in model.parameters() if p.grad is not None]))
    assert torch.allclose(ys[0], ys[1], atol=1e-5) and torch.allclose(grads[0], grads[1], atol=1e-4)


@pytest.mark.parametrize("family", FAMILIES)
def test_every_family_fits_a_three_defect_toy(family):
    g = toy_graph()
    gt = tgraph(g)
    torch.manual_seed(0)
    model = build_model(family, 23, 23, 3, width=32, layers=2).to(DEV)
    target = torch.tensor([[0.2, 0.9, 0.5, 1.0, 0.1, 0.4], [0.7, 0.3, 0.6, 0.6, 0.9, 0.2], [0.4, 0.4, 0.8, 0.1, 0.3, 0.7]], device=DEV)
    cond = conditions(defect_specs(DEFECTS, [0, 1, 2]), g.n_rxns, DEV)
    out = torch.tensor([0, 1, 2], device=DEV)
    opt = torch.optim.Adam(model.parameters(), lr=3e-3)
    for _ in range(6000):                                 # capacity, not speed: stop once the toy is fitted
        loss = ((model(gt, cond, out) - target) ** 2).mean()
        if loss.item() < 1e-4:
            break
        opt.zero_grad(); loss.backward(); opt.step()
    assert loss.item() < 1e-4, f"{family}: {loss.item()}"
