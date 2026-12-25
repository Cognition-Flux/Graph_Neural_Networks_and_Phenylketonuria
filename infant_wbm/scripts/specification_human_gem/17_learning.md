## 17. Using the graph for learning

### 17.1 The view for PyTorch Geometric

`pyg/hetero_data.pt` holds a `HeteroData` as a plain dictionary, so it opens without any code of this project:

```python
import torch
from torch_geometric.data import HeteroData

data = HeteroData.from_dict(torch.load("pyg/hetero_data.pt", weights_only=True))
data["reaction"].flux_mean          # 12,685 × 59, the attribute of the same name in graph.safetensors
```

It has every tensor of `graph.safetensors`, with these changes: unknown values become 0 beside their mask, float64 and float16 become float32, and the packed fingerprint becomes 2,048 columns of 0 and 1. Every attribute keeps its own name. No node type has a matrix `x`: which attributes enter a model is a choice (17.2), and `features()` makes the matrix from that choice. For node type τ with n_τ nodes and relation ρ from type a to type b with E_ρ edges,

```math
\texttt{data[a, }\rho\texttt{, b].edge\_index}\in\{0,1,\dots\}^{2\times E_\rho},\qquad
\texttt{features(data, }\tau\texttt{, names)}=X_\tau\in\mathbb{R}^{n_\tau\times f_\tau}
\qquad\text{(E:hetero)}
```

`load_bundle.py`, a copy of the module `pku_wbm.graph.pyg` inside the bundle, adds what a model needs: the draws of a run on the reactions, batches of draws, features ready for a network, and graphs of single molecules and proteins.

```python
from load_bundle import ResultsGraph, run_view, features, DrawDataset

g = ResultsGraph("humangem-liver-pku-graph-v2")
data = g.hetero(reverse=True)       # also edges in the opposite direction
one = run_view(data, g.run("avg_pku_s1"), [0, 1])   # draws 0 and 1 on the reactions, and the limits
x = features(one, "reaction", g.inputs("reaction", "avg_pku_s1"))
```

### 17.2 Which columns a model may see

Every attribute has a role in `schema.json`, because a column computed from the fluxes must not be an input to a model that predicts fluxes.

{{ roles() }}

`condition` holds the limits of a run, l^r and u^r. They tell PKU from healthy by themselves, since the two differ in the limits of six reactions. A test of whether fluxes tell the two apart must leave them out.

### 17.3 Features

For a column x with known values K,

```math
\tilde x_i=\begin{cases}\mathrm{clip}\Bigl(\dfrac{g(x_i)-\mathrm{mean}_K\,g(x)}{\max(\mathrm{sd}_K\,g(x),\,10^{-6})},\,-10,\,10\Bigr)&i\in K\\ 0&i\notin K\end{cases}
\qquad\text{(E:zscore)}
```

with g(x) = sign(x)·ln(1 + |x|) for counts and masses that span many powers of ten, and g(x) = x for the others. The logarithm goes to the attributes whose name contains `elements`, `n_carbon`, `n_heavy`, `mw`, `mass`, `degree`, `n_reactions`, `length`, `ntpm`, `n_pdb` or `n_genes`. The deviation sd divides by the number of known values. Codes of categories enter as plain numbers, so turn them into separate columns first if the model needs that. The mask is one more column. Limits use one fixed scale, because a z-score would lose differences of 10⁻⁴ beside the general limit of 1,000:

```math
b(x)=\tfrac14\,\mathrm{sign}(x)\,\ln\bigl(1+|x|/10^{-6}\bigr)
\qquad\text{(E:boundscale)}
```

### 17.4 A message along the edges

One layer of a network on this graph makes a new vector for each node from those of its neighbours:

```math
h_v^{(\ell+1)}=\mathrm{LayerNorm}\Bigl(h_v^{(\ell)}+\mathrm{GELU}\Bigl[\sum_{e}\Bigl(W_1^{e}h_v^{(\ell)}+W_2^{e}\,\mathrm{agg}_{u\in N_e(v)}\,w_{uv}\,h_u^{(\ell)}\Bigr)\Bigr]\Bigr)
\qquad\text{(E:message)}
```

e runs over the relations that end in the type of v, and w_uv is the weight of the edge: sign(S)·ln(1 + |S|) where the relation has a coefficient, which keeps the direction and tames the large ones, and 1 elsewhere. In `HeteroNet`, agg is the mean and h has 32 numbers.

Information from a protein needs three steps to reach a reaction: protein → gene → enzyme → reaction, with the opposite edges for the first one. A network with fewer layers does not see the proteins.

The edge itself can carry the flux. With a run on the reactions, `edge_flux` = S_ij v_j is how much of metabolite i reaction j makes (positive) or takes (negative). Its sum over the edges of a metabolite is the balance (E:steady).

### 17.5 Molecules, proteins and hypergraphs

- `compound_graph(structures, k)`: atoms as nodes with element and position, bonds as edges in both directions.
- `protein_graph(structures, k)`: residues as nodes at their Cα; an edge joins two residues when ‖Cα_i − Cα_j‖ < 10 Å, and `edge_kind` = 1 marks neighbours along the chain.
- `radius_edges(pos, batch, 6.0)`: edges between atoms closer than 6 Å, for networks that use distances.
- `hyperedges(num)`: each reaction as one hyperedge that joins all its metabolites, with the coefficient on each membership.

A position has no meaning by itself, only distances and angles do. A network that uses coordinates must give the same answer for a molecule that has been moved or turned.

### 17.6 The network that fills in hidden fluxes

`scripts/flux_completion_network.py` tests whether the map helps to guess fluxes that are hidden. It is a baseline, not a final model.

**Data.** z_j = (v_j − mean_j)/sd_j with the mean and deviation of the training draws, over the {{ kb(int(saved('flux_completion')['fluxes'].iloc[0])) }} fluxes with sd > 10⁻⁸. Training: persons p00 to p13 and the average person, healthy and classic PKU, 30 runs of 1,000 draws. Test: p17 to p19, 6 runs of 200 draws. Each flux is hidden with probability η, 50 or 90 %: o_j ∈ {0, 1}, 1 = seen. In training every draw gets a mask of its own; in the test all draws share one mask.

**Network.** r_j and m_i are the vectors of reaction j and metabolite i, with 32 numbers each. m_i⁽⁰⁾ is learned, one vector per metabolite, and so is e_j, a vector of 16 numbers for each reaction.

```math
\begin{aligned}
r_j^{(0)}&=\mathrm{MLP}\bigl(o_jz_j,\ o_j,\ e_j\bigr)\\
m^{(\ell+1)}&=\mathrm{LN}\bigl(m^{(\ell)}+\mathrm{GELU}(\mathrm{conv}(r^{(\ell)}\to m))\bigr)\\
r^{(\ell+1)}&=\mathrm{LN}\bigl(r^{(\ell)}+\mathrm{GELU}(\mathrm{conv}(m^{(\ell+1)}\to r))\bigr)\\
\hat z_j&=\mathrm{MLP}\bigl(r_j^{(6)},\,e_j\bigr)
\end{aligned}
\qquad\text{(E:network)}
```

There are six rounds, ℓ = 0 … 5. MLP is linear, GELU, linear, with 32 numbers in the middle. conv adds up two graph convolutions, one over the substrates and one over the products, each with matrices of its own:

```math
\mathrm{conv}(r\to m)_i=\sum_{\pm}\Bigl(W^{\pm}_1m_i+W^{\pm}_2\sum_{j:\ \pm A_{ij}>0}A_{ij}\,r_j\Bigr),\qquad
A_{ij}=\frac{S_{ij}\,\mathrm{sd}_j}{\lambda_i},\qquad \lambda_i=\Bigl(\sum_j(S_{ij}\,\mathrm{sd}_j)^2\Bigr)^{1/2}
\qquad\text{(E:conv)}
```

The weight A_ij keeps its sign, and conv(m → r) is the same with the roles exchanged. LN is a layer norm. The last layer of the network starts at zero, which is the answer "the mean". The network has {{ kb(int(saved('flux_completion')['parameters'].iloc[0])) }} parameters.

**Training.** Batches of 16 draws; the smooth L1 loss over the hidden fluxes, with targets cut at ±10; AdamW with weight decay 10⁻⁴; gradients cut at length 1; 60 seconds on one graphics card. With t the seconds since the start, step number k (from 1) has the rate 0.003 · min(1, k/100) · max(0.03, ½(1 + cos(πt/60))). Because the limit is time, the number of steps depends on the machine.

**The balance step.** Any guess z̃ of the hidden fluxes can be corrected by the least change that makes the balances hold:

```math
\hat z_H\ \leftarrow\ \tilde z_H+A_H^{\top}\bigl(A_HA_H^{\top}\bigr)^{+}\bigl(b-A_O\,z_O-A_H\tilde z_H\bigr),\qquad b_i=-\frac{1}{\lambda_i}\sum_jS_{ij}\,\mathrm{mean}_j
\qquad\text{(E:balancestep)}
```

H are the hidden fluxes and O the seen ones. S v = 0 reads A z = b in these units, with the same b for every draw. The pseudo-inverse keeps eigenvalues above 10⁻¹⁰ of the largest, and the step is repeated twice on what is left over, against rounding. "Least squares" is this step from the guess 0.

**Score.** The mean of (ẑ − z)² over the hidden fluxes and test draws, both cut at ±10, for two random choices of hidden fluxes per seed and three seeds. Less is better. The answer "mean", which is 0 everywhere, scores {{ f"{saved('flux_completion')['training mean'].min():.2f}" }} to {{ f"{saved('flux_completion')['training mean'].max():.2f}" }}; it would be 1 if the people of the test varied as those of the training do. "Shuffled" is the same network with its edges joined to random metabolites, to show whether the map itself helps.
