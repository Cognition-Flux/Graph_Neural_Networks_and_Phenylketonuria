## 17. Using the graph for learning

### 17.1 The view for PyTorch Geometric

`pyg/hetero.pt` holds a `HeteroData` that `torch.load(..., weights_only=True)` opens without any code of this project. It has every tensor of `graph.safetensors`, with these changes: unknown values become 0 beside their mask, float64 and float16 become float32, and the packed fingerprint becomes 2,048 columns of 0 and 1. For metabolite m, reaction r and relation e,

```math
\texttt{data[m].x}\in\mathbb{R}^{|V_m|\times f_m},\qquad
\texttt{data[a, e, b].edge\_index}\in\{0,1,\dots\}^{2\times|E_e|}
\qquad\text{(E:hetero)}
```

The module `pku_wbm.graph.pyg` adds what a model needs: the draws of a run on the reactions, batches of draws, features ready for a network, and graphs of single molecules and proteins.

```python
from pku_wbm.graph.pyg import ResultsGraph, run_view, features, DrawDataset

g = ResultsGraph("path/to/graph")
data = g.hetero(reverse=True)                      # also edges in the opposite direction
one = run_view(data, g.run("avg_pku_s1"), [0, 1])   # reactions carry draws 0 and 1, and the limits of that run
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

with g(x) = sign(x)·ln(1 + |x|) for counts and masses, which span many powers of ten, and g(x) = x for the others. The mask is one more column. Limits use one fixed scale, because a z-score would lose differences of 10⁻⁴ beside the general limit of 1,000:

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

e runs over the relations that end in the type of v, and w_uv is the weight of the edge: here sign(S)·ln(1 + |S|), which keeps the direction and tames the large coefficients. In `HeteroNet`, agg is the mean and h has 32 numbers.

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

**Data.** z = (v − mean)/sd with the mean and deviation of the training draws, over the {{ kb(int(saved('flux_completion')['fluxes'].iloc[0])) }} fluxes with sd > 10⁻⁸. Training: persons p00 to p13 and the average person, healthy and classic PKU, 30 runs of 1,000 draws. Test: p17 to p19, 6 runs of 200 draws. A random share η of the fluxes, 50 or 90 %, is hidden: h_j ∈ {0, 1}, 1 = seen.

**Network.** With r and m the vectors of reactions and metabolites, 32 numbers each, and e_j a vector of 16 numbers learned for reaction j,

```math
\begin{aligned}
r_j^{(0)}&=\mathrm{MLP}\bigl(h_jz_j,\ h_j,\ e_j\bigr)\\
m^{(\ell+1)}&=\mathrm{LN}\bigl(m^{(\ell)}+\mathrm{GELU}(\mathrm{conv}(r^{(\ell)}\to m))\bigr)\\
r^{(\ell+1)}&=\mathrm{LN}\bigl(r^{(\ell)}+\mathrm{GELU}(\mathrm{conv}(m^{(\ell+1)}\to r))\bigr)\\
\hat z_j&=\mathrm{MLP}\bigl(r_j^{(6)},\,e_j\bigr)
\end{aligned}
\qquad\text{(E:network)}
```

Six rounds up and down, with sums as agg and one convolution for substrates and one for products. The weights of the edges are the entries of A = S·diag(sd), each row scaled to length 1. The last layer starts at zero, which is the answer "the mean". It has {{ kb(int(saved('flux_completion')['parameters'].iloc[0])) }} parameters.

**Training.** Batches of 16 draws; the smooth L1 loss over the hidden fluxes, with targets cut at ±10; AdamW with rate 0.003, weight decay 10⁻⁴, 100 steps of warm-up, then half a cosine down to 3 % of the rate; gradients cut at length 1; 60 seconds on one graphics card. Because the limit is time, the number of steps depends on the machine.

**The balance step.** Any guess z̃ of the hidden fluxes can be corrected by the least change that makes the balances hold:

```math
\hat z_h\ \leftarrow\ \tilde z_h+A_h^{\top}\bigl(A_hA_h^{\top}\bigr)^{+}\bigl(y-A_h\tilde z_h\bigr),\qquad y=b-A_s z_s
\qquad\text{(E:balancestep)}
```

h and s are hidden and seen fluxes; b = −S̄ mean, the same for every draw. The pseudo-inverse keeps eigenvalues above 10⁻¹⁰ of the largest. "Least squares" is this step from the guess 0.

**Score.** The mean of (ẑ − z)² over the hidden fluxes and test draws, both cut at ±10, for two random choices of hidden fluxes per seed and three seeds. The answer "mean" scores near 1; less is better. "Shuffled" is the same network with its edges joined to random metabolites, to show whether the map itself helps.
