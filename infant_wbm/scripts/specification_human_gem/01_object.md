## 1. The object at a glance

### 1.1 Formal definition

The result is a directed graph with several types of nodes and edges, together with the simulated states of the network:

```math
\mathcal{G} = \bigl(\mathcal{V},\ \mathcal{E},\ X,\ M,\ \mathcal{R},\ \{(l^{r},u^{r},F^{r})\}_{r\in\mathcal{R}},\ \mathcal{T}\bigr)
\qquad\text{(E:object)}
```

| Symbol | What it is | Size | Section |
|---|---|---|---|
| 𝒱 = ⋃ 𝒱_τ | nodes of 9 types τ | {{ f"{sum(int(tensor('num_nodes/'+t)[0]) for t in ('metabolite','compound','reaction','gene','protein','enzyme','constraint','compartment','subsystem')):,}" }} nodes | [12](#12-the-graph) |
| ℰ = ⋃ ℰ_ρ | edges of 9 relations ρ, each an array 2 × E_ρ of node numbers | {{ f"{sum(v[1][1] for k,v in tensors().items() if k.endswith('edge_index')):,}" }} edges | [12](#12-the-graph) |
| X | attributes of nodes and edges: numbers, vectors, structures | {{ len(schema['attributes']) }} attributes, all described in [appendix D](#appendix-d-dictionary-of-the-tensors) and [E](#appendix-e-dictionary-of-the-tables) | 12 to 16 |
| M | masks: M = 1 where a number is known | one per attribute with unknown values, except four of structure | [2.6](#26-placeholders) |
| ℛ | the runs | {{ graph_runs() }} | [11](#11-runs-files-and-the-chain-of-hashes) |
| l^r, u^r | lower and upper limit of every flux in run r | vectors of n = 12,685 | [6](#6-the-limits-of-the-fluxes) |
| F^r | the draws of run r, loops removed | matrix of 10,240 × 12,685, of which 8,483 columns are stored | [8](#8-the-sampler), [9](#9-removing-loops) |
| 𝒯 | tables of identifiers, texts and records | 26 tables | [16](#16-texts-ontologies-and-diseases) |

**The central statement.** For run r let S be the stoichiometric matrix. The feasible fluxes form a bounded convex set, a polytope:

```math
\mathcal{P}_r=\{\,v\in\mathbb{R}^{n}\ :\ S\,v=0,\quad l^{r}\le v\le u^{r}\,\},\qquad n=12{,}685
\qquad\text{(E:polytope)}
```

Row q of the uniform sample V^r is a draw from the uniform law on it, which gives equal volumes equal probability:

```math
v^{(q)}\sim\mathrm{Uniform}(\mathcal{P}_r),\qquad q=0,\dots,10{,}239,\qquad \dim\mathcal{P}_r=2{,}722\ \text{ for the liver}
\qquad\text{(E:uniform)}
```

F^r is V^r after the internal loops were replaced by the smallest equivalent fluxes (E:noloops). Fluxes outside loops are the same in both. Inside loops F^r is a function of the uniform draw, not a uniform sample.

These sizes are those of the liver with its gene rules, which are 53 of the {{ graph_runs() }} runs. The others differ:

| Runs | n | Dimension | What else is different |
|---|---|---|---|
| `nogenes_…`, 2 runs | 12,685 | 2,966 | the gene rules close nothing |
| `hepg2_…`, 2 runs | 12,677 | 3,798 | another cell, without the 8 added reactions. In the graph their status is "not in the network of the run" |
| `budget_…`, 2 runs | 12,685 | 2,722 | the total flux has a cap (E:cap). The draws are uniform on the part of the polytope below it, and F^r = V^r |

The run with release 2.1.1 (n = 12,756, dimension 2,754) has metabolites that the graph lacks, so it stays outside.

### 1.2 The main arrays

| Array | Symbol | Shape | Type | Where |
|---|---|---|---|---|
| Stoichiometric matrix of the liver | S | 8,354 × 12,685, sparse, 54,016 nonzeros | float64 | `edge/metabolite/substrate_of/reaction/stoich`, `edge/reaction/produces/metabolite/stoich`, `edge/reaction/enters/constraint/stoich` |
| Limits per run | l, u | 12,685 × 59 each | float64 | `node/reaction/lb_run`, `ub_run` |
| Draws, loops removed | F | 10,240 × 8,483 per run | float32 | `fluxes/run_<run_id>.safetensors`, `flux` |
| Uniform draws of the reactions that can loop | V on the loops | 10,240 × 1,815 per liver run, 1,975 without gene rules, 1,982 in HepG2, 0 with a cap | float32 | same file, `flux_uniform` |
| Mean, standard deviation | μ, σ | 12,685 × 59 each | float32 | `node/reaction/flux_mean`, `flux_sd` |
| Quantiles 5, 25, 50, 75, 95 % | – | 12,685 × 59 × 5 | float32 | `node/reaction/flux_quantiles` |
| Reason why a flux is or is not possible | status | 12,685 × 59 | int8 | `node/reaction/status_run` |
| Atoms per compound | A | 4,096 × 25 | float64 | `node/compound/elements` |
| Atoms of the molecules, features and coordinates | – | 214,213 × 7 and × 3 | int16, float32 | `ragged/compound/atom_feat`, `atom_pos` |
| Residues of the proteins | – | 1,554,283 × 5 × 3 | float32 | `ragged/protein/residue_xyz` |
| Protein sequence vectors | – | 2,852 × 1,024 | float16 | `node/protein/emb_prott5` |
| Factor of the covariance of formation energies | U_c | 4,096 × 590 | float32 | `ragged/compound/dGf_cov_factor` |

### 1.3 Files

The bundle is a folder of {{ gb() }} named `humangem-liver-pku-graph-v2`. In this repository's data folder it is at `results/human_gem_sampling/v2/graph/`. It is not in git, because of its size.

{{ files_table() }}

### 1.4 Nodes

{{ nodes_table() }}

### 1.5 Edges

Every relation runs in one direction only. `load_bundle.py` adds the reverse relations on request, which gives 18.

{{ edges_table() }}

### 1.6 From the sources to the object

| Stage | Takes | Gives | Code in `src/pku_wbm/` | Section |
|---|---|---|---|---|
| 1. Network | Human-GEM 2.2.0, 192 corrections, 8 added reactions | S, general limits | `liver/model.py` | [4](#4-the-network) |
| 2. Limits | 127 published or chosen limits, gene expression | l, u of 77 cases, frozen as instance `v2` | `liver/bounds.py`, `liver/build.py`, `liver/hepg2.py` | [6](#6-the-limits-of-the-fluxes) |
| 3. Preparation | S, l, u | dimension, a basis, a point well inside, with proof | `sampling/polytope.py` | [7](#7-preparing-the-polytope) |
| 4. Sampling | the basis | 10,240 draws per run | `sampling/sparse_chr.py`, `sampling/_sweeps.cpp` | [8](#8-the-sampler) |
| 5. Loops | draws | draws without loops | `sampling/loops.py` | [9](#9-removing-loops) |
| 6. Checks | draws | a valid run, or none | `sampling/diagnostics.py`, `campaign.py` | [10](#10-the-checks-of-a-run) |
| 7. Annotation | formulas, structures, sequences, energies, texts | attributes of nodes | `graph/core.py`, `compounds.py`, `proteins.py`, `thermo.py`, `describe.py` | 12 to 16 |
| 8. Bundle | stages 1 to 7 | the files of 1.3 | `graph/runs.py`, `graph/bundle.py`, `graph/pyg.py` | [12](#12-the-graph) |
