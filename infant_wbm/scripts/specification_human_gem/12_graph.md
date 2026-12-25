## 12. The graph

### 12.1 From the release to nodes and edges

The nodes of the network come from 15 files of the release: the model itself, the annotation tables, the published energies, the quality reports and the lists of retired identifiers. The model file is YAML, and it is read with a loader that keeps every value as text or number exactly as written, because a plain loader turns the metabolite code `NO` into "false". The object is accepted only if 13 of the 15 files can be written again from it without a single difference (the first check of [section 18](#18-the-checks-of-the-graph)). The other two, the lists of retired identifiers, are kept as tables.

| Node type | Order of its nodes | How it is made |
|---|---|---|
| reaction | the release, then the 8 added ones | columns of S |
| metabolite | the release | rows of S that are not totals |
| compound | alphabetical | metabolites without their compartment letter |
| gene | the release | – |
| protein | first appearance along the genes | UniProt accessions of the genes |
| enzyme | first appearance along the reactions | alternatives of the gene rules (E:dnf) |
| constraint | the 5 totals | rows of S that are totals (E:total) |
| compartment | c e g i l m n r x | – |
| subsystem | first appearance along the reactions | – |

Nothing is merged or dropped. The 12,677 reactions of the release are all there, including the 8 that it already closes.

### 12.2 S as edges

Each nonzero S_ij is one edge with the signed value in `stoich`:

```math
S_{ij}<0:\ \ (i,\ \texttt{substrate\_of},\ j),\qquad
S_{ij}>0:\ \ (j,\ \texttt{produces},\ i),\qquad
S_{m'+k,\,j}=c_{kj}:\ \ (j,\ \texttt{enters},\ k)
\qquad\text{(E:edges)}
```

with m′ = 8,349 metabolites. `position` keeps the place of the metabolite in the equation of the source. The matrix comes back by adding the three lists into a sparse matrix. The function `balance(num, rows, v)` of `load_bundle.py` builds it that way and returns S v for draws v of the reactions `rows`.

### 12.3 Lists of unequal length

A molecule has 1 to 786 atoms, a model of a protein 51 to 2,696 residues. Such lists are stored one after another in one array, with an array of pointers `<name>_ptr`. Item k has rows

```math
\mathrm{rows}(k)=\{\mathrm{ptr}_k,\ \mathrm{ptr}_k+1,\ \dots,\ \mathrm{ptr}_{k+1}-1\},\qquad \mathrm{ptr}_0=0
\qquad\text{(E:ragged)}
```

An item without data has ptr_k = ptr_{k+1}.

### 12.4 What a reaction carries from the release

**Type.** The first rule that applies gives `type_code`:

| Order | Type | Code | Rule | Reactions |
|---|---|---|---|---|
| 1 | exchange | 2 | one side of the equation is empty and its only metabolite is outside the cell | 1,654 |
| 2 | transport | 4 | some compound is on both sides, and no compound is made or used in total | 4,117 |
| 3 | pool_or_biomass | 3 | the objective of the release; or its subsystem is "Pool reactions" or "Artificial reactions"; or its name has the word "pool" or contains "biomass" | 109 |
| 4 | transport_coupled | 5 | some compound is on both sides, together with chemistry | 486 |
| 5 | chemical | 1 | everything else | 6,311 |
| – | unknown | 0 | the 8 added reactions | 8 |

`sbo_code` holds a term of the Systems Biology Ontology, with a rule of its own. The first that applies decides:

| Order | Term | Code | Rule | Reactions |
|---|---|---|---|---|
| 1 | SBO:0000629, biomass production | 3 | the objective of the release | 1 |
| 2 | SBO:0000627, exchange reaction | 2 | one side of the equation is empty | 1,654 |
| 3 | SBO:0000655, transport reaction | 4 | some compound appears twice, in two compartments | 4,609 |
| 4 | SBO:0000176, biochemical reaction | 1 | everything else | 6,413 |

**Residuals.** With A_ie the number of atoms of element e in metabolite i, χ_i its charge and M_i its mass, what a reaction creates or destroys is

```math
\Delta A_{je}=\sum_i S_{ij}\,A_{ie},\qquad
\Delta\chi_j=\sum_i S_{ij}\,\chi_i,\qquad
\Delta M_j=\sum_i S_{ij}\,M_i
\qquad\text{(E:residual)}
```

Values below 10⁻⁶ are set to 0. Formulas are known for all metabolites of 12,666 reactions, and 10,957 reactions balance every atom. Most of the others are exchanges, which end outside the model.

### 12.5 What a reaction carries from the runs

F^r is the matrix of draws without loops (section 9). Column r of these attributes is run r, in the order of the table `run`:

```math
\begin{aligned}
\mu_{jr}&=\frac1Q\sum_qF^r_{qj},&
\sigma_{jr}&=\Bigl(\frac1Q\sum_q(F^r_{qj}-\mu_{jr})^2\Bigr)^{1/2},\\
p^{+}_{jr}&=\frac1Q\,\bigl|\{q:F^r_{qj}>10^{-9}\}\bigr|,&
p^{-}_{jr}&=\frac1Q\,\bigl|\{q:F^r_{qj}<-10^{-9}\}\bigr|
\end{aligned}
\qquad\text{(E:summary)}
```

| Attribute | Shape | Content |
|---|---|---|
| `flux_mean`, `flux_sd` | 12,685 × 59 | μ and σ |
| `p_forward`, `p_reverse` | 12,685 × 59 | p⁺ and p⁻ |
| `flux_quantiles` | 12,685 × 59 × 5 | 5, 25, 50, 75 and 95 % |
| `flux_ess`, `flux_rhat` | 12,685 × 59 | convergence. Unknown where the flux is constant, for the remade fluxes of loops that fewer than 1 % of the draws use (59 in `avg_healthy_s1`, 67 in `avg_pku_s1`), and for the totals of the HepG2 runs |
| `lb_run`, `ub_run` | 12,685 × 59 | the limits given to the sampler, l^r and u^r |
| `status_run` | 12,685 × 59 | codes 0 to 7, table in [6.11](#611-what-the-limits-leave) |
| `is_input_run` | 12,685 × 59 | the flux was held in a narrow window, so it is not a prediction |
| `is_active` | 12,685 | some draw of some run has a flux: 8,483 reactions |
| `in_loop` | 12,685 | in J in some run: 1,982 reactions |
| `is_input` | 12,685 | held in some run of the liver: 23 reactions |

For the two HepG2 runs, whose network lacks the 8 added reactions, the totals are computed as sums of the drawn fluxes by (E:total).

**Why a flux is zero.** `status_run` is the first rule that applies: 7, the reaction is not in the network of the run; 0 if its limits are open; otherwise the stage that closed it, 1 the release, 2 the corrections, 3 the liver setting, 4 gene expression, 5 the balances. An open reaction that no draw moves gets 6. The table `bound_change` lists every change of a limit from the release to the three average livers, with its reason:

{{ bound_changes() }}

### 12.6 The files of draws

`fluxes/run_<run_id>.safetensors`, one per run:

| Tensor | Shape | Content |
|---|---|---|
| `flux` | 10,240 × 8,483, float32 | F^r in the columns `active_rows`, the same columns in every run |
| `active_rows` | 8,483, int64 | numbers of the reactions |
| `flux_uniform` | 10,240 × 1,815, float32 | uniform draws of the reactions of J; 1,975 columns without gene rules, 1,982 in HepG2, none under a cap |
| `uniform_rows` | 1,815, int64 | their numbers |
| `num_reactions` | 1 | 12,685 |

The header holds the run, person, condition, seed, variant, split, number of chains, unit and the SHA-256 of the run. Row 64 s + c is draw s of chain c. The full vector of draw q is zero except in `active_rows`:

```math
v^{(q)}\in\mathbb{R}^{12685},\qquad v^{(q)}_{\mathrm{active\_rows}[k]}=\texttt{flux}[q,k]
\qquad\text{(E:scatter)}
```

### 12.7 Runs in the graph

{{ graph_runs() }} of the {{ len(done) }} runs are in the graph. The 23 `loo` runs are tests of the study, not states of the liver. The run `gem211` uses release 2.1.1, and 47 of its metabolites are not in release 2.2.0. The table `excluded_run` names all 24. The runs are split by person, so that no one is on two sides:

| Split | Who | Runs |
|---|---|---|
| train | p00 to p13 and the average person, with all its variants | 45 |
| val | p14 to p16 | 6 |
| test | p17 to p19 | 6 |
| none | HepG2, which is not a person | 2 |
