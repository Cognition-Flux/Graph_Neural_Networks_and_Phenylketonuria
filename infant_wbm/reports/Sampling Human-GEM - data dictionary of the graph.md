# humangem-liver-pku-graph-v2

Human-GEM 2.2.0 as one heterogeneous graph, with the sampled steady-state fluxes of a fasting adult liver, healthy and with
phenylketonuria (PKU). Research data: the fluxes are model predictions, the people are simulated, and nothing here is medical advice.

## Open it

```python
from load_bundle import ResultsGraph, features, run_view      # needs numpy, pandas and safetensors; PyTorch only for the views
g = ResultsGraph(".")
data = g.hetero(reverse=True)                                 # PyTorch Geometric HeteroData
x = {t: features(data, t, g.inputs(t)) for t in ("metabolite", "reaction", "gene", "protein")}
run = g.run(g.runs.run_id[0])                                 # run[i] is draw i: one flux per reaction node
one = run_view(data, run, draws=range(32))                    # the graph with 32 draws on its reactions
```

`torch.load("pyg/hetero_data.pt", weights_only=True)` gives the same view as a dictionary for `HeteroData.from_dict`. Without
PyTorch, `safetensors.numpy.load_file("graph.safetensors")` gives every array; row i of `tables/<type>.parquet` is node i.

## Before you train on it

- **Telling healthy from PKU is trivial.** The flux of PAH is an input of the study. `is_input` marks the reactions fixed beforehand in the
  liver runs, each to a narrow window around one value, and `is_input_run` those of each run (HepG2 has others). The column `status` of
  the table `measured_flux` says which values were measured and which the study chose. Leaving the `is_input`
  reactions out is not enough: the balances carry the same information to many others. The report of the study measures it, with people that the
  classifier has not seen.
- **Draws are not people.** Split by person: the column `split` of the table `run` is fixed (`p00` to `p13` train, `p14` to `p16`
  validate, `p17` to `p19` test; the average person may only train).
- **The summaries of the fluxes are the answer.** `schema.json` gives each attribute a role: `g.inputs(type)` lists only the
  inputs, the same for every run, and never a `target`.
- **`status_run` separates what is open from what can move.** A reaction "open, but the balances and the directions hold it at zero" has
  bounds that allow a flux, and never carries one, not even in the uniform draws. It is a `target`: that label is read from the draws.
- **The absolute size of small fluxes is a choice of the study.** Fluxes under about 1e-4 mmol/gDW/h share what the measurements leave
  free, so they all grow with the width of the windows (±0.1 standard deviations). Compare them between runs of the same variant only.
- **Use at least 3 layers.** With 2, what is known about proteins does not reach the reactions.
- **Counts and masses span seven decades.** `features` takes their logarithm.
- **Unknown is NaN on disk,** with a mask beside it (True = known). In the PyTorch view it is 0 with the same mask.
- **The 3D structures are computed:** RDKit for the compounds, AlphaFold for the proteins, with its confidence per residue.
- **Reactions that can loop** (`in_loop`) carry the smallest equivalent flux. Their uniform draws are in `flux_uniform`.
- **The variant `budget` keeps its loops.** Its draws are uniform under a cap on the total flux (250 mmol/gDW/h, exchanges not counted), and `flux_uniform` is empty.

## Condition on a person

What tells a run from the others, before the sampling, are its bounds: `lb_run` and `ub_run`, with one column per run and the role
`condition`. Ask for them with the name of the run, and read them from `run_view`, which keeps only its column:

```python
run = g.run("p00_healthy_s1")
one = run_view(data, run, draws=range(32))
x = features(one, "reaction", g.inputs("reaction", run="p00_healthy_s1"))       # the inputs, then the bounds of this run
```

`DrawDataset` does the same for many runs. **These bounds tell healthy from PKU by themselves**, so a model that sees them can say nothing
about how well fluxes tell the two apart. Use them to predict fluxes for a person, and to compare such predictions.

Before any flux is drawn, these 6 reactions have other bounds in PKU than in health (average person, mmol per gram of dry liver
and hour; uptake is negative). The last column says in which of the two the flux was fixed to a narrow window (`is_input_run`).
`is_input` does not mark the 2 with "none": they are ranges and ceilings.

| Reaction | Name | Healthy | PKU | Fixed in |
|---|---|---|---|---|
| MAR06725 | L-Phenylalanine:2-oxoglutarate aminotransferase | 0.000107 to 0.000118 | 0.00121 to 0.00133 | both |
| MAR08539 | L-phenylalanine,tetrahydrobiopterin:oxygen oxidoreductase(4-hydroxylating) | 0.000434 to 0.000455 | 6.57e-05 to 7.26e-05 | both |
| MAR09043 | Exchange of phenylalanine | -0.00134 to -0.0013 | -0.0043 to -0.000593 | healthy |
| MAR09064 | Exchange of tyrosine | -0.00214 to -0.0021 | -0.00137 to -0.00135 | both |
| MAR09391 | Exchange of phenylacetylglutamine | 0 to 0.000222 | 0 to 0.000578 | none |
| MAR10439 | Exchange of phenylacetate | -0.000222 to 0 | -0.000578 to 0 | none |

The ceilings of phenylacetate uptake and of phenylacetylglutamine output follow the concentrations in plasma, higher in PKU. If those two
fluxes differ, that is not a prediction either.

## Conditions and variants

- `healthy`: the adult liver after an overnight fast.
- `mild`: mild PKU: phenylalanine hydroxylase (PAH) between the classic form and the most that is left in the mild one.
- `pku`: classic PKU: PAH at 0.4 ± 0.2 µmol per kg of body and hour, a value that the study chose inside the published range.

Variants:

- `main`: the liver as the study defines it: the average person (`avg`, several seeds) and the simulated people (`p00`, `p01`, ...).
- `altpku`: PKU with the PAH flux of another study, 1.8 ± 0.8 µmol per kg of body and hour.
- `tyrpku`: PKU with the tyrosine uptake of the healthy liver.
- `nogenes`: without closing the reactions whose genes the liver does not express.
- `wide`: windows of ±0.5 standard deviations around the measured fluxes, instead of ±0.1.
- `budget`: draws under a cap on the total flux, instead of removing the loops.
- `hepg2`: the HepG2 cell line with its own measured growth and exchanges, not the liver; as PKU it keeps 3 % of PAH. It is not a person, so its split is `none`.
- `loo`: one measured flux left out, to predict it. Not in the graph: 23 in the table `excluded_run`.
- `gem211`: the healthy average person on the earlier release, Human-GEM 2.1.1. Not in the graph: 1 in the table `excluded_run`.

## What is inside

| Node type | Nodes |
|---|---|
| metabolite | 8,349 |
| compound | 4,096 |
| reaction | 12,685 |
| gene | 2,859 |
| protein | 2,852 |
| enzyme | 2,913 |
| constraint | 5 |
| compartment | 9 |
| subsystem | 146 |

| From | Relation | To | Edges |
|---|---|---|---|
| metabolite | substrate_of | reaction | 26,964 |
| reaction | produces | metabolite | 27,015 |
| reaction | enters | constraint | 37 |
| enzyme | catalyses | reaction | 22,112 |
| gene | part_of | enzyme | 6,783 |
| gene | encodes | protein | 2,864 |
| reaction | belongs_to | subsystem | 12,677 |
| metabolite | form_of | compound | 8,349 |
| metabolite | located_in | compartment | 8,349 |

| Variant | Condition | Runs | People | Draws |
|---|---|---|---|---|
| altpku | pku | 1 | 1 | 10240 |
| main | healthy | 23 | 21 | 235520 |
| main | mild | 3 | 1 | 30720 |
| main | pku | 23 | 21 | 235520 |
| budget | healthy | 1 | 1 | 10240 |
| budget | pku | 1 | 1 | 10240 |
| hepg2 | healthy | 1 | 1 | 10240 |
| hepg2 | pku | 1 | 1 | 10240 |
| nogenes | healthy | 1 | 1 | 10240 |
| nogenes | pku | 1 | 1 | 10240 |
| tyrpku | pku | 1 | 1 | 10240 |
| wide | healthy | 1 | 1 | 10240 |
| wide | pku | 1 | 1 | 10240 |

| File | Content |
|---|---|
| `graph.safetensors` | edges, numeric attributes and masks |
| `structures.safetensors` | atoms, bonds and residues with 3D coordinates |
| `detail.safetensors` | acid constants, protonation states, covariance of the energies, trees of the gene rules, references |
| `fluxes/run_<run_id>.safetensors` | every draw of a run: draws x active reactions, float32 |
| `tables/*.parquet` | names, texts, identifiers, diseases, functions, history, runs, bounds and measurements |
| `pyg/hetero_data.pt` | the view for PyTorch Geometric |
| `source/` | the files of Human-GEM 2.2.0 |
| `schema.json` | the data dictionary: role, unit, meaning, source, licence and coverage of every attribute |
| `checksums.sha256` | `sha256sum -c checksums.sha256` |

`S v = 0` can be read from the edges alone: `stoich` is the signed entry of the matrix, and edge flux = `stoich` x flux.

## Tensors

| Name | Role | Type | Shape | Unit | Meaning | Known |
|---|---|---|---|---|---|---|
| num_nodes/metabolite | info | int64 | 1 | nodes | number of nodes of the type | 100 % |
| num_nodes/compound | info | int64 | 1 | nodes | number of nodes of the type | 100 % |
| num_nodes/gene | info | int64 | 1 | nodes | number of nodes of the type | 100 % |
| num_nodes/protein | info | int64 | 1 | nodes | number of nodes of the type | 100 % |
| num_nodes/enzyme | info | int64 | 1 | nodes | number of nodes of the type | 100 % |
| num_nodes/compartment | info | int64 | 1 | nodes | number of nodes of the type | 100 % |
| num_nodes/subsystem | info | int64 | 1 | nodes | number of nodes of the type | 100 % |
| num_nodes/reaction | info | int64 | 1 | nodes | number of nodes of the type | 100 % |
| num_nodes/constraint | info | int64 | 1 | nodes | number of nodes of the type | 100 % |
| node/metabolite/charge | input | float32 | 8349 | elementary charge | net charge used in the balances, and its sign | 100 % |
| node/metabolite/degree | input | int64 | 8349 | count | reactions and compartments of the node | 100 % |
| node/compound/charge | input | float32 | 4096 | elementary charge | net charge used in the balances, and its sign | 100 % |
| node/compound/has_formula | input | bool | 4096 |  | has a formula; the formula has an unspecified group; formula or SMILES differ between compartments | 100 % |
| node/compound/formula_conflict | input | bool | 4096 |  | has a formula; the formula has an unspecified group; formula or SMILES differ between compartments | 100 % |
| node/compound/smiles_conflict | input | bool | 4096 |  | has a formula; the formula has an unspecified group; formula or SMILES differ between compartments | 100 % |
| node/compound/is_generic | input | float32 | 4096 |  | has a formula; the formula has an unspecified group; formula or SMILES differ between compartments | 99.83 % |
| node/compound/n_carbon | input | float32 | 4096 | atoms | carbon atoms of the formula; only the explicit part when the compound is generic. Use log1p | 98.51 % |
| node/compound/n_heavy_formula | input | float64 | 4096 | atoms | atoms other than hydrogen in the formula. Use log1p | 99.83 % |
| node/compound/mw_formula | input | float64 | 4096 | Da | mass of the formula; partial when is_generic. Use log1p | 99.83 % |
| node/compound/charge_sign | input | int8 | 4096 | elementary charge | net charge used in the balances, and its sign | 100 % |
| node/compound/n_compartments | input | int64 | 4096 | count | reactions and compartments of the node | 100 % |
| node/compound/is_currency | input | bool | 4096 |  | cofactor or small ion that links everything; the list is a judgement | 100 % |
| node/compound/n_reactions | input | int32 | 4096 | count | reactions and compartments of the node | 100 % |
| node/reaction/lb | input | float64 | 12685 | mmol/gDW/h | bounds of the release | 100 % |
| node/reaction/ub | input | float64 | 12685 | mmol/gDW/h | bounds of the release | 100 % |
| node/reaction/is_added | input | bool | 12685 |  | added by this study: not in Human-GEM | 100 % |
| node/reaction/objective | input | float32 | 12685 |  | objective coefficient of the release | 99.94 % |
| node/reaction/confidence_score | input | float32 | 12685 |  | curation score; 0 in the source is read as not evaluated | 0.39 % |
| node/reaction/spontaneous | input | float32 | 12685 |  | both directions allowed in the release; needs no enzyme | 99.94 % |
| node/reaction/reversible | input | float32 | 12685 |  | both directions allowed in the release; needs no enzyme | 99.94 % |
| node/reaction/n_substrates | input | float32 | 12685 | count | alternative enzymes, reactants and compartments | 99.94 % |
| node/reaction/n_products | input | float32 | 12685 | count | alternative enzymes, reactants and compartments | 99.94 % |
| node/reaction/n_compartments | input | float32 | 12685 | count | alternative enzymes, reactants and compartments | 99.94 % |
| node/reaction/mass_known | input | float32 | 12685 |  | all formulas known; the atoms balance | 99.94 % |
| node/reaction/mass_balanced | input | float32 | 12685 |  | all formulas known; the atoms balance | 99.94 % |
| node/reaction/mass_residual_da | input | float32 | 12685 | Da per reaction | mass of the products minus the substrates | 99.85 % |
| node/reaction/charge_residual | input | float32 | 12685 | elementary charge per reaction | charge of the products minus the substrates | 99.94 % |
| node/reaction/dGm_release | input | float32 | 12685 | kJ/mol | transformed reaction energy at 1 mM published with the model, and its error | 28.25 % |
| node/reaction/dGm_release_sd | input | float32 | 12685 | kJ/mol | transformed reaction energy at 1 mM published with the model, and its error | 28.25 % |
| node/reaction/dGm_release_usable | input | float32 | 12685 |  | published error below 1,000 kJ/mol | 28.25 % |
| node/reaction/gpr_id | info | float32 | 12685 | row | row of the gene rule in ragged/gpr/tree | 59.22 % |
| node/reaction/n_isozymes | input | float32 | 12685 | count | alternative enzymes, reactants and compartments | 99.94 % |
| node/protein/n_genes | input | int64 | 2852 | count | genes with this accession | 100 % |
| node/enzyme/n_subunits | input | int64 | 2913 | count | genes of the enzyme and reactions that it catalyses | 100 % |
| node/enzyme/n_reactions | input | int64 | 2913 | count | genes of the enzyme and reactions that it catalyses | 100 % |
| node/compound/elements | input | float64 | 4096 x 25 | atoms | atoms per element, and the unspecified groups R, X and Y (labels in vocab). Use log1p | 99.83 % |
| node/metabolite/elements | input | float64 | 8349 x 25 | atoms | atoms per element, and the unspecified groups R, X and Y (labels in vocab). Use log1p | 99.92 % |
| node/metabolite/n_carbon | input | float32 | 8349 | atoms | carbon atoms of the formula; only the explicit part when the compound is generic. Use log1p | 99.04 % |
| node/reaction/compartment_flags | input | float32 | 12685 x 9 |  | compartments that the reaction touches (labels in vocab) | 99.94 % |
| node/reaction/element_residual | input | float32 | 12685 x 25 | atoms per reaction | atoms of the products minus the substrates (labels: elements) | 99.85 % |
| node/reaction/lb_refined | input | float64 | 12685 | mmol/gDW/h | bounds after the corrections, before the liver setting | 100 % |
| node/reaction/ub_refined | input | float64 | 12685 | mmol/gDW/h | bounds after the corrections, before the liver setting | 100 % |
| node/reaction/type_code | input | int64 | 12685 | code | kind of reaction and its SBO term (labels in vocab; 0 = unknown) | 100 % |
| node/reaction/sbo_code | input | int64 | 12685 | code | kind of reaction and its SBO term (labels in vocab; 0 = unknown) | 100 % |
| edge/metabolite/substrate_of/reaction/edge_index | input | int64 | 2 x 26964 |  | source node, target node | 100 % |
| edge/metabolite/substrate_of/reaction/stoich | input | float64 | 26964 | per reaction | signed entry of the stoichiometric matrix: negative for substrates, positive for products | 100 % |
| edge/metabolite/substrate_of/reaction/position | info | int16 | 26964 |  | place in the equation of the source | 100 % |
| edge/reaction/produces/metabolite/edge_index | input | int64 | 2 x 27015 |  | source node, target node | 100 % |
| edge/reaction/produces/metabolite/stoich | input | float64 | 27015 | per reaction | signed entry of the stoichiometric matrix: negative for substrates, positive for products | 100 % |
| edge/reaction/produces/metabolite/position | info | int16 | 27015 |  | place in the equation of the source | 100 % |
| edge/reaction/enters/constraint/edge_index | input | int64 | 2 x 37 |  | source node, target node | 100 % |
| edge/reaction/enters/constraint/stoich | input | float64 | 37 | per reaction | signed coefficient of a linear total; the total's own flux has -1 | 100 % |
| edge/enzyme/catalyses/reaction/edge_index | input | int64 | 2 x 22112 |  | source node, target node; an enzyme is a set of genes that act together | 100 % |
| edge/gene/part_of/enzyme/edge_index | input | int64 | 2 x 6783 |  | source node, target node; an enzyme is a set of genes that act together | 100 % |
| edge/gene/encodes/protein/edge_index | input | int64 | 2 x 2864 |  | source node, target node | 100 % |
| edge/reaction/belongs_to/subsystem/edge_index | input | int64 | 2 x 12677 |  | source node, target node | 100 % |
| edge/metabolite/form_of/compound/edge_index | input | int64 | 2 x 8349 |  | source node, target node | 100 % |
| edge/metabolite/located_in/compartment/edge_index | input | int64 | 2 x 8349 |  | source node, target node | 100 % |
| edge/gene/encodes/protein/shared_accession | input | bool | 2864 |  | the UniProt accession belongs to several genes | 100 % |
| ragged/gpr/tree_ptr | input | int64 | 1878 |  | tree of each distinct gene rule: kind (gene, and, or), gene, parent row | 100 % |
| ragged/gpr/tree | input | int32 | 7732 x 3 |  | tree of each distinct gene rule: kind (gene, and, or), gene, parent row | 100 % |
| ragged/reaction/pmid_ptr | info | int64 | 12686 |  | PubMed identifiers of the reaction | 100 % |
| ragged/reaction/pmid | info | int64 | 14039 |  | PubMed identifiers of the reaction | 100 % |
| node/gene/hpa_ntpm | input | float32 | 2859 x 51 | nTPM | expression in 51 tissues (labels in vocab), and in liver | 99.89 % |
| node/gene/liver_ntpm | input | float32 | 2859 | nTPM | expression in 51 tissues (labels in vocab), and in liver | 99.93 % |
| node/compound/geometry | input | float32 | 4096 | code | 0 none, 1 single atom, 2 MMFF94s, 3 UFF, 4 embedding only (unreliable) | 81.98 % |
| node/compound/converged | input | float32 | 4096 |  | the minimisation converged; the 3D form keeps the stereochemistry | 81.98 % |
| node/compound/stereo_kept | input | float32 | 4096 |  | the minimisation converged; the 3D form keeps the stereochemistry | 81.54 % |
| node/compound/mw_structure | input | float32 | 4096 | Da | average and exact mass of the structure | 72.14 % |
| node/compound/exact_mass | input | float32 | 4096 | Da | average and exact mass of the structure | 72.14 % |
| node/compound/logp_neutral | input | float32 | 4096 |  | descriptor of the structure | 72.14 % |
| node/compound/n_carbon_structure | input | float32 | 4096 | atoms | atoms of the structure | 81.98 % |
| node/compound/n_heavy_structure | input | float32 | 4096 | atoms | atoms of the structure | 81.98 % |
| node/compound/structure_charge | input | float32 | 4096 | elementary charge | charge of the structure | 81.98 % |
| node/compound/tpsa | input | float32 | 4096 | square angstrom | topological polar surface area | 81.98 % |
| node/compound/hbd | input | float32 | 4096 |  | descriptor of the structure | 81.98 % |
| node/compound/hba | input | float32 | 4096 |  | descriptor of the structure | 81.98 % |
| node/compound/rotatable | input | float32 | 4096 |  | descriptor of the structure | 81.98 % |
| node/compound/rings | input | float32 | 4096 |  | descriptor of the structure | 81.98 % |
| node/compound/aromatic_rings | input | float32 | 4096 |  | descriptor of the structure | 81.98 % |
| node/compound/fsp3 | input | float32 | 4096 |  | descriptor of the structure | 81.98 % |
| node/compound/stereo_centres | input | float32 | 4096 |  | descriptor of the structure | 81.98 % |
| node/compound/stereo_undefined | input | float32 | 4096 |  | descriptor of the structure | 81.98 % |
| node/compound/morgan | input | uint8 | 4096 x 256 | bits | Morgan fingerprint, radius 2, with chirality, 2,048 bits packed in 256 bytes | 81.98 % |
| ragged/compound/atom_ptr | info | int64 | 4097 |  | pointers per compound | 100 % |
| ragged/compound/atom_feat | input | int16 | 214213 x 7 |  | columns in vocab; z = 0 marks an unspecified group | 100 % |
| ragged/compound/atom_pos | input | float32 | 214213 x 3 | angstrom | computed conformer, not a measured structure | 100 % |
| ragged/compound/atom_partial_charge | input | float32 | 214213 | elementary charge | MMFF94s partial charge | 100 % |
| ragged/compound/bond_ptr | info | int64 | 4097 |  | pointers per compound | 100 % |
| ragged/compound/bond_ends | input | int32 | 216724 x 2 |  | atoms of the bond, numbered inside the compound; features in vocab | 100 % |
| ragged/compound/bond_feat | input | int8 | 216724 x 4 |  | atoms of the bond, numbered inside the compound; features in vocab | 100 % |
| node/protein/served | input | bool | 2852 |  | UniProt still has the entry | 100 % |
| node/protein/reviewed | input | float32 | 2852 | residues; Da; count | facts of the entry | 99.96 % |
| node/protein/annotation_score | input | float32 | 2852 | residues; Da; count | facts of the entry | 99.96 % |
| node/protein/length | input | float32 | 2852 | residues; Da; count | facts of the entry | 99.96 % |
| node/protein/mass_da | input | float32 | 2852 | residues; Da; count | facts of the entry | 99.96 % |
| node/protein/n_pdb | input | float32 | 2852 | residues; Da; count | facts of the entry | 99.96 % |
| node/protein/has_structure | input | bool | 2852 | pLDDT 0-100 | there is a model; its mean confidence | 100 % |
| node/protein/plddt_mean | input | float32 | 2852 | pLDDT 0-100 | there is a model; its mean confidence | 98.42 % |
| node/protein/emb_prott5 | input | float16 | 2852 x 1024 |  | ProtT5 vector, mean over the residues | 99.79 % |
| ragged/protein/residue_ptr | input | int64 | 2853 | angstrom; pLDDT 0-100; code | residues of the predicted model: N, CA, C, O, CB, confidence, amino acid | 100 % |
| ragged/protein/residue_xyz | input | float32 | 1554283 x 5 x 3 | angstrom; pLDDT 0-100; code | residues of the predicted model: N, CA, C, O, CB, confidence, amino acid | 100 % |
| ragged/protein/residue_plddt | input | float32 | 1554283 | angstrom; pLDDT 0-100; code | residues of the predicted model: N, CA, C, O, CB, confidence, amino acid | 100 % |
| ragged/protein/residue_aa | input | uint8 | 1554283 | angstrom; pLDDT 0-100; code | residues of the predicted model: N, CA, C, O, CB, confidence, amino acid | 100 % |
| ragged/experimental/residue_xyz | input | float32 | 3369 x 5 x 3 | angstrom; code | residues of measured structures of PAH: N, CA, C, O, CB, amino acid, number in the sequence | 100 % |
| ragged/experimental/residue_b_factor | input | float32 | 3369 | angstrom; code | residues of measured structures of PAH: N, CA, C, O, CB, amino acid, number in the sequence | 100 % |
| ragged/experimental/residue_aa | input | uint8 | 3369 | angstrom; code | residues of measured structures of PAH: N, CA, C, O, CB, amino acid, number in the sequence | 100 % |
| ragged/experimental/residue_number | input | int64 | 3369 | angstrom; code | residues of measured structures of PAH: N, CA, C, O, CB, amino acid, number in the sequence | 100 % |
| ragged/experimental/residue_ptr | input | int64 | 9 | angstrom; code | residues of measured structures of PAH: N, CA, C, O, CB, amino acid, number in the sequence | 100 % |
| node/compound/eq_similarity | input | float32 | 4096 |  | 1 = the same molecule; below 1 = Tanimoto similarity of the isomer used in its place | 38.43 % |
| node/compound/dGf0 | input | float32 | 4096 | kJ/mol | formation energy, its error, and the part the method cannot determine | 38.43 % |
| node/compound/dGf0_sd | input | float32 | 4096 | kJ/mol | formation energy, its error, and the part the method cannot determine | 38.43 % |
| node/compound/dGf0_unspanned | input | float32 | 4096 | kJ/mol | formation energy, its error, and the part the method cannot determine | 38.43 % |
| node/compound/z_major_pH7 | input | float32 | 4096 | elementary charge | charge of the main form at pH 7 | 38.43 % |
| node/metabolite/dGf_prime | input | float32 | 8349 | kJ/mol | transformed formation energy in the compartment | 45 % |
| node/metabolite/mean_bound_H | input | float32 | 8349 | per molecule | average over the protonation states in the compartment; not the charge of the model | 45 % |
| node/metabolite/mean_bound_Mg | input | float32 | 8349 | per molecule | average over the protonation states in the compartment; not the charge of the model | 45 % |
| node/metabolite/mean_charge | input | float32 | 8349 | per molecule | average over the protonation states in the compartment; not the charge of the model | 45 % |
| node/reaction/dG0_prime | input | float32 | 12685 | kJ/mol | reaction energy at 1 M and the pH, ionic strength and potential of the compartments, 298.15 K | 54.99 % |
| node/reaction/dGm_prime | input | float32 | 12685 | kJ/mol | the same at 1 mM | 54.99 % |
| node/reaction/dG_sd | input | float32 | 12685 | kJ/mol | standard error of the estimate | 54.99 % |
| node/reaction/dG_min | input | float32 | 12685 | kJ/mol | range for concentrations from 1 uM to 10 mM, with 1.96 standard errors | 54.99 % |
| node/reaction/dG_max | input | float32 | 12685 | kJ/mol | range for concentrations from 1 uM to 10 mM, with 1.96 standard errors | 54.99 % |
| node/reaction/dG_proton_term | input | float32 | 12685 | kJ/mol | part due to protons and to charge that cross membranes | 54.99 % |
| node/reaction/dG_electric_term | input | float32 | 12685 | kJ/mol | part due to protons and to charge that cross membranes | 54.99 % |
| node/reaction/log10_Keq | input | float32 | 12685 |  | decimal logarithm of the apparent equilibrium constant | 54.99 % |
| node/reaction/ln_gamma | input | float32 | 12685 |  | logarithm of the reversibility index | 54.88 % |
| node/reaction/dG_flag_bound_cofactor | input | float32 | 12685 |  | the estimate treats a protein-bound cofactor as free, or uses an isomer in place of a compound: do not fix directions with it | 99.94 % |
| node/reaction/dG_flag_proxy | input | float32 | 12685 |  | the estimate treats a protein-bound cofactor as free, or uses an isomer in place of a compound: do not fix directions with it | 99.94 % |
| node/reaction/charge_moved | input | float32 | 12685 x 9 | elementary charge per reaction | charge that appears in each compartment (labels: compartment_flags) | 54.99 % |
| node/compartment/conditions | input | float32 | 9 x 3 | pH; M; mV | pH, ionic strength and potential relative to the cytosol used for the energies | 100 % |
| ragged/compound/pka_ptr | input | int64 | 4097 |  | acid constants; forms as charge, H, Mg, ddG/RT, is_major | 100 % |
| ragged/compound/pka | input | float32 | 4779 |  | acid constants; forms as charge, H, Mg, ddG/RT, is_major | 100 % |
| ragged/compound/microspecies_ptr | input | int64 | 4097 |  | acid constants; forms as charge, H, Mg, ddG/RT, is_major | 100 % |
| ragged/compound/microspecies | input | float32 | 7150 x 5 |  | acid constants; forms as charge, H, Mg, ddG/RT, is_major | 100 % |
| ragged/compound/dGf_cov_factor | input | float32 | 4096 x 590 | kJ/mol | U: the covariance of the reaction energies is (S U)(S U)^T; 0 where dGf0 is unknown | 100 % |
| node/reaction/dGm_best | input | float32 | 12685 | kJ/mol | own estimate, otherwise the published one with an error below 100 kJ/mol; PAH and QDPR are unknown | 62.15 % |
| node/reaction/dGm_best_sd | input | float32 | 12685 | kJ/mol | own estimate, otherwise the published one with an error below 100 kJ/mol; PAH and QDPR are unknown | 62.15 % |
| node/reaction/dGm_best_source_code | input | int64 | 12685 | code | origin of dGm_best (labels in vocab; 0 = unknown) | 100 % |
| node/reaction/flux_mean | target | float32 | 12685 x 59 | mmol/gDW/h | summary of the draws of each run (columns: runs; quantiles 5, 25, 50, 75, 95 %) | 100 % |
| node/reaction/flux_sd | target | float32 | 12685 x 59 | mmol/gDW/h | summary of the draws of each run (columns: runs; quantiles 5, 25, 50, 75, 95 %) | 100 % |
| node/reaction/p_forward | target | float32 | 12685 x 59 | share | share of the draws of each run with flux above 1e-9 in that direction | 100 % |
| node/reaction/p_reverse | target | float32 | 12685 x 59 | share | share of the draws of each run with flux above 1e-9 in that direction | 100 % |
| node/reaction/flux_quantiles | target | float32 | 12685 x 59 x 5 | mmol/gDW/h | summary of the draws of each run (columns: runs; quantiles 5, 25, 50, 75, 95 %) | 100 % |
| node/reaction/flux_ess | target | float32 | 12685 x 59 |  | effective draws and R-hat of the flux in each run; unknown where nothing moves | 38.43 % |
| node/reaction/flux_rhat | target | float32 | 12685 x 59 |  | effective draws and R-hat of the flux in each run; unknown where nothing moves | 38.43 % |
| node/reaction/lb_run | condition | float64 | 12685 x 59 | mmol/gDW/h | bounds given to the sampler in each run (columns: runs); they tell healthy from PKU by themselves; unknown where the network of the run lacks the reaction | 100 % |
| node/reaction/ub_run | condition | float64 | 12685 x 59 | mmol/gDW/h | bounds given to the sampler in each run (columns: runs); they tell healthy from PKU by themselves; unknown where the network of the run lacks the reaction | 100 % |
| node/reaction/is_active | target | bool | 12685 |  | carries flux in some draw of some run | 100 % |
| node/reaction/in_loop | target | bool | 12685 |  | can run in a loop in some run: its flux was set to the smallest equivalent one, except in the runs with a total_flux_cap | 100 % |
| node/reaction/is_input | info | bool | 12685 |  | its flux was fixed beforehand in some run of the liver, to a narrow window around one value; for HepG2, which has others, see is_input_run | 100 % |
| node/reaction/is_input_run | info | bool | 12685 x 59 |  | its flux was fixed beforehand in each run, to a narrow window around one value (columns: runs): there it is not a prediction | 100 % |
| node/reaction/status_run | target | int8 | 12685 x 59 | code | why the reaction can or cannot carry flux in each run (labels in vocab); one of the labels is read from the draws | 100 % |
| fluxes/run_<run_id>.safetensors:flux | target | float32 |  | mmol/gDW/h | draws x active_rows, loops removed (kept in the runs with a total_flux_cap); every other reaction is exactly 0 | 100 % |
| fluxes/run_<run_id>.safetensors:flux_uniform | target | float32 |  | mmol/gDW/h | uniform draws of uniform_rows, before loops were removed; empty in the runs with a total_flux_cap | 100 % |
| fluxes/run_<run_id>.safetensors:active_rows | info | int64 |  |  | rows of the reaction nodes; number of reactions | 100 % |
| fluxes/run_<run_id>.safetensors:uniform_rows | info | int64 |  |  | rows of the reaction nodes; number of reactions | 100 % |
| fluxes/run_<run_id>.safetensors:num_reactions | info | int64 |  |  | rows of the reaction nodes; number of reactions | 100 % |
