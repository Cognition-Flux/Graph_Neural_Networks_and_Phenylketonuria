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
| node/metabolite/charge | input | float32 | 8349 | elementary charge | net charge in the model, used in the balances | 100 % |
| node/metabolite/degree | input | int64 | 8349 | reactions | reactions in which the metabolite takes part | 100 % |
| node/compound/charge | input | float32 | 4096 | elementary charge | net charge in the model, the same in every compartment | 100 % |
| node/compound/has_formula | input | bool | 4096 |  | the release gives a formula | 100 % |
| node/compound/formula_conflict | input | bool | 4096 |  | the formula is not the same in all its compartments | 100 % |
| node/compound/smiles_conflict | input | bool | 4096 |  | the SMILES is not the same in all its compartments | 100 % |
| node/compound/is_generic | input | float32 | 4096 |  | the formula has an unspecified group R, X or Y | 99.83 % |
| node/compound/n_carbon | input | float32 | 4096 | atoms | carbon atoms of the formula, without those of an unspecified group; unknown if only such a group could hold them. Use log1p | 98.51 % |
| node/compound/n_heavy_formula | input | float64 | 4096 | atoms | atoms other than hydrogen in the formula. Use log1p | 99.83 % |
| node/compound/mw_formula | input | float64 | 4096 | Da | mass of the formula; without the unspecified groups when is_generic. Use log1p | 99.83 % |
| node/compound/charge_sign | input | int8 | 4096 |  | sign of the charge: -1, 0 or 1 | 100 % |
| node/compound/n_compartments | input | int64 | 4096 | compartments | compartments in which the compound exists | 100 % |
| node/compound/is_currency | input | bool | 4096 |  | cofactor or small ion that links everything; the list is a judgement | 100 % |
| node/compound/n_reactions | input | int32 | 4096 | reactions | reactions in which the compound takes part, in any compartment | 100 % |
| node/reaction/lb | input | float64 | 12685 | mmol/gDW/h | lower bound of the release | 100 % |
| node/reaction/ub | input | float64 | 12685 | mmol/gDW/h | upper bound of the release | 100 % |
| node/reaction/is_added | input | bool | 12685 |  | added by this study: not in Human-GEM | 100 % |
| node/reaction/objective | input | float32 | 12685 |  | coefficient of the reaction in the objective of the release | 99.94 % |
| node/reaction/confidence_score | input | float32 | 12685 |  | score of the curators of the release, 2 or 4; 0 in the source is read as not evaluated | 0.39 % |
| node/reaction/spontaneous | input | float32 | 12685 |  | needs no enzyme, according to the release | 99.94 % |
| node/reaction/reversible | input | float32 | 12685 |  | the release allows both directions: lb < 0 < ub | 99.94 % |
| node/reaction/n_substrates | input | float32 | 12685 | metabolites | metabolites with a negative coefficient | 99.94 % |
| node/reaction/n_products | input | float32 | 12685 | metabolites | metabolites with a positive coefficient | 99.94 % |
| node/reaction/n_compartments | input | float32 | 12685 | compartments | compartments of its metabolites | 99.94 % |
| node/reaction/mass_known | input | float32 | 12685 |  | every metabolite of the reaction has a formula | 99.94 % |
| node/reaction/mass_balanced | input | float32 | 12685 |  | every metabolite has a formula, and each element and group balances | 99.94 % |
| node/reaction/mass_residual_da | input | float32 | 12685 | Da per reaction | mass of the products minus the substrates; unknown when a formula is missing | 99.85 % |
| node/reaction/charge_residual | input | float32 | 12685 | elementary charge per reaction | charge of the products minus the substrates | 99.94 % |
| node/reaction/dGm_release | input | float32 | 12685 | kJ/mol | transformed reaction energy with every reactant at 1 mM, as published with the model | 28.25 % |
| node/reaction/dGm_release_sd | input | float32 | 12685 | kJ/mol | standard error of dGm_release, as published | 28.25 % |
| node/reaction/dGm_release_usable | input | float32 | 12685 |  | dGm_release_sd is below 1,000 kJ/mol | 28.25 % |
| node/reaction/gpr_id | info | float32 | 12685 | row | number k of the gene rule: its tree is in rows tree_ptr[k] to tree_ptr[k + 1] - 1 of ragged/gpr/tree | 59.22 % |
| node/reaction/n_isozymes | input | float32 | 12685 | enzymes | enzymes that can catalyse the reaction, each on its own | 99.94 % |
| node/protein/n_genes | input | int64 | 2852 | genes | genes with this accession | 100 % |
| node/enzyme/n_subunits | input | int64 | 2913 | genes | different genes that the enzyme needs together | 100 % |
| node/enzyme/n_reactions | input | int64 | 2913 | reactions | reactions that the enzyme catalyses | 100 % |
| node/compound/elements | input | float64 | 4096 x 25 | atoms | atoms of each element, and unspecified groups R, X and Y (columns: elements). Use log1p | 99.83 % |
| node/metabolite/elements | input | float64 | 8349 x 25 | atoms | atoms of each element, and unspecified groups R, X and Y (columns: elements). Use log1p | 99.92 % |
| node/metabolite/n_carbon | input | float32 | 8349 | atoms | carbon atoms of the formula, without those of an unspecified group; unknown if only such a group could hold them. Use log1p | 99.04 % |
| node/reaction/compartment_flags | input | float32 | 12685 x 9 |  | one column per compartment (labels in vocab): 1 if some metabolite of the reaction is there | 99.94 % |
| node/reaction/element_residual | input | float32 | 12685 x 25 | atoms per reaction | atoms of the products minus the substrates (columns: elements); unknown when a formula is missing | 99.85 % |
| node/reaction/lb_refined | input | float64 | 12685 | mmol/gDW/h | lower bound after the corrections, before the liver setting | 100 % |
| node/reaction/ub_refined | input | float64 | 12685 | mmol/gDW/h | upper bound after the corrections, before the liver setting | 100 % |
| node/reaction/type_code | input | int64 | 12685 | code | kind of reaction (labels in vocab; 0 = unknown) | 100 % |
| node/reaction/sbo_code | input | int64 | 12685 | code | term of the Systems Biology Ontology (labels in vocab; 0 = unknown) | 100 % |
| edge/metabolite/substrate_of/reaction/edge_index | input | int64 | 2 x 26964 |  | row 0: the metabolite; row 1: the reaction that uses it | 100 % |
| edge/metabolite/substrate_of/reaction/stoich | input | float64 | 26964 | molecules per reaction | negative entry of the stoichiometric matrix S: minus the molecules used when the reaction runs once | 100 % |
| edge/metabolite/substrate_of/reaction/position | info | int16 | 26964 |  | place of the metabolite in the equation of the model file, from 0; 0 in the added reactions | 100 % |
| edge/reaction/produces/metabolite/edge_index | input | int64 | 2 x 27015 |  | row 0: the reaction; row 1: the metabolite that it makes | 100 % |
| edge/reaction/produces/metabolite/stoich | input | float64 | 27015 | molecules per reaction | positive entry of S: the molecules made when the reaction runs once | 100 % |
| edge/reaction/produces/metabolite/position | info | int16 | 27015 |  | place of the metabolite in the equation of the model file, from 0; 0 in the added reactions | 100 % |
| edge/reaction/enters/constraint/edge_index | input | int64 | 2 x 37 |  | row 0: the reaction; row 1: the total that it enters | 100 % |
| edge/reaction/enters/constraint/stoich | input | float64 | 37 | per reaction | coefficient of a flux in a linear total; the flux of the total itself has -1 | 100 % |
| edge/enzyme/catalyses/reaction/edge_index | input | int64 | 2 x 22112 |  | row 0: the enzyme; row 1: a reaction that it alone can catalyse | 100 % |
| edge/gene/part_of/enzyme/edge_index | input | int64 | 2 x 6783 |  | row 0: the gene; row 1: an enzyme that needs it | 100 % |
| edge/gene/encodes/protein/edge_index | input | int64 | 2 x 2864 |  | row 0: the gene; row 1: its protein | 100 % |
| edge/reaction/belongs_to/subsystem/edge_index | input | int64 | 2 x 12677 |  | row 0: the reaction; row 1: its pathway | 100 % |
| edge/metabolite/form_of/compound/edge_index | input | int64 | 2 x 8349 |  | row 0: the metabolite; row 1: its compound | 100 % |
| edge/metabolite/located_in/compartment/edge_index | input | int64 | 2 x 8349 |  | row 0: the metabolite; row 1: its compartment | 100 % |
| edge/gene/encodes/protein/shared_accession | input | bool | 2864 |  | the UniProt accession belongs to several genes | 100 % |
| ragged/gpr/tree_ptr | info | int64 | 1878 | row | pointers per gene rule into tree | 100 % |
| ragged/gpr/tree | input | int32 | 7732 x 3 |  | one row per element of a rule: kind (gene, and, or; labels in vocab), row of the gene or -1, row of the parent inside the rule or -1 | 100 % |
| ragged/reaction/pmid_ptr | info | int64 | 12686 | row | pointers per reaction into pmid | 100 % |
| ragged/reaction/pmid | info | int64 | 14039 |  | PubMed identifiers of the articles cited for the reaction | 100 % |
| node/gene/hpa_ntpm | input | float32 | 2859 x 51 | nTPM | messenger RNA of the gene in 51 tissues (columns: tissues in vocab) | 99.89 % |
| node/gene/liver_ntpm | input | float32 | 2859 | nTPM | messenger RNA of the gene in liver: the column that closes reactions in the liver setting | 99.93 % |
| node/compound/geometry | input | float32 | 4096 | code | how the coordinates were made: 0 none, 1 single atom, 2 MMFF94s, 3 UFF, 4 embedding only (unreliable) | 81.98 % |
| node/compound/converged | input | float32 | 4096 |  | 1 = the relaxation of the coordinates finished; 0 also for structures only embedded or without coordinates | 81.98 % |
| node/compound/stereo_kept | input | float32 | 4096 |  | the coordinates have the stereochemistry of the SMILES | 81.54 % |
| node/compound/mw_structure | input | float32 | 4096 | Da | average mass of the structure; unknown with an R group | 72.14 % |
| node/compound/exact_mass | input | float32 | 4096 | Da | mass of the structure with the most common isotopes; unknown with an R group | 72.14 % |
| node/compound/logp_neutral | input | float32 | 4096 |  | Crippen estimate of log10 of the partition between octanol and water, for the neutral form; unknown with an R group | 72.14 % |
| node/compound/n_carbon_structure | input | float32 | 4096 | atoms | carbon atoms of the structure | 81.98 % |
| node/compound/n_heavy_structure | input | float32 | 4096 | atoms | atoms of the structure other than hydrogen | 81.98 % |
| node/compound/structure_charge | input | float32 | 4096 | elementary charge | net charge of the structure | 81.98 % |
| node/compound/tpsa | input | float32 | 4096 | square angstrom | topological polar surface area | 81.98 % |
| node/compound/hbd | input | float32 | 4096 | groups | hydrogen bond donors | 81.98 % |
| node/compound/hba | input | float32 | 4096 | groups | hydrogen bond acceptors | 81.98 % |
| node/compound/rotatable | input | float32 | 4096 | bonds | bonds that turn freely | 81.98 % |
| node/compound/rings | input | float32 | 4096 | rings | rings of the structure | 81.98 % |
| node/compound/aromatic_rings | input | float32 | 4096 | rings | rings that RDKit counts as aromatic | 81.98 % |
| node/compound/fsp3 | input | float32 | 4096 | share | share of the carbon atoms that are sp3 | 81.98 % |
| node/compound/stereo_centres | input | float32 | 4096 | atoms | stereocentres, phosphorus not counted | 81.98 % |
| node/compound/stereo_undefined | input | float32 | 4096 | atoms | stereocentres whose configuration the SMILES does not give | 81.98 % |
| node/compound/morgan | input | uint8 | 4096 x 256 | bits | Morgan fingerprint, radius 2, with chirality: 2,048 bits packed in 256 bytes, the highest bit first | 81.98 % |
| ragged/compound/atom_ptr | info | int64 | 4097 | row | pointers per compound into the arrays of atoms | 100 % |
| ragged/compound/atom_feat | input | int16 | 214213 x 7 | see vocab | atomic number (0 = an unspecified group), formal charge, aromatic, hybridisation, chirality, hydrogens, stands for a group | 100 % |
| ragged/compound/atom_pos | input | float32 | 214213 x 3 | angstrom | coordinates of a computed conformer, not a measured structure; NaN, without a mask, when geometry is 0 | 100 % |
| ragged/compound/atom_partial_charge | input | float32 | 214213 | elementary charge | MMFF94s partial charge; NaN, without a mask, when the force field lacks an atom | 100 % |
| ragged/compound/bond_ptr | info | int64 | 4097 | row | pointers per compound into the arrays of bonds | 100 % |
| ragged/compound/bond_ends | input | int32 | 216724 x 2 |  | the two atoms of the bond, numbered from 0 inside the compound | 100 % |
| ragged/compound/bond_feat | input | int8 | 216724 x 4 | see vocab | order, stereochemistry, conjugated, in a ring | 100 % |
| node/protein/served | input | bool | 2852 |  | UniProt still has the entry | 100 % |
| node/protein/reviewed | input | float32 | 2852 |  | the entry was reviewed by the curators of UniProt | 99.96 % |
| node/protein/annotation_score | input | float32 | 2852 | 1 to 5 | how much is known about the protein, according to UniProt | 99.96 % |
| node/protein/length | input | float32 | 2852 | residues | length of the sequence | 99.96 % |
| node/protein/mass_da | input | float32 | 2852 | Da | mass of the chain computed from the sequence | 99.96 % |
| node/protein/n_pdb | input | float32 | 2852 | entries | measured structures in the Protein Data Bank | 99.96 % |
| node/protein/has_structure | input | bool | 2852 |  | there is a predicted model with exactly the sequence of the entry | 100 % |
| node/protein/plddt_mean | input | float32 | 2852 | 0 to 100 | mean confidence (pLDDT) over the residues of the model | 98.42 % |
| node/protein/emb_prott5 | input | float16 | 2852 x 1024 |  | ProtT5 vector of the sequence, mean over its residues; unknown for 6 proteins | 99.79 % |
| ragged/protein/residue_ptr | info | int64 | 2853 | row | pointers per protein into the arrays of residues | 100 % |
| ragged/protein/residue_xyz | input | float32 | 1554283 x 5 x 3 | angstrom | predicted coordinates of N, CA, C, O and CB of each residue; CB of glycine is NaN, without a mask | 100 % |
| ragged/protein/residue_plddt | input | float32 | 1554283 | 0 to 100 | confidence (pLDDT) of each residue | 100 % |
| ragged/protein/residue_aa | input | uint8 | 1554283 | code | amino acid of each residue (labels in vocab) | 100 % |
| ragged/experimental/residue_xyz | input | float32 | 3369 x 5 x 3 | angstrom | measured coordinates of N, CA, C, O and CB in structures of PAH; NaN, without a mask, where there is no atom | 100 % |
| ragged/experimental/residue_b_factor | input | float32 | 3369 | square angstrom | B factor of the residue: how blurred it is. The opposite of a confidence | 100 % |
| ragged/experimental/residue_aa | input | uint8 | 3369 | code | amino acid of each residue (labels in vocab) | 100 % |
| ragged/experimental/residue_number | input | int64 | 3369 |  | number of the residue in the sequence, from 1 | 100 % |
| ragged/experimental/residue_ptr | info | int64 | 9 | row | pointers per chain of the table experimental_structure | 100 % |
| node/compound/eq_similarity | input | float32 | 4096 |  | 1 = the same molecule; below 1 = Tanimoto similarity of the isomer used in its place | 38.43 % |
| node/compound/dGf0 | input | float32 | 4096 | kJ/mol | energy of formation of the reference form, before the conditions of a compartment | 38.43 % |
| node/compound/dGf0_sd | input | float32 | 4096 | kJ/mol | standard error of dGf0 | 38.43 % |
| node/compound/dGf0_unspanned | input | float32 | 4096 |  | length of the part of the compound that no measurement determines; it must cancel in a reaction | 38.43 % |
| node/compound/z_major_pH7 | input | float32 | 4096 | elementary charge | charge of the main form at pH 7 | 38.43 % |
| node/metabolite/dGf_prime | input | float32 | 8349 | kJ/mol | transformed energy of formation at the pH and ionic strength of the compartment | 45 % |
| node/metabolite/mean_bound_H | input | float32 | 8349 | protons per molecule | mean number of hydrogens over the forms present in the compartment | 45 % |
| node/metabolite/mean_bound_Mg | input | float32 | 8349 | ions per molecule | mean number of magnesium ions bound, over the forms present in the compartment | 45 % |
| node/metabolite/mean_charge | input | float32 | 8349 | elementary charge | mean charge over the forms present in the compartment; not the charge of the model | 45 % |
| node/reaction/dG0_prime | input | float32 | 12685 | kJ/mol | transformed reaction energy with every reactant at 1 M, at the pH, ionic strength and potential of each compartment, 298.15 K | 54.99 % |
| node/reaction/dGm_prime | input | float32 | 12685 | kJ/mol | transformed reaction energy with every reactant at 1 mM, in the conditions of dG0_prime | 54.99 % |
| node/reaction/dG_sd | input | float32 | 12685 | kJ/mol | standard error of the estimate | 54.99 % |
| node/reaction/dG_min | input | float32 | 12685 | kJ/mol | least energy for concentrations from 1 uM to 10 mM, less 1.96 standard errors | 54.99 % |
| node/reaction/dG_max | input | float32 | 12685 | kJ/mol | greatest energy for concentrations from 1 uM to 10 mM, plus 1.96 standard errors | 54.99 % |
| node/reaction/dG_proton_term | input | float32 | 12685 | kJ/mol | part of dG0_prime due to protons in places of different pH; 0 inside one compartment | 54.99 % |
| node/reaction/dG_electric_term | input | float32 | 12685 | kJ/mol | part of dG0_prime due to charge that crosses a potential; 0 inside one compartment | 54.99 % |
| node/reaction/log10_Keq | input | float32 | 12685 |  | decimal logarithm of the apparent equilibrium constant | 54.99 % |
| node/reaction/ln_gamma | input | float32 | 12685 |  | natural logarithm of the reversibility index at 1 mM: far from 0 the direction is fixed | 54.88 % |
| node/reaction/dG_flag_bound_cofactor | input | float32 | 12685 |  | FAD, FMN or ubiquinone takes part: the estimate treats it as free in water. Do not fix a direction with it | 99.94 % |
| node/reaction/dG_flag_proxy | input | float32 | 12685 |  | an isomer stands in for a compound that changes. Do not fix a direction with it | 99.94 % |
| node/reaction/charge_moved | input | float32 | 12685 x 9 | elementary charge per reaction | sum of charge times coefficient over the metabolites of each compartment (columns: compartment_flags); 0 inside one compartment | 54.99 % |
| node/compartment/conditions | input | float32 | 9 x 3 | pH; M; mV | pH, ionic strength and electric potential relative to the cytosol, used for the energies | 100 % |
| ragged/compound/pka_ptr | info | int64 | 4097 | row | pointers per compound into pka | 100 % |
| ragged/compound/pka | input | float32 | 4779 | pKa | acid constants of the compound | 100 % |
| ragged/compound/microspecies_ptr | info | int64 | 4097 | row | pointers per compound into microspecies | 100 % |
| ragged/compound/microspecies | input | float32 | 7150 x 5 | see columns | one row per form: charge, hydrogens, magnesium ions, energy relative to the reference form over RT, 1 for the main form at pH 7 | 100 % |
| ragged/compound/dGf_cov_factor | input | float32 | 4096 x 590 | kJ/mol | row U_c of each compound: the covariance of two reaction energies with coefficients a and b is (sum_c a_c U_c) . (sum_c b_c U_c); 0 where dGf0 is unknown | 100 % |
| node/reaction/dGm_best | input | float32 | 12685 | kJ/mol | energy at 1 mM: dGm_prime where it exists, otherwise dGm_release if its error is below 100 kJ/mol | 62.15 % |
| node/reaction/dGm_best_sd | input | float32 | 12685 | kJ/mol | standard error of dGm_best | 62.15 % |
| node/reaction/dGm_best_source_code | input | int64 | 12685 | code | origin of dGm_best: own or release (labels in vocab; 0 = unknown) | 100 % |
| node/reaction/flux_mean | target | float32 | 12685 x 59 | mmol/gDW/h | mean of the draws of each run (columns: runs) | 100 % |
| node/reaction/flux_sd | target | float32 | 12685 x 59 | mmol/gDW/h | standard deviation of the draws of each run (columns: runs) | 100 % |
| node/reaction/p_forward | target | float32 | 12685 x 59 | share | share of the draws with a flux above 1e-9 (columns: runs) | 100 % |
| node/reaction/p_reverse | target | float32 | 12685 x 59 | share | share of the draws with a flux below -1e-9 (columns: runs) | 100 % |
| node/reaction/flux_quantiles | target | float32 | 12685 x 59 x 5 | mmol/gDW/h | quantiles of the draws of each run (axis 1: runs; axis 2: 5, 25, 50, 75 and 95 %) | 100 % |
| node/reaction/flux_ess | target | float32 | 12685 x 59 | draws | effective number of independent draws (columns: runs); unknown for a flux that never moves, for a remade loop flux that fewer than 1 % of the draws use, and for the totals of HepG2 | 38.43 % |
| node/reaction/flux_rhat | target | float32 | 12685 x 59 |  | convergence factor R-hat, 1 when the chains agree (columns: runs); unknown where flux_ess is | 38.43 % |
| node/reaction/lb_run | condition | float64 | 12685 x 59 | mmol/gDW/h | lower bound given to the sampler (columns: runs); with ub_run it tells healthy from PKU by itself; unknown where the network of the run lacks the reaction | 100 % |
| node/reaction/ub_run | condition | float64 | 12685 x 59 | mmol/gDW/h | upper bound given to the sampler (columns: runs); with lb_run it tells healthy from PKU by itself; unknown where the network of the run lacks the reaction | 100 % |
| node/reaction/is_active | target | bool | 12685 |  | carries flux in some draw of some run | 100 % |
| node/reaction/in_loop | target | bool | 12685 |  | can run in a loop in some run: its flux was set to the smallest equivalent one, except in the runs with a total_flux_cap | 100 % |
| node/reaction/is_input | info | bool | 12685 |  | held in a narrow window in some run of the liver; for HepG2, which has others, see is_input_run | 100 % |
| node/reaction/is_input_run | info | bool | 12685 x 59 |  | the flux was held in a narrow window around one value in that run (columns: runs): there it is not a prediction | 100 % |
| node/reaction/status_run | target | int8 | 12685 x 59 | code | why the reaction can or cannot carry flux in each run (labels in vocab); code 6 is read from the draws | 100 % |
| fluxes/run_<run_id>.safetensors:flux | target | float32 |  | mmol/gDW/h | draws x active_rows, loops removed (kept in the runs with a total_flux_cap); every other reaction is exactly 0 | 100 % |
| fluxes/run_<run_id>.safetensors:flux_uniform | target | float32 |  | mmol/gDW/h | uniform draws of uniform_rows, before loops were removed; empty in the runs with a total_flux_cap | 100 % |
| fluxes/run_<run_id>.safetensors:active_rows | info | int64 |  | row | reaction of each column of flux; the same in every run | 100 % |
| fluxes/run_<run_id>.safetensors:uniform_rows | info | int64 |  | row | reaction of each column of flux_uniform | 100 % |
| fluxes/run_<run_id>.safetensors:num_reactions | info | int64 |  | reactions | number of reaction nodes | 100 % |
