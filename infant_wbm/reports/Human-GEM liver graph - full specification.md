# The Human-GEM liver graph: full specification

This file defines the final result of the Human-GEM sampling project: a graph of human metabolism that carries simulated reaction rates of a liver after a night of fasting, healthy and with phenylketonuria (PKU). It says what the object is, element by element, and how each number in it was produced.

Three words are used throughout. A **flux** is the rate of one reaction, in mmol per gram of dry liver and hour. A **run** is one simulated liver: one set of limits on the fluxes and one random seed. A **draw** is one complete set of fluxes taken at random from all the sets that the limits allow.

| If you want | Read |
|---|---|
| the object in one page | [1](#1-the-object-at-a-glance) |
| symbols, units, data types, placeholders | [2](#2-notation-units-data-types-and-placeholders) |
| where the data come from | [3](#3-data-sources) |
| the network, genes and limits | [4](#4-the-network), [5](#5-genes-gene-rules-enzymes-and-expression), [6](#6-the-limits-of-the-fluxes) |
| the algorithms, with pseudocode | [7](#7-preparing-the-polytope), [8](#8-the-sampler), [9](#9-removing-loops), [10](#10-the-checks-of-a-run), [11](#11-runs-files-and-the-chain-of-hashes) |
| the graph and what each node carries | [12](#12-the-graph), [13](#13-chemistry-of-the-compounds), [14](#14-thermodynamics), [15](#15-proteins-and-their-structures), [16](#16-texts-ontologies-and-diseases) |
| how to use it for learning | [17](#17-using-the-graph-for-learning) |
| evidence that it is right | [18](#18-the-checks-of-the-graph), [19](#19-analyses), [20](#20-results) |
| what it rests on and where it stops | [21](#21-assumptions), [22](#22-limits) |
| how to rebuild it and what must come out | [23](#23-how-to-rebuild-it), [24](#24-what-a-rebuilt-object-must-show) |
| complete lists | [appendices A to H](#appendix-a-the-table-of-limits) |

**How the numbers got here.** `scripts/specification_human_gem.py` writes this file. Tables come from the frozen inputs, the saved runs and the graph; the text is in `scripts/specification_human_gem/`. With `--check` the script reports whether this file still agrees with the data. Equations are numbered (E1), (E2) and so on, algorithms (A1), (A2), and assumptions (H1), (H2).

**Two companions.** `reports/Sampling Human-GEM - healthy and PKU liver.md` discusses the results. `reports/Sampling Human-GEM - data dictionary of the graph.md` is the short card that travels with the graph.

**One warning before any number.** The PKU liver was made from the healthy one by changing six limits that we chose from published values. What the graph shows about PKU follows from those six changes and from the balances of mass. It is a consistent picture, not a discovery and not patient data.

## 1. The object at a glance

### 1.1 Formal definition

The result is a directed graph with several types of nodes and edges, together with the simulated states of the network:

```math
\mathcal{G} = \bigl(\mathcal{V},\ \mathcal{E},\ X,\ M,\ \mathcal{R},\ \{(l^{r},u^{r},F^{r})\}_{r\in\mathcal{R}},\ \mathcal{T}\bigr)
\qquad\text{(E1)}
```

| Symbol | What it is | Size | Section |
|---|---|---|---|
| 𝒱 = ⋃ 𝒱_τ | nodes of 9 types τ | 33,914 nodes | [12](#12-the-graph) |
| ℰ = ⋃ ℰ_ρ | edges of 9 relations ρ, each an array 2 × E_ρ of node numbers | 115,150 edges | [12](#12-the-graph) |
| X | attributes of nodes and edges: numbers, vectors, structures | 506 attributes, all described in [appendix D](#appendix-d-dictionary-of-the-tensors) and [E](#appendix-e-dictionary-of-the-tables) | 12 to 16 |
| M | masks: M = 1 where a number is known | one per attribute with unknown values | [2.6](#26-placeholders) |
| ℛ | the runs | 59 | [11](#11-runs-files-and-the-chain-of-hashes) |
| l^r, u^r | lower and upper limit of every flux in run r | vectors of 12,685 | [6](#6-the-limits-of-the-fluxes) |
| F^r | the draws of run r, loops removed | matrix of 10,240 × 12,685, of which 8,483 columns are stored | [8](#8-the-sampler), [9](#9-removing-loops) |
| 𝒯 | tables of identifiers, texts and records | 26 tables | [16](#16-texts-ontologies-and-diseases) |

**The central statement.** For run r let S be the stoichiometric matrix. The feasible fluxes form a bounded convex set, a polytope:

```math
\mathcal{P}_r=\{\,v\in\mathbb{R}^{n}\ :\ S\,v=0,\quad l^{r}\le v\le u^{r}\,\},\qquad n=12{,}685
\qquad\text{(E2)}
```

Row q of the uniform sample V^r is a draw from the uniform law on it, which gives equal volumes equal probability:

```math
v^{(q)}\sim\mathrm{Uniform}(\mathcal{P}_r),\qquad q=0,\dots,10{,}239,\qquad \dim\mathcal{P}_r=2{,}722\ \text{ for the liver}
\qquad\text{(E3)}
```

F^r is V^r after the internal loops were replaced by the smallest equivalent fluxes (E34). Fluxes outside loops are the same in both. Inside loops F^r is a function of the uniform draw, not a uniform sample.

### 1.2 The main arrays

| Array | Symbol | Shape | Type | Where |
|---|---|---|---|---|
| Stoichiometric matrix of the liver | S | 8,354 × 12,685, sparse, 54,016 nonzeros | float64 | `edge/metabolite/substrate_of/reaction/stoich`, `edge/reaction/produces/metabolite/stoich`, `edge/reaction/enters/constraint/stoich` |
| Limits per run | l, u | 12,685 × 59 each | float64 | `node/reaction/lb_run`, `ub_run` |
| Draws, loops removed | F | 10,240 × 8,483 per run | float32 | `fluxes/run_<run_id>.safetensors`, `flux` |
| Uniform draws of the reactions that can loop | V on the loops | 10,240 × 1,815 per liver run, 1,982 in HepG2, 0 with a total cap | float32 | same file, `flux_uniform` |
| Mean, standard deviation | μ, σ | 12,685 × 59 each | float32 | `node/reaction/flux_mean`, `flux_sd` |
| Quantiles 5, 25, 50, 75, 95 % | Q | 12,685 × 59 × 5 | float32 | `node/reaction/flux_quantiles` |
| Reason why a flux is or is not possible | status | 12,685 × 59 | int8 | `node/reaction/status_run` |
| Atoms per compound | A | 4,096 × 25 | float64 | `node/compound/elements` |
| Atoms of the molecules, features and coordinates | – | 214,213 × 7 and × 3 | int16, float32 | `ragged/compound/atom_feat`, `atom_pos` |
| Residues of the proteins | – | 1,554,283 × 5 × 3 | float32 | `ragged/protein/residue_xyz` |
| Protein sequence vectors | – | 2,852 × 1,024 | float16 | `node/protein/emb_prott5` |
| Factor of the covariance of formation energies | U_c | 4,096 × 590 | float32 | `ragged/compound/dGf_cov_factor` |

### 1.3 Files

The bundle is a folder of 25.1 GB named `humangem-liver-pku-graph-v2`. In this repository's data folder it is at `results/human_gem_sampling/v2/graph/`. It is not in git, because of its size.

| File | Files | Bytes | Contents |
| --- | --- | --- | --- |
| `graph.safetensors` | 1 | 67,905,026 | node attributes, edges, masks, bounds and flux summaries of every run |
| `structures.safetensors` | 1 | 110,391,546 | atoms and bonds of the compounds, residues of the proteins, measured PAH structures |
| `detail.safetensors` | 1 | 10,216,788 | gene-rule trees, microspecies, pKa, covariance factors, literature |
| `fluxes/*.safetensors` | 59 | 24,769,553,192 | the draws: one file per run |
| `tables/*.parquet` | 26 | 11,689,349 | identifiers, texts and records, one row per item |
| `pyg/hetero_data.pt` | 1 | 73,440,556 | the same graph as a PyTorch Geometric `HeteroData` |
| `schema.json` | 1 | 189,111 | name, type, shape, unit, meaning, role, source and licence of every attribute |
| `load_bundle.py` | 1 | 19,766 | opens the bundle without this repository |
| `croissant.json` | 1 | 168,239 | description for dataset tools (Croissant) |
| `README.md` | 1 | 31,193 | card and data dictionary |
| `LICENSES.md` | 1 | 2,888 | terms of every source |
| `checksums.sha256` | 1 | 23,217 | SHA-256 of every other file |
| `source/**/*` | 122 | 73,220,400 | the files of the Human-GEM release that the graph was read from |

### 1.4 Nodes

| Node type τ | Nodes n_τ | Tensors | First identifier | One node is |
| --- | --- | --- | --- | --- |
| `metabolite` | 8,349 | 14 | `MAM00001c` | a chemical species in one compartment |
| `compound` | 4,096 | 66 | `MAM00001` | a chemical species, in whatever compartment |
| `reaction` | 12,685 | 90 | `MAR00001` | a column of S: one flux |
| `gene` | 2,859 | 4 | `ENSG00000000419` | a human gene of the release |
| `protein` | 2,852 | 17 | `O60762` | a UniProt entry |
| `enzyme` | 2,913 | 2 | `ENZ00001` | a set of genes that act together |
| `constraint` | 5 | 0 | `CON1` | a balance that adds fluxes into a total |
| `compartment` | 9 | 1 | `c` | a place in the cell |
| `subsystem` | 146 | 0 | `Acylglycerides metabolism` | a pathway name of the release |

### 1.5 Edges

Every relation runs in one direction only. `load_bundle.py` adds the reverse relations on request, which gives 18.

| Edge type (from, relation, to) | Edges | Attributes |
| --- | --- | --- |
| (`enzyme`, `catalyses`, `reaction`) | 22,112 | – |
| (`gene`, `encodes`, `protein`) | 2,864 | `shared_accession` |
| (`gene`, `part_of`, `enzyme`) | 6,783 | – |
| (`metabolite`, `form_of`, `compound`) | 8,349 | – |
| (`metabolite`, `located_in`, `compartment`) | 8,349 | – |
| (`metabolite`, `substrate_of`, `reaction`) | 26,964 | `position`, `stoich` |
| (`reaction`, `belongs_to`, `subsystem`) | 12,677 | – |
| (`reaction`, `enters`, `constraint`) | 37 | `stoich` |
| (`reaction`, `produces`, `metabolite`) | 27,015 | `position`, `stoich` |

### 1.6 From the sources to the object

| Stage | Takes | Gives | Code in `src/pku_wbm/` | Section |
|---|---|---|---|---|
| 1. Network | Human-GEM, 204 corrections, 8 added reactions | S, general limits | `liver/model.py` | [4](#4-the-network) |
| 2. Limits | 127 published or chosen limits, gene expression | l, u of 77 cases, frozen as instance `v2` | `liver/bounds.py`, `liver/build.py`, `liver/hepg2.py` | [6](#6-the-limits-of-the-fluxes) |
| 3. Preparation | S, l, u | dimension, a basis, a point well inside, with proof | `sampling/polytope.py` | [7](#7-preparing-the-polytope) |
| 4. Sampling | the basis | 10,240 draws per run | `sampling/sparse_chr.py`, `sampling/_sweeps.cpp` | [8](#8-the-sampler) |
| 5. Loops | draws | draws without loops | `sampling/loops.py` | [9](#9-removing-loops) |
| 6. Checks | draws | a valid run, or none | `sampling/diagnostics.py`, `campaign.py` | [10](#10-the-checks-of-a-run) |
| 7. Annotation | formulas, structures, sequences, energies, texts | attributes of nodes | `graph/core.py`, `compounds.py`, `proteins.py`, `thermo.py`, `describe.py` | 12 to 16 |
| 8. Bundle | stages 1 to 7 | the files of 1.3 | `graph/runs.py`, `graph/bundle.py`, `graph/pyg.py` | [12](#12-the-graph) |

## 2. Notation, units, data types and placeholders

### 2.1 Symbols

Counting starts at 0, as in the files. Vectors are columns. Inequalities between vectors hold entry by entry.

| Symbol | Meaning | Size or range |
|---|---|---|
| n, j | reactions; index of a reaction, a column of S | n = 12,685; j = 0 … n − 1 |
| m, i | rows of S: metabolites and totals; index of a row | m = 8,354; i = 0 … m − 1 |
| S | stoichiometric matrix, S_ij = molecules of i made (+) or used (−) when reaction j runs once | m × n |
| v | fluxes of one state | n |
| l, u | lower and upper limits | n each |
| 𝒫 | polytope {v : S v = 0, l ≤ v ≤ u} | dimension d = 2,722 in the liver |
| K, Z | reactions that can move; reactions proven to be always zero | \|K\| = 5,999; \|Z\| = 2,749 in the liver |
| N, t₀, z | basis of the null space, a fixed solution and the d free fluxes: v_K = t₀ + N z | \|K\| × d, \|K\|, d |
| G, g | groups of proportional fluxes; index of a group | G = 4,037 in the liver |
| x | flux of a group, scaled | G |
| T | table of a basis: how the G − d dependent groups follow from the d free ones | (G − d) × d |
| B | number of bases that a run mixes | 12 |
| C | chains of a run | 64 |
| Q, q | draws of a run; index of a draw | Q = 10,240; q = 0 … Q − 1 |
| ζ | room of a polytope: how far its best point stays from the limits, as a share of their width | 0 to 1 |
| J | reactions that can run in a loop with every exchange closed | 1,815 in the liver |
| σ | standard deviation | – |
| R̂, ESS | convergence factor; effective sample size | see (E36), (E37) |
| k | virtual person | p00 … p19 |
| ⌊·⌋ | rounding down | – |
| Φ⁻¹ | quantile function of the standard normal law | – |

### 2.2 Units and constants

| Quantity | Unit or value | Note |
|---|---|---|
| Flux, limit | mmol per gram of dry liver and hour, written mmol/gDW/h | the unit of every flux and limit in the files |
| Flux in the text | µmol/gDW/h = 10⁻³ mmol/gDW/h | easier to read for amino acids |
| Growth reaction of HepG2 | 1/h | the only flux with another unit |
| Totals LIV_… | mmol/gDW/h | sums of fluxes |
| Energy | kJ/mol | at 298.15 K |
| Coordinates | ångström, 10⁻¹⁰ m | – |
| Expression | nTPM, normalised transcripts per million | Human Protein Atlas |
| Body | 70 kg | assumption (H2) |
| Liver | 1,500 g wet; dry share 0.27; so 405 g dry | assumption (H2) |
| Blood through the liver | 1.5 L/min | caps the uptake of what plasma carries |
| No limit | 1,000 mmol/gDW/h | the cap that Human-GEM uses for "free" |
| 1 mmol/min in the whole liver | 60 / 405 = 0.148148 mmol/gDW/h | all other conversions are in 6.2 |

### 2.3 Data types

All binary numbers are little-endian and stored row by row (C order), as safetensors requires.

| Type | Bytes | Used for | Largest relative rounding |
|---|---|---|---|
| float64 | 8 | stoichiometry, limits, atoms and masses of formulas; all arithmetic of the sampler | 1.1·10⁻¹⁶ |
| float32 | 4 | draws, summaries, energies, coordinates | 6.0·10⁻⁸ |
| float16 | 2 | protein vectors, as UniProt gives them | 4.9·10⁻⁴ |
| int64, int32 | 8, 4 | node numbers, pointers, counts | exact |
| int16, int8, uint8 | 2, 1, 1 | atom and bond features, codes, amino acids, packed bits | exact |
| bool | 1 | masks and marks | exact |
| text | – | tables only, UTF-8 | – |

The draws are rounded to float32 when they are saved. That is why S v computed from the files is about 4·10⁻⁷ instead of the 3·10⁻¹⁰ of the calculation.

### 2.4 Identifiers

| Pattern | Example | Names |
|---|---|---|
| `MAR` + 5 digits | `MAR08539` | a reaction of Human-GEM |
| `LIV_…` | `LIV_AA` | one of the 8 reactions that this study adds ([4.4](#44-the-eight-added-reactions)) |
| `MAM` + 5 digits + letter | `MAM02724c` | a metabolite: compound `MAM02724` in compartment `c` |
| `MAM` + 5 digits | `MAM02724` | a compound, in any compartment |
| `ENSG` + 11 digits | `ENSG00000171759` | a gene, by its Ensembl identifier |
| UniProt accession | `P00439` | a protein |
| `ENZ` + 5 digits | `ENZ02382` | an enzyme: one set of genes that act together, numbered here |
| `CON` + digit | `CON2` | a balance that defines a total |
| one letter | `c`, `m` | a compartment |
| case | `p07_pku`, `avg_healthy` | person or variant, then condition |
| run | `avg_healthy_s1` | case, then seed |

The number of a node is its row in the table of its type. Reaction number j is also column j of S and row j of every `node/reaction/…` tensor.

### 2.5 Signs

1. S_ij < 0: reaction j uses metabolite i. S_ij > 0: it makes it.
2. v_j > 0: the reaction runs as its equation is written. v_j < 0: it runs backwards.
3. An **exchange** is a reaction with a single metabolite, outside the cell, with S_ij = −1. A positive flux is release into the blood, a negative one is uptake.
4. A reaction energy ΔG < 0 favours the direction in which the equation is written.
5. PKU minus healthy: a positive difference means more flux in PKU.

### 2.6 Placeholders

A placeholder stands where there is no value. Each has one meaning:

| Placeholder | Where | Means |
|---|---|---|
| NaN, with `<name>_mask` = false | any float attribute | unknown. The mask is true where the number is known. When all columns of a matrix are known together, the mask has one column |
| code 0 | attributes that end in `_code` | unknown. The other codes are in [appendix F](#appendix-f-labels-of-codes-and-columns) |
| −1 | `ragged/gpr/tree` | "no gene" in a row that is an operator, "no parent" in the root |
| R, X, Y | formulas; columns 22 to 24 of `elements` | a group of atoms that the release does not specify, such as a fatty acid chain |
| z = 0, `is_cap` = 1 | `ragged/compound/atom_feat` | the atom that stands for such a group in a structure |
| empty text or null | tables | the source has nothing |
| exact 0 | `flux` columns left out of `active_rows` | the reaction carries no flux in that run. This is a result, not a placeholder |
| ±1,000 | limits | no limit |
| `{run_id}`, `<case>` | file names in this text | to be replaced by a name of [appendix C](#appendix-c-the-83-runs) |

## 3. Data sources

### 3.1 What each source gives and under which terms

| Source | Version | Licence | Address | Credit |
| --- | --- | --- | --- | --- |
| Human-GEM | 2.2.0, commit 142eb12c | CC BY 4.0 | https://github.com/SysBioChalmers/Human-GEM | Robinson et al., Sci Signal 13:eaaz1482 (2020), and the Human-GEM community |
| This study | infant_wbm of this repository | CC BY 4.0 |  | Sampling of Human-GEM as a healthy and a PKU liver, December 2026 |
| Human Protein Atlas | 26, consensus tissue expression | CC BY 4.0 | https://www.proteinatlas.org | Uhlen et al., Science 347:1260419 (2015); proteinatlas.org. Third-party parts may carry other terms |
| UniProtKB | 2026_04 | CC BY 4.0 | https://www.uniprot.org | The UniProt Consortium |
| UniProt ProtT5 vectors | 2026_04 | CC BY 4.0 | https://www.uniprot.org/help/embeddings | The UniProt Consortium; ProtTrans, Elnaggar et al., IEEE TPAMI (2022) |
| AlphaFold DB | v6 | CC BY 4.0 | https://alphafold.ebi.ac.uk | Jumper et al., Nature 596:583 (2021); Varadi et al., Nucleic Acids Res (2024) |
| Protein Data Bank | 6N1K, 6HYC | CC0 1.0 | https://www.rcsb.org | wwPDB |
| RDKit on the structures of Human-GEM | see the table part | CC BY 4.0 | https://www.rdkit.org | Computed here with RDKit from the SMILES of Human-GEM |
| eQuilibrator | 0.8.1, reduced database | MIT | https://equilibrator.weizmann.ac.il | Beber et al., Nucleic Acids Res 50:D603 (2022). Its pKa values are ChemAxon predictions; their terms were not checked |
| ChEBI | 258 | CC BY 4.0 | https://www.ebi.ac.uk/chebi | Hastings et al., Nucleic Acids Res 44:D1214 (2016) |
| MetaNetX | answers of the date in the table part | CC BY 4.0 | https://www.metanetx.org | Moretti et al., Nucleic Acids Res 49:D570 (2021) |
| ENZYME | as distributed by UniProt 2026_04 | CC BY 4.0 | https://enzyme.expasy.org | Bairoch, Nucleic Acids Res 28:304 (2000) |
| Rhea | answers of the date in the table part | CC BY 4.0 | https://www.rhea-db.org | Bansal et al., Nucleic Acids Res 50:D693 (2022) |
| Reactome | answers of the date in the table part | CC0 1.0 | https://reactome.org | Reactome |
| Gene Ontology | as distributed by UniProt 2026_04; human annotations | CC BY 4.0 | https://geneontology.org | The Gene Ontology Consortium |
| NCBI Gene | gene_summary of December 2026 | public domain, except the rows with summary_public = 0 | https://www.ncbi.nlm.nih.gov/gene | NCBI Gene |
| Orphadata and ClinGen | products 1 and 6; gene validity, December 2026 | CC BY 4.0; CC0 1.0 | https://www.orphadata.com | Orphadata (Orphanet, INSERM); ClinGen |

The bundle repeats this table in `LICENSES.md` and in the table `source`. Every attribute names its source and licence in `schema.json`.

### 3.2 Files with a fixed address

`scripts/fetch_inputs.py` downloads them from the publishers and records size, SHA-256 and date.

| Entry of `config/sources.yaml` | File | Bytes | SHA-256 |
| --- | --- | --- | --- |
| `human_gem_2_2_0` | [SysBioChalmers__Human-GEM-142eb12c093b.tar.gz](https://codeload.github.com/SysBioChalmers/Human-GEM/tar.gz/142eb12c093b8c713967de3b3699e7a6d9196f13) | 9,620,948 | `b065f7a0627228d07b9bcb1c193353e563d990e4a5ddb63b6fe765ac61ec666a` |
| `human_gem` | [SysBioChalmers__Human-GEM-6812be2a5c15.tar.gz](https://codeload.github.com/SysBioChalmers/Human-GEM/tar.gz/6812be2a5c1504a89ea9e84d770786a84f5f3ce2) | 9,175,922 | `3aaf886b87588bdc3218a63f2bd0b2363b86e1213f1f3de1168efddb909b01ea` |
| `hepg2_exchange` | [hepg2-6.tsv](https://raw.githubusercontent.com/SysBioChalmers/LiverCellMetabolismSimulation/a288315273821ab9ef357f3eaf0810941cb44b5a/confidenceIntervalls/output/pooledData/hepg2-6.tsv) | 974 | `83e2c0a9feb71e15a93158ade833fa4d8eb5be4bd80b09fad49163f62d1007e1` |
| `hpa_v26` | [rna_tissue_consensus.tsv.zip](https://v26.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip) | 5,293,680 | `1238e89fb1094c031db0b44cba9ed97e69f2465bdcc9065d13771fd05414108b` |
| `uniprot_prott5` | [UP000005640_9606_per-protein.h5](https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/embeddings/UP000005640_9606/per-protein.h5) | 49,688,080 | `4fc902667bad24c7451026941e7c5e498551d4f4be828ccc98fddd62d3e37b25` |
| `uniprot_rdf` | [enzyme.rdf.xz](https://ftp.uniprot.org/pub/databases/uniprot/current_release/rdf/enzyme.rdf.xz) | 1,182,204 | `095239ac0a25831ad75564956ef9200162ff266d2b77ed7d0014be9417039b4e` |
| `uniprot_rdf` | [go.owl.xz](https://ftp.uniprot.org/pub/databases/uniprot/current_release/rdf/go.owl.xz) | 2,876,360 | `93f561cc37160784803c785de5449267eb8d5be1576dfc642c7e1254083f26cd` |
| `chebi_flat_files` | [chemical_data.tsv.gz](https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/chemical_data.tsv.gz) | 3,756,859 | `d77eb2ed76a38df89d5b4303f49f5e21bc59850bac898d5fefc0d913dde2c33d` |
| `chebi_flat_files` | [compounds.tsv.gz](https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/compounds.tsv.gz) | 7,107,745 | `bacb7e05011b92b7be4384d6378456273d07493ef7de203e49ded199474bb520` |
| `chebi_flat_files` | [database_accession.tsv.gz](https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/database_accession.tsv.gz) | 4,399,158 | `e6e937103b756140742f9c1239d9bf4462bcff7e52d040ab157dcadd86b3c3b0` |
| `chebi_flat_files` | [relation.tsv.gz](https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/relation.tsv.gz) | 2,703,695 | `6f43210724affdf7dad3bfcabdcd8764c65c29fa4a74c8c9e954148250ae4475` |
| `chebi_flat_files` | [secondary_ids.tsv.gz](https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/secondary_ids.tsv.gz) | 86,804 | `4d46e6241a8dd280e383554340f40aa226bb547367b7a0ccdc36f264cba8112d` |
| `go_annotations` | [goa_human.gaf.gz](https://current.geneontology.org/annotations/goa_human.gaf.gz) | 15,041,996 | `db472faff1785878521693af62646546cea6af4a386609dd01c72c0554a46a30` |
| `ncbi_gene_summary` | [gene_summary.gz](https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_summary.gz) | 24,328,474 | `501e1c1673c1496eb154568b0ce8d0f8ac5ffa072da1255cad684ef80c78b605` |
| `orphadata` | [en_product1.xml](https://www.orphadata.com/data/xml/en_product1.xml) | 74,265,554 | `ac15922c32b6cb61aad3a6a6e9087dcab51fbd337d41ffd4d59a914715c09174` |
| `orphadata` | [en_product6.xml](https://www.orphadata.com/data/xml/en_product6.xml) | 36,284,822 | `0cc79a5415d59757ba15c559be18cb79bb620a3c08ff0f2773dd978eb7cecc87` |
| `clingen_gene_validity` | [gene_validity.csv](https://search.clinicalgenome.org/kb/gene-validity/download) | 1,151,724 | `83da52d332d3a9faeb6e5aae7bcc5dcbfcd7e230f7ebcd87a8979006018adfde` |
| `pah_experimental_structures` | [6HYC.cif](https://files.rcsb.org/download/6HYC.cif) | 1,427,371 | `75373a3e79014f695e13cc03db6a5f8923de6b42cd9a3f31f801c99c73b78807` |
| `pah_experimental_structures` | [6N1K.cif](https://files.rcsb.org/download/6N1K.cif) | 3,849,427 | `2af94759715cc1b8f3b448e3ef222ed4ee4171760b892c6e3c5cf4fbd1dedfbc` |

### 3.3 The energy data

eQuilibrator is used through two data files of its packages. None of its code runs. `equilibrator-api` is pinned to 0.8.1.

| File | Bytes | SHA-256 |
| --- | --- | --- |
| `equilibrator_cache_data/mini_compounds.sqlite` | 61,722,624 | `4770f5d0787e7d12183974404ab3af8ac98b964fecac0b4526453d91a50c561f` |
| `component_contribution/data/cc_params.npz` | 49,991,723 | `6716493d029d6cd2b0ee38b3135da546fcb4bd62e7e8d8e7e73c5a6aa9ffc4c9` |

### 3.4 Sources asked by identifier

UniProt, AlphaFold DB, Reactome, Rhea and MetaNetX were asked on 2026-12-25 for the identifiers that the release names.

**Algorithm (A1). Ask a source.**

```text
input   identifiers, sorted; block size b (100; 20 for Reactome)
for each block of b identifiers:
    if the block and its record are on disk: skip it
    ask the source, with a generic agent name and compressed answers
    answer          -> write it as it came, compressed; fsync; rename
    404             -> record the identifier as absent
    401, 403, 451   -> record the block as refused; do not try to get around it
    record beside it: address, date, SHA-256, number asked, identifiers without answer
```

Many identifiers in the release have been replaced since. Each was compared with the current list of its source, and the table `identifier_status` keeps the answer:

| Namespace | current | missing | replaced | secondary |
| --- | --- | --- | --- | --- |
| chebi | 2,137 | 0 | 0 | 11 |
| ec | 1,118 | 2 | 0 | 0 |
| metanetx.chemical | 3,345 | 0 | 193 | 0 |
| metanetx.reaction | 6,235 | 0 | 0 | 0 |
| reactome | 191 | 12 | 0 | 0 |
| rhea | 2,992 | 1 | 0 | 0 |

### 3.5 Literature values

The limits of the liver come from 127 rows in `config/liver_fasting_bounds.csv`. Each row has its value, unit, source and a status: *measured* when an article reports the number, *judgement* when we derived or chose it. [Appendix A](#appendix-a-the-table-of-limits) lists them all. For most articles we read the abstract and not the full text.

## 4. The network

### 4.1 Starting point

The network is Human-GEM 2.2.0, commit `142eb12c093b8c713967de3b3699e7a6d9196f13`, a genome-scale model of the metabolism of a generic human cell. It lists reactions, the metabolites that each one uses and makes, and the genes that each one needs. One sensitivity case uses the earlier release 2.1.1, commit `6812be2a5c1504a89ea9e84d770786a84f5f3ce2`.

### 4.2 The balance of mass

Let c be the amounts of the metabolites per gram of dry liver. Reactions change them at the rate S v. A resting liver keeps its small pools nearly constant for hours while the fluxes through them are fast, so the change is set to zero:

```math
\frac{dc}{dt}=S\,v\;\approx\;0
\quad\Longrightarrow\quad
\sum_{j=0}^{n-1}S_{ij}\,v_j=0\qquad\text{for every row } i
\qquad\text{(E4)}
```

This is assumption (H1). Large stores that do change overnight, glycogen and fat, are therefore modelled as exchanges or as sources, not as pools.

### 4.3 The matrices

Three networks are used:

| Network | S (m × n) | Nonzeros | Density | Totals | Two-way | Exchanges | Added | Bounds corrected | Nonzeros per column, median / most | Per row, median / most | \|S\|, least – most | Cases |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `liver22` | 8,354 × 12,685 | 54,016 | 5.10e-04 | 5 | 5,367 | 1,654 | 8 | 192 | 4 / 147 | 2 / 2,618 | 0.0001 – 77,243 | 74 |
| `hepg2` | 8,349 × 12,677 | 53,961 | 5.10e-04 | 0 | 5,367 | 1,654 | 0 | 192 | 4 / 147 | 2 / 2,616 | 0.0001 – 77,243 | 2 |
| `liver211` | 8,379 × 12,756 | 54,380 | 5.09e-04 | 5 | 5,493 | 1,654 | 8 | 200 | 4 / 147 | 2 / 2,665 | 0.0001 – 77,243 | 1 |

- `liver22` is release 2.2.0 with the corrections and the eight added reactions. `hepg2` is the same release with the corrections only. `liver211` is release 2.1.1 with its corrections and the added reactions.
- S is stored by columns (compressed sparse column, float64) in the frozen instance, and as two lists of edges in the graph: 26,964 entries for substrates and 27,015 for products. Another 37 entries define the totals.
- 95.4 % of the coefficients are integers. The largest, 77,243, belongs to the lipase that breaks down chylomicrons (`MAR00001`). The widest row is H⁺ in the cytosol, with 2,618 reactions.
- "Two-way" counts reactions whose limits in the release allow both directions. An exchange is a column with one single entry.

### 4.4 The eight added reactions

Three reactions stand for steps that the release lacks or splits over many lipids:

| Reaction | Equation | Limits | Stands for |
|---|---|---|---|
| `LIV_PYGL` | glycogen + Pi → glucose 1-phosphate | 0 to 1,000 | glycogen phosphorylase on a generic glycogen |
| `LIV_VTAG` | 3 ATP + H₂O + 3 plasma fatty acids + sn-glycerol 3-phosphate → 3 AMP + 3 H⁺ + Pi + 3 PPi + VLDL triacylglycerol | 0 to 1,000 | triacylglycerol for VLDL from the fatty acids of plasma |
| `LIV_VSTORE` | ATP + H₂O (+ 1 unit of `LIV_VNET`) → AMP + H⁺ + PPi + VLDL triacylglycerol | 0 to 1,000 | the same from the fat stored in the liver, with one fatty acid taken off and put back |

Five more columns are **totals**. A total T_k adds fluxes with coefficients c_kj. It gets a row of its own and a flux of its own, so that one limit can hold the sum:

```math
\sum_{j}c_{kj}\,v_j-T_k=0,\qquad 0\le T_k\le 1000
\qquad\text{(E5)}
```

| Total | Node | Definition | Meaning |
|---|---|---|---|
| `LIV_VNET` | `CON1` | 10,385 · v(VLDL output, `MAR09049`) − v(`LIV_VSTORE`) | triacylglycerol of VLDL that did not come from the store. T ≥ 0 keeps the store from being used as fuel |
| `LIV_AA` | `CON2` | − Σ v over the 24 exchanges of amino acids | total uptake of amino acids |
| `LIV_KB` | `CON3` | v(acetoacetate, `MAR09132`) + v((R)-3-hydroxybutanoate, `MAR09134`) | total output of ketone bodies |
| `LIV_GNG` | `CON4` | v(glucose, `MAR09034`) + v(glycogen, `MAR09729`) | new glucose: output minus what glycogen gave. Glycogen use is an uptake, hence negative |
| `LIV_ATPM` | `CON5` | v(ATP hydrolysis, `MAR03964`) − 0.45 · v(ATP synthase, `MAR06916`) | T ≥ 0 makes maintenance take at least 45 % of the ATP of the synthase |

10,385 is the number of triacylglycerol molecules per VLDL particle in Human-GEM. The 24 amino acids are alanine (`MAR09061`), phenylalanine (`MAR09043`), tyrosine (`MAR09064`), arginine (`MAR09066`), histidine (`MAR09038`), lysine (`MAR09041`), methionine (`MAR09042`), tryptophan (`MAR09045`), glycine (`MAR09067`), serine (`MAR09069`), threonine (`MAR09044`), aspartate (`MAR09070`), glutamate (`MAR09071`), asparagine (`MAR09062`), glutamine (`MAR09063`), isoleucine (`MAR09039`), leucine (`MAR09040`), proline (`MAR09068`), valine (`MAR09046`), cysteine (`MAR09065`), cystine (`MAR09363`), citrulline (`MAR09201`), ornithine (`MAR09087`), taurine (`MAR09418`).

### 4.5 Corrections of the release

The release allows some conversions that no cell can do, such as making ATP from nothing. `config/human_gem_corrections.csv` closes them or makes them one-way, one row per reaction, each with its reason and source. It has 204 rows; 192 apply to release 2.2.0 and 200 to 2.1.1.

| Kind | In 2.2.0 | Where it comes from |
|---|---|---|
| test | 113 | found by the tests of 4.6 and confirmed in a database or article |
| authors | 61 | the authors of Human-GEM removed or changed it on their development branch after the release |
| energy | 14 | the reaction energy published with the release fixes the direction, by rule (E6) |
| judgement | 4 | our choice, not confirmed: three copies of the respiratory chain that run through vitamin E quinone, and one lumped copy of a pterin reaction |

**Algorithm (A2). Apply the corrections.**

```text
input   network (S, l, u) of one release; table of corrections
for each row whose release list names this release:
    j <- column of the reaction; stop if the equation in the row is not the one in the network
    new_l <- the row's lower limit, or l_j if the cell is empty; the same for new_u
    stop if (new_l, new_u) = (l_j, u_j): a row that changes nothing is an error of the table
    record (id, kind, reason, source, l_j, u_j, new_l, new_u); l_j, u_j <- new_l, new_u
```

**The energy rule.** The release publishes an energy ΔG′ᵐ (every reactant at 1 mM) and its error s for each reaction. Let ν be its coefficients without water and H⁺, and let each concentration c_i lie between 1 µM and 10 mM. With RT = 2.579 kJ/mol at 37 °C,

```math
\Delta G(c)=\Delta G'^{m}+RT\sum_i\nu_i\ln\frac{c_i}{1\,\mathrm{mM}},\qquad 10^{-3}\le \frac{c_i}{1\,\mathrm{mM}}\le 10
```

```math
\text{forward only if }\max_c\Delta G(c)+2s<0,\qquad
\text{backward only if }\min_c\Delta G(c)-2s>0
\qquad\text{(E6)}
```

The largest and smallest values are reached at the ends of the ranges, term by term. The rule was applied only to two-way reactions inside one compartment, with s ≤ 10 kJ/mol, and never to the reactions that the release itself lists as unreliable estimates. [Appendix B](#appendix-b-the-corrections-of-human-gem) lists every correction.

### 4.6 Tests that the network must pass

All three are linear programs, solved after scaling the matrix (E19).

**Impossible conversions.** Let d be a conversion that cannot happen by itself, for example d = (ADP −1, Pi −1, H⁺ −1, ATP +1, H₂O +1). With every exchange closed and only the signs of the limits kept,

```math
\max_{v,\,t}\ t\quad\text{subject to}\quad S\,v=t\,d,\quad 0\le t\le 1,\quad
v_j\ge 0\ \text{if}\ l_j\ge 0,\quad v_j\le 0\ \text{if}\ u_j\le 0
\qquad\text{(E7)}
```

The answer is 1 if the network can do it and 0 if it cannot. Nine conversions are tested: NADH + NADP⁺ → NAD⁺ + NADPH in the cytosol, the mitochondria, the endoplasmic reticulum and the peroxisome; NADH → NAD⁺ + H⁺ without acceptor; acetate + H⁺ → acetaldehyde + ½ O₂; xylulose 5-phosphate + ADP → xylulose + ATP; tetrahydrobiopterin + NAD⁺ → quinonoid dihydrobiopterin + NADH; and ADP + Pi → ATP.

**Functions that must survive.** Human-GEM ships lists of tasks: what may enter, what must leave. Each is a feasibility problem in which the entries and exits are limits of the balances, −enter ≤ S v ≤ leave, with the exchanges closed.

**Inborn errors.** Removing an enzyme should cost the liver the function that patients lose. The healthy measured ranges [l_j, u_j], j ∈ M, are allowed to give way at a cost:

```math
\min\ \sum_{j\in M}(p_j+q_j)\quad\text{subject to}\quad S\,v=0,\quad
\frac{l_j}{w_j}\le\frac{v_j}{w_j}+p_j-q_j\le\frac{u_j}{w_j},\quad p,q\ge 0,\quad w_j=\max(|l_j|,|u_j|)
\qquad\text{(E8)}
```

A function counts as lost when its p_j + q_j exceeds 10⁻⁶. Three errors also close steps that other genes keep open in the model but not in patients: G6PC1 closes `MAR04521`, CPT1A also removes CPT1B and CPT1C, and SLC25A20 closes its transports between cytosol and mitochondria.

| Test | Network | Result | Of |
|---|---|---|---|
| Impossible conversions still possible | release 2.2.0 | 7 | 9 |
| | corrected | 0 | 9 |
| | corrected, with the liver reactions | 0 | 9 |
| Essential functions kept, H⁺ free outside the cell | corrected | 57 | 57 |
| Functions of the full list kept, H⁺ free | corrected | 265 | 265 |
| The same, H⁺ closed | corrected | 188 | 265 |
| Inborn errors that lose a measured function | liver | 12 | 17 |

The five errors that lose nothing are PCK1 alone (PCK2 replaces it), CPT1A, CPT2, SLC25A20 and G6PC1. For these the model is more flexible than patients are.

### 4.7 One reaction as an example

Phenylalanine hydroxylase (PAH) is the enzyme that PKU disables. It is reaction `MAR08539`, column 8,023 of S:

```math
\text{phenylalanine}+\text{tetrahydrobiopterin}+\mathrm{O_2}\ \longrightarrow\ \text{tyrosine}+4a\text{-hydroxytetrahydrobiopterin}
\qquad\text{(E9)}
```

| Row i of S | Metabolite | Formula | S_ij |
|---|---|---|---|
| 5,180 | `MAM02630c` O₂ | O2 | −1 |
| 5,409 | `MAM02724c` phenylalanine | C9H11NO2 | −1 |
| 6,009 | `MAM02978c` tetrahydrobiopterin | C9H15N5O3 | −1 |
| 1,750 | `MAM00965c` 4a-hydroxytetrahydrobiopterin | C9H15N5O4 | +1 |
| 6,237 | `MAM03101c` tyrosine | C9H11NO3 | +1 |

Adding the formulas shows that the atoms balance: C18 H26 N6 O7 on both sides. Sections 5, 13, 14 and 15 follow the same reaction to its gene, molecules, energy and protein.

## 5. Genes, gene rules, enzymes and expression

### 5.1 What a gene rule says

A **gene** holds the instructions for a protein, and enzymes are made of proteins. A reaction of the model names the genes it needs in a **gene rule** (GPR, for gene, protein, reaction). "A and B" means that both proteins are needed, as in a complex of several subunits. "A or B" means that either is enough, as in two enzymes that do the same work.

Of the 12,685 reactions of the liver, 7,512 have a rule and there are 1,877 different rules. The other reactions have no known enzyme, need none, or are exchanges and added reactions.

### 5.2 Grammar, tree and sets of genes

```text
rule  =  term { "or" term }
term  =  atom { "and" atom }
atom  =  gene | "(" rule ")"
gene  =  "ENSG" 11 digits
```

**Tree.** Each different rule is stored once, as a tree with one row per gene or operator, in the order in which it is read. The three columns of `ragged/gpr/tree` are the kind (0 gene, 1 and, 2 or), the number of the gene (−1 in an operator) and the row of the parent inside the tree (−1 in the root). Rule p takes rows `tree_ptr[p]` to `tree_ptr[p + 1] − 1`. There are 7,732 rows in all. `node/reaction/gpr_id` gives the rule of each reaction, and it is unknown when the reaction has none.

**Sets of genes.** A rule is also written as alternatives, each a set of genes that act together. Let D(e) be the list of sets of an expression e:

```math
D(\text{gene } g)=\{\{g\}\},\qquad
D(e_1\ \mathrm{or}\ e_2)=D(e_1)\cup D(e_2),\qquad
D(e_1\ \mathrm{and}\ e_2)=\{A\cup B: A\in D(e_1),\,B\in D(e_2)\}
\qquad\text{(E10)}
```

Order is kept and repeats are dropped. With a set P of genes that are present, the rule holds when some alternative is complete:

```math
\mathrm{holds}(e,P)\iff \exists\,A\in D(e):\ A\subseteq P
\qquad\text{(E11)}
```

**Algorithm (A3). Read a rule.**

```text
input   text of a rule, split into the words "(", ")", "and", "or" and genes
read_or(parent):                                   read_and(parent):
    parts <- [read_and]; while the next word is        parts <- [read_atom]; while the next word is
    "or": skip it, add read_and                        "and": skip it, add read_atom
    one part: return it; else an "or" node             one part: return it; else an "and" node
read_atom(parent):
    "(" -> read_or, then expect ")";   gene -> a leaf
output  rows (kind, gene, parent) in reading order; D(rule) by (E10)
stop    if words are left over or a gene is not in the release
```

### 5.3 Enzymes and proteins

- An **enzyme** node is one set of genes that act together, an element of some D(e). There are 2,913: 2,520 with one gene, 74 with two, 43 with three, and complexes of up to 44 genes. They are numbered `ENZ00001` … in the order in which they first appear.
- Edge (`gene`, `part_of`, `enzyme`): the gene is in the set. Edge (`enzyme`, `catalyses`, `reaction`): the set is an alternative of the rule. A reaction has up to 192 alternative enzymes, and an enzyme catalyses up to 255 reactions.
- A **protein** node is a UniProt entry. Edge (`gene`, `encodes`, `protein`) follows the accession in the release. 18 of the 2,864 edges carry `shared_accession`, because several genes have the same accession.

So `node/reaction/n_isozymes` = |D(rule)| is the number of `catalyses` edges that reach the reaction, and the check "gene rules = enzyme and gene edges" of [section 18](#18-the-checks-of-the-graph) rebuilds every rule from the edges.

### 5.4 Expression, and which reactions the liver lacks

The Human Protein Atlas (version 26, consensus) gives the amount of messenger RNA of each gene in 51 tissues, in transcripts per million after normalisation (nTPM). It is stored in `node/gene/hpa_ntpm` (2,859 × 51), and the liver column also in `node/gene/liver_ntpm`. A gene counts as present in the liver when it has at least 1 nTPM:

```math
P=\{\,g:\ \mathrm{nTPM}_g\ge 1\ \text{ or }\ \mathrm{nTPM}_g\text{ is unknown}\,\},\qquad
l_j=u_j=0\ \text{ if }\ \neg\,\mathrm{holds}(\mathrm{rule}_j,P)
\qquad\text{(E12)}
```

- Reactions without a rule stay open.
- 504 genes of the model are below 1 nTPM, and 2 are not in the atlas and count as present.
- `MAR06916` (ATP synthase) and `MAR06914` (cytochrome c oxidase) are exempt, because their rules ask for forms of a subunit that the liver replaces by others.
- In the healthy average liver the rule closes 421 reactions that were still open. The threshold of 1 nTPM is a common convention, assumption (H10).

Messenger RNA says whether an enzyme may be there. It is not used to scale any flux.

### 5.5 The example

The rule of PAH is a single gene, `ENSG00000171759`, symbol PAH. Its tree is one row, (0, 2196, −1): a gene, number 2,196 among the genes, without parent. Its only enzyme is `ENZ02382`, and its protein is `P00439`. In the liver it has 1,316.7 nTPM, far above the threshold. In PKU the gene is still transcribed. The disease lies in variants of the protein, so PKU enters through the limits of the flux (section 6) and not through expression.

## 6. The limits of the fluxes

### 6.1 The livers that are simulated

**Healthy.** An adult of 70 kg after a night without food. The liver takes up oxygen, fatty acids, lactate, glycerol and amino acids. It releases glucose, ketone bodies, urea, plasma proteins and VLDL.

**Classic PKU.** In phenylketonuria the enzyme PAH works too little, so phenylalanine is not turned into tyrosine and builds up in the blood. More of it is then changed by transamination into phenylpyruvate, which becomes phenyllactate and other acids. The model gets less PAH, more transamination, less uptake of tyrosine and wider limits for phenylacetate, and nothing else.

**Mild PKU.** Between the two. We found ranges for it but no mean, so its PAH and its uptake of phenylalanine and tyrosine are only limited by ranges. Its transamination is worked out as in the other two states.

### 6.2 From a published value to a limit

`config/liver_fasting_bounds.csv` has 127 rows. Each gives a range, and sometimes a mean and a standard deviation, in the unit of its source. The value x becomes a flux by a factor f:

```math
v = f\,x,\qquad W=1500\ \mathrm{g}\times 0.27=405\ \mathrm{g\ dry\ liver}
\qquad\text{(E13)}
```

| Unit of the source | Factor f to mmol/gDW/h | Value |
|---|---|---|
| mmol/gDW/h | 1 | 1 |
| mmol/min, whole liver | 60 / W | 0.148148 |
| µmol/min, whole liver | 60 / W / 1,000 | 1.48148·10⁻⁴ |
| µmol/kg/min, per kg of body | 70 · 60 / W / 1,000 | 0.0103704 |
| µmol/kg/h, per kg of body | 70 / W / 1,000 | 1.72840·10⁻⁴ |
| µmol/g wet liver/min | 60 / 1,000 / 0.27 | 0.222222 |
| mmol of triacylglycerol/min, as VLDL particles | 60 / W / 10,385 | 1.42656·10⁻⁵ |
| g/day of a protein of molar mass M g/mol | 1,000 / 24 / W / M | 0.102881 / M |
| plasma µM, all of the blood flow | 1.5 L/min · 60 / W / 1,000 | 2.22222·10⁻⁴ |
| plasma µM, a quarter of the flow | a quarter of the above | 5.55556·10⁻⁵ |

The last two are ceilings: the liver cannot take up more of a substance than the blood brings. A flux of uptake changes sign: its range [a, b] becomes [−f b, −f a], and its mean −f x.

**Which row counts.** Every row belongs to a condition and to the version of the table that added it. A case reads its conditions in order, and for each reaction the last row wins:

| Case | Rows read, in order |
|---|---|
| healthy | all, healthy |
| mild | all, mild |
| pku | all, pku |
| altpku | all, pku, altpku |
| tyrpku | all, pku, tyrpku |

Rows of the condition `ceiling` are read only for a flux whose measurement is left out (6.9).

### 6.3 Building one liver

**Algorithm (A4). Limits of a person before the measurements narrow them.**

```text
input   network (S, l, u) after the corrections; rows of the condition; person k or the average
1  every exchange:           l_j = u_j = 0        nothing enters or leaves unless the table says so
   every other reaction:     l_j, u_j clipped to [-1000, 1000]
   every row of the table:   l_j, u_j <- its range; an empty side keeps the side it had
2  every reaction with a rule that fails with the genes of the liver:  l_j = u_j = 0        (E12)
3  every two-way reaction that the balances force to zero:             l_j = u_j = 0        (below)
4  targets: for each row with mean mu and sd s, the pair (mu + s * score_k, s)              (E14)
output  l, u, targets, number of reactions closed in steps 2 and 3
```

Step 3 finds the reactions that the signs let move (E20), computes the null space of those columns of S modulo a prime, and closes the reactions that are zero in all of it. It changes nothing in the set of feasible fluxes. It only writes down what the balances already imply.

### 6.4 The 23 measured fluxes

These fluxes are held in a narrow window around a published mean. In the PKU column "same" means the same window as in the healthy liver, and phenylalanine uptake keeps only a range because no one has measured it.

| Reaction | Name | Published, healthy | Mean ± sd, mmol/gDW/h | Centre used | Window, healthy | Window, PKU |
| --- | --- | --- | --- | --- | --- | --- |
| `MAR09048` | O2 | 2 ± 0.3 mmol/min | -0.2963 ± 0.0444 | -0.29772 | [-0.30217, -0.29328] | same |
| `MAR09034` | glucose | 0.73 ± 0.08 mmol/min | 0.1081 ± 0.0119 | 0.10815 | [0.10696, 0.10933] | same |
| `LIV_GNG` | gluconeogenesis, total | 0.43 ± 0.04 mmol/min | 0.0637 ± 0.00593 | 0.063704 | [0.063111, 0.064296] | same |
| `MAR09135` | L-lactate | 5.7 ± 0.7 umol/kg/min | -0.05911 ± 0.00726 | -0.059111 | [-0.059837, -0.058385] | same |
| `MAR09061` | alanine | 1.8 ± 0.1 umol/kg/min | -0.01867 ± 0.00104 | -0.018667 | [-0.01877, -0.018563] | same |
| `MAR09085` | glycerol | 0.08 ± 0.03 mmol/min | -0.01185 ± 0.00444 | -0.011852 | [-0.012296, -0.011407] | same |
| `MAR09033` | NEFA blood pool | 0.109 ± 0.06 mmol/min | -0.01615 ± 0.00889 | -0.016148 | [-0.017037, -0.015259] | same |
| `LIV_KB` | ketone bodies, total | 0.25 ± 0.05 mmol/min | 0.03704 ± 0.00741 | 0.037037 | [0.036296, 0.037778] | same |
| `MAR09134` | (R)-3-hydroxybutanoate | 0.125 ± 0.03 mmol/min | 0.01852 ± 0.00444 | 0.018519 | [0.018074, 0.018963] | same |
| `MAR09438` | urea | 242 ± 19 umol/kg/h | 0.04183 ± 0.00328 | 0.041827 | [0.041499, 0.042156] | same |
| `LIV_AA` | amino acids, total | 0.231 ± 0.044 mmol/min | 0.03422 ± 0.00652 | 0.034222 | [0.03357, 0.034874] | same |
| `MAR09730` | albumin | 10 ± 2 g/day | 1.491e-05 ± 2.98e-06 | 1.491e-05 | [1.4612e-05, 1.5208e-05] | same |
| `MAR04117` | fibrinogen | 1.6 ± 0.2 g/day | 5.487e-07 ± 6.86e-08 | 5.487e-07 | [5.4184e-07, 5.5556e-07] | same |
| `MAR04140` | transferrin | 0.52 ± 0.05 g/day | 6.723e-07 ± 6.46e-08 | 6.7234e-07 | [6.6587e-07, 6.788e-07] | same |
| `MAR04110` | apoA-I | 0.78 ± 0.16 g/day | 2.856e-06 ± 5.86e-07 | 2.8558e-06 | [2.7972e-06, 2.9143e-06] | same |
| `MAR04104` | antitrypsin | 1.2 ± 0.25 g/day | 2.374e-06 ± 4.95e-07 | 2.3742e-06 | [2.3247e-06, 2.4236e-06] | same |
| `MAR09049` | VLDL | 0.054 ± 0.035 mmol TAG/min | 7.703e-07 ± 4.99e-07 | 3.2301e-07 | [2.7308e-07, 3.7294e-07] | same |
| `MAR04145` | citrate synthase | 0.43 ± 0.04 umol/g wet/min | 0.09556 ± 0.00889 | 0.095556 | [0.094667, 0.096444] | same |
| `MAR04143` | pyruvate carboxylase | 0.6 ± 0.11 umol/g wet/min | 0.1333 ± 0.0244 | 0.13333 | [0.13089, 0.13578] | same |
| `MAR08539` | PAH | 3 ± 0.7 umol/min | 0.0004444 ± 0.000104 | 0.00044444 | [0.00043407, 0.00045481] | [6.5679e-05, 7.2593e-05] |
| `MAR09043` | phenylalanine | 9.5 ± 1.2 umol/min | -0.001407 ± 0.000178 | -0.0013196 | [-0.0013374, -0.0013018] | [-0.0043037, -0.00059259] |
| `MAR09064` | tyrosine | 14.3 ± 1.3 umol/min | -0.002119 ± 0.000193 | -0.0021185 | [-0.0021378, -0.0020993] | [-0.0013729, -0.0013481] |
| `MAR06725` | phenylalanine transamination | 0.65 ± 0.325 umol/kg/h | 0.0001123 ± 5.62e-05 | 0.00011235 | [0.00010673, 0.00011796] | [0.0012069, 0.0013339] |

Negative values are uptakes. The published values are of the whole liver or body; the fourth column has them after (E13).

### 6.5 Virtual people

Person k = 0 … 19 has one score for each flux with a mean, the same in health and in PKU, so that both livers belong to the same person:

```math
\mu_{kj}=\mu_j+\sigma_j\,s_{kj},\qquad s_{kj}=\min\bigl(2,\max(-2,\xi_{kj})\bigr),\qquad \xi_{kj}\sim\mathcal{N}(0,1)
\qquad\text{(E14)}
```

The ξ come from `numpy.random.default_rng([k, 7])`, one after another over the fluxes in alphabetical order of their identifiers. The scores of different fluxes are independent. Real people are not like that: someone who takes up more oxygen probably also burns more fat. The 20 people show how much the published spread matters, not how people vary (H8).

### 6.6 The nearest state that balances

Published means come from different studies and do not satisfy S v = 0 together. For each person one linear program finds the nearest set of fluxes that does, for all conditions b at once. Let M_b be the fluxes with a mean in condition b, and M_0 those whose row is shared by all conditions:

```math
\min\ \sum_{b}\ \sum_{j\in M_b}^{\text{shared once}}\frac{|v^{b}_j-\mu^{b}_j|}{\sigma^{b}_j}
\quad\text{subject to}\quad S\,v^{b}=0,\quad l^{b}\le v^{b}\le u^{b},\quad v^{b}_j=v^{b'}_j\ \ (j\in M_0)
\qquad\text{(E15)}
```

Each absolute value is split into two variables between 0 and 1,000, and a shared flux counts once. The program is solved by an interior-point method (HiGHS, 300 s at most) on the scaled matrix (E19).

Solving all conditions together is what makes the comparison fair. When each condition was solved alone (instance `v1`), the shared fluxes moved apart in 19 of 20 people, and 110 reactions differed between the average livers instead of 40.

The cases that share one search are: the two of each person; the average group with five states (healthy, mild, pku, altpku, tyrpku), whose values the cases `budget`, `wide` and `gem211` use too; and the two cases `nogenes`.

### 6.7 The windows

Around the value y_j of the nearest state, the limits close to a window of w standard deviations on each side, and never open beyond the published range:

```math
l_j\leftarrow\max(l_j,\ y_j-w\,\sigma_j),\qquad u_j\leftarrow\min(u_j,\ y_j+w\,\sigma_j),\qquad w=0.1
\qquad\text{(E16)}
```

So a run describes one person with well-known fluxes, not the spread of a population. The cases `wide` use w = 0.5, and [section 20](#20-results) shows that fluxes below 10⁻⁴ mmol/gDW/h depend on this choice.

### 6.8 What differs between healthy and PKU

Exactly six reactions of the average liver have other limits in classic PKU. The other 12,679 pairs of limits are identical to the last bit. The same six differ in each of the 20 people.

| Column j (from 0) | Reaction | Equation | Healthy [l, u] | Classic PKU [l, u] |
| --- | --- | --- | --- | --- |
| 6310 | `MAR06725` | AKG[c] + phenylalanine[c] <=> glutamate[c] + phenylpyruvate[c] | [0.00010673, 0.00011796] | [0.0012069, 0.0013339] |
| 8023 | `MAR08539` | O2[c] + phenylalanine[c] + tetrahydrobiopterin[c] => 4alpha-hydroxytetrahydrobiopterin[c] + tyrosine[c] | [0.00043407, 0.00045481] | [6.5679e-05, 7.2593e-05] |
| 8502 | `MAR09043` | phenylalanine[e] <=> | [-0.0013374, -0.0013018] | [-0.0043037, -0.00059259] |
| 8523 | `MAR09064` | tyrosine[e] <=> | [-0.0021378, -0.0020993] | [-0.0013729, -0.0013481] |
| 8849 | `MAR09391` | phenylacetylglutamine[e] <=> | [0, 0.00022222] | [0, 0.00057778] |
| 9873 | `MAR10439` | phenylacetate[e] <=> | [-0.00022222, 0] | [-0.00057778, 0] |

| Reaction | Value used for PKU | Basis |
|---|---|---|
| PAH, `MAR08539` | 0.4 ± 0.2 µmol/kg/h; range 0.048 to 0.95 | classic PKU has 0.13 to 0.95 in the whole body (PMID 9637722). The mean and the deviation inside that range are our choice |
| Transamination, `MAR06725` | 7.35 ± 3.675 µmol/kg/h; range 0 to 14.7 | (E17) at 1.2 mM of phenylalanine in plasma. That half of it runs in the liver is our judgement |
| Tyrosine uptake, `MAR09064` | 9.18 ± 0.83 µmol/min | the healthy uptake times 41.1 / 64, the ratio of tyrosine in plasma (PMID 10870846). Our judgement |
| Phenylalanine uptake, `MAR09043` | 4 to 29 µmol/min, no mean | no measurement found |
| Phenylacetate and phenylacetylglutamine | ceilings × 2.6 | their ratio in plasma (PMC10343293) |

The rate of transamination follows Michaelis and Menten with the published V_max = 0.063 mmol/L/h and K_m = 1.37 mM (PMC8298439):

```math
r(c)=\frac{V_{\max}\,c}{K_m+c}
\qquad\text{(E17)}
```

With c = 0.06, 0.4 and 1.2 mM of phenylalanine in healthy, mild and classic plasma it gives 0.0026, 0.014 and 0.029 mmol/L/h. The table uses 1.3, 7.0 and 14.7 µmol per kg of body and hour, which corresponds to a volume of about 0.5 L/kg.

### 6.9 All cases

A case is a network with one pair of vectors l and u. Instance `v2` freezes 77. Its SHA-256 is `0bc12d7e6f25b54363523ca94c9b64a8d855c5cc62e089fb557cd2a72dfae650`.

| Cases | Number | Difference from the average liver | Purpose |
|---|---|---|---|
| `avg_healthy`, `avg_mild`, `avg_pku` | 3 | – | the main comparison, three seeds each |
| `p00_…` to `p19_…`, healthy and pku | 40 | means moved by (E14) | spread, and training data |
| `hepg2_healthy`, `hepg2_pku` | 2 | another cell with its own measured rates (6.10) | a system with more data |
| `budget_healthy`, `budget_pku` | 2 | the same limits; the run adds a cap on the total flux (E31) | does the way of treating loops matter? |
| `nogenes_healthy`, `nogenes_pku` | 2 | step 2 of (A4) is left out | does gene expression matter? |
| `wide_healthy`, `wide_pku` | 2 | w = 0.5 | does the width of the windows matter? |
| `altpku_pku` | 1 | PAH 1.8 ± 0.8 µmol/kg/h, from another study | does the PKU value matter? |
| `tyrpku_pku` | 1 | tyrosine uptake as in health | is it the uptake or PAH? |
| `gem211_healthy` | 1 | release 2.1.1 | does the release matter? |
| `loo_<reaction>` | 23 | healthy, with the measurement of one flux removed. An uptake keeps what the blood can bring, any other flux 0 to 1,000 | can the model predict it? |

For the 23 `loo` cases and for HepG2 the nearest state is searched alone, because values shared with another case would reveal the flux that was left out.

### 6.10 HepG2

HepG2 is a line of liver tumour cells. A published study measured its growth and 23 exchanges with 95 % intervals (doi 10.1073/pnas.1919250117, 6 mM glucose).

**Algorithm (A5). Limits of the HepG2 cell.**

```text
1  every exchange may release; uptake is closed, except: 18 vitamins, lipids and other trace nutrients, at most 0.01 each;
   water, phosphate, sulfate and Fe2+, at most 10 each; O2, at most 0.5. Hydroxide may not leave.
   ATP for maintenance (MAR03964) is at least 1.0. The 24 measured rates get their 95 % intervals [lo, hi].
2  h = (hi - lo) / 2;  D* = least possible value of the largest |v_j - best_j| / h_j
   then the least sum of those distances with each one <= 1.001 D* + 1e-6. Its fluxes are the centres y.
3  window: y -+ 0.02 h, inside [lo, hi]. For the records, sd = h / 1.96
4  range of PAH that these rates force: its least and largest value, by two linear programs: [a, b]
5  PKU: PAH <= 0.03 (a + b) / 2;  phenylalanine goes back to its whole interval;  tyrosine may be taken up as fast
   as phenylalanine, because without PAH the measured tyrosine has no solution
6  step 3 of (A4)
```

The measured rates force PAH to run between 5.1617 and 5.7498 µmol/gDW/h with these narrow windows. The ceiling on oxygen is an assumption.

### 6.11 What the limits leave

Each reaction of a case falls in one class, the first that applies. The table counts them for the cases of the average person and two variants:

| Code | Meaning | `avg_healthy` | `avg_mild` | `avg_pku` | `nogenes_healthy` | `hepg2_healthy` |
| --- | --- | --- | --- | --- | --- | --- |
| 0 | usable | 5,999 | 5,999 | 5,999 | 6,431 | 8,551 |
| 1 | closed in the release | 8 | 8 | 8 | 8 | 8 |
| 2 | closed by the corrections | 159 | 159 | 159 | 159 | 159 |
| 3 | closed by the liver setting | 1,569 | 1,569 | 1,569 | 1,569 | 1 |
| 4 | closed by gene expression | 421 | 421 | 421 | 0 | 0 |
| 5 | blocked by mass balance | 1,780 | 1,780 | 1,780 | 1,767 | 1,251 |
| 6 | open, but the balances and the directions hold it at zero | 2,749 | 2,749 | 2,749 | 2,751 | 2,707 |
| 7 | not in the network of the run | 0 | 0 | 0 | 0 | 8 |

In the liver, 5,999 reactions can carry flux, and the balances tie them together so that only 2,722 of them are free:

```math
12{,}685 = 5{,}999+8+159+1{,}569+421+1{,}780+2{,}749,\qquad
d=|K|-\mathrm{rank}(S_K)=5{,}999-3{,}277=2{,}722
\qquad\text{(E18)}
```

### 6.12 Room

A case is usable only if a point stays away from all its nonzero limits at once. The room ζ is the largest common distance, as a share of w_j, half the width of the interval or the size of the limit, whichever is smaller. It is computed by (E21). Cases with ζ below 10⁻⁵ are refused. The 77 cases have ζ from 0.052 (`p04_healthy`) to 0.386 (`loo_LIV_AA`).

## 7. Preparing the polytope

The limits of a case define the polytope 𝒫 of (E2) by 12,685 pairs of limits and 8,354 balances. Most reactions cannot move, many move together, and the units of the fluxes span nine powers of ten. This step turns 𝒫 into an equivalent body with 2,722 free coordinates and proves that the two are the same. The code is `sampling/polytope.py`.

### 7.1 Scaling

Linear programs need numbers of similar size. The matrix is multiplied by a positive factor e_i for each row and s_j for each column:

```math
A=\mathrm{diag}(e)\;S\;\mathrm{diag}(s),\qquad x_j=\frac{v_j}{s_j},\qquad S\,v=0\iff A\,x=0
\qquad\text{(E19)}
```

Rounds 1 to 20 divide each row by the geometric mean of its nonzeros, and then each column by its own. Rounds 21 to 30 divide rows and columns at once by the square root of their largest entry, so that this entry tends to 1. The scaling changes no answer, only the accuracy.

### 7.2 Reactions that are always zero

A one-way reaction may be open and still never run, because nothing can use what it makes. Let O be the reactions with a limit at zero, σ_j = +1 if l_j = 0 and σ_j = −1 if u_j = 0. One linear program finds all of them at once:

```math
\max\ \sum_{j\in O}t_j\quad\text{subject to}\quad A\,x=0,\quad \sigma_j x_j\ge t_j,\quad 0\le t_j\le 1\ \ (j\in O)
\qquad\text{(E20)}
```

Other limits are left out. The feasible x form a cone: any two can be added and any one can be enlarged. So a reaction that can move at all reaches t_j = 1, and the others stay at 0. The program ends with t_j near 0 or near 1, and it is refused if any value lies between 10⁻⁶ and 0.99. The reactions with t_j ≤ 0.5 form the set Z, the others the set K.

A two-way reaction can also be held at zero by the balances alone. These show up as zero rows of the null space (7.4) and were closed when the case was built (6.3).

### 7.3 A point well inside

```math
\zeta=\max\ z\le 1\quad\text{subject to}\quad S\,v=0,\quad
\frac{v_j-l_j}{w^l_j}\ge z\ (l_j\neq 0),\quad \frac{u_j-v_j}{w^u_j}\ge z\ (u_j\neq 0),\quad
\sigma_jv_j\ge 0\ (j\in O)
\qquad\text{(E21)}
```

with w = min(half the width of the interval, the size of the limit). ζ is the room of the case, and a case with ζ < 10⁻⁵ is refused. Let v¹ be its solution and v² the solution of (E20). Then v° = v¹ + ε v² is strictly inside every limit, where ε is half of the largest step that keeps the nonzero limits, or 1 if none stops it.

Each program is solved with HiGHS on one thread: the simplex method with tolerances of 10⁻⁹, and if it does not finish, an interior-point method with crossover, 300 s at most.

### 7.4 The free fluxes

Gauss–Jordan elimination on the columns K splits them into dependent fluxes, one per independent balance, and free ones:

```math
v_K=t_0+N\,z,\qquad N\in\mathbb{R}^{|K|\times d},\qquad d=|K|-\mathrm{rank}(S_K)
\qquad\text{(E22)}
```

z holds the free fluxes themselves, so N has a 1 in the row of each free flux. Which fluxes become free is a matter of choice, and the choice matters for speed: a move is limited by the narrowest flux that it touches. Each flux gets a width at the current point v:

```math
\omega_j=\Bigl[(v_j-l_j)^{-2}+(u_j-v_j)^{-2}\Bigr]^{-1/2}
\qquad\text{(E23)}
```

The elimination takes columns by decreasing ω_j / s_j, so wide fluxes become dependent and narrow ones stay free.

**Algorithm (A6). From limits to a basis.**

```text
input   S, l, u. Refused: NaN; l > u; a limit with 0 < |limit| < 1e-12; an interval narrower than 1e-9 of its limits
1  scale the matrix (E19); solve (E20) -> K, Z; solve (E21) -> room, v°
2  numeric elimination of A on the columns K, in floating point:
       columns by decreasing omega/s; in a column, the pivot is the largest entry of the rows left; none above 1e-9: free
       after each subtraction a - g, a result below 1e-11 max(|a|, |g|) is set to exactly 0
3  the same elimination, with the dependent fluxes of step 2, in whole numbers modulo the prime p = 2,147,483,629:
       coefficients as the exact decimals of the model; pivot = the row with fewest entries; inverse a^(p-2) mod p
       -> exact rank, exact pattern of zeros of N, rows of N that are proportional to one another
   refused if those fluxes depend on one another, or if an independent balance is left over
4  delete the entries of N that step 3 proves to be zero. Their largest effect is kept as `debris`; refused above 1e-6
5  t0: zero in instance v2, where no flux is fixed at a value other than zero. In general, a sparse LU solution with
   three rounds of refinement
6  groups (7.5); centre = the first mix p v° + (1 - p) v, p in {0, 0.1, 0.3, 0.6, 0.9, 1}, strictly inside all intervals
output  K, Z, N, t0, groups with their intervals, centre
```

### 7.5 Groups of proportional fluxes

In an unbranched pathway all fluxes are the same number up to a factor. Two fluxes belong to one group g when their rows of N have the same pattern and the same ratios modulo p. Within a group,

```math
v_j=\alpha_j\,x_g+\beta_j,\qquad
L_g=\max_{j\in g}\min\Bigl(\tfrac{l_j-\beta_j}{\alpha_j},\tfrac{u_j-\beta_j}{\alpha_j}\Bigr),\quad
U_g=\min_{j\in g}\max\Bigl(\tfrac{l_j-\beta_j}{\alpha_j},\tfrac{u_j-\beta_j}{\alpha_j}\Bigr)
\qquad\text{(E24)}
```

x_g is the flux of one member, a free one if there is any. The 5,999 fluxes of the liver form 4,037 groups, 2,722 of them free. The sampler works on groups and never repeats a wall.

### 7.6 The proof

Rounding could hide an error in either list, so both are proven with fractions of whole numbers, without rounding.

**The set Z is right.** The dual solution of (E20) gives a vector y ∈ ℚᵐ, corrected to exact fractions, with

```math
(y^{\top}S)_j=0\ \ (j\in K),\qquad \sigma_j\,(y^{\top}S)_j>0\ \ (j\in Z)
\qquad\text{(E25)}
```

For every feasible v, 0 = yᵀS v = Σ_{j∈Z} (yᵀS)_j v_j. Each term is a product of two numbers of equal sign, so it is at least 0. A sum of such terms is zero only if each one is, and therefore v_j = 0 for every j in Z. ∎

**The set K is right.** Take the free fluxes at the centre as exact fractions, solve the dependent ones exactly, and check that every balance is exactly 0 and that every flux in K is strictly between its limits. Such a point exists, so no flux of K is stuck at a limit, and around it all d free fluxes can move. ∎

**The dimension.** Columns that are independent modulo p are also independent over the fractions, so d ≤ |K| − rank_p(S_K) is a theorem. Equality could only fail if p divided certain determinants of S. In that case the free fluxes would obey one more equation, which the exact point above, with 2,722 unrelated values, would violate. It does not. So the dimension is certain for all practical purposes, though this last step is not a formal proof.

Both proofs run again in every one of the 83 runs (`proof_dual` and `proof_interior` in the record of the run).

### 7.7 Fingerprint

The first 8 bytes of the SHA-256 of S, l and u, read as a whole number, name the polytope. The fingerprint enters every random seed (8.5), so two cases never share random numbers even with the same seed.

## 8. The sampler

### 8.1 What it must do

Every point of 𝒫 is a state of the liver that agrees with what we know. Without more knowledge none is preferred, so the draws must follow the uniform law (E3). The sampler is a Markov chain: a point moves inside the body by random steps, and after enough steps its position no longer depends on where it started. The code is `sampling/sparse_chr.py`, with the inner loop in `sampling/_sweeps.cpp`.

### 8.2 One step

A **direction** D ∈ ℝᴳ says how the groups change together without breaking a balance. For a basis with free groups F and dependent groups E, direction a changes free group a by 1 and the dependent ones by column a of the table T:

```math
D_{F_a}=1,\qquad D_{F_{a'}}=0\ (a'\ne a),\qquad D_{E}=T_{\cdot a}
\qquad\text{(E26)}
```

From the point x the line x + t D stays inside the body for t between two ends:

```math
t_{\mathrm{lo}}=\max\Bigl\{\max_{D_g>0}\frac{L_g-x_g}{D_g},\ \max_{D_g<0}\frac{U_g-x_g}{D_g}\Bigr\},\qquad
t_{\mathrm{hi}}=\min\Bigl\{\min_{D_g>0}\frac{U_g-x_g}{D_g},\ \min_{D_g<0}\frac{L_g-x_g}{D_g}\Bigr\}
\qquad\text{(E27)}
```

The step goes to a uniform point of this chord:

```math
x\leftarrow x+t\,D,\qquad t=t_{\mathrm{lo}}+(t_{\mathrm{hi}}-t_{\mathrm{lo}})\,U,\qquad U\sim\mathrm{Uniform}[0,1)
\qquad\text{(E28)}
```

### 8.3 Why the draws are uniform

**Claim.** If x is uniform on the body and D is chosen without looking at x, the new point is uniform too.

**Proof.** Split the body into the parallel chords of direction D. Given its chord, a uniform x is uniform on it, because equal lengths of a chord carry equal volume. (E28) replaces the place on the chord by a new uniform place on the same chord. Neither the law of the chord nor the law on the chord changes. ∎

A mixture of such steps, or one after another, keeps the uniform law as well. The d directions of one basis span all the ways in which the body can move, and the body is convex with an interior. So the chain can reach every part of it, and the uniform law is the only one that it keeps. From any start the chain approaches that law.

Two conditions carry the argument. The directions, their order and their number must not depend on the present point. That is why everything learned from the pilot runs is frozen before the draws begin. And the order must be random: a fixed order also keeps the uniform law, but it mixed sums of many fluxes slowly, a fault that an early version had and that the check of the sums (E38) now guards against.

### 8.4 Good directions

A step is short if D pushes one group hard against a near wall. In units of the typical distance to the walls, W_g, the coefficient of dependent group i in direction a is |T_ia| W_{F_a} / W_{E_i}. Exchanging a free group with a dependent one changes all of them. With p the row of the largest coefficient in column a, one exchange (a pivot) is

```math
f_i=\frac{T_{ia}}{T_{pa}},\quad
T_{ic}\leftarrow T_{ic}-f_i\,T_{pc}\ (c\ne a),\quad
T_{ia}\leftarrow f_i\ (i\ne p),\quad
T_{pc}\leftarrow-\frac{T_{pc}}{T_{pa}}\ (c\ne a),\quad
T_{pa}\leftarrow\frac{1}{T_{pa}}
\qquad\text{(E29)}
```

**Algorithm (A7). One basis.**

```text
input   first table T with free and dependent groups; widths W; noise 0.7
W_g <- W_g exp(0.7 e_g), e_g ~ N(0, 1)                      a different basis for every noise
repeat up to 60 times:
    for each column a:
        p <- row with the largest |T_ia| W(free a) / W(dependent i)
        if that is above 2 and fewer than 20,000 exchanges were made: exchange a and p by (E29)
    stop when a pass exchanges nothing
output  d directions (E26), with few entries each, whose steps are all of a similar relative size
```

After the exchanges no coefficient is above 2 (`exchange` in the table of section 10). Twelve bases give 12 × 2,722 = 32,664 directions. Different bases move along different combinations, which helps where one basis is slow.

### 8.5 A whole run

**Algorithm (A8). 10,240 draws of one case.**

```text
input   prepared body (section 7), seed, fingerprint f
rng <- default_rng([seed, f])
1  corners:   32 vertices of the body, each the solution of min g·x with g ~ N(0, I) over the scaled fluxes
2  centre:    basis computed at the point 0.9 (mean of the corners, cut to the limits) + 0.1 v°
3  pilot 1:   16 chains: 30 draws 10 sweeps apart on the plain basis; slack of the last 20 -> 4 bases;
              40 draws 10 sweeps apart on those; drop 10. Basis computed again at the mean of the rest
4  pilot 2:   the same with 64 chains -> widths W_g = median over the last 4,000 states of min(x_g - L_g, U_g - x_g),
              but at least a thousandth of the standard deviation
5  bases:     12 by (A7). From here on nothing changes any more
6  starts:    chains 0-31 at the centre; chains 32-63 at the corners, pulled towards the centre by the first share of
              0.001, 0.003, 0.01, 0.03, 0.1, 0.3 that lies strictly inside
7  burn-in:   2,000 sweeps per chain, thrown away
8  draws:     160 per chain, one every 30 sweeps
9  checks of section 10. If only checks of convergence fail, go on from the last state with twice the spacing,
   three times at most
output  x (160 × 64 × G) and v = t0 + N z
```

A **sweep** is one step along each of the d directions of one basis. A liver run takes 64 × (2,000 + 160 × 30) × 2,722 ≈ 1.18·10⁹ steps after the pilots. All 83 runs passed at the first spacing.

Draw s of chain c is row 64 s + c of the files. After each draw the dependent groups are computed again from the free ones, so rounding does not build up.

### 8.6 The inner loop

Eight chains share a thread and one register of the processor (AVX2). They use the same directions in the same order and have different random numbers and positions.

**Algorithm (A9). Sweeps of eight chains.**

```text
input   x (G × 8), directions stored as lists (group i, value D_i) with the positive values first
for each sweep:
    b <- a basis at random, 0..11
    order <- a new random permutation of its d directions (Fisher-Yates)
    for a in order:
        hi <- +1e300; lo <- -1e300                                                     8 chains at once
        for each (i, D_i) of direction (b, a):
            far, near <- (U_i, L_i) if D_i > 0 else (L_i, U_i)
            hi <- min(hi, (far - x_i) · (1 / D_i));   lo <- max(lo, (near - x_i) · (1 / D_i))
        t <- lo + (hi - lo) · uniform() if hi > lo, else 0
        for each (i, D_i):  x_i <- fma(t, D_i, x_i)                         one rounding: x_i + t D_i
```

### 8.7 Random numbers

NumPy's `default_rng` (PCG64) makes the numbers of the preparation. Inside the loop each chain has a small generator of its own, xorshift64\*, with a state of 64 bits:

```math
z\leftarrow z\oplus(z\gg12),\quad z\leftarrow z\oplus(z\ll25),\quad z\leftarrow z\oplus(z\gg27),\quad
U=2^{-53}\Bigl\lfloor\frac{(2685821657736338717\,z)\bmod 2^{64}}{2^{11}}\Bigr\rfloor
\qquad\text{(E30)}
```

Stage number k of a run (pilots, draws, continuations) has the entropy (seed, f, k). `SeedSequence` splits it into 8 independent streams, one per group of 8 chains. Each stream gives nine states, eight for the chains and one for the order of the directions, and the random sequence of bases.

### 8.8 Same input, same bytes

- The stream of a group of chains does not depend on which thread runs it, so any number of threads gives the same file.
- The compiled kernel uses `-O3 -march=native -std=c++20 -ffp-contract=off` and explicit fused multiply-add. A second version in Numba gives the same bits, and it takes over when there is no compiler.
- The record of each run keeps the SHA-256 of its files. Repeating a run on another machine gives the same bytes only if the processor supports the same instructions and the libraries have the versions of [section 23](#23-how-to-rebuild-it). Otherwise it gives other draws of the same law.

### 8.9 A cap on the total flux

The two `budget` runs do not remove loops afterwards. They forbid them to grow, with one more limit:

```math
\sum_{j=0}^{n-1}w_j\,|v_j|\le R_{\max}=250\ \mathrm{mmol/gDW/h},\qquad
w_j=0\ \text{for exchanges and totals},\quad w_j=1\ \text{otherwise}
\qquad\text{(E31)}
```

The body stays convex, so (E28) stays valid with shorter chords. Along a direction the total f(t) = Σ w_i(|x_i + t D_i| − |x_i|) is convex and piecewise linear. With R = R_max minus the present total, the upper end of the chord comes from Newton steps, which reach the crossing from outside:

```math
t\leftarrow\max\Bigl(0,\ t-\frac{f(t)-R}{f'(t)}\Bigr)\quad\text{while}\quad f(t)>R+10^{-13}\sum_i w_i|x_i|+10^{-11}R
\qquad\text{(E32)}
```

at most 200 times, and the lower end in the same way. The chains start at a mix of the centre and the state with the least total. 250 is about 22 times that least total.

### 8.10 A second sampler, for contrast

`sampling/billiard.py` moves draws along straight lines that reflect on the walls like light on a mirror. This also keeps the uniform law, and it shares neither directions nor kernel with the first sampler. Each path starts in a random direction in coordinates where the draws look round, and its length is random. 360 draws are moved along 4 paths each. If the draws were not uniform, their means would drift. It compares five functions of every group (value, square, size, sign, distance to the nearest wall) before and after, and it is part of the tests of the code.

### 8.11 Why this method

General samplers take dense directions, so each step touches thousands of fluxes and is stopped by the nearest wall. Here a direction touches few groups, and the bases are chosen so that the steps are long. The idea of choosing by slack, freezing and mixing bases comes from network tomography (Hazelton 2015, doi 10.1214/15-AOAS805; Hazelton et al. 2021, doi 10.1093/biomet/asaa083), and the exchange of rows and columns to keep coefficients small from linear programming (Schork and Gondzio 2020).

## 9. Removing loops

### 9.1 The problem

Some reactions can run in a circle, A → B → C → A, and end where they began. Nothing drives such a circle, so a cell cannot keep it going. The balances allow it all the same, at any speed up to the general limit of 1,000. In a uniform draw these reactions have fluxes in the hundreds that mean nothing.

The reactions that can take part are those that can carry flux with every exchange closed. The set is found with the tools of section 7, keeping only the signs of the limits:

```math
J=\bigl\{\,j:\ \exists\,w,\ S\,w=0,\ w_j\ne 0,\ w_i=0\ (i\ \text{exchange}),\ \mathrm{sign}(w)\ \text{allowed}\,\bigr\}
\qquad\text{(E33)}
```

In the liver |J| = 1,815, and loops span a space of dimension 1,248. Almost half of the 2,722 free fluxes are therefore loops.

### 9.2 The remedy

In each draw the fluxes outside J stay as they are. Those inside are replaced by the smallest ones that do the same net work:

```math
F_J=\arg\min_{w}\ \sum_{j\in J}\omega_j\,|w_j|
\quad\text{subject to}\quad S_J\,w=b,\quad l_J\le w\le u_J,\qquad
b=-S_{\bar J}\,v_{\bar J}
\qquad\text{(E34)}
```

J̄ are the reactions outside J. ω_j = 1 + 0.01 U_j, with U from `default_rng(11)`, the same in all draws. These weights break ties between equal routes, so that the answer does not depend on the solver. A circle added to w only makes the sum larger, so the smallest solution has none.

**Algorithm (A10). Remove loops.**

```text
input   S, l, u, draws v (n × 10,240), J
b <- -S_rest v_rest, on the balances that J touches
Q <- orthonormal basis of {y : y S_J = 0};  b <- b - Q Qᵀ b          what no loop flux can balance: rounding only
     refuse the run if this moves a balance by more than 1e-10
split w = w⁺ - w⁻ with w⁺, w⁻ >= 0; solve in µmol, simplex with tolerances 1e-9
64 fixed blocks of 160 draws; inside a block each program starts from the solution of the one before
values below 1e-9 become 0; the rest is cut to the limits
```

The blocks are fixed so that the result does not depend on the number of threads.

### 9.3 What the result is

- For j outside J, F_j = v_j is a uniform draw.
- For j in J, F_j depends only on the fluxes outside J. It is the least flux that the rest of the network asks for, and not a uniform sample of the loop.
- Of the 1,815 reactions, about 550 are used in at least 1 % of the draws, and most others are zero in all of them. The largest flux falls from 1,000 to 1.17 mmol/gDW/h in the healthy average liver.
- The file keeps both: `flux` without loops, and `flux_uniform` with the uniform draws of J.
- With the minimum of (E34) a reaction inside J never runs against a parallel one. If real enzymes do run such futile cycles, they are not in F.

## 10. The checks of a run

A run is saved as valid only if every check passes. Otherwise it leaves a file `FAILED.json` and no draws. The checks ask three questions. Have the chains forgotten their start? Is the law the uniform one? Do the draws obey the balances and limits?

### 10.1 Have the chains forgotten their start?

Let y be one flux: 64 chains of 160 draws. The checks follow Vehtari et al. 2021 (doi 10.1214/20-BA1221), with ranks in place of values, so that heavy tails do no harm. With r the average rank of a draw among all M = 10,240,

```math
z=\Phi^{-1}\Bigl(\frac{r-3/8}{M+1/4}\Bigr)
\qquad\text{(E35)}
```

Each chain is cut in two, which gives 128 half chains of h = 80 draws. Let κ number them, 1 … 𝒦, with means z̄_κ and total mean z̄:

```math
W=\frac{1}{\mathcal{K}(h-1)}\sum_{\kappa,s}(z_{\kappa s}-\bar z_\kappa)^2,\quad
B=\frac{h}{\mathcal{K}-1}\sum_\kappa(\bar z_\kappa-\bar z)^2,\quad
\widehat{\mathrm{var}}=\frac{h-1}{h}W+\frac{B}{h},\quad
\hat R=\sqrt{\widehat{\mathrm{var}}/W}
\qquad\text{(E36)}
```

R̂ is 1 when all half chains agree. The larger of two values counts: that of y, and that of |y − median(y)|, which sees chains that differ in spread. The **effective sample size** says how many independent draws the 10,240 are worth. With the autocovariance γ_t at a distance of t draws,

```math
\gamma_t=\frac{1}{\mathcal{K}(h-1)}\sum_{\kappa}\sum_{s=0}^{h-t-1}\tilde z_{\kappa s}\,\tilde z_{\kappa,s+t},\qquad
\varrho_0=1,\quad \varrho_t=1-\frac{W-\gamma_t}{\widehat{\mathrm{var}}}
```

```math
\tau=-1+2\sum_{i=0}^{i^*}P_i,\quad P_i=\min_{i'\le i}\bigl(\varrho_{2i'}+\varrho_{2i'+1}\bigr),\qquad
\mathrm{ESS}=\frac{\mathcal{K}h}{\max\bigl(\tau,\ 1/\log_{10}(\mathcal{K}h)\bigr)}
\qquad\text{(E37)}
```

z̃ = z − z̄_κ, and i\* is the last pair before the first one that is zero or negative.

Two more checks see what single fluxes hide:

- **Sums.** Thirteen sums over all d free fluxes, each scaled to mean 0 and deviation 1, need the same R̂ and ESS. For k = 1 … 6 and a the place in the list of free fluxes,

```math
\sum_{a=0}^{d-1}\cos\!\Bigl(\frac{2\pi k a}{d}\Bigr)\tilde x_a,\qquad
\sum_{a=0}^{d-1}\sin\!\Bigl(\frac{2\pi k a}{d}\Bigr)\tilde x_a,\qquad
\sum_{a=0}^{d-1}\tilde x_a^2
\qquad\text{(E38)}
```

- **Starts.** The 32 chains that began at the centre and the 32 that began near corners must have the same means. For each group, z = (x̄₁ − x̄₂) / √(s₁²/32 + s₂²/32), with s² the variance of the 32 means of chains.

### 10.2 Is it the uniform law?

Along any direction, a uniform draw sits at a uniform place of its chord. For a direction D that the chains never used, let

```math
p=\frac{-t_{\mathrm{lo}}}{t_{\mathrm{hi}}-t_{\mathrm{lo}}}\in(0,1),\qquad
\mathbb{E}[p]=\tfrac12,\qquad 12\,\mathbb{E}\bigl[(p-\tfrac12)^2\bigr]=1
\qquad\text{(E39)}
```

It is measured on the last 2,560 draws and 600 directions. Each direction is a sum of three vectors of two fresh bases (noise 1.5 in place of 0.7) with normal weights. The mean, the spread and their z values over chains must stay within the limits of the table.

Two exact comparisons complete it: the walls that the kernel uses against the limits of every reaction, and the directions of every basis against the balances.

### 10.3 Do the draws obey?

```math
\text{balance}=\max_{i,q}\bigl|(S\,v^{(q)})_i\bigr|,\qquad
\text{relative}=\max_i\frac{\max_q|(S\,v^{(q)})_i|}{\mathrm{mean}_q\sum_j|S_{ij}|\,|v^{(q)}_j|},\qquad
\text{violation}=\max_{j,q}\bigl(l_j-v^{(q)}_j,\ v^{(q)}_j-u_j\bigr)
\qquad\text{(E40)}
```

After loops are removed the same is measured again, and R̂ and ESS are computed for every remade flux that at least 1 % of the draws use.

### 10.4 Limits, and what the 83 runs gave

The two runs with a cap keep their loops, so the rows on loops cover the other 81.

| Key in `DONE.json` | Quantity | Limit | Least | Median | Most |
| --- | --- | --- | --- | --- | --- |
| `dimension` | Dimension d of the polytope | – | 2,722 | 2,722 | 3,798 |
| `groups` | Groups of proportional fluxes | – | 4,037 | 4,037 | 5,824 |
| `reactions` | Fluxes stored per draw | – | 4,762 | 4,797 | 7,449 |
| `always_zero` | Open fluxes proven to be always zero | – | 2,683 | 2,749 | 2,751 |
| `loop_reactions` | Reactions that can loop | – | 1,815 | 1,815 | 1,982 |
| `loop_dimension` | Dimension of the loops | – | 1,248 | 1,248 | 1,378 |
| `ess_min` | Smallest effective sample size | ≥ 400 | 6,345 | 8,167 | 9,212 |
| `rhat_max` | Largest R̂ | < 1.01 | 1.0028 | 1.0035 | 1.0056 |
| `collective_ess_min` | Smallest effective size of the 13 sums | ≥ 400 | 9,714 | 10,092 | 10,358 |
| `collective_rhat_max` | Largest R̂ of the 13 sums | < 1.01 | 1.0006 | 1.0016 | 1.0028 |
| `loops_ess_min` | Smallest effective size after loop removal | ≥ 400 | 7,541 | 9,390 | 9,934 |
| `loops_rhat_max` | Largest R̂ after loop removal | < 1.01 | 1.0021 | 1.0028 | 1.0041 |
| `start_rms` | RMS z between the two kinds of start | < 1.25 | 0.965 | 1.016 | 1.065 |
| `start_max` | Largest z between them | < 6 | 3.38 | 3.89 | 5.30 |
| `chord.mean` | Mean place on the chord | 0.5 ± 0.003 | 0.49917 | 0.49998 | 0.50057 |
| `chord.spread` | Spread of that place, 1 if uniform | 1 ± 0.015 | 0.9902 | 1.0007 | 1.0082 |
| `chord.z_mean` | RMS z of the mean place | < 1.3 | 0.85 | 1.01 | 1.27 |
| `chord.z_spread` | RMS z of the spread | < 1.3 | 0.92 | 1.00 | 1.20 |
| `balance` | Largest \|S v\|, mmol/gDW/h | ≤ 1e-6 | 1.0e-13 | 3.0e-10 | 8.5e-10 |
| `relative` | Largest \|S v\| over turnover | < 1e-6 | 1.2e-13 | 1.0e-12 | 2.9e-11 |
| `violation` | Largest step beyond a bound | ≤ 0 | 0 | 0 | 0 |
| `step_error` | Error of one step, scaled | < 1e-6 | 9.6e-14 | 1.1e-12 | 1.0e-11 |
| `wall_error` | Error of a wall, scaled | < 1e-6 | 2.0e-16 | 1.7e-15 | 8.1e-15 |
| `loops_balance` | Largest \|S v\| after loop removal | ≤ 1e-6 | 6.5e-10 | 1.1e-09 | 3.6e-09 |
| `loops_moved` | Balance moved by loop removal | ≤ 1e-10 | 2.5e-15 | 1.3e-14 | 2.1e-13 |
| `loops_violation` | Largest step beyond a bound after it | ≤ 0 | 0 | 0 | 0 |
| `stored_balance` | Largest \|S v\| of the stored float32 | measured only | 3.9e-07 | 4.2e-07 | 1.9e-06 |
| `exchange` | Largest entry of a basis after the pivots | ≤ 2 | 1.997 | 2.000 | 2.000 |
| `debris` | Rounding cleaned from the basis, over the slack | ≤ 1e-6 | 5.4e-17 | 2.6e-12 | 9.0e-11 |
| `near_vertices` | Chains started near a vertex | ≥ 16 | 32 | 32 | 32 |
| `room` | Room ρ of the case | ≥ 1e-5 | 0.052 | 0.127 | 0.386 |

Four more conditions are yes or no, and all hold: no value that is not a finite number, no flux that a chain never moves, all 10,240 programs of (E34) solved, and both proofs of [7.6](#76-the-proof). In the runs with a cap, the largest total is within one part in 10⁹ of the cap.

If only checks of convergence fail, the run goes on with twice the spacing, up to three times. If only the remade fluxes fail to converge, it starts again with a spacing of 60 and then 120. Neither happened.

### 10.5 What the draws are good for

With an effective size of n_eff, the mean of a flux with standard deviation σ has a standard error of σ/√n_eff. With the smallest value found, 6,345, that is 1.3 % of σ. The 5 % quantile is off by about 0.3 percentage points of probability.

## 11. Runs, files and the chain of hashes

### 11.1 The campaign

83 runs: the three average livers with seeds 1, 2 and 3, and every other case with seed 1. The list is in `config/human_gem_campaign.yaml`, and [appendix C](#appendix-c-the-83-runs) gives each run with its results. A run took 59 to 180 s with three threads, with three or four runs at a time on one desktop computer.

**Algorithm (A11). Work through a list of units.** Several workers may run at once, and any of them may be killed at any time.

```text
hash <- SHA-256 over names and contents of the source files that the unit depends on
for each unit of the list, again and again until a full pass finds nothing to do:
    wanted <- (parameters, hash, SHA-256 of the instance)
    if DONE.json or FAILED.json holds exactly `wanted`: skip
    if the source files have changed since the worker started: stop, to start again with the new code
    take the lock of the unit's folder (flock); if another worker has it: skip
    count the attempt on disk before starting; after 3 attempts write FAILED.json
    work in the empty folder part/
    a check that does not pass  -> FAILED.json, not tried again: the same input gives the same answer
    an error                    -> recorded; may be tried again
    success -> SHA-256 of every file, fsync, rename to its place; DONE.json last
```

A finished unit becomes stale by itself when its parameters, its instance or its code change.

### 11.2 Files of a run

Folder `results/human_gem_sampling/v2/runs/<run_id>/`:

| File | Contents |
|---|---|
| `fluxes.safetensors` | `v` float32 [10,240 × fluxes that ever move], loops removed; `rxn` int32, the column of S of each column of `v`; `v_uniform`, `rxn_uniform`: the same for the uniform draws of J. Row 64 s + c is draw s of chain c |
| `summary.parquet` | one row per reaction, 12,685: id, mean, sd, q05, q25, q50, q75, q95, ess, rhat, moves, in_loop |
| `DONE.json` | parameters, hashes of code, instance and files, all checks, attempts, threads, seconds, time |

Example, `avg_healthy_s1`: `v` is 10,240 × 4,792 and `v_uniform` 10,240 × 1,815, in 270,649,780 bytes.

The summary uses all 10,240 draws. The deviation divides by M, not by M − 1. Quantiles interpolate linearly between ordered draws.

### 11.3 Files of an instance

Folder `results/human_gem_sampling/instances/v2/`. An instance is written once and never changed, so the sampler never reads tables that someone may be editing.

| File | Contents |
|---|---|
| `networks/<network>/S.npz` | S by columns, float64 |
| `networks/<network>/reactions.parquet` | id, name, equation, limits of the release, limits after the corrections, gene rule, whether it is added or an exchange |
| `networks/<network>/rows.parquet` | id, kind (metabolite or total), name, compartment |
| `networks/<network>/corrections.parquet` | every corrected limit, before and after, with reason and source |
| `bounds.safetensors` | `<case>.lb` and `<case>.ub`, float64, for 77 cases |
| `cases.parquet`, `inputs.parquet` | one row per case; one row per case and measured flux |
| `INSTANCE.json` | version, commit and SHA-256 of every file above |

### 11.4 From the release to a number in the graph

```text
Human-GEM commit 142eb12c…  +  config/*.csv at a commit of this repository
   -> instance v2, SHA-256 0bc12d7e6f25b54363523ca94c9b64a8d855c5cc62e089fb557cd2a72dfae650
      -> run: DONE.json holds the hash of the instance, of the code and of its files
         code of the sampler, SHA-256 f06b4b4b36c2418964f257275060f48bc581bd5245d45ec965a8e151a131dee1
         -> fluxes/run_<run_id>.safetensors: its header holds the SHA-256 of the run it was made from
            -> checksums.sha256 of the graph
```

`python -m pku_wbm.campaign verify` recomputes the hashes of all finished units.

## 12. The graph

### 12.1 From the release to nodes and edges

The nodes of the network come from 15 files of the release: the model itself, the annotation tables, the published energies, the quality reports and the lists of retired identifiers. The model file is YAML, and it is read with a loader that keeps every value as text or number exactly as written, because a plain loader turns the metabolite code `NO` into "false". The object is accepted only if the 15 files can be written again from it without a single difference (check 1 of [section 18](#18-the-checks-of-the-graph)).

| Node type | Order of its nodes | How it is made |
|---|---|---|
| reaction | the release, then the 8 added ones | columns of S |
| metabolite | the release | rows of S that are not totals |
| compound | alphabetical | metabolites without their compartment letter |
| gene | the release | – |
| protein | first appearance along the genes | UniProt accessions of the genes |
| enzyme | first appearance along the reactions | alternatives of the gene rules (E10) |
| constraint | the 5 totals | rows of S that are totals (E5) |
| compartment | c e g i l m n r x | – |
| subsystem | first appearance along the reactions | – |

Nothing is merged or dropped. The 12,677 reactions of the release are all there, including the 8 that it already closes.

### 12.2 S as edges

Each nonzero S_ij is one edge with the signed value in `stoich`:

```math
S_{ij}<0:\ \ (i,\ \texttt{substrate\_of},\ j),\qquad
S_{ij}>0:\ \ (j,\ \texttt{produces},\ i),\qquad
S_{m'+k,\,j}=c_{kj}:\ \ (j,\ \texttt{enters},\ k)
\qquad\text{(E41)}
```

with m′ = 8,349 metabolites. `position` keeps the place of the metabolite in the equation of the source. The matrix comes back by adding the three lists into a sparse matrix. The function `matrix()` of `load_bundle.py` does this.

### 12.3 Lists of unequal length

A molecule has 1 to 786 atoms, a protein up to 5,537 residues. Such lists are stored one after another in one array, with an array of pointers `<name>_ptr`. Item k has rows

```math
\mathrm{rows}(k)=\{\mathrm{ptr}_k,\ \mathrm{ptr}_k+1,\ \dots,\ \mathrm{ptr}_{k+1}-1\},\qquad \mathrm{ptr}_0=0
\qquad\text{(E42)}
```

An item without data has ptr_k = ptr_{k+1}.

### 12.4 What a reaction carries from the release

**Type.** The first rule that applies gives `type_code`:

| Order | Type | Rule | Reactions |
|---|---|---|---|
| 1 | exchange | one side of the equation is empty and its only metabolite is outside the cell | 1,654 |
| 2 | transport | the same compounds on both sides, in different compartments | 4,117 |
| 3 | pool_or_biomass | the objective, the subsystem of pool reactions, or "pool" or "biomass" in the name | 109 |
| 4 | transport_coupled | some compound on both sides, together with chemistry | 486 |
| 5 | chemical | everything else | 6,311 |
| – | unknown (code 0) | the 8 added reactions | 8 |

`sbo_code` gives the matching term of the Systems Biology Ontology.

**Residuals.** With A the atoms and q the charges of the metabolites, what a reaction creates or destroys is

```math
\Delta A_{je}=\sum_i S_{ij}\,A_{ie},\qquad
\Delta q_j=\sum_i S_{ij}\,q_i,\qquad
\Delta M_j=\sum_i S_{ij}\,M_i
\qquad\text{(E43)}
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
\qquad\text{(E44)}
```

| Attribute | Shape | Content |
|---|---|---|
| `flux_mean`, `flux_sd` | 12,685 × 59 | μ and σ |
| `p_forward`, `p_reverse` | 12,685 × 59 | p⁺ and p⁻ |
| `flux_quantiles` | 12,685 × 59 × 5 | 5, 25, 50, 75 and 95 % |
| `flux_ess`, `flux_rhat` | 12,685 × 59 | convergence; unknown where nothing moves |
| `lb_run`, `ub_run` | 12,685 × 59 | the limits given to the sampler, l^r and u^r |
| `status_run` | 12,685 × 59 | codes 0 to 7, table in [6.11](#611-what-the-limits-leave) |
| `is_input_run` | 12,685 × 59 | the flux was held in a narrow window, so it is not a prediction |
| `is_active` | 12,685 | some draw of some run has a flux: 8,483 reactions |
| `in_loop` | 12,685 | in J in some run: 1,982 reactions |
| `is_input` | 12,685 | held in some run of the liver: 23 reactions |

For the two HepG2 runs, whose network lacks the 8 added reactions, the totals are computed as sums of the drawn fluxes by (E5).

**Why a flux is zero.** `status_run` is the first rule that applies: 7, the reaction is not in the network of the run; 0 if its limits are open; otherwise the stage that closed it, 1 the release, 2 the corrections, 3 the liver setting, 4 gene expression, 5 the balances. An open reaction that no draw moves gets 6. The table `bound_change` lists every change of a limit from the release to the three average livers, with its reason:

| Stage | `all` | `avg_healthy` | `avg_mild` | `avg_pku` |
| --- | --- | --- | --- | --- |
| corrections | 192 | 0 | 0 | 0 |
| liver setting | 0 | 1,631 | 1,634 | 1,632 |
| gene expression | 0 | 421 | 421 | 421 |
| mass balance | 0 | 1,780 | 1,780 | 1,780 |
| measurement | 0 | 23 | 20 | 22 |

### 12.6 The files of draws

`fluxes/run_<run_id>.safetensors`, one per run:

| Tensor | Shape | Content |
|---|---|---|
| `flux` | 10,240 × 8,483, float32 | F^r in the columns `active_rows`, the same columns in every run |
| `active_rows` | 8,483, int64 | numbers of the reactions |
| `flux_uniform` | 10,240 × 1,815, float32 | uniform draws of the reactions of J; other widths in 1.2 |
| `uniform_rows` | 1,815, int64 | their numbers |
| `num_reactions` | 1 | 12,685 |

The header holds the run, person, condition, seed, variant, split, number of chains, unit and the SHA-256 of the run. Row 64 s + c is draw s of chain c. The full vector of draw q is zero except in `active_rows`:

```math
v^{(q)}\in\mathbb{R}^{12685},\qquad v^{(q)}_{\mathrm{active\_rows}[k]}=\texttt{flux}[q,k]
\qquad\text{(E45)}
```

### 12.7 Runs in the graph

59 of the 83 runs are in the graph. The 23 `loo` runs are tests of the study and `gem211` uses another list of reactions; the table `excluded_run` names them. The runs are split by person, so that no one is on two sides:

| Split | Who | Runs |
|---|---|---|
| train | p00 to p13 and the average person, with all its variants | 45 |
| val | p14 to p16 | 6 |
| test | p17 to p19 | 6 |
| none | HepG2, which is not a person | 2 |

## 13. Chemistry of the compounds

### 13.1 Compound and metabolite

A **metabolite** is a compound in a place: glucose in the cytosol and glucose in the blood are two metabolites, because transport between them is a reaction. A **compound** is the molecule itself. The 8,349 metabolites are forms of 4,096 compounds. Structures, fingerprints and energies belong to the compound; balances and concentrations to the metabolite.

### 13.2 Formula, mass and charge

Row k of `elements` counts the atoms of compound k in 25 columns:

| Column | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Element | H | C | N | O | P | S | F | Cl | Br | I | Se | Fe | Co | Na | K | Li | Mg | Ca | Zn | Cu | As | Ba | R | X | Y |
| Atomic mass, Da | 1.008 | 12.011 | 14.007 | 15.999 | 30.9738 | 32.06 | 18.9984 | 35.45 | 79.904 | 126.904 | 78.971 | 55.845 | 58.9332 | 22.9898 | 39.0983 | 6.94 | 24.305 | 40.078 | 65.38 | 63.546 | 74.9216 | 137.327 | – | – | – |

R, X and Y stand for groups that the release does not specify; 702 compounds have one (`is_generic`), and 7 have no formula at all. The mass is M_k = Σ_e A_ke · m_e, partial for a generic compound. `charge` is the net charge of the form that the model uses.

42 compounds take part in very many reactions and link everything with everything. They are marked `is_currency`, a judgement: ADP, AMP, ATP, Ca2+, CDP, chloride, CMP, CO2, CoA, CTP, FAD, FADH2, ferricytochrome C, ferrocytochrome C, GDP, GMP, GTP, H+, H2O, H2O2, HCO3-, K+, Na+, NAD+, NADH, NADP+, NADPH, NH3, NH4+, O2, PAP, PAPS, Pi, PPi, SAH, SAM, sulfate, ubiquinol, ubiquinone, UDP, UMP, UTP.

### 13.3 From SMILES to the protonation of the model

A SMILES is a line of text that describes a molecule, such as `[NH3+][C@@H](Cc1ccccc1)C(=O)[O-]` for phenylalanine. The release gives one for 3,312 of the compounds, often in another state of protonation than its formula. The structure must have the atoms and the charge of the model, or the balances of the graph and its chemistry would disagree.

**Algorithm (A12). Fit a structure to the model.**

```text
input   SMILES; formula and charge of the model
remove isotopes. No SMILES -> "missing"; unreadable -> "unparsable"
a group R in the structure               -> "generic": keep it
a group R only in the formula            -> "model formula generic": keep it
same atoms, same charge                  -> "identical"
     if an acid group of pKa <= 7 (sulfonic, phosphoric, carboxylic) and an amine, amidine or guanidine
     are both neutral, move the proton from the first to the second: the real form in water
different heavy atoms                    -> "different"
hydrogens and charge differ unequally    -> "hydrogens"
otherwise the difference is a number of protons, x:
     x < 0: |x| times, take a proton from the strongest acid of the table of acids that is present
     x > 0: x times, give a proton to the strongest base of the table of bases
     among equal groups, the first in the canonical order of RDKit
     -> "protons" if atoms and charge now agree, else "protons unresolved"
```

The tables of acids and bases are in [appendix G](#appendix-g-chemical-patterns). Two SMILES were corrected by hand.

**Gaps.** For a compound without structure, a reaction may give it. If exactly one unknown acyl group is joined to coenzyme A, glycine, taurine, carnitine or cholesterol, in a reaction with at most 14 compounds, the structure is the known acid joined to the known carrier. This gave 37 structures. MetaNetX gave 9 more. All must have the formula of the model (class "filled").

| Class | Compounds | Structure equals the model |
|---|---|---|
| identical | 2,875 | yes |
| filled | 46 | yes |
| protons | 27 | yes |
| generic | 403 | known part only |
| model formula generic | 6 | – |
| different | 1 | no |
| missing | 738 | no structure |

The first three classes, 2,948 compounds, are called **whole**. 3,358 compounds have a structure.

### 13.4 Atoms and bonds

Molecule k is a small graph of its own, with atoms in the rows of `atom_ptr` and bonds in those of `bond_ptr`. Hydrogens are atoms like the others.

| Array | Columns |
|---|---|
| `atom_feat`, int16 | z, atomic number (0 for a group R); formal charge; aromatic; hybridisation (1 sp, 2 sp², 3 sp³, 4 sp²d, 5 sp³d, 6 sp³d², 0 other); chirality (1 clockwise, 2 counter-clockwise, 0 none); hydrogens on the atom; cap (1 = stands for a group R) |
| `atom_pos`, float32 | x, y, z in ångström |
| `atom_partial_charge`, float32 | partial charge of the MMFF94s force field |
| `bond_ends`, int32 | the two atoms, counted from 0 inside the molecule |
| `bond_feat`, int8 | order (1, 2, 3, 4 aromatic, 5 dative); stereo (1 Z or cis, 2 E or trans, 0 none); conjugated; in a ring |

### 13.5 Shapes in space

**Algorithm (A13). One conformer per molecule.**

```text
no conformer for molecules above 200 heavy atoms; one atom: the origin
groups R are methyl groups while the molecule is folded, then they become z = 0 again
embed with ETKDGv3, seed 42 + number of the attempt, 40 tries in each of up to five ways:
     1 standard; 2 random start coordinates; 3 the same with a new seed;
     4 also ignore failures of smoothing and drop the torsion preferences; 5 the same with a new seed
relax with the MMFF94s force field, dielectric constant 80, up to 10 × 500 steps; UFF if MMFF94s has no parameters
check that the stereochemistry survived
```

MMFF94s was used for 3,293 molecules and UFF for 33. Another 14 are only embedded, and 13 are single atoms. 5 structures have no conformer. In 20 molecules the relaxation did not finish (`converged`), and 2 lost some stereochemistry (`stereo_kept`). A conformer is one plausible shape in water, not a measured one, and not the shape inside an enzyme.

The dielectric constant weakens the attraction of charges as water does. Without it, molecules such as ATP fold onto themselves.

### 13.6 Descriptors and fingerprint

- Mass and exact mass, polar surface (TPSA), estimated partition between octanol and water (Crippen logP) of the neutral form, hydrogen bond donors and acceptors, rotatable bonds, rings, aromatic rings, share of sp³ carbons, and stereocentres defined and undefined. All are from RDKit.
- `morgan`: the Morgan fingerprint of radius 2 with chirality, 2,048 bits packed into 256 bytes, the highest bit first. Bit b is `(morgan[b // 8] >> (7 − b % 8)) & 1`. Two molecules a and b compare by the Tanimoto similarity:

```math
\mathrm{Tanimoto}(a,b)=\frac{|a\wedge b|}{|a\vee b|}
\qquad\text{(E46)}
```

### 13.7 The example

| | Phenylalanine | Tyrosine | Tetrahydrobiopterin | 4a-Hydroxytetrahydrobiopterin | O₂ |
|---|---|---|---|---|---|
| Compound | `MAM02724` | `MAM03101` | `MAM02978` | `MAM00965` | `MAM02630` |
| Formula | C9H11NO2 | C9H11NO3 | C9H15N5O3 | C9H15N5O4 | O2 |
| Charge | 0 | 0 | 0 | 0 | 0 |
| Atoms | 23 | 24 | 32 | 33 | 2 |
| pKa values | 9.45, 2.47 | 9.79, 9.19, 2.00 | 13.55, 11.37, 6.13 | 13.51, 10.98, 2.87 | none |
| logP, neutral form | 0.64 | 0.35 | −1.70 | −3.77 | 0.07 |
| Polar surface, Å² | 67.8 | 88.0 | 136.3 | 152.6 | 34.1 |

Tyrosine is phenylalanine with one oxygen more, on the ring. The oxygen comes from O₂; its other atom goes to the pterin.

## 14. Thermodynamics

### 14.1 What the energies are for

A reaction runs only in the direction in which its Gibbs energy falls. The graph gives an energy for the compounds and reactions where one can be estimated. These energies are attributes. No limit of a run depends on them; only the 14 corrections of (E6) use energies, and those are the ones published with the release.

The method is component contribution as fitted by eQuilibrator 0.8.1. It joins measured equilibrium constants with estimates from the chemical groups of a molecule. We read its data files and compute the energies ourselves, because the reactions here cross membranes and use the compounds of Human-GEM.

### 14.2 Which entry is each compound?

**Algorithm (A14). Find a compound in eQuilibrator.**

```text
input   formula, charge, names, identifiers, InChI, SMILES of the compound
a group R in the formula -> "generic formula"
candidates in this order: cross-references (MetaNetX, KEGG, ChEBI, HMDB, LIPID MAPS, BiGG, SEED), InChI, InChIKey,
     its first 14 letters (same atoms and bonds, other stereochemistry), name
take the first candidate whose formula, with the charge taken away as protons, equals that of the model,
     and that has an energy
if a candidate is the right compound but the method cannot decompose it: stop, "not decomposable".
     It never gets the energy of an isomer: this is the case of quinonoid dihydrobiopterin
otherwise an isomer of the same formula with Tanimoto >= 0.9 (Morgan, radius 2) may stand in: "proxy"
```

| Result | Compounds |
|---|---|
| found by a cross-reference | 1,431 |
| by InChI or the skeleton of its key | 95 |
| by name | 3 |
| by an isomer (proxy) | 45 |
| **with energy** | **1,574** |
| no match | 1,083 |
| generic formula | 714 |
| formula differs | 625 |
| not decomposable | 100 |

### 14.3 Energy of formation

Compound c is a vector x_c over the compounds with measurements and the chemical groups. It has a single 1 if the compound was measured (354 compounds), or its numbers of groups (1,220). With the fitted energies μ,

```math
\Delta_fG^{\circ}_c=x_c\cdot\mu
\qquad\text{(E47)}
```

Errors of different compounds are related, because they share measurements and groups. The covariance of the fit, C, is factored once, and each compound keeps 590 numbers:

```math
C=\mathrm{MSE}_{rc}\,R_r^{\top}R_r+\mathrm{MSE}_{gc}\,R_g^{\top}R_g=L^{\top}L,\qquad
U_c=x_c\,L^{\top}\in\mathbb{R}^{590},\qquad
\mathrm{sd}(\Delta_fG^{\circ}_c)=\lVert U_c\rVert
\qquad\text{(E48)}
```

R_r = [S⁺P_r, 0] and R_g = [(GS)⁺Gᵀ P_n, (GS)⁺] are matrices of the fit, read from its parameters. Eigenvalues of C below 10⁻⁹ of the largest are dropped. The factor is `ragged/compound/dGf_cov_factor`.

### 14.4 The conditions of a compartment

In a cell a compound is a mix of forms with more or fewer protons and magnesium ions. Form s has charge z_s, h_s protons, g_s magnesium ions and an energy δ_s, relative to the reference form and divided by RT. At a given pH and ionic strength I,

```math
a_s=-\delta_s-h_s\ln(10)\,\mathrm{pH}-g_s\Bigl(\ln(10)\,\mathrm{pMg}+\frac{455.3}{RT}\Bigr)+\frac{D(I)}{RT}\,(z_s^2-h_s-4g_s)
```

```math
\mathrm{shift}=-RT\,\ln\sum_s e^{a_s},\qquad
\pi_s=\frac{e^{a_s}}{\sum_{s'}e^{a_{s'}}},\qquad
\Delta_fG'^{\circ}=\Delta_fG^{\circ}+\mathrm{shift}
\qquad\text{(E49)}
```

```math
D(I)=\frac{\alpha}{I^{-1/2}+1.6},\qquad
\alpha=9.20483\cdot10^{-3}\,T-1.284668\cdot10^{-5}\,T^2+4.95199\cdot10^{-8}\,T^3
\qquad\text{(E50)}
```

T = 298.15 K, RT = 8.31·10⁻³ · T = 2.478 kJ/mol, pMg = 3, and 455.3 kJ/mol is the energy of the magnesium ion with its sign changed. π_s are the shares of the forms. The means Σ π_s h_s, Σ π_s g_s and Σ π_s z_s are `mean_bound_H`, `mean_bound_Mg` and `mean_charge`.

| Code | Compartment | Metabolites | pH | Ionic strength, M | Electric potential, mV |
| --- | --- | --- | --- | --- | --- |
| `c` | Cytosol | 3,279 | 7.2 | 0.25 | 0 |
| `e` | Extracellular | 1,654 | 7.4 | 0.25 | 30 |
| `g` | Golgi apparatus | 358 | 6.6 | 0.25 | 0 |
| `i` | Inner mitochondria | 2 | 7.2 | 0.25 | 0 |
| `l` | Lysosome | 449 | 5 | 0.25 | 19 |
| `m` | Mitochondria | 928 | 8 | 0.25 | -155 |
| `n` | Nucleus | 204 | 7.2 | 0.25 | 0 |
| `r` | Endoplasmic reticulum | 974 | 7.2 | 0.25 | 0 |
| `x` | Peroxisome | 501 | 7 | 0.25 | 0 |

### 14.5 Energy of a reaction

Let ν_i = S_ij be the coefficients of the metabolites and ν_c their sums per compound. Then

```math
\Delta_rG'^{\circ}=\sum_{c\neq H^+}\nu_c\,\Delta_fG^{\circ}_c+\sum_{i\neq H^+}\nu_i\,\mathrm{shift}_i
\;-\;RT\ln(10)\sum_i\nu_i\,\mathrm{pH}_i\,n^H_i\;+\;\mathcal{F}\sum_i\nu_i\,\varphi_i\,q_i
\qquad\text{(E51)}
```

The last two sums apply only when the reaction touches several compartments. The first is the work of moving protons between places of different pH, with n^H the hydrogens of the formula in the model. The second is the work of moving charge q through the potential φ, with 𝓕 = 96.485·10⁻³ kJ/mol/mV. From it follow

```math
\Delta_rG'^{m}=\Delta_rG'^{\circ}+RT\ln(10^{-3})\sum_i{}^{*}\nu_i,\qquad
\mathrm{sd}=\Bigl\lVert\sum_c\nu_c\,U_c\Bigr\rVert,\qquad
\log_{10}K'_{eq}=-\frac{\Delta_rG'^{\circ}}{RT\ln 10}
\qquad\text{(E52)}
```

```math
\begin{aligned}
\Delta G_{\min}&=\Delta_rG'^{\circ}+RT\sum_i{}^{*}\min_{c}\,(\nu_i\ln c)-1.96\,\mathrm{sd},\\
\Delta G_{\max}&=\Delta_rG'^{\circ}+RT\sum_i{}^{*}\max_{c}\,(\nu_i\ln c)+1.96\,\mathrm{sd},
\end{aligned}
\qquad c\in[10^{-6},10^{-2}]\ \mathrm{M},\qquad
\ln\gamma=\frac{2}{\sum_i^{*}|\nu_i|}\,\frac{\Delta_rG'^{m}}{RT}
\qquad\text{(E53)}
```

Σ\* leaves out water and H⁺. `dGm_prime` is the energy with every reactant at 1 mM, `ln_gamma` the reversibility index of Noor et al.: near 0 the direction is open, far from 0 it is fixed.

**When there is none.** The first reason that applies is in `dG_skip_reason`:

| Reason | Reactions | Meaning |
|---|---|---|
| boundary | 1,654 | an exchange |
| not balanced | 153 | an atom other than hydrogen is missing, or hydrogen and charge do not agree |
| compound without energy | 3,712 | a compound that changes has none |
| outside group contribution | 183 | the fit cannot determine the sum: the part of the vectors outside the measured space does not cancel (above 10⁻⁶) |
| **with energy** | **6,975** | 4,117 exact (only transport, no compound changes), 1,084 from measurements, 1,774 with groups |

### 14.6 How sure they are

- `dG_flag_proxy` (283 reactions): an isomer stands in for a compound.
- `dG_flag_bound_cofactor` (301): FAD, FMN or ubiquinone, which work bound to a protein or in the membrane, are treated as free.
- `dGm_release` is the value published with Human-GEM; it is marked usable when its error is below 1,000 kJ/mol (3,130 of 3,583).
- `dGm_best` is our own estimate where there is one (6,975). Otherwise it is the published one if its error is below 100 kJ/mol (909). Otherwise it is unknown (4,801).

### 14.7 The example

The energies of all five compounds of PAH are known, but not that of the reaction: 4a-hydroxytetrahydrobiopterin has a group that no measured reaction fixes, so the reason is "outside group contribution". The release publishes −226 ± 49,656 kJ/mol, an error that makes it unusable. The graph says "unknown", which is the honest answer, although chemists know that breaking the O–O bond makes this reaction run one way.

## 15. Proteins and their structures

### 15.1 From gene to protein

A gene of the model is an Ensembl identifier. The release links it to entries of UniProt, and each entry becomes a protein node: 2,852 proteins, joined to their genes by the relation `encodes`. UniProt release 2026_04 serves 2,851 of them, 2,848 reviewed by its curators. The other accession has been withdrawn (`served` = 0).

A protein is a chain of residues s₁ s₂ … s_L, with L from tens to 5,537 (median 475). It is written with one letter per residue; the sequence is in the table `protein` with its checksums, function, catalytic activity, cofactor, pathway, domains, keywords and identifiers in other databases.

### 15.2 The predicted structure

The models of AlphaFold DB (version 6) give coordinates for each residue. A model is taken **only if its residues are the sequence of the entry**, one by one, because a model of another isoform would put a mutation in the wrong place. 2,807 proteins have one.

| Array, one row per residue | Type | Content |
|---|---|---|
| `residue_xyz` | float32 [5, 3] | positions in Å of N, Cα, C, O and Cβ. Glycine has no Cβ: unknown |
| `residue_plddt` | float32 | confidence of the prediction, 0 to 100 |
| `residue_aa` | uint8 | code 0 to 22 of the amino acid: 0 ALA, 1 ARG, 2 ASN, 3 ASP, 4 CYS, 5 GLN, 6 GLU, 7 GLY, 8 HIS, 9 ILE, 10 LEU, 11 LYS, 12 MET, 13 PHE, 14 PRO, 15 SER, 16 THR, 17 TRP, 18 TYR, 19 VAL, 20 SEC, 21 PYL, 22 UNK |

All models together have 1,554,283 residues. The mean confidence of a protein is 85.4 on average, and 20.5 % of the residues are below 70, where the position means little; many of these are loose tails. The models have no ligand, no metal, no partner chain and no movement.

A check of geometry: two neighbouring Cα atoms of a real chain are 3.8 Å apart. In every model more than 95 % of the steps are within 0.3 Å of it.

### 15.3 A vector that stands for the sequence

`emb_prott5` has 1,024 numbers per protein, float16. They are the mean over the residues of the last layer of ProtT5, a language model trained on protein sequences, as published by UniProt. Proteins of similar family and function get similar vectors. No single coordinate has a meaning.

### 15.4 Measured structures of PAH

Two crystal and electron microscopy structures of the human enzyme are kept apart, in `ragged/experimental/*`:

| Entry | What it is | Chains and residues |
|---|---|---|
| 6N1K | resting tetramer, without activator | A 419, B 420, C 423, D 414 |
| 6HYC | with tetrahydrobiopterin bound; two half tetramers in the unit | A 423, B 424, C 423, D 423 |

`residue_number` gives the place of each residue in the sequence, since measured structures lack the parts that are disordered. `residue_b_factor` tells how much an atom moves or how uncertain it is; it is the opposite of a confidence.

### 15.5 Enzymes

An enzyme node is one alternative of a gene rule: the least set of genes that catalyses the reaction, by (E10). Genes join it by `subunit_of`, and it joins reactions by `catalyses`. The graph has 2,913 enzymes. The relation says which genes must be there together; it does not say how many copies of each. PAH, for example, is one node with one gene, although four copies of the chain form the enzyme.

### 15.6 Expression

`hpa_ntpm` is the amount of messenger RNA of each gene in 51 tissues, in normalised transcripts per million, from the consensus table of the Human Protein Atlas. `liver_ntpm` is its liver column. PAH has 1,317 in the liver, the highest of all tissues; the kidney follows with 464. These columns describe the gene. They are not what opened or closed the limits: that was the choice of [5.4](#54-expression-and-which-reactions-the-liver-lacks).

### 15.7 The example

| | Phenylalanine hydroxylase |
|---|---|
| Gene | `ENSG00000171759`, symbol PAH, NCBI Gene 5053 |
| Protein | `P00439`, PH4H_HUMAN, 452 residues, 51,862 Da |
| Enzyme code | EC 1.14.16.1 |
| Cofactor | Fe²⁺, held by residues 285, 290 and 330; the pterin is a substrate that is used up and recycled |
| Domains | ACT, residues 36–114, which senses phenylalanine; then the catalytic domain and the tail that joins four chains |
| Form | dimer and tetramer |
| Predicted structure | mean confidence 88.7 |
| Measured structures | 20 entries in the Protein Data Bank |
| Row of the protein in the graph | 2,197 |

In phenylketonuria changes in this gene make the enzyme unstable or slow. The runs express that only as a lower limit u for the flux of `MAR08539`. They do not model a particular mutation.

## 16. Texts, ontologies and diseases

These columns are for reading and searching. None of them is a number that enters a run.

### 16.1 The rule for outside identifiers

An identifier from another database is added to a compound only if that entry has the same atoms, hydrogen aside; among several, those with the same charge come first. The charge and the formula of a compound always come from Human-GEM, since ChEBI often describes another state of protonation. `chebi_from` and `metanetx_from` tell the route: "release" or "via" another database.

2,692 compounds have an entry of ChEBI and 3,848 one of MetaNetX. 1,892 have a definition in words and 1,627 a list of roles, such as "human metabolite". If the entry lacks one, it is taken from its conjugate acid or base, and `definition_from` says so.

The table `identifier_status` tells which identifiers of the release are still valid: 16,237 rows for ChEBI, EC numbers, Rhea, Reactome and MetaNetX, with the replacement where there is one.

### 16.2 What a reaction is, in words

`description` is the first of these texts that exists, and `description_source` says which:

| Order | Source | Reactions |
|---|---|---|
| 1 | summary of the event in Reactome | 196 |
| 2 | comment of the enzyme in ENZYME | 4,503 |
| 3 | note of Human-GEM | 242 |
| 4 | equation of Rhea | 1,025 |
| 5 | name of the enzyme in ENZYME | 413 |
| 6 | summary of a gene that catalyses it, from NCBI Gene | 1,813 |
| – | none | 4,493 |

The text of row 6 describes a gene, not the reaction. Summaries of OMIM are under copyright: the column `summary_public` marks them, and row 6 leaves them out.

### 16.3 What a gene does

- **Gene Ontology.** `gene_go` has 51,457 rows, one per gene and term, for 2,856 genes and 9,102 terms. `aspect` is P (process), F (molecular function) or C (place in the cell). `evidence` is the code of the annotation and `experimental` tells if it rests on an experiment (49 %). When a gene has the same term with several kinds of evidence, the experimental one is kept. Statements that a gene does **not** do something are left out.
- **Comments of UniProt.** `protein_comment` has 32,213 rows by type: function, catalytic activity, regulation, tissue, disease and others, with the articles that support them.

### 16.4 Diseases

`gene_disease` has 2,903 links between 1,201 genes and rare diseases, from Orphadata (1,915) and ClinGen (988). ClinGen adds how strong the evidence is and the inheritance. For PAH:

| Source | Disease | Statement |
|---|---|---|
| ClinGen | MONDO:0009861, phenylketonuria | Definitive, autosomal recessive |
| Orphadata | ORPHA:2209, maternal phenylketonuria | link with articles |
| Orphadata | ORPHA:293284, phenylketonuria that responds to tetrahydrobiopterin | link with articles |
| Orphadata | ORPHA:708895, phenylketonuria that does not respond | link with articles |

The equation of PAH is RHEA:20273 in Rhea, R07211 in KEGG and MNXR190072 in MetaNetX.

### 16.5 The other tables

| Table | Rows | Content |
|---|---|---|
| `metabolic_task` | 4,316 | the tests of Human-GEM: what a cell must, or must not, be able to make |
| `measured_flux` | 1,191 | the measured value of each case and flux, with its deviation and score z |
| `history` | 7,912 | past changes of the release: field, before, after |
| `deprecated_metabolite`, `deprecated_reaction` | 2,456 and 645 | retired identifiers |
| `source` | 17 | the sources of the data with licence and link |

[Appendix E](#appendix-e-dictionary-of-the-tables) lists every column.

## 17. Using the graph for learning

### 17.1 The view for PyTorch Geometric

`pyg/hetero.pt` holds a `HeteroData` that `torch.load(..., weights_only=True)` opens without any code of this project. It has every tensor of `graph.safetensors`, with these changes: unknown values become 0 beside their mask, float64 and float16 become float32, and the packed fingerprint becomes 2,048 columns of 0 and 1. For metabolite m, reaction r and relation e,

```math
\texttt{data[m].x}\in\mathbb{R}^{|V_m|\times f_m},\qquad
\texttt{data[a, e, b].edge\_index}\in\{0,1,\dots\}^{2\times|E_e|}
\qquad\text{(E54)}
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

| Role | Attributes | Meaning |
| --- | --- | --- |
| `input` | 133 | the same in every run; may be given to a model |
| `condition` | 2 | known before the sampling and different in every run; may be given to a model that is told which run it looks at |
| `target` | 28 | computed from the draws: the answer, never an input |
| `info` | 343 | identifiers, texts, records and pointers |

`condition` holds the limits of a run, l^r and u^r. They tell PKU from healthy by themselves, since the two differ in the limits of six reactions. A test of whether fluxes tell the two apart must leave them out.

### 17.3 Features

For a column x with known values K,

```math
\tilde x_i=\begin{cases}\mathrm{clip}\Bigl(\dfrac{g(x_i)-\mathrm{mean}_K\,g(x)}{\max(\mathrm{sd}_K\,g(x),\,10^{-6})},\,-10,\,10\Bigr)&i\in K\\ 0&i\notin K\end{cases}
\qquad\text{(E55)}
```

with g(x) = sign(x)·ln(1 + |x|) for counts and masses, which span many powers of ten, and g(x) = x for the others. The mask is one more column. Limits use one fixed scale, because a z-score would lose differences of 10⁻⁴ beside the general limit of 1,000:

```math
b(x)=\tfrac14\,\mathrm{sign}(x)\,\ln\bigl(1+|x|/10^{-6}\bigr)
\qquad\text{(E56)}
```

### 17.4 A message along the edges

One layer of a network on this graph makes a new vector for each node from those of its neighbours:

```math
h_v^{(\ell+1)}=\mathrm{LayerNorm}\Bigl(h_v^{(\ell)}+\mathrm{GELU}\Bigl[\sum_{e}\Bigl(W_1^{e}h_v^{(\ell)}+W_2^{e}\,\mathrm{agg}_{u\in N_e(v)}\,w_{uv}\,h_u^{(\ell)}\Bigr)\Bigr]\Bigr)
\qquad\text{(E57)}
```

e runs over the relations that end in the type of v, and w_uv is the weight of the edge: here sign(S)·ln(1 + |S|), which keeps the direction and tames the large coefficients. In `HeteroNet`, agg is the mean and h has 32 numbers.

Information from a protein needs three steps to reach a reaction: protein → gene → enzyme → reaction, with the opposite edges for the first one. A network with fewer layers does not see the proteins.

The edge itself can carry the flux. With a run on the reactions, `edge_flux` = S_ij v_j is how much of metabolite i reaction j makes (positive) or takes (negative). Its sum over the edges of a metabolite is the balance (E4).

### 17.5 Molecules, proteins and hypergraphs

- `compound_graph(structures, k)`: atoms as nodes with element and position, bonds as edges in both directions.
- `protein_graph(structures, k)`: residues as nodes at their Cα; an edge joins two residues when ‖Cα_i − Cα_j‖ < 10 Å, and `edge_kind` = 1 marks neighbours along the chain.
- `radius_edges(pos, batch, 6.0)`: edges between atoms closer than 6 Å, for networks that use distances.
- `hyperedges(num)`: each reaction as one hyperedge that joins all its metabolites, with the coefficient on each membership.

A position has no meaning by itself, only distances and angles do. A network that uses coordinates must give the same answer for a molecule that has been moved or turned.

### 17.6 The network that fills in hidden fluxes

`scripts/flux_completion_network.py` tests whether the map helps to guess fluxes that are hidden. It is a baseline, not a final model.

**Data.** z = (v − mean)/sd with the mean and deviation of the training draws, over the 4,881 fluxes with sd > 10⁻⁸. Training: persons p00 to p13 and the average person, healthy and classic PKU, 30 runs of 1,000 draws. Test: p17 to p19, 6 runs of 200 draws. A random share η of the fluxes, 50 or 90 %, is hidden: h_j ∈ {0, 1}, 1 = seen.

**Network.** With r and m the vectors of reactions and metabolites, 32 numbers each, and e_j a vector of 16 numbers learned for reaction j,

```math
\begin{aligned}
r_j^{(0)}&=\mathrm{MLP}\bigl(h_jz_j,\ h_j,\ e_j\bigr)\\
m^{(\ell+1)}&=\mathrm{LN}\bigl(m^{(\ell)}+\mathrm{GELU}(\mathrm{conv}(r^{(\ell)}\to m))\bigr)\\
r^{(\ell+1)}&=\mathrm{LN}\bigl(r^{(\ell)}+\mathrm{GELU}(\mathrm{conv}(m^{(\ell+1)}\to r))\bigr)\\
\hat z_j&=\mathrm{MLP}\bigl(r_j^{(6)},\,e_j\bigr)
\end{aligned}
\qquad\text{(E58)}
```

Six rounds up and down, with sums as agg and one convolution for substrates and one for products. The weights of the edges are the entries of A = S·diag(sd), each row scaled to length 1. The last layer starts at zero, which is the answer "the mean". It has 242,833 parameters.

**Training.** Batches of 16 draws; the smooth L1 loss over the hidden fluxes, with targets cut at ±10; AdamW with rate 0.003, weight decay 10⁻⁴, 100 steps of warm-up, then half a cosine down to 3 % of the rate; gradients cut at length 1; 60 seconds on one graphics card. Because the limit is time, the number of steps depends on the machine.

**The balance step.** Any guess z̃ of the hidden fluxes can be corrected by the least change that makes the balances hold:

```math
\hat z_h\ \leftarrow\ \tilde z_h+A_h^{\top}\bigl(A_hA_h^{\top}\bigr)^{+}\bigl(y-A_h\tilde z_h\bigr),\qquad y=b-A_s z_s
\qquad\text{(E59)}
```

h and s are hidden and seen fluxes; b = −S̄ mean, the same for every draw. The pseudo-inverse keeps eigenvalues above 10⁻¹⁰ of the largest. "Least squares" is this step from the guess 0.

**Score.** The mean of (ẑ − z)² over the hidden fluxes and test draws, both cut at ±10, for two random choices of hidden fluxes per seed and three seeds. The answer "mean" scores near 1; less is better. "Shuffled" is the same network with its edges joined to random metabolites, to show whether the map itself helps.

## 18. The checks of the graph

After the files are written, a separate program opens them as a stranger would, with public libraries, and tests them. It never uses the objects in memory that wrote them. The result is in `check.json`: 18 of 18 checks pass.

| # | Check | Passes | What it found |
| --- | --- | --- | --- |
| 1 | Human-GEM is rebuilt without differences | yes | 5750510 items compared, differences: 0 |
| 2 | PAH: gene, protein, liver and reaction agree | yes | 6 of 6 |
| 3 | S v = 0, bounds, summaries and order of the runs | yes | 59 runs, largest /S v/ 1.9e-06, beyond a bound 1.1e-08, mean 0, share 2.4e-08; 0 states of a reaction that its draws deny; /S v/ above 1e-06, judged against 1e-07 of the turnover of the metabolite: budget_healthy_s1 (1.9e-06, 2.3e-08 of the turnover), budget_pku_s1 (1.9e-06, 2.4e-08 of the turnover) |
| 4 | an unknown number is NaN and has a mask | yes | 0 attributes wrong [] |
| 5 | atoms and charge of every whole structure = formula and charge of the model | yes | 2948 structures, 0 wrong |
| 6 | atoms, mass and carbons follow the formula | yes | 0 differences |
| 7 | checksums | yes | 216 files, 0 wrong, 0 not listed |
| 8 | edges in range, none repeated | yes | all |
| 9 | every structure is the molecule of its compound, stereochemistry included | yes | 3353 rebuilt from atoms and coordinates, 0 wrong; 0 differ from Human-GEM |
| 10 | gene rules = enzyme and gene edges | yes | 7512 rules, 0 wrong |
| 11 | healthy and PKU differ in PAH, and no person is on two sides of the split | yes | train 45, val 6, test 6, none 2 |
| 12 | one table row per node, identifiers unique | yes | compartment 9, compound 4096, constraint 5, enzyme 2913, gene 2859, metabolite 8349, protein 2852, reaction 12685, subsystem 146 |
| 13 | reaction energies = sum of the energies of the compounds | yes | 2357 reactions, largest difference 0.0019 kJ/mol |
| 14 | residues of the model = sequence of the protein | yes | 2807 models, 0 wrong; 0.980 of the steps between C-alphas near 3.8 A |
| 15 | the PyTorch Geometric view opens safely and equals the arrays | yes | 218 attributes, 0 wrong |
| 16 | the changes of the bounds lead from the release to every case | yes | 11757 changes, 9 runs rebuilt, 0 differences, 0 without reason |
| 17 | the schema covers every attribute, and nothing from the fluxes is an input | yes | 506 attributes, 0 not matched, 0 leaks |
| 18 | the uniform draws also balance | yes | largest /S v/ over the turnover 5.9e-08; runs under a cap, without them: 2 |

What the numbers mean:

- **Rebuilt from the graph.** The 15 files of the release are written again from the nodes, edges and tables, and compared value by value.
- **Largest S v.** Computed from the edges and the draws alone. It is not zero because the draws are stored with 24 bits: a flux of 900 has an error of about 3·10⁻⁵. The limit is 10⁻⁶, or 10⁻⁷ of what passes through the metabolite.
- **Structures equal to the model.** The molecule is built again from its atoms and bonds, and its formula and charge are compared with those of the compound. For structures with coordinates it is also compared with the SMILES of the table, stereochemistry included.
- **Energies.** For reactions inside one compartment, the energy is added up again from those of the metabolites.
- **No leak.** An attribute computed from fluxes that had the role "input" would fail.

## 19. Analyses

`scripts/analyse_human_gem_sampling.py` makes the tables of `docs/plans/2026-12-25-human-gem-sampling/tables/` from the finished runs. In this section μ, σ and n are the mean, the standard deviation and the effective sample size of one flux in one run. Fluxes whose means are below 10⁻⁶ mmol/gDW/h in both runs are left out: 10⁻⁶ is the largest imbalance that a run may have.

### 19.1 Classic PKU against healthy, over people

For person k and flux j, with both livers of the same person,

```math
\delta_{kj}=\mu^{\,k,\mathrm{pku}}_j-\mu^{\,k,\mathrm{healthy}}_j,\qquad
\bar\delta_j=\frac1{20}\sum_k\delta_{kj},\qquad
\mathrm{effect}_j=\bar\delta_j\Big/\Bigl(\tfrac1{19}\sum_k(\delta_{kj}-\bar\delta_j)^2\Bigr)^{1/2}
\qquad\text{(E60)}
```

`people_up` and `people_down` count the people with δ above 10⁻⁹ or below −10⁻⁹. There are no p-values: the people are draws that we made, so their number is our choice and says nothing about patients.

### 19.2 Which fluxes change?

Flux j changes from run a to run b if the difference is large and is not noise:

```math
|\mu_b-\mu_a|\ \ge\ 0.1\,\max(|\mu_a|,|\mu_b|)
\quad\text{and}\quad
|\mu_b-\mu_a|\ >\ 5\sqrt{\frac{\sigma_a^2}{n_a}+\frac{\sigma_b^2}{n_b}}
\quad\text{and}\quad
\max(|\mu_a|,|\mu_b|)>10^{-6}
\qquad\text{(E61)}
```

It counts as growth if |μ_b| > |μ_a| or if the flux turned round. In the average person a flux must pass with the same sign in three pairs of runs, seed 1 with 1, 2 with 2 and 3 with 3. The same count between two seeds of one condition measures the noise of the method. The six fluxes whose limits differ are counted apart.

### 19.3 Can a measured flux be predicted without its measurement?

For each of the 23 measured fluxes, a run without its window and range (case `loo_<reaction>`) is compared with the published mean m and deviation s:

```math
z=\frac{\mathrm{median}-m}{s},\qquad
\text{close}:\ |z|\le 2,\qquad
\text{covered}:\ q_{05}\le m\le q_{95}
\qquad\text{(E62)}
```

### 19.4 Seeds and variants

```math
z_j=\frac{\mu_{a}-\mu_{b}}{\sqrt{\sigma_a^2/n_a+\sigma_b^2/n_b}},\qquad
\mathrm{RMS}=\Bigl(\frac1{|\mathcal J|}\sum_{j\in\mathcal J}z_j^2\Bigr)^{1/2},\qquad
\text{share}=\frac{\bigl|\{j:|\mu_a-\mu_b|>0.1\max(|\mu_a|,|\mu_b|)\}\bigr|}{|\mathcal J|}
\qquad\text{(E63)}
```

𝒥 are the fluxes that both runs move. Two seeds of one case should give RMS ≈ 1; this tests the sampler and the effective sizes together. Between a variant and the average liver, the share says how much a choice of ours matters. The ratios μ_b/μ_a are also taken apart by the size of the flux in the base run: under 10⁻⁴, 10⁻⁴ to 10⁻³ and above 10⁻³ mmol/gDW/h.

### 19.5 Can a linear rule tell PKU from healthy?

100 draws of each of the 40 runs of people, z-scored on the training part and cut at ±10. The rule is a ridge classifier with labels y = ±1:

```math
(w,w_0)=\arg\min\ \sum_q\bigl(w^{\top}x^{(q)}+w_0-y^{(q)}\bigr)^2+100\,\lVert w\rVert^2,\qquad
\hat y=\mathrm{sign}(w^{\top}x+w_0)
\qquad\text{(E64)}
```

It is tested in two ways: on a random half of the draws, and in five folds by person (k mod 5), so that no person is in both parts. Fluxes that simply repeat the inputs are removed step by step. The inputs X_in are the fluxes whose limits differ between conditions or people. For each person, the share of flux j that they explain is

```math
R_j^2=\underset{k}{\mathrm{median}}\ \frac{\lVert U_kU_k^{\top}\tilde x_{kj}\rVert^2}{\lVert\tilde x_{kj}\rVert^2}
\qquad\text{(E65)}
```

x̃_kj is the centred column of flux j over the 200 draws of person k, and U_k the orthonormal basis (singular values above 10⁻⁸ of the largest) of the centred inputs.

### 19.6 Can hidden fluxes be filled in?

Section [17.6](#176-the-network-that-fills-in-hidden-fluxes).

### 19.7 Tests of the network, without draws

**Impossible conversions.** Nine conversions, such as ADP + phosphate → ATP, must be impossible with every exchange closed. For the vector d of a conversion,

```math
t^*=\max\{\,t\le1:\ S\,v=t\,d,\ \ \mathrm{sign}(v)\ \text{allowed},\ v_{\mathrm{exchange}}=0\,\}
\qquad\text{(E66)}
```

t\* = 0 means impossible and t\* = 1 possible.

**Functions.** Human-GEM ships lists of what a cell must be able to do. For each, the exchanges are closed, the substances that may enter or leave get ranges [a, b] in the balances, and the task is met if a ≤ S v ≤ b has a solution. A few tasks must fail. H⁺ may move freely, because without that 77 correct functions fail on protons alone.

**Inborn errors.** Without an enzyme, a real fasting liver loses something that was measured in people. With the limits closed by the lost gene, the least relative change of the measured ranges that still allows a state is

```math
\min\ \sum_j(p_j+q_j)\quad\text{subject to}\quad S\,v=0,\quad
\frac{l_j}{s_j}\le\frac{v_j}{s_j}+p_j-q_j\le\frac{u_j}{s_j},\quad p,q\ge0,\qquad s_j=\max(|l_j|,|u_j|)
\qquad\text{(E67)}
```

If the sum is above 10⁻⁶, the fluxes with a change are the functions that are lost.

**Ranges.** Two linear programs without draws: the least and greatest PAH that the HepG2 rates allow with windows of k standard deviations, and the greatest VLDL output of the average healthy liver with windows of w.

### 19.8 What moves phenylpyruvate and phenyllactate?

The PKU liver of the average person is sampled again with the changes since an older instance taken back one group at a time: the corrections of the second pass, the VLDL output, and the fat store. These are short runs of 2,560 draws, enough for a mean but not judged by the limits of section 10.

## 20. Results

These are the expected results of the object. The report `reports/Sampling Human-GEM - healthy and PKU liver.md` discusses them with figures. Fluxes in this section are in µmol/gDW/h, a thousand times smaller than the unit of the files.

### 20.1 The average liver

| Flux | Healthy | Mild PKU | Classic PKU | Classic / healthy | Where the difference comes from |
| --- | --- | --- | --- | --- | --- |
| Phe → Tyr (PAH) (MAR08539) | 0.451 (0.447–0.454) | 0.168 (0.165–0.182) | 0.0682 (0.0659–0.0720) | 0.15 | input |
| Phe → phenylpyruvate (transamination) (MAR06725) | 0.115 (0.111–0.118) | 0.581 (0.575–0.600) | 1.21 (1.21–1.23) | 11 | input |
| Tyr uptake (MAR09064) | 2.10 (2.10–2.12) | 1.45 (1.44–1.47) | 1.35 (1.35–1.37) | 0.64 | input |
| Phe uptake (MAR09043) | 1.30 (1.30–1.31) | 1.49 (1.48–1.51) | 2.02 (2.01–2.04) | 1.5 | input when healthy; in PKU, follows from PAH and the transamination |
| BH4 recycling (QDPR, with NADH and with NADPH) (MAR03925 + MAR04523) | 0.451 (0.447–0.454) | 0.168 (0.165–0.182) | 0.0682 (0.0659–0.0720) | 0.15 | equals PAH |
| Tyr breakdown (HPD) (MAR06772) | 2.07 (2.03–2.11) | 1.14 (1.10–1.18) | 0.939 (0.899–0.978) | 0.45 | follows from Tyr uptake and PAH |
| Phenylpyruvate + phenyllactate output (MAR11438 + MAR10440) | 0.107 (0.0803–0.115) | 0.572 (0.540–0.592) | 1.20 (1.17–1.22) | 11 | follows from the transamination |
| O₂ uptake (MAR09048) | 302 (302–302) | 302 (302–302) | 302 (302–302) | 1.00 | input, the same in both |
| Glucose output (MAR09034) | 108 (107–109) | 108 (107–109) | 108 (107–109) | 1.00 | input, the same in both |
| ATP synthase (MAR06916) | 1,160 (1,160–1,160) | 1,170 (1,170–1,170) | 1,170 (1,170–1,170) | 1.0 | result |

**The routes of phenylalanine and tyrosine restate the inputs.** The balances leave them no choice. Every turn of PAH oxidises one BH4, so BH4 recycling equals PAH in every draw (largest difference 3e-08). Phenylalanine uptake is PAH plus the transamination plus 0.737 for protein. The two acids carry away what the transamination makes. Tyrosine breakdown falls by 1.13: 0.751 (66 %) because less tyrosine enters, and 0.383 (34 %) because PAH makes less. The lower tyrosine uptake in PKU is our judgement: the healthy uptake times the ratio of tyrosine in plasma. With the healthy uptake instead, tyrosine breakdown in PKU stays at 82 % of the healthy flux instead of 45 %.

### 20.2 How far does the change reach?

**Does the change reach further?** We count a flux as changed when its mean differs by 10 % or more and by more than five standard errors. In the average person, 40 reactions whose bounds are the same in both conditions change so with each of the three seeds; between two seeds of one condition, 2 to 4 do. 22 of the 40 carry phenylalanine, tyrosine, their acids or BH4. The other 18 are carriers and side routes. Of these, 5 change in one direction in at least half of the people: transport of alanine (cytosol to extracellular) and proline (extracellular to cytosol) (MAR05481, less in 13); transport of histidine (cytosol to extracellular) (MAR05070, more in 12); transport of acetone (mitochondria to cytosol) (MAR02222, more in 10); acetoacetate carboxy-lyase (acetone-forming) (MAR04464, more in 10); cytochrome P450 (acetone) (MAR08498, more in 10). They are hints at most, because the bounds leave the choice of carrier and of side route open. Within a single person more fluxes change, 359 on average, but mostly in directions that vary from person to person. In all 20 people, 17 reactions change in the same direction, and every one of them is on the routes of phenylalanine, tyrosine and BH4.

**A fault that the review of this report found.** In an earlier round (instance `v1`) we searched the nearest feasible state separately for each condition. Windows that healthy and PKU should share, such as those of VLDL and oxygen, moved apart, and the comparison mixed PKU with that shift: 110 reactions changed in the average person instead of 40, and 1,434 per virtual person instead of 359. All results here come from the corrected instance.

### 20.3 The 20 people

Each of the 20 virtual people was sampled healthy and with classic PKU. The effect is the mean difference between PKU and healthy divided by its spread between people. It is large because we gave both conditions of a person the same place in the published spread; for tyrosine uptake it is −11.9, and it would be about −3.6 if the two were independent.

| Flux | Healthy, µmol/gDW/h | Classic PKU | PKU / healthy | Effect, SD | People up / down | Where the difference comes from |
| --- | --- | --- | --- | --- | --- | --- |
| Phe → Tyr (PAH) | 0.418 | 0.0590 | 0.14 | -5.3 | 0 / 20 | input |
| Phe → phenylpyruvate (transamination) | 0.119 | 1.27 | 11 | +1.9 | 20 / 0 | input |
| Tyr uptake | 2.17 | 1.39 | 0.64 | -11.9 | 0 / 20 | input |
| Phe uptake | 1.26 | 2.06 | 1.6 | +1.3 | 17 / 3 | input when healthy; in PKU, follows from PAH and the transamination |
| BH4 recycling (QDPR, with NADH and with NADPH) | 0.418 | 0.0590 | 0.14 | -5.3 | 0 / 20 | equals PAH |
| Tyr breakdown (HPD) | 2.10 | 0.974 | 0.46 | -12.3 | 0 / 20 | follows from Tyr uptake and PAH |
| Phenylpyruvate + phenyllactate output | 0.103 | 1.24 | 12 | +1.9 | 20 / 0 | follows from the transamination |
| O₂ uptake | 330 | 330 | 1.00 | -0.3 | 8 / 12 | input, the same in both |
| Glucose output | 105 | 105 | 1.00 | -0.1 | 9 / 11 | input, the same in both |
| ATP synthase | 1,240 | 1,250 | 1.0 | +1.9 | 19 / 1 | result |

### 20.4 Predicting a measured flux

<bound method Numbers.left_out_close of <__main__.Specification object at 0x7707fb2b1700>> fluxes are close by (E62). The three phenylalanine fluxes among them are tied by one balance: leaving one out, the other two fix it, so they are not independent evidence.

| Flux left out | Published mean ± SD, µmol/gDW/h | Sampled median (5–95 %) | Median off by, SD |
| --- | --- | --- | --- |
| glucose (MAR09034) | 108 ± 12 | 115 (95.2 to 135) | +0.6 |
| NEFA blood pool (MAR09033) | -16.1 ± 8.9 | -21.6 (-22.4 to -21.3) | -0.6 |
| phenylalanine (MAR09043) | -1.41 ± 0.18 | -1.29 (-1.30 to -1.28) | +0.7 |
| albumin (MAR09730) | 0.0149 ± 0.0030 | 0.0170 (0.0169 to 0.0170) | +0.7 |
| PAH (MAR08539) | 0.444 ± 0.10 | 0.544 (0.537 to 0.556) | +1.0 |
| VLDL (MAR09049) | 0.000770 ± 0.00050 | 0.000137 (0.000136 to 0.000138) | -1.3 |
| pyruvate carboxylase (MAR04143) | 133 ± 24 | 101 (101 to 101) | -1.3 |
| phenylalanine transamination (MAR06725) | 0.112 ± 0.056 | 0.218 (0.204 to 0.234) | +1.9 |
| (R)-3-hydroxybutanoate (MAR09134) | 18.5 ± 4.4 | 7.57 (3.32 to 22.0) | -2.5 |
| ketone bodies, total (LIV_KB) | 37.0 ± 7.4 | 18.1 (18.1 to 18.2) | -2.6 |
| O2 (MAR09048) | -296 ± 44 | -411 (-411 to -410) | -2.6 |
| citrate synthase (MAR04145) | 95.6 ± 8.9 | 54.7 (53.8 to 55.6) | -4.6 |
| amino acids, total (LIV_AA) | 34.2 ± 6.5 | 66.1 (65.6 to 66.9) | +4.9 |
| gluconeogenesis, total (LIV_GNG) | 63.7 ± 5.9 | 32.9 (32.9 to 33.0) | -5.2 |
| antitrypsin (MAR04104) | 0.00237 ± 0.00049 | 0.00532 (0.00513 to 0.00540) | +6.0 |
| fibrinogen (MAR04117) | 0.000549 ± 0.000069 | 0.00121 (0.00121 to 0.00123) | +9.7 |
| tyrosine (MAR09064) | -2.12 ± 0.19 | -0.0272 (-0.0614 to -0.00587) | +10.9 |
| urea (MAR09438) | 41.8 ± 3.3 | 0.505 (0.137 to 1.22) | -12.6 |
| apoA-I (MAR04110) | 0.00286 ± 0.00059 | 0.0105 (0.0104 to 0.0107) | +13.1 |
| alanine (MAR09061) | -18.7 ± 1.0 | -0.187 (-0.824 to -0.0137) | +17.8 |
| glycerol (MAR09085) | -11.9 ± 4.4 | -95.8 (-95.9 to -95.6) | -18.9 |
| L-lactate (MAR09135) | -59.1 ± 7.3 | -240 (-244 to -236) | -24.9 |
| transferrin (MAR04140) | 0.000672 ± 0.000065 | 0.00297 (0.00292 to 0.00303) | +35.5 |

### 20.5 How much depends on our choices

| Variant | Reactions that differ | Tyr breakdown | BH4 recycling | Phenylpyruvate output | Phenyllactate output | Both acids |
| --- | --- | --- | --- | --- | --- | --- |
| Base, healthy |  | 2.07 | 0.451 | 0.0487 | 0.0546 | 0.103 |
| Base, PKU |  | 0.939 | 0.0685 | 0.293 | 0.908 | 1.20 |
| Cap on the total flux (250 mmol/gDW/h) instead of removing loops, healthy | 12 % | 2.07 | 0.451 | 0.0486 | 0.0544 | 0.103 |
| Cap on the total flux (250 mmol/gDW/h) instead of removing loops, PKU | 12 % | 0.939 | 0.0685 | 0.296 | 0.905 | 1.20 |
| No reaction closed by genes, healthy | 70 % | 2.07 | 0.451 | 0.0485 | 0.0558 | 0.104 |
| No reaction closed by genes, PKU | 68 % | 0.933 | 0.0684 | 0.268 | 0.934 | 1.20 |
| Window of ±0.5 SD instead of ±0.1, healthy | 94 % | 2.09 | 0.470 | 0.0463 | 0.0478 | 0.0941 |
| Window of ±0.5 SD instead of ±0.1, PKU | 94 % | 0.965 | 0.0668 | 0.412 | 0.526 | 0.939 |
| The other published PAH flux in PKU, PKU | 1 % | 1.17 | 0.303 | 0.292 | 0.909 | 1.20 |
| Tyrosine uptake in PKU as in the healthy liver, PKU | 2 % | 1.69 | 0.0684 | 0.287 | 0.915 | 1.20 |
| Human-GEM 2.1.1, healthy | 93 % | 2.07 | 0.451 | 0.0456 | 0.0481 | 0.0937 |
| Before the second pass of curation (v0), healthy | 91 % | 2.10 | 0.447 | 0.0468 | 0.0485 | 0.0953 |
| Before the second pass of curation (v0), PKU | 91 % | 0.992 | 0.0689 | 0.721 | 0.468 | 1.19 |

By the size of the flux in the base run, with the median ratio and the share that differs by more than 10 %:

| Variant | Under 0.1 µmol/gDW/h (3,470) | 0.1 to 1 (398) | Over 1 (445) |
| --- | --- | --- | --- |
| Cap on the total flux (250 mmol/gDW/h) instead of removing loops, healthy | × 1.00 (6 %) | × 1.00 (14 %) | × 1.00 (25 %) |
| Cap on the total flux (250 mmol/gDW/h) instead of removing loops, PKU | × 1.00 (5 %) | × 1.00 (15 %) | × 1.00 (26 %) |
| No reaction closed by genes, healthy | × 0.88 (80 %) | × 0.98 (53 %) | × 1.00 (17 %) |
| No reaction closed by genes, PKU | × 0.88 (78 %) | × 0.98 (51 %) | × 1.00 (17 %) |
| Window of ±0.5 SD instead of ±0.1, healthy | × 4.38 (99 %) | × 1.96 (88 %) | × 0.95 (58 %) |
| Window of ±0.5 SD instead of ±0.1, PKU | × 4.34 (99 %) | × 1.82 (87 %) | × 0.95 (64 %) |
| The other published PAH flux in PKU, PKU | × 0.97 (1 %) | × 0.98 (2 %) | × 1.00 (0 %) |
| Tyrosine uptake in PKU as in the healthy liver, PKU | × 0.93 (2 %) | × 0.97 (4 %) | × 1.00 (2 %) |
| Human-GEM 2.1.1, healthy | × 2.27 (99 %) | × 1.51 (77 %) | × 1.06 (64 %) |
| Before the second pass of curation (v0), healthy | × 1.72 (98 %) | × 1.16 (86 %) | × 1.00 (41 %) |
| Before the second pass of curation (v0), PKU | × 1.69 (98 %) | × 1.15 (88 %) | × 1.00 (45 %) |

**The PAH flux in PKU is uncertain.** Two articles disagree about what is left of PAH in classic PKU. With the one we use, PAH and BH4 recycling keep 15 % of the healthy flux and tyrosine breakdown 45 %; with the other, 67 % and 57 %. Half of our value, the middle of the first range if the whole of it is reduced to the share of the liver, needs no run: by the balances BH4 recycling would halve too, and tyrosine breakdown would lose another 0.034 µmol/gDW/h.

### 20.6 The split of the two acids

| Taken back to v0 | Phenylpyruvate | Phenyllactate | Sum |
| --- | --- | --- | --- |
| nothing | 0.29 | 0.91 | 1.20 |
| the corrections of the second pass | 0.36 | 0.84 | 1.20 |
| the VLDL output | 0.38 | 0.82 | 1.20 |
| the VLDL output and the fat store | 0.78 | 0.42 | 1.19 |
| everything | 0.71 | 0.48 | 1.19 |

The sum is firm and the parts are not: use the sum.

### 20.7 Learning

**Draws are not people.** A linear classifier tells PKU from healthy. The share of right answers depends on which fluxes it sees and on how the data are split:

| Fluxes it sees | Number | Draws split at random | People it has not seen | Worst fifth of the people |
| --- | --- | --- | --- | --- |
| all reactions | 4,865 | 100 % | 99 % | 93 % |
| PAH alone | 1 | 100 % | 98 % | 91 % |
| without the inputs | 4,840 | 100 % | 99 % | 94 % |
| also without fluxes that the inputs explain, R² ≥ 0.9 | 4,804 | 99 % | 96 % | 88 % |
| also without fluxes that the inputs explain, R² ≥ 0.5 | 4,780 | 99 % | 98 % | 90 % |
| also without fluxes that the inputs explain, R² ≥ 0.1 | 189 | 65 % | 57 % | 49 % |

PAH alone is enough, and PAH is an input. Leaving the inputs out changes little, because many fluxes follow from them. Without every flux that the inputs explain to 10 % or more, 189 fluxes are left and 57 % of the answers are right for unseen people (50 % is chance), against 65 % when draws of the same person fall on both sides. So a high score here is not a discovery. Split by person; the graph carries the split.

**A small graph network adds little to the algebra.** We hid part of the fluxes of people it had not seen and asked for them back. The mean squared error (1 is about the error of answering the mean of training) is:

| Hidden | Least change that restores the balance | Network | Network, then balance | Network, edges shuffled | Edges shuffled, then balance |
| --- | --- | --- | --- | --- | --- |
| 50 % | 0.122 | 0.215 | 0.120 | 0.599 | 0.119 |
| 90 % | 0.492 | 0.523 | 0.444 | 0.601 | 0.413 |

The values are means of 3 seeds, after a minute of training each. Alone, the network does worse than one step of linear algebra. Followed by that step, its error is 0.99 times that of the step alone with 50 % hidden, and 0.90 times with 90 % hidden (lower in 3 of 3 seeds). With shuffled edges the last figure is 0.84. A model that learns from this graph should be compared with that step, and with shuffled edges, not only with the mean.

### 20.8 Tests of the network

| Test | Network | Holds | Of |
| --- | --- | --- | --- |
| impossible conversions still possible | release | 7 | 9 |
| impossible conversions still possible | corrected | 0 | 9 |
| impossible conversions still possible | liver | 0 | 9 |
| essential functions kept, H+ free | corrected | 57 | 57 |
| full functions kept, H+ free | corrected | 265 | 265 |
| full functions kept, H+ closed | corrected | 188 | 265 |

For "impossible conversions", fewer is better; for the functions, more.

Without the enzyme, a faithful fasting liver must lose a function that was measured in people. The model does in 12 of 17 errors: PCK1+PCK2, PC, FBP1, CPS1, OTC, ASS1, ASL, SLC25A15, HMGCS2, HMGCL, ETFDH, APOB. It does not in 5: PCK1, CPT1A, CPT2, SLC25A20, G6PC1. Two of them (PC and HMGCS2) were won by closing detours that the first count exposed, so they are a repair and not a prediction.

| Least and greatest value by linear programs | Windows, SD | Least, µmol/gDW/h | Greatest |
| --- | --- | --- | --- |
| PAH in HepG2 | those of the run | 5.16 | 5.75 |
| PAH in HepG2 | 1 | 4.59 | 6.64 |
| PAH in HepG2 | 2 | 3.5 | 8.23 |
| VLDL output of the average healthy liver | 0.1 | 0 | 0.000451 |
| VLDL output of the average healthy liver | 0.25 | 0 | 0.000624 |
| VLDL output of the average healthy liver | 0.5 | 0 | 0.000899 |
| VLDL output of the average healthy liver | 1 | 0 | 0.00142 |

In the average person the secretion of VLDL lies 0.9 standard deviations below the published mean (0.00077 µmol/gDW/h). With the other measured fluxes within 0.1 standard deviations of their means, at most 0.00045 is possible; within 0.5, 0.00090. So the published value is possible. It is low here because the search for the nearest state puts the misfit on the least certain flux.

## 21. Assumptions

Every number of the object rests on these. "Support" says how far each one is backed: M, measured and published; C, common practice; J, a judgement of ours.

| Label | Assumption | Where it enters | What depends on it | Support |
|---|---|---|---|---|
| (H1) | The liver is in steady state: no metabolite builds up or runs out over hours. Stores, such as glycogen and fat, are fluxes across the border | (E4) | everything | C |
| (H2) | Body of 70 kg; liver of 1,500 g with 27 % dry matter; blood flow 1.5 L/min; person after a night without food | (E13) | every measured limit; a liver of another size scales them all | M, taken as one value |
| (H3) | All states inside the limits are equally likely. It adds no knowledge of its own, but it is a choice: another law gives other means | (E3) | every draw; the size of fluxes that nothing measures | C |
| (H4) | The uniform law is on net fluxes. A two-way reaction is one number, and its forward and backward parts are not told apart | (E2) | fluxes of two-way reactions | C |
| (H5) | A limit of ±1,000 mmol/gDW/h stands for "no limit" | (E2) | loops, before they are removed | C |
| (H6) | Measured fluxes are held within 0.1 standard deviations of the nearest state that balances | (E16) | the size of small fluxes: see section 20.5 | J |
| (H7) | Published means that do not fit together are moved as little as possible, counted in standard deviations | (E15) | the centres; VLDL gives way most | J |
| (H8) | Virtual people have independent, normal scores, cut at ±2 | (E14) | the spread between people | J |
| (H9) | An uptake without measurement is at most a quarter of what the blood brings to the liver | (E13) | ceilings of the exchanges | J |
| (H10) | A gene with less than 1 nTPM of messenger RNA in the liver makes no enzyme; above it, the enzyme sets no limit | (E12) | 421 closed reactions | C |
| (H11) | PAH in classic PKU is 0.4 ± 0.2 µmol/kg/h in the liver, inside a published range | section 6.8 | BH₄ recycling and tyrosine breakdown in PKU | J |
| (H12) | Transamination follows (E17) at the plasma level of phenylalanine, and half of it is in the liver | section 6.8 | phenylpyruvate and phenyllactate | J |
| (H13) | In PKU the liver takes up less tyrosine, in proportion to plasma | section 6.8 | tyrosine breakdown in PKU, two thirds of its fall | J |
| (H14) | Everything else is equal in health and in PKU: no change of other enzymes, of diet or of size | section 6.8 | which fluxes can differ at all | J |
| (H15) | 192 reactions of the release are closed or made one-way for the reasons in [appendix B](#appendix-b-the-corrections-of-human-gem) | (E6) | conversions, loops, energy balance | M and J, see each row |
| (H16) | Three added reactions and five totals describe the liver well enough for what was measured | section 4 | glycogen, VLDL, the totals | M and J |
| (H17) | At least 45 % of the ATP made by ATP synthase is used up by upkeep, given as a published share | section 4 | energy fluxes | M |
| (H18) | A reaction that can turn in a circle carries the least flux that the rest of the network needs | (E34) | 1,815 reactions; not the others | J, tested with a cap instead |
| (H19) | One average liver cell stands for the organ: no zones, no other cell types, compartments well mixed | section 4 | everything | C |
| (H20) | HepG2 cells may take up at most 0.5 mmol/gDW/h of oxygen and trace nutrients; they need 1.0 mmol/gDW/h of ATP for upkeep | section 6.10 | the two HepG2 runs | J |
| (H21) | 298.15 K, pMg 3, and the pH, ionic strength and potential of the table of [section 14](#14-thermodynamics); reactants at 1 mM or between 1 µM and 10 mM | (E49), (E51), (E53) | energies only, no limit | C |
| (H22) | One conformer in water stands for a molecule, and one predicted structure without partners for a protein | sections 13 and 15 | structures only | C |
| (H23) | 42 compounds count as currency | section 13 | the flag, nothing else | J |

Where a run could test a judgement, one did: the windows (`wide`), the way of treating loops (`budget`), the genes (`nogenes`), PAH in PKU (`altpku`), tyrosine uptake (`tyrpku`) and the release (`gem211`). [Section 20.5](#205-how-much-depends-on-our-choices) has the results. Not tested by a run: the law of the virtual people, the ceilings and the size of the body.

## 22. Limits

What this object cannot do, in order of importance:

1. **It does not predict a flux that nobody measured.** With a measurement left out, only <bound method Numbers.left_out_close of <__main__.Specification object at 0x7707fb2b1700>> came back within two standard deviations, three of them tied by one balance. A flux far from every measurement shows what the limits allow, not what a liver does.
2. **The range of a draw is not an error bar.** In thousands of dimensions the uniform law concentrates. A narrow 5–95 % range says that the states with other values are few, not that the flux is known.
3. **What PKU does here follows from what we put in.** Four of the six limits that differ are fluxes of phenylalanine and tyrosine. The balances force the rest of those routes. The object cannot discover an effect of PKU on another pathway, because nothing in the limits tells it to.
4. **Small fluxes have no firm size.** Under 10⁻⁴ mmol/gDW/h, windows five times wider make them about four times larger. Compare them inside one run, or between runs with the same windows.
5. **The split of phenylpyruvate and phenyllactate is open.** Only their sum is firm.
6. **No regulation and no kinetics.** Enzyme amounts, saturation, inhibition and hormones are not in the limits, except where a measured flux already contains them. PAH is inhibited by BH₄ and activated by phenylalanine; the runs do not know it.
7. **No time.** The states are steady. The object says nothing about a meal, a blood spike or a growing child.
8. **An adult liver, not an infant and not a brain.** The damage in PKU is in the brain, which this network does not have.
9. **5 of 17 inborn errors are not reproduced**, because the network keeps a detour open that patients lack.
10. **Energies are estimates**, missing for 5,710 reactions, and PAH is one of them. They set no limit.
11. **Texts and identifiers of other databases can be wrong or old.** `identifier_status` tells which are out of date.

## 23. How to rebuild it

### 23.1 Machine and software

| | Used here | Needed |
|---|---|---|
| Processor | Intel i7-12700KF, 20 threads | any x86-64 for the same bits; 12 threads used at most |
| Memory | 125 GB | about 10 GB per run at once, 30 GB for the graph |
| Graphics card | RTX 3060 | only for the flux completion network |
| Disk | 25.1 GB of graph, 22 GB of runs, 18 MB of instance | about 50 GB, more with older versions |
| Compiler | g++ 15.2.0 | a C++17 compiler; without one, numba gives the same bits, two to three times slower |
| Environment `.venv` | Python 3.12.16, numpy 2.5.5, scipy 1.18.1, numba 0.68.1, pandas 2.3.3, highspy 1.16.1, safetensors 0.8.0 | the pinned versions of `pyproject.toml` |
| Environment `poc/.venv` | Python 3.12.16, RDKit 2026.09.3, PyTorch 2.12.1, PyTorch Geometric 2.8.1, scikit-learn 1.9.1 | for molecules, proteins, energies, the graph and learning |

### 23.2 Steps

```bash
.venv/bin/python scripts/fetch_inputs.py --only human_gem_2_2_0          # 1  the release and the other sources
.venv/bin/python -m pku_wbm.liver.build v2                                # 2  the instance: matrix and limits of 77 cases
bash scripts/worker.sh sampling 3                                         # 3  the 83 runs; start several, 12 threads at most
.venv/bin/python -m pku_wbm.campaign verify                               # 4  the hashes of all runs
.venv/bin/python scripts/analyse_human_gem_sampling.py all                # 5  tables; the classifier needs poc/.venv
poc/.venv/bin/python scripts/flux_completion_network.py --version v2      # 6  the network that fills in fluxes
for part in download compounds proteins thermo describe bundle; do        # 7  the graph and its checks
    poc/.venv/bin/python scripts/build_results_graph.py --part $part
done
.venv/bin/python scripts/report_human_gem_sampling.py                     # 8  the report
.venv/bin/python scripts/specification_human_gem.py                       # 9  this file
```

Steps 1 to 4 take most of the time: 83 runs of about 116 s each, three or four at once. Each step may be stopped and started again; finished pieces are kept.

### 23.3 What stays outside the repository

The graph, the runs, the instance and the downloaded sources stay outside git, because they are large or belong to others. The code, the tables of limits and corrections, the results as tables and this text are in the repository. The licences of the sources are in [section 3](#3-data-sources) and in the table `source`; some of them do not allow the data to be passed on, so a copy of the graph should not be published without looking at them.

### 23.4 What is the same on another machine

- With the same release, tables, code, compiler flags and kind of processor, a run gives the same bytes and the same SHA-256. The number of threads does not matter.
- With another compiler or library version, the draws can differ from the first step on. Then compare statistics, not bytes, with the tolerances of section 24.
- The network that fills in fluxes stops after 60 seconds of training, so its scores move a little from machine to machine.

## 24. What a rebuilt object must show

A rebuilt object is right if it passes the checks of section 18, the checks of section 10 in all runs, and agrees with this table. Medians and means may differ by noise: for two independent runs, |Δμ| ≤ 5·√(σ₁²/n₁ + σ₂²/n₂) for almost every flux.

**Must be equal:**

| Quantity | Value |
| --- | --- |
| SHA-256 of the instance | `0bc12d7e6f25b54363523ca94c9b64a8d855c5cc62e089fb557cd2a72dfae650` |
| Nodes, edges | 33,914, 115,150 |
| Reactions open in the average liver | 5,999 |
| Dimension d | 2,722 (liver), 2,966 (without gene rules), 3,798 (HepG2), 2,754 (release 2.1.1) |
| Reactions that can loop | 1,815 of dimension 1,248 (liver), 1,975 of dimension 1,372 (without gene rules), 1,982 of dimension 1,378 (HepG2) |
| Reactions with some flux in some run of the graph | 8,483 |
| Runs that pass every check | 83 of 83 |
| Checks of the graph that pass | 18 of 18 |

**Mean fluxes of the average person,** in µmol/gDW/h, seed 1, with the tolerance for another run:

| Reaction | Flux | Healthy | Mild PKU | Classic PKU |
| --- | --- | --- | --- | --- |
| `MAR08539` | PAH | 0.4512 ± 0.0002 | 0.1701 ± 0.0004 | 0.06848 ± 0.0001 |
| `MAR06725` | transamination of phenylalanine | 0.1149 ± 0.0001 | 0.5833 ± 0.0006 | 1.215 ± 0.0006 |
| `MAR09064` | tyrosine exchange | -2.107 ± 0.0005 | -1.452 ± 0.0006 | -1.355 ± 0.0004 |
| `MAR09043` | phenylalanine exchange | -1.304 ± 0.0001 | -1.492 ± 0.0007 | -2.022 ± 0.0006 |
| `MAR06772` | tyrosine breakdown (HPD) | 2.073 ± 0.002 | 1.137 ± 0.002 | 0.9387 ± 0.002 |
| `MAR09048` | O₂ exchange | -302.2 ± 0.001 | -302.2 ± 0.001 | -302.2 ± 0.001 |
| `MAR09034` | glucose exchange | 108.2 ± 0.05 | 108.2 ± 0.05 | 108.2 ± 0.05 |
| `MAR09438` | urea exchange | 41.51 ± 0.0007 | 41.51 ± 0.0008 | 41.51 ± 0.0007 |
| `MAR06916` | ATP synthase | 1162 ± 0.07 | 1168 ± 0.07 | 1168 ± 0.07 |
| `MAR04145` | citrate synthase | 94.71 ± 0.003 | 94.71 ± 0.003 | 94.71 ± 0.003 |

## Appendix A. The table of limits

`config/liver_fasting_bounds.csv`, 127 rows. Values are in the unit of the source; (E13) turns them into mmol/gDW/h. A dash means that the side keeps the limit of the network.

| Reaction | Name | Condition | Direction | Least | Most | Mean | SD | Unit | Status | Since | Source |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `MAR09048` | O2 | all | uptake | 1.41 | 2.77 | 2 | 0.3 | mmol/min | measured | v0 | Splanchnic O2, mmol/min: 2.18 (1.41-3.31) PMID 16373281; 2.35 PMID 7614813; 62 mL/min = 2.77 PMID 8177052 |
| `MAR09034` | glucose | all | release | 0.53 | 0.96 | 0.73 | 0.08 | mmol/min | measured | v0 | Glucose output, mmol/min: 0.53 PMID 3193901; 0.73 PMID 10831183; 0.96 PMID 10469012 |
| `MAR09729` | glycogen | all | uptake | 0.2 | 0.5 |  |  | mmol/min | measured | v0 | Glycogenolysis 40 +- 10 % of 10 umol/kg/min PMID 10070020; upper end 52 % of 0.96 mmol/min |
| `LIV_GNG` | gluconeogenesis, total | all | forward | 0.35 | 0.53 | 0.43 | 0.04 | mmol/min | measured | v0 | Gluconeogenesis 54-60 % PMID 10070020, 64 +- 5 % PMID 1948033, of 0.73 mmol/min |
| `MAR09135` | L-lactate | all | uptake | 4.3 | 7.1 | 5.7 | 0.7 | umol/kg/min | measured | v0 | Lactate uptake 5.7 +- 0.7 umol/kg/min PMID 10831183 |
| `MAR09061` | alanine | all | uptake | 1.6 | 2.4 | 1.8 | 0.1 | umol/kg/min | measured | v0 | Alanine uptake 1.8 +- 0.1 umol/kg/min PMID 10831183; upper end 0.140 mmol/min + 20 % (COBRA Toolbox, after Frayn) |
| `MAR09085` | glycerol | all | uptake | 0.049 | 0.147 | 0.08 | 0.03 | mmol/min | measured | v0 | Glycerol uptake 0.7 umol/kg/min PMID 10831183 to 111 + 36 umol/min PMID 10329980 |
| `MAR09033` | NEFA blood pool | all | uptake | 0.082 | 0.35 | 0.109 | 0.06 | mmol/min | measured | v0 | NEFA uptake 5.5-9.0 umol/100 mL/min PMID 17053033; upper end = sum of the measured sinks (judgement) |
| `LIV_KB` | ketone bodies, total | all | forward | 0.149 | 0.335 | 0.25 | 0.05 | mmol/min | measured | v0 | Ketone production 206 +- 57 and 294 +- 41 umol/min PMID 2336923 |
| `MAR09132` | acetoacetate | all | release | 0 | 0.225 |  |  | mmol/min | measured | v0 | Part of the ketone total, about equal shares PMID 4430728 |
| `MAR09134` | (R)-3-hydroxybutanoate | all | release | 0 | 0.225 | 0.125 | 0.03 | mmol/min | measured | v0 | Part of the ketone total, about equal shares PMID 4430728 |
| `MAR09438` | urea | all | release | 196 | 285 | 242 | 19 | umol/kg/h | measured | v0 | Urea production 224 +- 14 and 261 +- 12 umol/kg/h PMID 6742113 |
| `MAR11420` | NH4+ | all | uptake | 0.012 | 0.12 |  |  | mmol/min | measured | v0 | Net splanchnic 12 umol/min PMID 4042572; ceiling: 1.5 L/min x 80 uM (HMDB) |
| `LIV_AA` | amino acids, total | all | forward | 0.143 | 0.319 | 0.231 | 0.044 | mmol/min | measured | v0 | Total amino acid uptake 231 +- 44 umol/min PMID 3193901 |
| `MAR09730` | albumin | all | release | 5.2 | 16.2 | 10 | 2 | g/day; 69000 g/mol | measured | v0 | Albumin 74 mg/kg/day PMID 10642360 to 13.8 + 2.4 g/day PMID 16443881 |
| `MAR04117` | fibrinogen | all | release | 1.2 | 2 | 1.6 | 0.2 | g/day; 300000 g/mol | measured | v0 | Fibrinogen 1.6 +- 0.2 g/day PMID 16443881 |
| `MAR04140` | transferrin | all | release | 0.42 | 0.62 | 0.52 | 0.05 | g/day; 79570 g/mol | measured | v0 | Transferrin 7.4 +- 0.7 mg/kg/day PMID 11316861 |
| `MAR04110` | apoA-I | all | release | 0.46 | 1.11 | 0.78 | 0.16 | g/day; 28100 g/mol | measured | v0 | ApoA-I 11.2 +- 2.3 mg/kg/day PMID 10428988 |
| `MAR04104` | antitrypsin | all | release | 0.92 | 1.49 | 1.2 | 0.25 | g/day; 52000 g/mol | measured | v0 | Antitrypsin: 0.26-0.28 of the plasma pool per day PMID 301079, 307478 x 3 L x 1.48 +- 0.30 g/L PMID 10562938 |
| `MAR09049` | VLDL | all | release | 0.0087 | 0.108 | 0.054 | 0.035 | mmol TAG/min | measured | v0 | VLDL-TAG 2.9 umol/L/min x 3 L PMID 12475756 to 78 + 30 umol/min PMID 22752024; 10385 TAG per particle |
| `MAR09075` | urate | all | release | 0 | 0.872 |  |  | g/day; 168.1 g/mol | measured | v0 | Uric acid turnover 612-872 mg/day PMID 1117839 |
| `MAR09285` | cholesterol | all | release | -0.6 | 0.6 |  |  | g/day; 386.65 g/mol | measured | v0 | Biliary cholesterol 600 mg/day PMID 8704015 |
| `MAR09281` | glycocholate | all | release | 0 | 0.202 |  |  | g/day; 450 g/mol | measured | v0 | Bile acid synthesis: 17.6 mg/day is 8.7 % of the total PMID 10393204 |
| `MAR09282` | taurocholate | all | release | 0 | 0.202 |  |  | g/day; 450 g/mol | measured | v0 | Bile acid synthesis: 17.6 mg/day is 8.7 % of the total PMID 10393204 |
| `MAR09283` | glycochenodeoxycholate | all | release | 0 | 0.202 |  |  | g/day; 450 g/mol | measured | v0 | Bile acid synthesis: 17.6 mg/day is 8.7 % of the total PMID 10393204 |
| `MAR09284` | taurochenodeoxycholate | all | release | 0 | 0.202 |  |  | g/day; 450 g/mol | measured | v0 | Bile acid synthesis: 17.6 mg/day is 8.7 % of the total PMID 10393204 |
| `MAR04145` | citrate synthase | all | forward | 0.35 | 0.51 | 0.43 | 0.04 | umol/g wet/min | measured | v0 | TCA flux 0.43 +- 0.04 umol/g wet/min PMID 24317120 |
| `MAR04143` | pyruvate carboxylase | all | forward | 0.38 | 0.82 | 0.6 | 0.11 | umol/g wet/min | measured | v0 | Anaplerosis 0.60 +- 0.11 umol/g wet/min PMID 24317120 |
| `MAR03964` | ATP hydrolysis | all | forward | 0.34 | 1.48 |  |  | mmol/gDW/h | judgement | v0 | ATP for pumps, contraction and protein turnover: 45-100 % of the ATP made from O2; shares from PMID 9234964 |
| `MAR13082` | biomass | all | forward | 0 | 0 |  |  | mmol/gDW/h | judgement | v0 | Adult hepatocytes do not grow: secretion and maintenance replace biomass |
| `MAR00006` | lipoprotein lipase, VLDL | all | forward | 0 | 0 |  |  | mmol/gDW/h | judgement | v0 | Lipoprotein lipase works on capillaries, not in the hepatocyte (LPL 0.7 nTPM in liver, HPA v26) |
| `MAR00007` | triacylglycerol lipase, extracellular | all | forward | 0 | 0 |  |  | mmol/gDW/h | judgement | v0 | Lipoprotein lipase works on capillaries, not in the hepatocyte (LPL 0.7 nTPM in liver, HPA v26) |
| `MAR00008` | diacylglycerol lipase, extracellular | all | forward | 0 | 0 |  |  | mmol/gDW/h | judgement | v0 | Lipoprotein lipase works on capillaries, not in the hepatocyte (LPL 0.7 nTPM in liver, HPA v26) |
| `MAR06627` | pyruvate kinase, dTDP | all | forward | 0 |  |  |  | mmol/gDW/h | judgement | v0 | The dTDP copy of pyruvate kinase is reversible: it makes PEP from pyruvate and skips PEPCK; the other copies are irreversible |
| `MAR20070` | sedoheptulose bisphosphatase | all | forward | 0 | 0 |  |  | mmol/gDW/h | judgement | v0 | Has no gene and skips FBPase; in mammals it is a side activity of FBPase PMID 20624, 212415 |
| `MAR13087` | cis-aconitate decarboxylase | all | forward | 0 | 0 |  |  | mmol/gDW/h | judgement | v0 | ACOD1 has 0.0 nTPM in liver (HPA v26) |
| `MAR04681` | phenylalanine decarboxylase | all | forward | 0 | 0 |  |  | mmol/gDW/h | judgement | v0 | Phenylacetate comes from gut microbes PMID 32142679 |
| `MAR09066` | arginine | all | release | -114 | 0 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193; net uptake measured PMID 3193901, 17209193 |
| `MAR09038` | histidine | all | release | -131 | 0 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193; net uptake measured PMID 3193901, 17209193 |
| `MAR09041` | lysine | all | release | -179 | 0 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193; net uptake measured PMID 3193901, 17209193 |
| `MAR09042` | methionine | all | release | -30 | 30 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09045` | tryptophan | all | release | -54.5 | 54.5 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09067` | glycine | all | release | -325 | 0 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193; net uptake measured PMID 3193901, 17209193 |
| `MAR09069` | serine | all | release | -160 | 0 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193; net uptake measured PMID 3193901, 17209193 |
| `MAR09044` | threonine | all | release | -128 | 0 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193; net uptake measured PMID 3193901, 17209193 |
| `MAR09070` | aspartate | all | release | -21 | 21 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09071` | glutamate | all | release | -97 | 97 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09062` | asparagine | all | release | -82 | 82 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09063` | glutamine | all | release | -620 | 620 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: PMID 2377079 |
| `MAR09039` | isoleucine | all | release | -61 | 61 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09040` | leucine | all | release | -99 | 99 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09068` | proline | all | release | -198 | 198 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09046` | valine | all | release | -212 | 212 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09065` | cysteine | all | release | -33.5 | 33.5 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09363` | cystine | all | release | -63 | 63 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09201` | citrulline | all | release | -55 | 0 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: HMDB blood table of the COBRA Toolbox; net uptake measured PMID 3193901, 17209193 |
| `MAR09087` | ornithine | all | release | -67 | 67 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09418` | taurine | all | release | -50 | 0 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: HMDB blood table of the COBRA Toolbox; net uptake measured PMID 3193901, 17209193 |
| `MAR09133` | pyruvate | all | release | -64 | 64 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09086` | acetate | all | release | -42 | 42 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09083` | choline | all | release | -14.5 | 14.5 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09286` | citrate | all | release | -114 | 114 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09341` | betaine | all | release | -72 | 72 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09848` | dimethylglycine | all | release | -3.7 | 3.7 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09292` | L-carnitine | all | release | -45.7 | 45.7 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09920` | O-acetylcarnitine | all | release | -5.5 | 5.5 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09361` | inositol | all | release | -23 | 23 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09358` | hypoxanthine | all | release | -8 | 8 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: HMDB blood table of the COBRA Toolbox |
| `MAR09318` | formate | all | release | -33 | 33 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09351` | GSH | all | release | -4 | 4 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: HMDB blood table of the COBRA Toolbox |
| `MAR09378` | nicotinamide | all | release | -0.45 | 0.45 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09074` | sulfate | all | release | -300 | 300 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09072` | Pi | all | release | -1100 | 1100 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma: Psychogios 2011 PMC3040193 |
| `MAR09852` | guanidinoacetate | all | uptake | 0 | 2.4 |  |  | plasma uM, all of flow | judgement | v0 | Kidney to liver, plasma 2.4 uM PMID 17928413 |
| `MAR09290` | creatine | all | release | 0 | 2.4 |  |  | plasma uM, all of flow | judgement | v0 | Made from guanidinoacetate PMID 17928413 |
| `MAR09035` | linoleate | all | uptake | 0 | 84 |  |  | plasma uM, 25 % of flow | judgement | v0 | Essential; plasma 84 uM PMC3040193 |
| `MAR09036` | linolenate | all | uptake | 0 | 34.3 |  |  | plasma uM, 25 % of flow | judgement | v0 | Essential; up to 34 uM (HMDB) |
| `MAR09047` | H2O | all | release | -2 | 2 |  |  | mmol/gDW/h | judgement | v0 | Not limiting |
| `MAR09079` | H+ | all | release | -1 | 1 |  |  | mmol/gDW/h | judgement | v0 | Not limiting |
| `MAR09058` | CO2 | all | release | 0 | 1 |  |  | mmol/gDW/h | judgement | v0 | Free; HCO3- closed so that CO2 carries the net flux |
| `MAR08539` | PAH | healthy | forward | 1.6 | 7.385 | 3 | 0.7 | umol/min | measured | v0 | Splanchnic hydroxylation 3.0 +- 0.7 umol/min PMID 10655515; upper end 6.33 umol/kg/h in the whole body PMID 9637722 |
| `MAR08539` | PAH | mild | forward | 0.95 | 5.3 |  |  | umol/kg/h | judgement | v0 | Between classic PKU (0.95 umol/kg/h PMID 9637722) and the highest residual hydroxylation in mild PKU, 5.3 PMID 2365821 |
| `MAR08539` | PAH | pku | forward | 0.0481 | 0.95 | 0.4 | 0.2 | umol/kg/h | measured | v0 | Classic PKU, whole body 0.13-0.95 umol/kg/h PMID 9637722; lower end x 0.37, the share of the liver |
| `MAR09043` | phenylalanine | healthy | uptake | 7.1 | 11.9 | 9.5 | 1.2 | umol/min | measured | v0 | Splanchnic uptake 9.5 +- 1.2 umol/min PMID 10655515 |
| `MAR09043` | phenylalanine | mild | uptake | 4 | 20.0667 |  |  | umol/min | judgement | v0 | Healthy uptake PMID 10655515 plus the transaminase capacity, 7 umol/kg/h; no measurement in PKU |
| `MAR09043` | phenylalanine | pku | uptake | 4 | 29.05 |  |  | umol/min | judgement | v0 | Healthy uptake PMID 10655515 plus the transaminase capacity, 14.7 umol/kg/h; no measurement in PKU |
| `MAR09064` | tyrosine | healthy | uptake | 11.7 | 16.9 | 14.3 | 1.3 | umol/min | measured | v0 | Splanchnic uptake 14.3 +- 1.3 umol/min PMID 10655515 |
| `MAR09064` | tyrosine | mild | uptake | 9.74391 | 14.0745 |  |  | umol/min | judgement | v0 | Splanchnic uptake 14.3 +- 1.3 umol/min PMID 10655515; x 53.3/64, the ratio of plasma tyrosine PMID 10870846 |
| `MAR09064` | tyrosine | pku | uptake | 7.51359 | 10.853 | 9.18328 | 0.834844 | umol/min | judgement | v0 | Splanchnic uptake 14.3 +- 1.3 umol/min PMID 10655515; x 41.1/64, the ratio of plasma tyrosine PMID 10870846 |
| `MAR06725` | phenylalanine transamination | healthy | forward | 0 | 1.3 | 0.65 | 0.325 | umol/kg/h | judgement | v0 | Vmax 0.063 mmol/L/h, Km 1.37 mM PMC8298439 at plasma Phe 0.06 mM; the liver takes half of the whole-body rate, sd half of that (judgement) |
| `MAR11438` | phenylpyruvate | healthy | release | 0 | 1.3 |  |  | umol/kg/h | judgement | v0 | At most the transamination flux |
| `MAR10440` | phenyllactate | healthy | release | 0 | 1.3 |  |  | umol/kg/h | judgement | v0 | At most the transamination flux |
| `MAR11440` | 2-hydroxyphenylacetate | healthy | release | 0 | 1.3 |  |  | umol/kg/h | judgement | v0 | At most the transamination flux |
| `MAR06725` | phenylalanine transamination | mild | forward | 0 | 7 | 3.5 | 1.75 | umol/kg/h | judgement | v0 | Vmax 0.063 mmol/L/h, Km 1.37 mM PMC8298439 at plasma Phe 0.4 mM; the liver takes half of the whole-body rate, sd half of that (judgement) |
| `MAR11438` | phenylpyruvate | mild | release | 0 | 7 |  |  | umol/kg/h | judgement | v0 | At most the transamination flux |
| `MAR10440` | phenyllactate | mild | release | 0 | 7 |  |  | umol/kg/h | judgement | v0 | At most the transamination flux |
| `MAR11440` | 2-hydroxyphenylacetate | mild | release | 0 | 7 |  |  | umol/kg/h | judgement | v0 | At most the transamination flux |
| `MAR06725` | phenylalanine transamination | pku | forward | 0 | 14.7 | 7.35 | 3.675 | umol/kg/h | judgement | v0 | Vmax 0.063 mmol/L/h, Km 1.37 mM PMC8298439 at plasma Phe 1.2 mM; the liver takes half of the whole-body rate, sd half of that (judgement) |
| `MAR11438` | phenylpyruvate | pku | release | 0 | 14.7 |  |  | umol/kg/h | judgement | v0 | At most the transamination flux |
| `MAR10440` | phenyllactate | pku | release | 0 | 14.7 |  |  | umol/kg/h | judgement | v0 | At most the transamination flux |
| `MAR11440` | 2-hydroxyphenylacetate | pku | release | 0 | 14.7 |  |  | umol/kg/h | judgement | v0 | At most the transamination flux |
| `MAR01616` | phenylalanine transaminase, mitochondrial | all | forward | 0 | 0 |  |  | mmol/gDW/h | judgement | v0 | Closed so that the rate is counted once |
| `MAR10439` | phenylacetate | healthy | uptake | 0 | 4 |  |  | plasma uM, 25 % of flow | judgement | v0 | Made by gut microbes, conjugated in the liver PMID 32142679 |
| `MAR09391` | phenylacetylglutamine | healthy | release | 0 | 4 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma up to 4 uM (HMDB) |
| `MAR10439` | phenylacetate | mild | uptake | 0 | 10.4 |  |  | plasma uM, 25 % of flow | judgement | v0 | Made by gut microbes, conjugated in the liver PMID 32142679; x 2.6 in PKU PMC10343293 |
| `MAR09391` | phenylacetylglutamine | mild | release | 0 | 10.4 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma up to 4 uM (HMDB); x 2.6 in PKU PMC10343293 |
| `MAR10439` | phenylacetate | pku | uptake | 0 | 10.4 |  |  | plasma uM, 25 % of flow | judgement | v0 | Made by gut microbes, conjugated in the liver PMID 32142679; x 2.6 in PKU PMC10343293 |
| `MAR09391` | phenylacetylglutamine | pku | release | 0 | 10.4 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma up to 4 uM (HMDB); x 2.6 in PKU PMC10343293 |
| `MAR09010` | 4-hydroxyphenylpyruvate | all | release | 0 | 1 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma 1 uM (HMDB) |
| `MAR10184` | 4-hydroxyphenyllactate | all | release | 0 | 1 |  |  | plasma uM, 25 % of flow | judgement | v0 | Plasma 1 uM (HMDB) |
| `MAR06285` | adipoyl-CoA oxidation (last step of omega-oxidation) | all | forward | 0 | 0.0153 |  |  | mmol/min | judgement | v1 | At most 14 % of the NEFA uptake (0.109 mmol/min): omega-oxidation takes 5-10 %, and starvation raises it by 40 %, PMC3675900. Without it, fat became succinyl-CoA and PC was not needed |
| `MAR08539` | PAH | altpku | forward | 0.0481 | 3.4 | 1.8 | 0.8 | umol/kg/h | measured | v1 | Classic PKU, whole body 4.8 +- 2.2 umol/kg/h PMID 2365821 x 0.37, the share of the liver; lower end as in the other study |
| `MAR09048` | O2 | ceiling | uptake | 0 | 8800 |  |  | plasma uM, all of flow | judgement | v1 | Arterial blood carries about 8.8 mmol O2 per L: 150 g/L of haemoglobin x 1.34 mL/g x 0.98 / 22.4 mL/mmol (textbook arithmetic, no measurement) |
| `MAR09135` | L-lactate | ceiling | uptake | 0 | 1489.4 |  |  | plasma uM, all of flow | judgement | v1 | Plasma 1489 +- 371 uM: Psychogios 2011 PMC3040193 |
| `MAR09061` | alanine | ceiling | uptake | 0 | 427.2 |  |  | plasma uM, all of flow | judgement | v1 | Plasma 427 +- 84 uM: Psychogios 2011 PMC3040193 |
| `MAR09085` | glycerol | ceiling | uptake | 0 | 431.6 |  |  | plasma uM, all of flow | judgement | v1 | Plasma 432 +- 100 uM by NMR, the highest of the three values of Psychogios 2011 PMC3040193 |
| `MAR09033` | NEFA blood pool | ceiling | uptake | 0 | 600 |  |  | plasma uM, all of flow | judgement | v1 | About 600 uM of NEFA in fasting plasma: usual textbook value, not taken from a paper of this project |
| `MAR09043` | phenylalanine | ceiling | uptake | 0 | 78.1 |  |  | plasma uM, all of flow | judgement | v1 | Plasma 78 +- 21 uM: Psychogios 2011 PMC3040193 |
| `MAR09064` | tyrosine | ceiling | uptake | 0 | 54.5 |  |  | plasma uM, all of flow | judgement | v1 | Plasma 55 +- 10 uM: Psychogios 2011 PMC3040193 |
| `MAR08539` | PAH | pku | forward | 0.0481 | 0.95 | 0.4 | 0.2 | umol/kg/h | judgement | v2 | Classic PKU, whole body 0.13-0.95 umol/kg/h PMID 9637722, a range without mean or sd. The mean and the sd are ours, chosen inside it; only the lower end is x 0.37, the share of the liver (the whole range x 0.37 is 0.05-0.35) |
| `MAR09064` | tyrosine | tyrpku | uptake | 11.7 | 16.9 | 14.3 | 1.3 | umol/min | judgement | v2 | The splanchnic uptake of healthy people, 14.3 +- 1.3 umol/min PMID 10655515, taken for PKU too: tests the smaller uptake that we assume there |
| `MAR11438` | phenylpyruvate | healthy | release | 0 | 14.7 |  |  | umol/kg/h | judgement | v2 | The ceiling of PKU in every condition, so that it makes no difference between them; the transamination flux is what limits it |
| `MAR10440` | phenyllactate | healthy | release | 0 | 14.7 |  |  | umol/kg/h | judgement | v2 | The ceiling of PKU in every condition, so that it makes no difference between them; the transamination flux is what limits it |
| `MAR11440` | 2-hydroxyphenylacetate | healthy | release | 0 | 14.7 |  |  | umol/kg/h | judgement | v2 | The ceiling of PKU in every condition, so that it makes no difference between them; the transamination flux is what limits it |
| `MAR11438` | phenylpyruvate | mild | release | 0 | 14.7 |  |  | umol/kg/h | judgement | v2 | The ceiling of PKU in every condition, so that it makes no difference between them; the transamination flux is what limits it |
| `MAR10440` | phenyllactate | mild | release | 0 | 14.7 |  |  | umol/kg/h | judgement | v2 | The ceiling of PKU in every condition, so that it makes no difference between them; the transamination flux is what limits it |
| `MAR11440` | 2-hydroxyphenylacetate | mild | release | 0 | 14.7 |  |  | umol/kg/h | judgement | v2 | The ceiling of PKU in every condition, so that it makes no difference between them; the transamination flux is what limits it |

## Appendix B. The corrections of Human-GEM

`config/human_gem_corrections.csv`, 204 rows for 192 reactions; a reaction may need more than one. Each row is applied only if the equation of the release is still the one written there.

| Kind | Reactions | New l | New u | Releases | Since | Reason | Identifiers | Source |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| test | 51 | 0 | 0 | 2.1.1, 2.2.0 | v1 | Long-chain carnitine acyltransferase of the endoplasmic reticulum: it has no gene, and it replaces CPT1A | `MAR02803` `MAR02806` `MAR02809` `MAR02812` `MAR02814` `MAR02816` `MAR02819` `MAR02822` `MAR02824` `MAR02827` `MAR02830` `MAR02832` `MAR02834` `MAR02836` `MAR02838` `MAR02840` `MAR02842` `MAR02844` `MAR02846` `MAR02848` `MAR02850` `MAR02852` `MAR02854` `MAR02856` `MAR02859` `MAR02862` `MAR02864` `MAR02866` `MAR02868` `MAR02870` `MAR02872` `MAR02874` `MAR02876` `MAR02879` `MAR02882` `MAR02886` `MAR02890` `MAR02894` `MAR02897` `MAR02899` `MAR02901` `MAR02905` `MAR02908` `MAR02911` `MAR02914` `MAR02917` `MAR02920` `MAR02923` `MAR02926` `MAR02929` `MAR02932` | Human-GEM 2.2.0 names no gene; inborn error test of this project |
| test | 19 | 0 | 0 | 2.1.1, 2.2.0 | v1 | The inner membrane has no carrier for acyl-CoA: long chains enter as acylcarnitines (CPT1, SLC25A20, CPT2). This transport let the liver oxidise fat without them | `MAR02377` `MAR02379` `MAR04566` `MAR04578` `MAR04616` `MAR06489` `MAR06491` `MAR06493` `MAR06528` `MAR06538` `MAR06586` `MAR06688` `MAR12093` `MAR12094` `MAR12095` `MAR00175` `MAR00182` `MAR00169` `MAR07757` | PMID 20195903; https://rest.uniprot.org/uniprotkb/O43772; inborn error test of this project |
| test | 7 | 0 | 0 | 2.1.1, 2.2.0 | v1 | Long-chain carnitine acyltransferase of the endoplasmic reticulum: CRAT takes short chains, and it replaces CPT1A | `MAR02788` `MAR02790` `MAR02792` `MAR02794` `MAR02796` `MAR02798` `MAR02800` | PMID 16681386; inborn error test of this project |
| test | 1 | 0 | 0 | 2.1.1, 2.2.0 | v0 | Phe + O2 -> 2-phenylacetamide is bacterial phenylalanine 2-monooxygenase (EC 1.13.12.9), no human gene; EPX is a peroxidase. False source of phenylacetate. | `MAR07628` | https://rest.kegg.jp/get/ec:1.13.12.9 ; https://rest.uniprot.org/uniprotkb/P11678 |
| test | 1 | 0 | 0 | 2.1.1, 2.2.0 | v0 | Phenethylamine -> tyramine, no gene. Lets phenylalanine reach tyramine and dopamine without PAH (0.1 -> 0 after closing). Animal evidence is mixed; no human evidence found. | `MAR11224` | closed-model test of this project; PMID 963535, PMID 6632007 |
| test | 1 | 0 | 0 | 2.2.0 | v0 | 5-methyl-THF + quinonoid BH2 -> BH4, no gene. Bypasses QDPR; mean +627 in healthy samples. Known only in vitro for pig liver MTHFR, while QDPR deficiency causes hyperphenylalaninaemia in people. | `MAR08740` | closed-model test of this project; PMID 6967065; https://rest.uniprot.org/uniprotkb/P09417 |
| test | 1 | 0 | 0 | 2.1.1, 2.2.0 | v0 | Labelled PCBD but makes 7,8-dihydrobiopterin instead of the quinonoid form; part of a loop at +-900. | `MAR04541` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P61457 (RHEA:11920) |
| test | 1 | 0 | 0 | 2.1.1, 2.2.0 | v0 | Same wrong product as MAR04541, although it carries the KEGG and Rhea ids of the right reaction. The correct one, MAR08538, stays. | `MAR04543` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P61457 (RHEA:11920) |
| test | 1 | 0 | keep | 2.1.1, 2.2.0 | v0 | QDPR with NADH ran backwards in 65 % of healthy draws (mean -190). Physiological direction is towards BH4. | `MAR03925` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P09417 (RHEA:17871) |
| test | 1 | 0 | keep | 2.1.1, 2.2.0 | v0 | QDPR with NADPH ran backwards in 84 % of healthy draws (mean -437) and turned NADH into NADPH. | `MAR04523` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P09417 (RHEA:17867) |
| test | 1 | 0 | keep | 2.1.1, 2.2.0 | v0 | Lumped sepiapterin reductase ran backwards in 100 % of draws (mean -501) against its own two-step copy MAR04166 + MAR04167. | `MAR04165` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P35270 (RHEA:32629) |
| test | 1 | keep | 0 | 2.1.1, 2.2.0 | v0 | Phenylacetate + NADPH -> phenylacetaldehyde: an aldehyde dehydrogenase cannot run from the acid. Forbidden direction in 100 % of draws (mean +439). | `MAR04686` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P43353 (RHEA:11889) |
| test | 1 | 0 | 0 | 2.1.1, 2.2.0 | v0 | Monodehydroascorbate -> dehydroascorbate + H+ destroys one electron (charge +1), so NADH is oxidised with no acceptor. A balanced replacement would be 2 monodehydroascorbate + H+ -> ascorbate + dehydroascorbate. | `MAR03265` | closed-model test of this project; Human-GEM 2.1.1 data/testResults/balance_results.csv |
| test | 1 | 0 | 0 | 2.1.1, 2.2.0 | v0 | Hydroxide copy of MAR03265 with the same charge error. Either one alone keeps the electron sink open. | `MAR06393` | closed-model test of this project; Human-GEM 2.1.1 data/testResults/balance_results.csv |
| test | 1 | keep | 0 | 2.1.1, 2.2.0 | v0 | Ribokinase made ATP from ribose-5-phosphate in 100 % of healthy draws. | `MAR04350` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/Q9H477 |
| test | 1 | keep | 0 | 2.1.1, 2.2.0 | v0 | Xylulokinase made 0.38 mmol ATP/gDW/h from xylulose-5-phosphate in 100 % of healthy draws. | `MAR04595` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/O75191 |
| test | 1 | keep | 0 | 2.1.1, 2.2.0 | v0 | Gluconokinase made ATP from 6-phosphogluconate in 100 % of healthy draws. | `MAR04476` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/Q5T6J7 (RHEA:19434) |
| test | 1 | 0 | 0 | 2.1.1, 2.2.0 | v0 | NAD+ dihydropyrimidine dehydrogenase (EC 1.3.1.1) has no human gene; human DPYD uses NADP+ (EC 1.3.1.2). Pairs with MAR04345 to turn NADH into NADPH. | `MAR04344` | closed-model test of this project; https://rest.kegg.jp/get/ec:1.3.1.1 ; https://rest.uniprot.org/uniprotkb/Q12882 |
| test | 1 | 0 | 0 | 2.1.1, 2.2.0 | v0 | NADH version of cytosolic MTHFD1, which is NADP+ specific. Pairs with MAR04442. | `MAR08144` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P11586 (EC 1.5.1.5) |
| test | 1 | 0 | 0 | 2.1.1, 2.2.0 | v0 | NADP+ copy of S-(hydroxymethyl)glutathione dehydrogenase, filed under 'Isolated'. One closure replaces two locks (MAR03933 ub=0 and MAR08530 lb=0). UniProt lists both cofactors for ADH5. | `MAR20044` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P11766 |
| test | 1 | 0 | 0 | 2.1.1, 2.2.0 | v0 | NADH version of dihydrofolate reductase; the human enzyme is NADPH dependent. Pairs with MAR04333 and MAR04335. | `MAR04332` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P00374 |
| test | 1 | 0 | 0 | 2.2.0 | v0 | NADH version of folate reduction by DHFR. Pairs with MAR04655. | `MAR04654` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P00374 |
| test | 1 | 0 | keep | 2.1.1, 2.2.0 | v0 | 13-cis-retinoate + NADH -> 13-cis-retinal (acid to aldehyde) in 69 % of healthy draws. | `MAR06675` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P00352 (RHEA:67333) |
| test | 1 | 0 | keep | 2.1.1, 2.2.0 | v0 | Cysteine + NADP+ -> cystine + NADPH in 78 % of healthy draws; uphill at the measured NADP+/NADPH ratio. | `MAR03995` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/Q16881 ; PMID 4391039 |
| test | 1 | 0 | keep | 2.1.1, 2.2.0 | v0 | Glutamate dehydrogenase with both cofactors reversible is a free transhydrogenase. Keep the NADP reaction for glutamate synthesis only; the NAD reaction MAR03802 stays reversible. My choice between two options. | `MAR03804` | closed-model test of this project; PMID 4291787, PMID 4391039 |
| test | 1 | keep | 0 | 2.1.1, 2.2.0 | v0 | RDH5 oxidises 11-cis-retinol with NAD+; the model reduced the retinal with NADH in 89 % of healthy draws. | `MAR06638` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/Q92781 |
| test | 1 | keep | 0 | 2.1.1, 2.2.0 | v0 | Same enzyme for 9-cis-retinol; forbidden direction in 86 % of healthy draws. | `MAR06644` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/Q92781 |
| test | 1 | keep | 0 | 2.1.1, 2.2.0 | v0 | Aldose reductase makes sorbitol from glucose with NADPH; it ran backwards in 69 % of healthy draws. | `MAR04316` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P15121 (RHEA:59926) |
| test | 1 | keep | 0 | 2.1.1, 2.2.0 | v0 | AKR1C enzymes reduce 5alpha-pregnane-3,20-dione with NADPH; it ran backwards in 69 % of healthy draws. | `MAR02003` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P17516 (RHEA:84156) |
| test | 1 | keep | 0 | 2.1.1, 2.2.0 | v0 | HSD11B2 oxidises cortisol with NAD+ and does not reduce cortisone; forbidden direction in 32 % of healthy draws. | `MAR07943` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P80365 (RHEA:50209) |
| test | 1 | keep | 0 | 2.1.1, 2.2.0 | v0 | H6PD oxidises glucose-6-phosphate; the model ran it backwards with NADH in 100 % of healthy draws (mean +342). | `MAR08653` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/O95479 (RHEA:38216) |
| test | 1 | keep | 0 | 2.1.1, 2.2.0 | v0 | Mitochondrial MTHFD2 oxidises methylene-THF; the NADH-consuming direction pairs with MAR04444 to make NADPH. | `MAR04440` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P13995 ; PMID 24805240 |
| test | 1 | -1000 | 0 | 2.1.1, 2.2.0 | v0 | NAD+ linked HSD17B2 oxidises estradiol to estrone; the model only allows the opposite. The flip also cuts the free transhydrogenation through MAR02036 and MAR02041. | `MAR07968` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P37059 (RHEA:24613) |
| test | 1 | 0 | 0 | 2.1.1 | v0 | Tyrosine + O2 + 2 H+ -> L-dopa + H2O takes two electrons from nowhere (charge -2). Balanced tyrosinase reactions MAR08541 and MAR06874 remain. | `MAR06729` | Human-GEM 2.1.1 data/testResults/balance_results.csv |
| test | 1 | keep | 0 | 2.1.1 | v0 | Mitochondrial copy of MAR04686; forbidden direction in 100 % of draws (mean +620). | `MAR04687` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P43353 (RHEA:11889) |
| test | 1 | 0 | keep | 2.1.1 | v0 | CYP17A1 lyase backwards makes O2 and NADPH from acetate and water. | `MAR01987` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P05093 (RHEA:14754) |
| test | 1 | 0 | keep | 2.1.1 | v0 | Second CYP17A1 lyase (17alpha-hydroxypregnenolone), same defect as MAR01987; both must be locked. | `MAR01960` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P05093 (RHEA:50245) |
| test | 1 | 0 | 0 | 2.1.1 | v0 | CYP27A1 written as NADP+ -> NADPH; UniProt lists only O2-consuming reactions with reduced adrenodoxin. Reactome R-HSA-193497 disagrees. MAR02885 and MAR01684 keep the step possible. | `MAR01685` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/Q02318 ; https://reactome.org/ContentService/data/query/R-HSA-193497 |
| test | 1 | 0 | keep | 2.1.1 | v0 | Bile-acid aldehyde dehydrogenase ran from acid to aldehyde in 75 % of healthy draws. | `MAR01692` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P05091 (RHEA:16186) |
| test | 1 | 0 | keep | 2.1.1 | v0 | 3,4-dihydroxymandelate + NADH -> aldehyde (acid to aldehyde) in 100 % of healthy draws. | `MAR02188` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P43353 (RHEA:16186) |
| test | 1 | 0 | keep | 2.1.1 | v0 | Homovanillate + NADH -> aldehyde (acid to aldehyde) in 100 % of healthy draws; homovanillate is the dopamine end product, so this matters for PKU. | `MAR02192` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P43353 (RHEA:16186) |
| test | 1 | 0 | keep | 2.1.1 | v0 | Vanillylmandelate + NADH -> aldehyde (acid to aldehyde) in 100 % of healthy draws. | `MAR02196` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P43353 (RHEA:16186) |
| test | 1 | keep | 0 | 2.1.1 | v0 | ALDH4A1 is irreversible towards the acid; the model ran 4-hydroxyglutamate + NADH -> semialdehyde in 100 % of healthy draws (mean +627). | `MAR08097` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P30038 |
| test | 1 | 0 | 0 | 2.1.1 | v0 | 5-methyl-THF + quinonoid BH2 -> BH4, no gene. Bypasses QDPR; mean +627 in healthy samples. Known only in vitro for pig liver MTHFR, while QDPR deficiency causes hyperphenylalaninaemia in people. | `MAR08740` | closed-model test of this project; PMID 6967065; https://rest.uniprot.org/uniprotkb/P09417 |
| test | 1 | 0 | 0 | 2.1.1 | v0 | NADH version of folate reduction by DHFR. Pairs with MAR04655. | `MAR04654` | closed-model test of this project; https://rest.uniprot.org/uniprotkb/P00374 |
| test | 1 | 0 | 0 | 2.1.1, 2.2.0 | v1 | Acylcarnitine crosses the inner membrane only in exchange for carnitine (SLC25A20): this one-way transport has no gene | `MAR00112` | PMID 20195903; https://rest.uniprot.org/uniprotkb/O43772; inborn error test of this project |
| test | 1 | 0 | 0 | 2.1.1, 2.2.0 | v1 | SLC25A20 exchanges carnitine for acylcarnitine, not for a free fatty acid | `MAR11304` | PMID 20195903; https://rest.uniprot.org/uniprotkb/O43772; inborn error test of this project |
| test | 1 | 0 | 0 | 2.2.0 | v1 | Long-chain carnitine acyltransferase of the endoplasmic reticulum: it has no gene, and it replaces CPT1A | `MAR02903` | Human-GEM 2.2.0 names no gene; inborn error test of this project |
| test | 1 | 0 | 0 | 2.1.1, 2.2.0 | v1 | The peroxisomal HMG-CoA lyase makes no ketones in people who lack HMGCS2, so this route is closed | `MAR01449` | PMID 39798988; PMID 9869651; inborn error test of this project |
| test | 1 | 0 | 0 | 2.1.1, 2.2.0 | v1 | Galactosylceramidase (GALC, EC 3.2.1.46) releases galactose, not glucose: MAR08210 is the right reaction | `MAR00793` | https://rest.uniprot.org/uniprotkb/P54803 |
| test | 1 | 0 | 0 | 2.1.1, 2.2.0 | v1 | Dolichyl phosphate glucose gives its glucose to N-glycans (ALG6, ALG8, ALG10): its hydrolysis has no gene | `MAR08692` | Human-GEM 2.2.0 (MAR07279 to MAR07281 use it); inborn error test of this project |
| authors | 38 | 0 | 0 | 2.1.1, 2.2.0 | v0 | Removed by the authors on their develop branch after 2.2.0: transport or exchange of a phosphorylated compound without a gene | `MAR04063` `MAR07781` `MAR07898` `MAR07900` `MAR09156` `MAR09173` `MAR09183` `MAR09184` `MAR09187` `MAR09450` `MAR09456` `MAR09457` `MAR09461` `MAR09642` `MAR09691` `MAR09820` `MAR09822` `MAR09827` `MAR09829` `MAR09834` `MAR09836` `MAR09837` `MAR09840` `MAR09841` `MAR09842` `MAR09845` `MAR09849` `MAR09850` `MAR09860` `MAR09862` `MAR09864` `MAR09866` `MAR09867` `MAR09927` `MAR10396` `MAR10441` `MAR11319` `MAR11349` | https://github.com/SysBioChalmers/Human-GEM/pull/1207 |
| authors | 21 | 0 | 0 | 2.1.1, 2.2.0 | v0 | Removed by the authors on their develop branch after 2.2.0: radical chemistry without a gene | `MAR03120` `MAR03167` `MAR03168` `MAR03255` `MAR04007` `MAR04552` `MAR04553` `MAR06456` `MAR06457` `MAR06458` `MAR06459` `MAR06460` `MAR06461` `MAR06605` `MAR06606` `MAR06607` `MAR06608` `MAR08619` `MAR11905` `MAR11906` `MAR12125` | https://github.com/SysBioChalmers/Human-GEM/pull/1206 |
| authors | 1 | 0 | 0 | 2.1.1, 2.2.0 | v0 | Removed by the authors on their develop branch after 2.2.0: hydrolysis of NADP+ to nicotinamide | `MAR07627` | comparison of 2.2.0 with the develop branch, 2026-12-25 |
| authors | 1 | 0 | keep | 2.1.1, 2.2.0 | v0 | One-way on the develop branch after 2.2.0: ATP leaves the cell, it does not enter | `MAR05303` | https://github.com/SysBioChalmers/Human-GEM/issues/1191 |
| energy | 3 | 0 | keep | 2.1.1, 2.2.0 | v0 | Reaction energy -40.5 +- 2.7 kJ/mol: one sign for every reactant between 1 uM and 10 mM, two sd of margin | `MAR01341` `MAR01342` `MAR01343` | Human-GEM 2.2.0 data/thermodynamics/reactionDeltaG.tsv |
| energy | 2 | 0 | keep | 2.1.1, 2.2.0 | v0 | Reaction energy -32.3 +- 1.2 kJ/mol: one sign for every reactant between 1 uM and 10 mM, two sd of margin | `MAR01352` `MAR03012` | Human-GEM 2.2.0 data/thermodynamics/reactionDeltaG.tsv |
| energy | 1 | keep | 0 | 2.1.1, 2.2.0 | v0 | Reaction energy 35.5 +- 3.5 kJ/mol: one sign for every reactant between 1 uM and 10 mM, two sd of margin | `MAR01395` | Human-GEM 2.2.0 data/thermodynamics/reactionDeltaG.tsv |
| energy | 1 | 0 | keep | 2.1.1, 2.2.0 | v0 | Reaction energy -44.6 +- 2.9 kJ/mol: one sign for every reactant between 1 uM and 10 mM, two sd of margin | `MAR02124` | Human-GEM 2.2.0 data/thermodynamics/reactionDeltaG.tsv |
| energy | 1 | 0 | keep | 2.1.1, 2.2.0 | v0 | Reaction energy -33.5 +- 3.0 kJ/mol: one sign for every reactant between 1 uM and 10 mM, two sd of margin | `MAR02958` | Human-GEM 2.2.0 data/thermodynamics/reactionDeltaG.tsv |
| energy | 1 | 0 | keep | 2.1.1, 2.2.0 | v0 | Reaction energy -32.7 +- 1.2 kJ/mol: one sign for every reactant between 1 uM and 10 mM, two sd of margin | `MAR03010` | Human-GEM 2.2.0 data/thermodynamics/reactionDeltaG.tsv |
| energy | 1 | 0 | keep | 2.1.1, 2.2.0 | v0 | Reaction energy -38.3 +- 3.1 kJ/mol: one sign for every reactant between 1 uM and 10 mM, two sd of margin | `MAR04725` | Human-GEM 2.2.0 data/thermodynamics/reactionDeltaG.tsv |
| energy | 1 | keep | 0 | 2.1.1, 2.2.0 | v0 | Reaction energy 43.5 +- 2.7 kJ/mol: one sign for every reactant between 1 uM and 10 mM, two sd of margin | `MAR06971` | Human-GEM 2.2.0 data/thermodynamics/reactionDeltaG.tsv |
| energy | 1 | keep | 0 | 2.1.1, 2.2.0 | v0 | Reaction energy 48.0 +- 5.2 kJ/mol: one sign for every reactant between 1 uM and 10 mM, two sd of margin | `MAR08096` | Human-GEM 2.2.0 data/thermodynamics/reactionDeltaG.tsv |
| energy | 1 | keep | 0 | 2.1.1, 2.2.0 | v0 | Reaction energy 32.1 +- 3.9 kJ/mol: one sign for every reactant between 1 uM and 10 mM, two sd of margin | `MAR11506` | Human-GEM 2.2.0 data/thermodynamics/reactionDeltaG.tsv |
| energy | 1 | keep | 0 | 2.1.1, 2.2.0 | v1 | PPi 3- enters a matrix at -150 mV with no counter-ion and no gene: 20 kJ/mol uphill even from 10 mM to 1 uM. It carried 0.08 mmol/gDW/h | `MAR08987` | energy test of this project; Human-GEM 2.2.0 names no gene |
| judgement | 2 | 0 | 0 | 2.1.1, 2.2.0 | v0 | Vitamin E quinone cycle: copies of complexes I and III that run through tocopheryl quinone and replace half of the respiratory chain in the samples | `MAR06500` `MAR20189` | judgement of this project, not checked against the literature |
| judgement | 1 | 0 | 0 | 2.2.0 | v0 | Vitamin E quinone cycle: copies of complexes I and III that run through tocopheryl quinone and replace half of the respiratory chain in the samples | `MAR20221` | judgement of this project, not checked against the literature |
| judgement | 1 | 0 | 0 | 2.1.1, 2.2.0 | v0 | Lumped copy of MAR04540 + MAR04542 (PCBD1, nucleus) with the wrong dihydrobiopterin as product; the three form a loop | `MAR04544` | https://rest.uniprot.org/uniprotkb/P61457 (RHEA:11920); model equations |

## Appendix C. The 83 runs

d is the dimension, ζ the room, "spacing" the sweeps between two draws. ESS and R̂ are the worst of all fluxes, before loops are removed; the loop columns are after.

| Run | Group | Network | Condition | Split | d | Fluxes stored | Room | ESS, least | R̂, most | Balance | Seconds | SHA-256 of the draws, first 12 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `altpku_pku_s1` | sensitivity | liver22 | pku | train | 2,722 | 4,794 | 0.1583 | 8,842 | 1.0046 | 3e-10 | 114 | `be83c3cdd20d` |
| `avg_healthy_s1` | average | liver22 | healthy | train | 2,722 | 4,792 | 0.1624 | 7,578 | 1.0035 | 3e-10 | 75 | `cc8ead44fcf1` |
| `avg_healthy_s2` | average | liver22 | healthy | train | 2,722 | 4,791 | 0.1624 | 8,923 | 1.0032 | 3e-10 | 71 | `cc43a2d11bb5` |
| `avg_healthy_s3` | average | liver22 | healthy | train | 2,722 | 4,798 | 0.1624 | 8,202 | 1.0046 | 3e-10 | 70 | `09159fdb449c` |
| `avg_mild_s1` | average | liver22 | mild | train | 2,722 | 4,791 | 0.1706 | 8,511 | 1.0039 | 3e-10 | 63 | `9e48121ed4aa` |
| `avg_mild_s2` | average | liver22 | mild | train | 2,722 | 4,791 | 0.1706 | 8,764 | 1.0033 | 3e-10 | 59 | `3dbadf25cb36` |
| `avg_mild_s3` | average | liver22 | mild | train | 2,722 | 4,802 | 0.1706 | 9,027 | 1.0030 | 3e-10 | 67 | `73bf6f78faed` |
| `avg_pku_s1` | average | liver22 | pku | train | 2,722 | 4,797 | 0.1631 | 8,263 | 1.0033 | 3e-10 | 63 | `fb0a663527b6` |
| `avg_pku_s2` | average | liver22 | pku | train | 2,722 | 4,792 | 0.1631 | 7,819 | 1.0034 | 3e-10 | 60 | `8e526540afda` |
| `avg_pku_s3` | average | liver22 | pku | train | 2,722 | 4,792 | 0.1631 | 8,241 | 1.0033 | 3e-10 | 60 | `4752589492cc` |
| `budget_healthy_s1` | sensitivity | liver22 | healthy | train | 2,722 | 5,999 | 0.1624 | 6,951 | 1.0041 | 1e-13 | 131 | `fd9ada665da6` |
| `budget_pku_s1` | sensitivity | liver22 | pku | train | 2,722 | 5,999 | 0.1631 | 6,746 | 1.0043 | 1e-13 | 139 | `4416a0fd5ac1` |
| `gem211_healthy_s1` | sensitivity | liver211 | healthy | not in the graph | 2,754 | 4,792 | 0.1624 | 7,766 | 1.0040 | 3e-10 | 107 | `d1f32c52330d` |
| `hepg2_healthy_s1` | hepg2 | hepg2 | healthy | none | 3,798 | 7,440 | 0.1287 | 8,051 | 1.0031 | 5e-10 | 177 | `f57071cf4f30` |
| `hepg2_pku_s1` | hepg2 | hepg2 | pku | none | 3,798 | 7,449 | 0.1363 | 8,442 | 1.0036 | 7e-10 | 180 | `ef2ca8a746f3` |
| `loo_LIV_AA_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,810 | 0.3864 | 8,926 | 1.0039 | 5e-10 | 114 | `10c74c758b65` |
| `loo_LIV_GNG_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,819 | 0.0671 | 8,032 | 1.0032 | 3e-10 | 122 | `226dec3db8a9` |
| `loo_LIV_KB_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,794 | 0.0959 | 7,824 | 1.0033 | 3e-10 | 118 | `151ca63992b3` |
| `loo_MAR04104_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,800 | 0.1212 | 8,957 | 1.0035 | 3e-10 | 109 | `978a4acd3345` |
| `loo_MAR04110_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,797 | 0.0889 | 9,212 | 1.0030 | 3e-10 | 112 | `8201dedcf42b` |
| `loo_MAR04117_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,800 | 0.0987 | 7,433 | 1.0035 | 3e-10 | 120 | `509deb036bcf` |
| `loo_MAR04140_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,794 | 0.1041 | 8,513 | 1.0030 | 3e-10 | 118 | `87d5022f341b` |
| `loo_MAR04143_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,779 | 0.1412 | 8,127 | 1.0029 | 3e-10 | 119 | `6fce12fc92df` |
| `loo_MAR04145_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,790 | 0.1275 | 8,134 | 1.0034 | 3e-10 | 110 | `5c0b83dfc301` |
| `loo_MAR06725_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,793 | 0.1619 | 7,870 | 1.0041 | 3e-10 | 123 | `0174caaf6962` |
| `loo_MAR08539_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,792 | 0.1622 | 8,167 | 1.0035 | 3e-10 | 109 | `bddeea8c28f3` |
| `loo_MAR09033_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,786 | 0.0671 | 8,279 | 1.0033 | 3e-10 | 134 | `c2822fcf2d8a` |
| `loo_MAR09034_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,794 | 0.1562 | 7,831 | 1.0032 | 3e-10 | 143 | `d7e1b8a8fdeb` |
| `loo_MAR09043_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,796 | 0.1636 | 7,873 | 1.0034 | 3e-10 | 114 | `c17a065b403e` |
| `loo_MAR09048_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,778 | 0.0671 | 7,825 | 1.0037 | 2e-10 | 95 | `505448795d7d` |
| `loo_MAR09049_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,800 | 0.1857 | 8,042 | 1.0030 | 3e-10 | 106 | `816d19b345f4` |
| `loo_MAR09061_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,813 | 0.2646 | 8,101 | 1.0036 | 4e-10 | 132 | `ec11f00c246c` |
| `loo_MAR09064_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,797 | 0.1975 | 8,316 | 1.0033 | 3e-10 | 118 | `5396c9b4784c` |
| `loo_MAR09085_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,810 | 0.0671 | 8,437 | 1.0035 | 4e-10 | 127 | `d6d98ebc5c17` |
| `loo_MAR09134_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,804 | 0.1507 | 8,438 | 1.0035 | 3e-10 | 143 | `3c81784a9bab` |
| `loo_MAR09135_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,771 | 0.0671 | 9,067 | 1.0034 | 5e-10 | 103 | `60a240633dee` |
| `loo_MAR09438_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,811 | 0.2513 | 7,939 | 1.0033 | 3e-10 | 95 | `bfe79bd6ca9e` |
| `loo_MAR09730_s1` | prediction | liver22 | healthy | not in the graph | 2,722 | 4,794 | 0.1174 | 8,265 | 1.0037 | 3e-10 | 117 | `09162a5df175` |
| `nogenes_healthy_s1` | sensitivity | liver22 | healthy | train | 2,966 | 5,123 | 0.1541 | 8,565 | 1.0036 | 4e-10 | 145 | `0951510244d9` |
| `nogenes_pku_s1` | sensitivity | liver22 | pku | train | 2,966 | 5,121 | 0.1548 | 7,802 | 1.0034 | 3e-10 | 152 | `3199b6a5fa41` |
| `p00_healthy_s1` | people | liver22 | healthy | train | 2,722 | 4,797 | 0.1027 | 8,173 | 1.0032 | 3e-10 | 76 | `ef137021b846` |
| `p00_pku_s1` | people | liver22 | pku | train | 2,722 | 4,804 | 0.0934 | 8,923 | 1.0032 | 3e-10 | 64 | `ec2252b69c58` |
| `p01_healthy_s1` | people | liver22 | healthy | train | 2,722 | 4,801 | 0.0741 | 8,702 | 1.0030 | 3e-10 | 76 | `e14beb1a4860` |
| `p01_pku_s1` | people | liver22 | pku | train | 2,722 | 4,795 | 0.0741 | 8,638 | 1.0037 | 4e-10 | 73 | `7760ba61f9b7` |
| `p02_healthy_s1` | people | liver22 | healthy | train | 2,722 | 4,833 | 0.3292 | 7,744 | 1.0035 | 3e-10 | 69 | `d0054e995648` |
| `p02_pku_s1` | people | liver22 | pku | train | 2,722 | 4,827 | 0.3292 | 7,827 | 1.0034 | 4e-10 | 80 | `63de1bb2c597` |
| `p03_healthy_s1` | people | liver22 | healthy | train | 2,722 | 4,782 | 0.0671 | 7,901 | 1.0036 | 3e-10 | 98 | `c8c8eab6ab75` |
| `p03_pku_s1` | people | liver22 | pku | train | 2,722 | 4,782 | 0.0715 | 7,495 | 1.0031 | 3e-10 | 82 | `503d7e0f3e02` |
| `p04_healthy_s1` | people | liver22 | healthy | train | 2,722 | 4,794 | 0.0515 | 7,923 | 1.0033 | 8e-10 | 78 | `522e084e9efe` |
| `p04_pku_s1` | people | liver22 | pku | train | 2,722 | 4,802 | 0.0694 | 8,151 | 1.0032 | 8e-10 | 134 | `4c6623b8e159` |
| `p05_healthy_s1` | people | liver22 | healthy | train | 2,722 | 4,803 | 0.1658 | 8,630 | 1.0035 | 3e-10 | 88 | `3af9e0dc22eb` |
| `p05_pku_s1` | people | liver22 | pku | train | 2,722 | 4,810 | 0.1861 | 7,831 | 1.0037 | 3e-10 | 98 | `950adc55433b` |
| `p06_healthy_s1` | people | liver22 | healthy | train | 2,722 | 4,792 | 0.0611 | 8,012 | 1.0037 | 3e-10 | 124 | `30d42da2191a` |
| `p06_pku_s1` | people | liver22 | pku | train | 2,722 | 4,811 | 0.0795 | 9,127 | 1.0032 | 3e-10 | 116 | `c9006c053632` |
| `p07_healthy_s1` | people | liver22 | healthy | train | 2,722 | 4,794 | 0.0741 | 8,460 | 1.0037 | 3e-10 | 138 | `43528e3302be` |
| `p07_pku_s1` | people | liver22 | pku | train | 2,722 | 4,795 | 0.0741 | 8,292 | 1.0041 | 3e-10 | 138 | `4c57e2e47ad3` |
| `p08_healthy_s1` | people | liver22 | healthy | train | 2,722 | 4,800 | 0.0741 | 7,716 | 1.0034 | 3e-10 | 118 | `c0bc58ce666d` |
| `p08_pku_s1` | people | liver22 | pku | train | 2,722 | 4,806 | 0.0741 | 8,689 | 1.0030 | 3e-10 | 142 | `e37f8f98e5f7` |
| `p09_healthy_s1` | people | liver22 | healthy | train | 2,722 | 4,793 | 0.0713 | 8,496 | 1.0031 | 3e-10 | 120 | `b8d5639506ab` |
| `p09_pku_s1` | people | liver22 | pku | train | 2,722 | 4,793 | 0.0683 | 8,936 | 1.0035 | 3e-10 | 136 | `78289971b78e` |
| `p10_healthy_s1` | people | liver22 | healthy | train | 2,722 | 4,805 | 0.2528 | 8,320 | 1.0033 | 3e-10 | 104 | `3e9a55c9ee82` |
| `p10_pku_s1` | people | liver22 | pku | train | 2,722 | 4,802 | 0.2514 | 7,527 | 1.0046 | 3e-10 | 126 | `dd729dc4fdff` |
| `p11_healthy_s1` | people | liver22 | healthy | train | 2,722 | 4,813 | 0.0548 | 7,152 | 1.0056 | 3e-10 | 141 | `fb3e62c6dd7b` |
| `p11_pku_s1` | people | liver22 | pku | train | 2,722 | 4,813 | 0.0520 | 6,345 | 1.0040 | 3e-10 | 105 | `45519b7304d0` |
| `p12_healthy_s1` | people | liver22 | healthy | train | 2,722 | 4,804 | 0.2169 | 8,755 | 1.0039 | 3e-10 | 100 | `15237cd67a73` |
| `p12_pku_s1` | people | liver22 | pku | train | 2,722 | 4,809 | 0.2018 | 8,757 | 1.0031 | 3e-10 | 112 | `563b7d9cba7c` |
| `p13_healthy_s1` | people | liver22 | healthy | train | 2,722 | 4,791 | 0.0664 | 8,081 | 1.0036 | 4e-10 | 123 | `67ec1b9a7e15` |
| `p13_pku_s1` | people | liver22 | pku | train | 2,722 | 4,791 | 0.0810 | 7,873 | 1.0035 | 4e-10 | 130 | `798a0f9805a6` |
| `p14_healthy_s1` | people | liver22 | healthy | val | 2,722 | 4,799 | 0.0693 | 9,127 | 1.0038 | 3e-10 | 104 | `315788494bfc` |
| `p14_pku_s1` | people | liver22 | pku | val | 2,722 | 4,799 | 0.0684 | 8,089 | 1.0028 | 3e-10 | 106 | `b46182eb3b59` |
| `p15_healthy_s1` | people | liver22 | healthy | val | 2,722 | 4,770 | 0.0671 | 8,611 | 1.0033 | 3e-10 | 120 | `474315034310` |
| `p15_pku_s1` | people | liver22 | pku | val | 2,722 | 4,776 | 0.0733 | 8,497 | 1.0035 | 3e-10 | 120 | `ebb4e0693364` |
| `p16_healthy_s1` | people | liver22 | healthy | val | 2,722 | 4,762 | 0.0790 | 7,951 | 1.0039 | 3e-10 | 102 | `b329bd56daae` |
| `p16_pku_s1` | people | liver22 | pku | val | 2,722 | 4,767 | 0.0854 | 8,628 | 1.0047 | 3e-10 | 130 | `79e8771b8320` |
| `p17_healthy_s1` | people | liver22 | healthy | test | 2,722 | 4,797 | 0.0515 | 7,748 | 1.0036 | 3e-10 | 116 | `90bfc5ee47a0` |
| `p17_pku_s1` | people | liver22 | pku | test | 2,722 | 4,804 | 0.0547 | 7,943 | 1.0032 | 3e-10 | 117 | `75135d484f9e` |
| `p18_healthy_s1` | people | liver22 | healthy | test | 2,722 | 4,805 | 0.2975 | 8,202 | 1.0035 | 3e-10 | 126 | `87e9925b0032` |
| `p18_pku_s1` | people | liver22 | pku | test | 2,722 | 4,800 | 0.2635 | 8,642 | 1.0040 | 3e-10 | 108 | `8e65226d5b43` |
| `p19_healthy_s1` | people | liver22 | healthy | test | 2,722 | 4,790 | 0.0679 | 7,971 | 1.0047 | 3e-10 | 120 | `ed0e5d925593` |
| `p19_pku_s1` | people | liver22 | pku | test | 2,722 | 4,764 | 0.0526 | 8,052 | 1.0030 | 3e-10 | 118 | `eaa6abfae7c0` |
| `tyrpku_pku_s1` | sensitivity | liver22 | pku | train | 2,722 | 4,792 | 0.1477 | 7,996 | 1.0040 | 3e-10 | 144 | `30d6330eda76` |
| `wide_healthy_s1` | sensitivity | liver22 | healthy | train | 2,722 | 4,829 | 0.3375 | 7,478 | 1.0045 | 3e-10 | 158 | `b0beac5bda2e` |
| `wide_pku_s1` | sensitivity | liver22 | pku | train | 2,722 | 4,826 | 0.3408 | 8,239 | 1.0032 | 3e-10 | 150 | `253ab906df2d` |

## Appendix D. Dictionary of the tensors

Every array of the graph, with its shape, type, role, unit and meaning. An attribute whose name ends in `_mask` (not listed) is True where the value is known. "Known" is the share of rows with a value.

### D.1 `graph.safetensors`

| Name | Type | Shape | Known | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `num_nodes/metabolite`, `num_nodes/compound`, `num_nodes/gene`, `num_nodes/protein`, `num_nodes/enzyme`, `num_nodes/compartment`, `num_nodes/subsystem`, `num_nodes/reaction`, `num_nodes/constraint` | int64 | 1 | all | info | nodes | number of nodes of the type | This study |
| `node/metabolite/charge` | float32 | 8,349 | all | input | elementary charge | net charge used in the balances, and its sign | Human-GEM |
| `node/metabolite/degree` | int64 | 8,349 | all | input | count | reactions and compartments of the node | Human-GEM |
| `node/compound/charge` | float32 | 4,096 | all | input | elementary charge | net charge used in the balances, and its sign | Human-GEM |
| `node/compound/has_formula`, `node/compound/formula_conflict`, `node/compound/smiles_conflict` | bool | 4,096 | all | input |  | has a formula; the formula has an unspecified group; formula or SMILES differ between compartments | Human-GEM |
| `node/compound/is_generic` | float32 | 4,096 | 99.8 % | input |  | has a formula; the formula has an unspecified group; formula or SMILES differ between compartments | Human-GEM |
| `node/compound/n_carbon` | float32 | 4,096 | 98.5 % | input | atoms | carbon atoms of the formula; only the explicit part when the compound is generic. Use log1p | Human-GEM |
| `node/compound/n_heavy_formula` | float64 | 4,096 | 99.8 % | input | atoms | atoms other than hydrogen in the formula. Use log1p | Human-GEM |
| `node/compound/mw_formula` | float64 | 4,096 | 99.8 % | input | Da | mass of the formula; partial when is_generic. Use log1p | Human-GEM |
| `node/compound/charge_sign` | int8 | 4,096 | all | input | elementary charge | net charge used in the balances, and its sign | Human-GEM |
| `node/compound/n_compartments` | int64 | 4,096 | all | input | count | reactions and compartments of the node | Human-GEM |
| `node/compound/is_currency` | bool | 4,096 | all | input |  | cofactor or small ion that links everything; the list is a judgement | This study |
| `node/compound/n_reactions` | int32 | 4,096 | all | input | count | reactions and compartments of the node | Human-GEM |
| `node/reaction/lb`, `node/reaction/ub` | float64 | 12,685 | all | input | mmol/gDW/h | bounds of the release | Human-GEM |
| `node/reaction/is_added` | bool | 12,685 | all | input |  | added by this study: not in Human-GEM | This study |
| `node/reaction/objective` | float32 | 12,685 | 99.9 % | input |  | objective coefficient of the release | Human-GEM |
| `node/reaction/confidence_score` | float32 | 12,685 | 0.4 % | input |  | curation score; 0 in the source is read as not evaluated | Human-GEM |
| `node/reaction/spontaneous`, `node/reaction/reversible` | float32 | 12,685 | 99.9 % | input |  | both directions allowed in the release; needs no enzyme | Human-GEM |
| `node/reaction/n_substrates`, `node/reaction/n_products`, `node/reaction/n_compartments` | float32 | 12,685 | 99.9 % | input | count | alternative enzymes, reactants and compartments | Human-GEM |
| `node/reaction/mass_known`, `node/reaction/mass_balanced` | float32 | 12,685 | 99.9 % | input |  | all formulas known; the atoms balance | Human-GEM |
| `node/reaction/mass_residual_da` | float32 | 12,685 | 99.9 % | input | Da per reaction | mass of the products minus the substrates | Human-GEM |
| `node/reaction/charge_residual` | float32 | 12,685 | 99.9 % | input | elementary charge per reaction | charge of the products minus the substrates | Human-GEM |
| `node/reaction/dGm_release`, `node/reaction/dGm_release_sd` | float32 | 12,685 | 28.2 % | input | kJ/mol | transformed reaction energy at 1 mM published with the model, and its error | Human-GEM |
| `node/reaction/dGm_release_usable` | float32 | 12,685 | 28.2 % | input |  | published error below 1,000 kJ/mol | Human-GEM |
| `node/reaction/gpr_id` | float32 | 12,685 | 59.2 % | info | row | row of the gene rule in ragged/gpr/tree | Human-GEM |
| `node/reaction/n_isozymes` | float32 | 12,685 | 99.9 % | input | count | alternative enzymes, reactants and compartments | Human-GEM |
| `node/protein/n_genes` | int64 | 2,852 | all | input | count | genes with this accession | Human-GEM |
| `node/enzyme/n_subunits`, `node/enzyme/n_reactions` | int64 | 2,913 | all | input | count | genes of the enzyme and reactions that it catalyses | Human-GEM |
| `node/compound/elements` | float64 | 4,096×25 | 99.8 % | input | atoms | atoms per element, and the unspecified groups R, X and Y (labels in vocab). Use log1p | Human-GEM |
| `node/metabolite/elements` | float64 | 8,349×25 | 99.9 % | input | atoms | atoms per element, and the unspecified groups R, X and Y (labels in vocab). Use log1p | Human-GEM |
| `node/metabolite/n_carbon` | float32 | 8,349 | 99.0 % | input | atoms | carbon atoms of the formula; only the explicit part when the compound is generic. Use log1p | Human-GEM |
| `node/reaction/compartment_flags` | float32 | 12,685×9 | 99.9 % | input |  | compartments that the reaction touches (labels in vocab) | Human-GEM |
| `node/reaction/element_residual` | float32 | 12,685×25 | 99.9 % | input | atoms per reaction | atoms of the products minus the substrates (labels: elements) | Human-GEM |
| `node/reaction/lb_refined`, `node/reaction/ub_refined` | float64 | 12,685 | all | input | mmol/gDW/h | bounds after the corrections, before the liver setting | This study |
| `node/reaction/type_code`, `node/reaction/sbo_code` | int64 | 12,685 | all | input | code | kind of reaction and its SBO term (labels in vocab; 0 = unknown) | Human-GEM |
| `edge/metabolite/substrate_of/reaction/edge_index` | int64 | 2×26,964 | all | input |  | source node, target node | Human-GEM |
| `edge/metabolite/substrate_of/reaction/stoich` | float64 | 26,964 | all | input | per reaction | signed entry of the stoichiometric matrix: negative for substrates, positive for products | Human-GEM |
| `edge/metabolite/substrate_of/reaction/position` | int16 | 26,964 | all | info |  | place in the equation of the source | Human-GEM |
| `edge/reaction/produces/metabolite/edge_index` | int64 | 2×27,015 | all | input |  | source node, target node | Human-GEM |
| `edge/reaction/produces/metabolite/stoich` | float64 | 27,015 | all | input | per reaction | signed entry of the stoichiometric matrix: negative for substrates, positive for products | Human-GEM |
| `edge/reaction/produces/metabolite/position` | int16 | 27,015 | all | info |  | place in the equation of the source | Human-GEM |
| `edge/reaction/enters/constraint/edge_index` | int64 | 2×37 | all | input |  | source node, target node | This study |
| `edge/reaction/enters/constraint/stoich` | float64 | 37 | all | input | per reaction | signed coefficient of a linear total; the total's own flux has -1 | This study |
| `edge/enzyme/catalyses/reaction/edge_index` | int64 | 2×22,112 | all | input |  | source node, target node; an enzyme is a set of genes that act together | Human-GEM |
| `edge/gene/part_of/enzyme/edge_index` | int64 | 2×6,783 | all | input |  | source node, target node; an enzyme is a set of genes that act together | Human-GEM |
| `edge/gene/encodes/protein/edge_index` | int64 | 2×2,864 | all | input |  | source node, target node | Human-GEM |
| `edge/reaction/belongs_to/subsystem/edge_index` | int64 | 2×12,677 | all | input |  | source node, target node | Human-GEM |
| `edge/metabolite/form_of/compound/edge_index`, `edge/metabolite/located_in/compartment/edge_index` | int64 | 2×8,349 | all | input |  | source node, target node | Human-GEM |
| `edge/gene/encodes/protein/shared_accession` | bool | 2,864 | all | input |  | the UniProt accession belongs to several genes | Human-GEM |
| `node/gene/hpa_ntpm` | float32 | 2,859×51 | 99.9 % | input | nTPM | expression in 51 tissues (labels in vocab), and in liver | Human Protein Atlas |
| `node/gene/liver_ntpm` | float32 | 2,859 | 99.9 % | input | nTPM | expression in 51 tissues (labels in vocab), and in liver | Human Protein Atlas |
| `node/compound/geometry` | float32 | 4,096 | 82.0 % | input | code | 0 none, 1 single atom, 2 MMFF94s, 3 UFF, 4 embedding only (unreliable) | RDKit on the structures of Human-GEM |
| `node/compound/converged` | float32 | 4,096 | 82.0 % | input |  | the minimisation converged; the 3D form keeps the stereochemistry | RDKit on the structures of Human-GEM |
| `node/compound/stereo_kept` | float32 | 4,096 | 81.5 % | input |  | the minimisation converged; the 3D form keeps the stereochemistry | RDKit on the structures of Human-GEM |
| `node/compound/mw_structure`, `node/compound/exact_mass` | float32 | 4,096 | 72.1 % | input | Da | average and exact mass of the structure | RDKit on the structures of Human-GEM |
| `node/compound/logp_neutral` | float32 | 4,096 | 72.1 % | input |  | descriptor of the structure | RDKit on the structures of Human-GEM |
| `node/compound/n_carbon_structure`, `node/compound/n_heavy_structure` | float32 | 4,096 | 82.0 % | input | atoms | atoms of the structure | RDKit on the structures of Human-GEM |
| `node/compound/structure_charge` | float32 | 4,096 | 82.0 % | input | elementary charge | charge of the structure | RDKit on the structures of Human-GEM |
| `node/compound/tpsa` | float32 | 4,096 | 82.0 % | input | square angstrom | topological polar surface area | RDKit on the structures of Human-GEM |
| `node/compound/hbd`, `node/compound/hba`, `node/compound/rotatable`, `node/compound/rings`, `node/compound/aromatic_rings`, `node/compound/fsp3`, `node/compound/stereo_centres`, `node/compound/stereo_undefined` | float32 | 4,096 | 82.0 % | input |  | descriptor of the structure | RDKit on the structures of Human-GEM |
| `node/compound/morgan` | uint8 | 4,096×256 | 82.0 % | input | bits | Morgan fingerprint, radius 2, with chirality, 2,048 bits packed in 256 bytes | RDKit on the structures of Human-GEM |
| `node/protein/served` | bool | 2,852 | all | input |  | UniProt still has the entry | UniProtKB |
| `node/protein/reviewed`, `node/protein/annotation_score`, `node/protein/length`, `node/protein/mass_da`, `node/protein/n_pdb` | float32 | 2,852 | 100.0 % | input | residues; Da; count | facts of the entry | UniProtKB |
| `node/protein/has_structure` | bool | 2,852 | all | input | pLDDT 0-100 | there is a model; its mean confidence | AlphaFold DB |
| `node/protein/plddt_mean` | float32 | 2,852 | 98.4 % | input | pLDDT 0-100 | there is a model; its mean confidence | AlphaFold DB |
| `node/protein/emb_prott5` | float16 | 2,852×1,024 | 99.8 % | input |  | ProtT5 vector, mean over the residues | UniProt ProtT5 vectors |
| `node/compound/eq_similarity` | float32 | 4,096 | 38.4 % | input |  | 1 = the same molecule; below 1 = Tanimoto similarity of the isomer used in its place | eQuilibrator |
| `node/compound/dGf0`, `node/compound/dGf0_sd`, `node/compound/dGf0_unspanned` | float32 | 4,096 | 38.4 % | input | kJ/mol | formation energy, its error, and the part the method cannot determine | eQuilibrator |
| `node/compound/z_major_pH7` | float32 | 4,096 | 38.4 % | input | elementary charge | charge of the main form at pH 7 | eQuilibrator |
| `node/metabolite/dGf_prime` | float32 | 8,349 | 45.0 % | input | kJ/mol | transformed formation energy in the compartment | eQuilibrator |
| `node/metabolite/mean_bound_H`, `node/metabolite/mean_bound_Mg`, `node/metabolite/mean_charge` | float32 | 8,349 | 45.0 % | input | per molecule | average over the protonation states in the compartment; not the charge of the model | eQuilibrator |
| `node/reaction/dG0_prime` | float32 | 12,685 | 55.0 % | input | kJ/mol | reaction energy at 1 M and the pH, ionic strength and potential of the compartments, 298.15 K | eQuilibrator |
| `node/reaction/dGm_prime` | float32 | 12,685 | 55.0 % | input | kJ/mol | the same at 1 mM | eQuilibrator |
| `node/reaction/dG_sd` | float32 | 12,685 | 55.0 % | input | kJ/mol | standard error of the estimate | eQuilibrator |
| `node/reaction/dG_min`, `node/reaction/dG_max` | float32 | 12,685 | 55.0 % | input | kJ/mol | range for concentrations from 1 uM to 10 mM, with 1.96 standard errors | eQuilibrator |
| `node/reaction/dG_proton_term`, `node/reaction/dG_electric_term` | float32 | 12,685 | 55.0 % | input | kJ/mol | part due to protons and to charge that cross membranes | eQuilibrator |
| `node/reaction/log10_Keq` | float32 | 12,685 | 55.0 % | input |  | decimal logarithm of the apparent equilibrium constant | eQuilibrator |
| `node/reaction/ln_gamma` | float32 | 12,685 | 54.9 % | input |  | logarithm of the reversibility index | eQuilibrator |
| `node/reaction/dG_flag_bound_cofactor`, `node/reaction/dG_flag_proxy` | float32 | 12,685 | 99.9 % | input |  | the estimate treats a protein-bound cofactor as free, or uses an isomer in place of a compound: do not fix directions with it | eQuilibrator |
| `node/reaction/charge_moved` | float32 | 12,685×9 | 55.0 % | input | elementary charge per reaction | charge that appears in each compartment (labels: compartment_flags) | eQuilibrator |
| `node/compartment/conditions` | float32 | 9×3 | all | input | pH; M; mV | pH, ionic strength and potential relative to the cytosol used for the energies | eQuilibrator |
| `node/reaction/dGm_best`, `node/reaction/dGm_best_sd` | float32 | 12,685 | 62.2 % | input | kJ/mol | own estimate, otherwise the published one with an error below 100 kJ/mol; PAH and QDPR are unknown | eQuilibrator |
| `node/reaction/dGm_best_source_code` | int64 | 12,685 | all | input | code | origin of dGm_best (labels in vocab; 0 = unknown) | eQuilibrator |
| `node/reaction/flux_mean`, `node/reaction/flux_sd` | float32 | 12,685×59 | all | target | mmol/gDW/h | summary of the draws of each run (columns: runs; quantiles 5, 25, 50, 75, 95 %) | This study |
| `node/reaction/p_forward`, `node/reaction/p_reverse` | float32 | 12,685×59 | all | target | share | share of the draws of each run with flux above 1e-9 in that direction | This study |
| `node/reaction/flux_quantiles` | float32 | 12,685×59×5 | all | target | mmol/gDW/h | summary of the draws of each run (columns: runs; quantiles 5, 25, 50, 75, 95 %) | This study |
| `node/reaction/flux_ess`, `node/reaction/flux_rhat` | float32 | 12,685×59 | 38.4 % | target |  | effective draws and R-hat of the flux in each run; unknown where nothing moves | This study |
| `node/reaction/lb_run`, `node/reaction/ub_run` | float64 | 12,685×59 | all | condition | mmol/gDW/h | bounds given to the sampler in each run (columns: runs); they tell healthy from PKU by themselves; unknown where the network of the run lacks the reaction | This study |
| `node/reaction/is_active` | bool | 12,685 | all | target |  | carries flux in some draw of some run | This study |
| `node/reaction/in_loop` | bool | 12,685 | all | target |  | can run in a loop in some run: its flux was set to the smallest equivalent one, except in the runs with a total_flux_cap | This study |
| `node/reaction/is_input` | bool | 12,685 | all | info |  | its flux was fixed beforehand in some run of the liver, to a narrow window around one value; for HepG2, which has others, see is_input_run | This study |
| `node/reaction/is_input_run` | bool | 12,685×59 | all | info |  | its flux was fixed beforehand in each run, to a narrow window around one value (columns: runs): there it is not a prediction | This study |
| `node/reaction/status_run` | int8 | 12,685×59 | all | target | code | why the reaction can or cannot carry flux in each run (labels in vocab); one of the labels is read from the draws | This study |

### D.2 `structures.safetensors` and `detail.safetensors`

| Name | Type | Shape | Known | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `ragged/gpr/tree_ptr` | int64 | 1,878 | all | input |  | tree of each distinct gene rule: kind (gene, and, or), gene, parent row | Human-GEM |
| `ragged/gpr/tree` | int32 | 7,732×3 | all | input |  | tree of each distinct gene rule: kind (gene, and, or), gene, parent row | Human-GEM |
| `ragged/reaction/pmid_ptr` | int64 | 12,686 | all | info |  | PubMed identifiers of the reaction | Human-GEM |
| `ragged/reaction/pmid` | int64 | 14,039 | all | info |  | PubMed identifiers of the reaction | Human-GEM |
| `ragged/compound/atom_ptr` | int64 | 4,097 | all | info |  | pointers per compound | RDKit on the structures of Human-GEM |
| `ragged/compound/atom_feat` | int16 | 214,213×7 | all | input |  | columns in vocab; z = 0 marks an unspecified group | RDKit on the structures of Human-GEM |
| `ragged/compound/atom_pos` | float32 | 214,213×3 | all | input | angstrom | computed conformer, not a measured structure | RDKit on the structures of Human-GEM |
| `ragged/compound/atom_partial_charge` | float32 | 214,213 | all | input | elementary charge | MMFF94s partial charge | RDKit on the structures of Human-GEM |
| `ragged/compound/bond_ptr` | int64 | 4,097 | all | info |  | pointers per compound | RDKit on the structures of Human-GEM |
| `ragged/compound/bond_ends` | int32 | 216,724×2 | all | input |  | atoms of the bond, numbered inside the compound; features in vocab | RDKit on the structures of Human-GEM |
| `ragged/compound/bond_feat` | int8 | 216,724×4 | all | input |  | atoms of the bond, numbered inside the compound; features in vocab | RDKit on the structures of Human-GEM |
| `ragged/protein/residue_ptr` | int64 | 2,853 | all | input | angstrom; pLDDT 0-100; code | residues of the predicted model: N, CA, C, O, CB, confidence, amino acid | AlphaFold DB |
| `ragged/protein/residue_xyz` | float32 | 1,554,283×5×3 | all | input | angstrom; pLDDT 0-100; code | residues of the predicted model: N, CA, C, O, CB, confidence, amino acid | AlphaFold DB |
| `ragged/protein/residue_plddt` | float32 | 1,554,283 | all | input | angstrom; pLDDT 0-100; code | residues of the predicted model: N, CA, C, O, CB, confidence, amino acid | AlphaFold DB |
| `ragged/protein/residue_aa` | uint8 | 1,554,283 | all | input | angstrom; pLDDT 0-100; code | residues of the predicted model: N, CA, C, O, CB, confidence, amino acid | AlphaFold DB |
| `ragged/experimental/residue_xyz` | float32 | 3,369×5×3 | all | input | angstrom; code | residues of measured structures of PAH: N, CA, C, O, CB, amino acid, number in the sequence | Protein Data Bank |
| `ragged/experimental/residue_b_factor` | float32 | 3,369 | all | input | angstrom; code | residues of measured structures of PAH: N, CA, C, O, CB, amino acid, number in the sequence | Protein Data Bank |
| `ragged/experimental/residue_aa` | uint8 | 3,369 | all | input | angstrom; code | residues of measured structures of PAH: N, CA, C, O, CB, amino acid, number in the sequence | Protein Data Bank |
| `ragged/experimental/residue_number` | int64 | 3,369 | all | input | angstrom; code | residues of measured structures of PAH: N, CA, C, O, CB, amino acid, number in the sequence | Protein Data Bank |
| `ragged/experimental/residue_ptr` | int64 | 9 | all | input | angstrom; code | residues of measured structures of PAH: N, CA, C, O, CB, amino acid, number in the sequence | Protein Data Bank |
| `ragged/compound/pka_ptr` | int64 | 4,097 | all | input |  | acid constants; forms as charge, H, Mg, ddG/RT, is_major | eQuilibrator |
| `ragged/compound/pka` | float32 | 4,779 | all | input |  | acid constants; forms as charge, H, Mg, ddG/RT, is_major | eQuilibrator |
| `ragged/compound/microspecies_ptr` | int64 | 4,097 | all | input |  | acid constants; forms as charge, H, Mg, ddG/RT, is_major | eQuilibrator |
| `ragged/compound/microspecies` | float32 | 7,150×5 | all | input |  | acid constants; forms as charge, H, Mg, ddG/RT, is_major | eQuilibrator |
| `ragged/compound/dGf_cov_factor` | float32 | 4,096×590 | all | input | kJ/mol | U: the covariance of the reaction energies is (S U)(S U)^T; 0 where dGf0 is unknown | eQuilibrator |

### D.3 `fluxes/run_<run_id>.safetensors`

| Name | Type | Shape | Known | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `fluxes/run_<run_id>.safetensors:flux` | float32 |  | all | target | mmol/gDW/h | draws x active_rows, loops removed (kept in the runs with a total_flux_cap); every other reaction is exactly 0 | This study |
| `fluxes/run_<run_id>.safetensors:flux_uniform` | float32 |  | all | target | mmol/gDW/h | uniform draws of uniform_rows, before loops were removed; empty in the runs with a total_flux_cap | This study |
| `fluxes/run_<run_id>.safetensors:active_rows`, `fluxes/run_<run_id>.safetensors:uniform_rows`, `fluxes/run_<run_id>.safetensors:num_reactions` | int64 |  | all | info |  | rows of the reaction nodes; number of reactions | This study |

## Appendix E. Dictionary of the tables

**`bound_change`**, 11,757 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `reaction` (text), `case` (text), `stage` (text), `lb_old` (float64), `ub_old` (float64), `lb_new` (float64), `ub_new` (float64), `reason` (text), `source` (text, 4 %) | target | mmol/gDW/h | every changed bound, with stage, reason and source: corrections, and the average person | This study |

**`compartment`**, 9 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `id` (text) | info |  | identifier; row i is node i | Human-GEM |
| `name` (text) | info |  | text of the release; identifiers of other databases, as in the release; only the identifiers of KEGG, HMDB, BiGG and Recon3D are included | Human-GEM |

**`compound`**, 4,096 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `id` (text) | info |  | identifier; row i is node i | Human-GEM |
| `name` (text), `formula` (text, > 99 %), `metBiGGID` (text, 74 %), `metKEGGID` (text, 46 %), `metHMDBID` (text, 42 %), `metChEBIID` (text, 54 %), `metPubChemID` (text, 60 %), `metLipidMapsID` (text, 22 %), `metMetaNetXID` (text, 87 %), `metInChI` (text, 71 %), `metSeedID` (text, 44 %), `metSmiles` (text, 81 %) | info |  | text of the release; identifiers of other databases, as in the release; only the identifiers of KEGG, HMDB, BiGG and Recon3D are included | Human-GEM |
| `structure_class` (text), `structure_action` (text, 12 %), `structure_source` (text, 82 %), `smiles` (text, 82 %), `inchikey` (text, 72 %) | info |  | structure in the protonation of the model, how it was obtained, and how it compares with the formula | RDKit on the structures of Human-GEM |
| `eq_id` (Int64, 38 %), `eq_match` (text), `thermo_basis` (text, 38 %) | info |  | compound of eQuilibrator and how it was found | eQuilibrator |
| `chebi_current` (text, 66 %), `chebi_from` (text, 66 %), `chebi_name` (text, 66 %), `chebi_stars` (Int64, 66 %), `definition` (text, 46 %), `definition_from` (text, 46 %), `roles` (text, 40 %), `roles_from` (text, 40 %), `chebi_parents` (text, 66 %) | info |  | ChEBI entry, definition and roles; it may describe another protonation | ChEBI |
| `metanetx_current` (text, 94 %), `metanetx_from` (text, 94 %) | info |  | MetaNetX identifier that exists, and where it comes from | MetaNetX |

**`constraint`**, 5 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `id` (text) | info |  | identifier; row i is node i | Human-GEM |
| `name` (text) | info |  | linear totals of measured fluxes | This study |

**`deprecated_metabolite`**, 2,456 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `mets` (text), `metsNoComp` (text), `metBiGGID` (text, 73 %), `metKEGGID` (text, 45 %), `metHMDBID` (text, 34 %), `metChEBIID` (text, 45 %), `metPubChemID` (text, 51 %), `metLipidMapsID` (text, 19 %), `metEHMNID` (text, 15 %), `metHepatoNET1ID` (text, 24 %), `metRecon3DID` (text, 97 %), `metMetaNetXID` (text, 68 %), `metSmiles` (text, 7 %), `metInChI` (text, 6 %), `metSeedID` (text, 4 %), `metHMR2ID` (text, 45 %), `metRetired` (text, 98 %) | info |  | earlier identifiers, curation history and metabolic tasks of the release | Human-GEM |

**`deprecated_reaction`**, 645 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `rxns` (text), `rxnKEGGID` (text, 19 %), `rxnBiGGID` (text, 64 %), `rxnEHMNID` (text, 18 %), `rxnHepatoNET1ID` (text, 20 %), `rxnREACTOMEID` (text, 2 %), `rxnRecon3DID` (text, 91 %), `rxnMetaNetXID` (text, 73 %), `rxnSeedID` (text, 8 %), `rxnHMR2ID` (text, 56 %), `rxnRatconID` (text, 55 %), `rxnTCDBID` (text, 4 %), `spontaneous` (text, > 99 %), `rxnRheaID` (text, 8 %), `rxnRheaMasterID` (text, 12 %), `rxnRetired` (text, 97 %) | info |  | earlier identifiers, curation history and metabolic tasks of the release | Human-GEM |

**`enzyme`**, 2,913 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `id` (text) | info |  | identifier; row i is node i | Human-GEM |
| `genes` (text) | info |  | text of the release; identifiers of other databases, as in the release; only the identifiers of KEGG, HMDB, BiGG and Recon3D are included | Human-GEM |

**`excluded_run`**, 24 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `run_id` (text), `reason` (text) | info |  | the runs: case, person, condition, seed, variant, split and checks; and the runs left out | This study |

**`experimental_structure`**, 8 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `entry` (text), `chain` (text), `protein` (text), `title` (text), `residues` (int64), `first` (int64), `last` (int64) | info |  | measured structures of PAH | Protein Data Bank |

**`gene`**, 2,859 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `id` (text) | info |  | identifier; row i is node i | Human-GEM |
| `name` (text), `geneENSTID` (text), `geneENSPID` (text, > 99 %), `geneUniProtID` (text), `geneSymbols` (text), `geneEntrezID` (text, > 99 %), `geneNames` (text), `geneAliases` (text, 84 %), `compartments` (text, 99 %), `compDataSource` (text, 99 %), `essential_geneSymbol` (text), `essential_DLD1_class` (text), `essential_DLD1_tasks` (text, 50 %), `essential_DLD1_growth` (text), `essential_GBM_class` (text), `essential_GBM_tasks` (text, 50 %), `essential_GBM_growth` (text), `essential_HCT116_class` (text), `essential_HCT116_tasks` (text, 49 %), `essential_HCT116_growth` (text), `essential_HELA_class` (text), `essential_HELA_tasks` (text, 50 %), `essential_HELA_growth` (text), `essential_RPE1_class` (text), `essential_RPE1_tasks` (text, 52 %), `essential_RPE1_growth` (text) | info |  | text of the release: symbols, identifiers, location and predicted essentiality in five cell lines | Human-GEM |
| `annotation_row` (Int64) | info | row | row in the annotation table of the release | Human-GEM |
| `summary_source` (text, > 99 %), `summary` (text, > 99 %), `summary_public` (Int64, > 99 %) | info |  | summary of the gene; summary_public = 0 marks the texts that are not in the public domain | NCBI Gene |

**`gene_disease`**, 2,903 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `gene` (text), `disease` (text), `name` (text), `relation` (text), `status` (text, 34 %), `inheritance` (text, 34 %), `definition` (text, 55 %), `pubmed` (text, 60 %), `url` (text, 34 %), `source` (text) | info |  | inherited diseases of the gene | Orphadata and ClinGen |

**`gene_go`**, 51,457 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `gene` (text), `protein` (text), `go` (text), `aspect` (text), `evidence` (text), `experimental` (bool) | info |  | Gene Ontology annotations and terms | Gene Ontology |

**`go_term`**, 9,102 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `go` (text), `name` (text), `definition` (text) | info |  | Gene Ontology annotations and terms | Gene Ontology |

**`history`**, 7,912 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `file` (text), `row` (int64), `entity` (text), `field` (text), `before` (text, 87 %), `after` (text, 91 %), `group` (text, 3 %), `note` (text, 3 %), `list` (text, 5 %), `before_symbols` (text, 3 %), `after_symbols` (text, < 1 %) | info |  | earlier identifiers, curation history and metabolic tasks of the release | Human-GEM |

**`identifier_status`**, 16,237 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `namespace` (text), `identifier` (text), `status` (text), `replacement` (text, 1 %) | info |  | whether each outside identifier still exists, and what replaced it | This study |

**`measured_flux`**, 1,191 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `case` (text), `reaction` (text), `mean` (float64), `sd` (float64, > 99 %), `value` (float64), `z` (float64, > 99 %), `status` (text) | target | mmol/gDW/h | fluxes fixed to a narrow window in each case: mean, deviation, value used, its distance in deviations, and whether the mean was measured or is a judgement of the study | This study |

**`metabolic_task`**, 4,316 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `file` (text), `line` (int64), `task` (text), `description` (text), `should_fail` (bool), `role` (text), `item` (text), `metabolite` (text, 98 %), `lb` (text, 53 %), `ub` (text, 47 %), `comment` (text, < 1 %), `reference` (text, 2 %), `explanation` (text, 2 %) | info |  | earlier identifiers, curation history and metabolic tasks of the release | Human-GEM |

**`metabolite`**, 8,349 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `id` (text) | info |  | identifier; row i is node i | Human-GEM |
| `name` (text), `compartment` (text), `formula` (text, > 99 %), `metFrom` (text, 97 %), `metBiGGID` (text, 82 %), `metKEGGID` (text, 50 %), `metHMDBID` (text, 49 %), `metChEBIID` (text, 60 %), `metPubChemID` (text, 66 %), `metLipidMapsID` (text, 27 %), `metEHMNID` (text, 17 %), `metHepatoNET1ID` (text, 25 %), `metRecon3DID` (text, 97 %), `metMetaNetXID` (text, 88 %), `metSmiles` (text, 84 %), `metInChI` (text, 76 %), `metSeedID` (text, 49 %), `metHMR2ID` (text, 65 %), `metRetired` (text, 98 %), `qc_structure_name` (text, < 1 %), `qc_structure_issue` (text, < 1 %), `qc_structure_model_formula` (text, < 1 %), `qc_structure_model_charge` (text, < 1 %), `qc_structure_smiles_formula` (text, < 1 %), `qc_structure_smiles_charge` (text, < 1 %), `qc_structure_metSmiles` (text, < 1 %) | info |  | text of the release; identifiers of other databases, as in the release; only the identifiers of KEGG, HMDB, BiGG and Recon3D are included | Human-GEM |
| `annotation_row` (Int64) | info | row | row in the annotation table of the release | Human-GEM |

**`part`**, 6 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `part` (text), `state` (text), `note` (text) | info |  | labels of codes and columns; parts of the graph; sources and licences | This study |

**`protein`**, 2,852 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `id` (text) | info |  | identifier; row i is node i | Human-GEM |
| `uniprot_id` (text, > 99 %), `protein_existence` (text, > 99 %), `secondary_accessions` (text, 96 %), `protein_name` (text, > 99 %), `alt_names` (text, 91 %), `gene_symbol` (text, > 99 %), `sequence` (text, > 99 %), `seq_crc64` (text, > 99 %), `seq_md5` (text, > 99 %), `ec` (text, 76 %), `function` (text, 98 %), `catalytic_activity` (text, 86 %), `rhea` (text, 75 %), `cofactor_chebi` (text, 29 %), `cofactor_name` (text, 29 %), `subunit` (text, 69 %), `subcellular_location` (text, 91 %), `pathway` (text, 34 %), `activity_regulation` (text, 32 %), `kinetics` (text, 37 %), `disease` (text, 42 %), `keywords` (text, > 99 %), `go` (text, > 99 %), `pfam` (text, > 99 %), `interpro` (text, > 99 %), `panther` (text, > 99 %), `prosite` (text, 65 %), `pdb` (text, 61 %), `emdb` (text, 24 %), `alphafold` (text, 99 %), `reactome` (text, 90 %), `mim` (text, 98 %), `hgnc` (text, > 99 %), `brenda` (text, 58 %), `sabio_rk` (text, 25 %), `biocyc` (text, 36 %), `chembl` (text, 60 %), `drugbank` (text, 47 %), `features` (text, > 99 %) | info |  | text of the UniProt entry | UniProtKB |

**`protein_comment`**, 32,213 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `protein` (text), `type` (text), `molecule` (text, 5 %), `text` (text), `pubmed` (text, 72 %) | info |  | text of the UniProt entry | UniProtKB |

**`reaction`**, 12,685 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `id` (text) | info |  | identifier; row i is node i | Human-GEM |
| `name` (text), `equation_ids` (text), `subsystem` (text, > 99 %), `gpr` (text, 59 %), `ec` (text, 43 %), `references` (text, 46 %), `notes` (text, 2 %), `rxnFrom` (text, > 99 %), `rxnKEGGID` (text, 20 %), `rxnBiGGID` (text, 75 %), `rxnEHMNID` (text, 15 %), `rxnHepatoNET1ID` (text, 18 %), `rxnREACTOMEID` (text, 2 %), `rxnRecon3DID` (text, 96 %), `rxnMetaNetXID` (text, 64 %), `rxnSeedID` (text, 22 %), `rxnHMR2ID` (text, 62 %), `rxnRatconID` (text, 62 %), `rxnTCDBID` (text, 8 %), `rxnRheaID` (text, 12 %), `rxnRheaMasterID` (text, 22 %), `rxnRetired` (text, 98 %), `equation` (text, > 99 %), `type` (text, > 99 %), `sbo` (text, > 99 %), `dG_compartments` (text, 28 %), `dG_type` (text, 28 %), `dG_hash` (text, 28 %), `loop_exception_reason` (text, < 1 %), `reversibility_exception_reason` (text, < 1 %), `macaw_reaction_equation` (text, 14 %), `macaw_dead_end_test` (text, 14 %), `macaw_duplicate_test_exact` (text, 14 %), `macaw_duplicate_test_directions` (text, 14 %), `macaw_duplicate_test_coefficients` (text, 14 %), `macaw_duplicate_test_redox` (text, 14 %), `qc_rev_name` (text, < 1 %), `qc_rev_lower_bound` (text, < 1 %), `qc_rev_upper_bound` (text, < 1 %), `qc_rev_dGm_kJ_per_mol` (text, < 1 %), `qc_rev_sd_kJ_per_mol` (text, < 1 %), `qc_rev_ln_gamma` (text, < 1 %), `qc_rev_verdict` (text, < 1 %), `qc_rev_note` (text, < 1 %), `qc_bal_name` (text, < 1 %), `qc_bal_mass_imbalance` (text, < 1 %), `qc_bal_charge_imbalance` (text, < 1 %), `qc_split_name` (text, < 1 %), `qc_split_compartments` (text, < 1 %), `qc_split_equation` (text, < 1 %) | info |  | text of the release; identifiers of other databases, as in the release; only the identifiers of KEGG, HMDB, BiGG and Recon3D are included | Human-GEM |
| `annotation_row` (Int64, > 99 %) | info | row | row in the annotation table of the release | Human-GEM |
| `dG_basis` (text, 55 %), `dG_skip_reason` (text, 45 %) | info |  | kind of estimate, or why there is none | eQuilibrator |
| `ec_current` (text, 43 %), `enzyme_name` (text, 43 %), `enzyme_comment` (text, 37 %) | info |  | EC numbers with replaced ones updated, and the texts of ENZYME | ENZYME |
| `rhea_current` (text, 22 %), `rhea_equation` (text, 22 %) | info |  | Rhea identifiers that exist, and their equations | Rhea |
| `reactome_current` (text, 2 %), `reactome_name` (text, 2 %), `reactome_summation` (text, 2 %) | info |  | Reactome event and its text | Reactome |
| `description` (text, 65 %), `description_source` (text, 65 %) | info |  | text of the reaction and where it comes from | This study |

**`run`**, 59 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `run_id` (text), `case` (text), `person` (text), `condition` (text), `seed` (int64), `variant` (text), `split` (text), `network` (text), `dimension` (int64), `draws` (int64), `file` (text), `options` (text), `total_flux_cap` (float64, 3 %), `checks` (text), `source_sha256` (text) | info |  | the runs: case, person, condition, seed, variant, split and checks; and the runs left out | This study |

**`source`**, 17 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `name` (text), `version` (text), `licence` (text), `url` (text), `credit` (text) | info |  | labels of codes and columns; parts of the graph; sources and licences | This study |

**`subsystem`**, 146 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `id` (text) | info |  | identifier; row i is node i | Human-GEM |

**`vocab`**, 251 rows

| Columns (type, share known when not all) | Role | Unit | Meaning | Source |
| --- | --- | --- | --- | --- |
| `attribute` (text), `code` (int64), `label` (text) | info |  | labels of codes and columns; parts of the graph; sources and licences | This study |

## Appendix F. Labels of codes and columns

Code 0 of every attribute that ends in `_code` is "unknown". The table `vocab` holds this list in full.

| Attribute | Entries | Code or column, and what it is |
| --- | --- | --- |
| `elements` | 25 | 0 H; 1 C; 2 N; 3 O; 4 P; 5 S; 6 F; 7 Cl; 8 Br; 9 I; 10 Se; 11 Fe; 12 Co; 13 Na; 14 K; 15 Li; 16 Mg; 17 Ca; 18 Zn; 19 Cu; 20 As; 21 Ba; 22 R; 23 X; 24 Y |
| `element_residual` | 25 | 0 H; 1 C; 2 N; 3 O; 4 P; 5 S; 6 F; 7 Cl; 8 Br; 9 I; 10 Se; 11 Fe; 12 Co; 13 Na; 14 K; 15 Li; 16 Mg; 17 Ca; 18 Zn; 19 Cu; 20 As; 21 Ba; 22 R; 23 X; 24 Y |
| `compartment_flags` | 9 | 0 c; 1 e; 2 g; 3 i; 4 l; 5 m; 6 n; 7 r; 8 x |
| `type_code` | 6 | 0 unknown; 1 chemical; 2 exchange; 3 pool_or_biomass; 4 transport; 5 transport_coupled |
| `sbo_code` | 5 | 0 unknown; 1 SBO:0000176; 2 SBO:0000627; 3 SBO:0000629; 4 SBO:0000655 |
| `tree` | 3 | 0 gene; 1 and; 2 or |
| `hpa_ntpm` | 51 | 0 adipose tissue; 1 adrenal gland; 2 amygdala; 3 appendix; 4 basal ganglia; 5 blood vessel; 6 bone marrow; 7 breast; 8 cerebellum; 9 cerebral cortex; 10 cervix; 11 choroid plexus; 12 colon; 13 duodenum; 14 endometrium; 15 epididymis; 16 esophagus; 17 fallopian tube; 18 gallbladder; 19 heart muscle; 20 hippocampal formation; 21 hypothalamus; 22 kidney; 23 liver; 24 lung; 25 lymph node; 26 midbrain; 27 ovary; 28 pancreas; 29 parathyroid gland; 30 pituitary gland; 31 placenta; 32 prostate; 33 rectum; 34 retina; 35 salivary gland; 36 seminal vesicle; 37 skeletal muscle; 38 skin; 39 small intestine; 40 smooth muscle; 41 spinal cord; 42 spleen; 43 stomach; 44 testis; 45 thymus; 46 thyroid gland; 47 tongue; 48 tonsil; 49 urinary bladder; 50 vagina |
| `atom_feat` | 7 | 0 z; 1 formal_charge; 2 is_aromatic; 3 hybridisation; 4 chirality; 5 num_h; 6 is_cap |
| `bond_feat` | 4 | 0 order; 1 stereo; 2 is_conjugated; 3 in_ring |
| `geometry` | 5 | 0 none; 1 single atom at the origin; 2 ETKDGv3 and MMFF94s; 3 ETKDGv3 and UFF; 4 embedding only (unreliable) |
| `residue_aa` | 23 | 0 ALA; 1 ARG; 2 ASN; 3 ASP; 4 CYS; 5 GLN; 6 GLU; 7 GLY; 8 HIS; 9 ILE; 10 LEU; 11 LYS; 12 MET; 13 PHE; 14 PRO; 15 SER; 16 THR; 17 TRP; 18 TYR; 19 VAL; 20 SEC; 21 PYL; 22 UNK |
| `residue_xyz` | 5 | 0 N; 1 CA; 2 C; 3 O; 4 CB |
| `microspecies` | 5 | 0 charge; 1 H; 2 Mg; 3 ddG/RT; 4 is_major |
| `conditions` | 3 | 0 pH; 1 ionic strength; 2 potential |
| `dGm_best_source_code` | 3 | 0 unknown; 1 own; 2 release |
| `runs` | 59 | 0 altpku_pku_s1; 1 avg_healthy_s1; 2 avg_healthy_s2; 3 avg_healthy_s3; 4 avg_mild_s1; 5 avg_mild_s2; 6 avg_mild_s3; 7 avg_pku_s1; 8 avg_pku_s2; 9 avg_pku_s3; 10 budget_healthy_s1; 11 budget_pku_s1; 12 hepg2_healthy_s1; 13 hepg2_pku_s1; 14 nogenes_healthy_s1; 15 nogenes_pku_s1; 16 p00_healthy_s1; 17 p00_pku_s1; 18 p01_healthy_s1; 19 p01_pku_s1; 20 p02_healthy_s1; 21 p02_pku_s1; 22 p03_healthy_s1; 23 p03_pku_s1; 24 p04_healthy_s1; 25 p04_pku_s1; 26 p05_healthy_s1; 27 p05_pku_s1; 28 p06_healthy_s1; 29 p06_pku_s1; 30 p07_healthy_s1; 31 p07_pku_s1; 32 p08_healthy_s1; 33 p08_pku_s1; 34 p09_healthy_s1; 35 p09_pku_s1; 36 p10_healthy_s1; 37 p10_pku_s1; 38 p11_healthy_s1; 39 p11_pku_s1; 40 p12_healthy_s1; 41 p12_pku_s1; 42 p13_healthy_s1; 43 p13_pku_s1; 44 p14_healthy_s1; 45 p14_pku_s1; 46 p15_healthy_s1; 47 p15_pku_s1; 48 p16_healthy_s1; 49 p16_pku_s1; 50 p17_healthy_s1; 51 p17_pku_s1; 52 p18_healthy_s1; 53 p18_pku_s1; 54 p19_healthy_s1; 55 p19_pku_s1; 56 tyrpku_pku_s1; 57 wide_healthy_s1; 58 wide_pku_s1 |
| `flux_quantiles` | 5 | 0 0.05; 1 0.25; 2 0.5; 3 0.75; 4 0.95 |
| `status_run` | 8 | 0 usable; 1 closed in the release; 2 closed by the corrections; 3 closed by the liver setting; 4 closed by gene expression; 5 blocked by mass balance; 6 open, but the balances and the directions hold it at zero; 7 not in the network of the run |

## Appendix G. Chemical patterns

Used by (A12), in this order. The first atom of each pattern is the one that loses or gains the proton. pKa are approximate and set only the order.

**Acids, strongest first**

| Order | Group | SMARTS, proton site first | pKa, approximate |
| --- | --- | --- | --- |
| 1 | SO3H | `[OX2H1]S(=O)=O` | -2 |
| 2 | inorganic HA | `[F,Cl,Br,I;H1;D0]` | -5 |
| 3 | SeO4H | `[OX2H1][Se](=O)=O` | 1.7 |
| 4 | P-OH | `[OX2H1][PX4;!$(P[O-])]` | 1.5 |
| 5 | As-OH | `[OX2H1][As;!$([As][O-])]` | 2.3 |
| 6 | COOH | `[OX2H1]C(=O)[$(C=O),$(C[N+]),$(C[OX2])]` | 2.8 |
| 7 | COOH | `[OX2H1]C(=O)` | 4.3 |
| 8 | reductone | `[OX2H1]C(=C)C(=O)` | 4.2 |
| 9 | enol | `[OX2H1]C=CC=O` | 5 |
| 10 | HOO | `[OX2H1][O;D1]` | 4.8 |
| 11 | thioacid | `[SX2H1]C=O` | 3.5 |
| 12 | SeH | `[Se;H1,H2]` | 4 |
| 13 | urate NH | `[nX3H1]c(=O)[nX3H1]` | 5.5 |
| 14 | P-OH | `[OX2H1][PX4]` | 6.5 |
| 15 | SeO3H | `[OX2H1][Se]=O` | 2.6 |
| 16 | As-OH | `[OX2H1][As]` | 7 |
| 17 | H2S | `[SX2H2]` | 7 |
| 18 | NH+ | `[N+;H1,H2,H3,H4]` | 9.5 |
| 19 | nH+ | `[n+;H1]` | 6 |
| 20 | SH | `[SX2H1]` | 8.5 |
| 21 | phenol | `[OX2H1]c` | 9.9 |
| 22 | OH | `[OX2;H1,H2]` | 14 |

**Bases, strongest first**

| Order | Group | SMARTS, proton site first | pKa, approximate |
| --- | --- | --- | --- |
| 1 | guanidine | `[NX2;H1,H0;!R;!$(N~[!#6;!#1])]=C([NX3])[NX3]` | 12.5 |
| 2 | amidine | `[NX2;H1,H0;!R]=C[NX3]` | 11.5 |
| 3 | amine | `[NX3;!$(N-C=[O,S,N]);!$(N-[a]);!$(N-[!#6;!#1]);!$(N-C=C)]` | 9.8 |
| 4 | O- | `[O-;!$([O-][C,S,P,N+,As]=O);!$([O-][P,As,S])]` | 9.9 |
| 5 | S- | `[S-,Se-]` | 8.5 |
| 6 | PO3-- | `[O-]P[O-]` | 6.5 |
| 7 | imidazole | `[nX2]1c[nX3H1]cc1` | 6.5 |
| 8 | PO- | `[O-][PX4]` | 1.5 |
| 9 | COO- | `[O-]C=O` | 4.3 |
| 10 | aniline | `[NX3;H2]-a` | 4.6 |
| 11 | imine | `[NX2]=[CX3]` | 7 |
| 12 | ring N | `[nX2]` | 5.2 |
| 13 | any O- | `[O-]` | 1 |

**Bonds that join an acid to its carrier**, for the gaps of section 13.3:

| Carrier | Reaction SMARTS |
| --- | --- |
| cholesterol | `[C:1](=[O:2])[O;-,H1:3].[OX2H1:4][CX4;R:5]>>[C:1](=[O:2])[O:4][C:5]` |
| CoA | `[C:1](=[O:2])[O;-,H1:3].[SX2H1:4]>>[C:1](=[O:2])[S:4]` |
| glycine | `[C:1](=[O:2])[O;-,H1:3].[NX4+,NX3;H2,H3:4][CH2:5][C:6](=[O:7])[O:8]>>[C:1](=[O:2])[NH;+0:4][C:5][C:6](=[O:7])[O:8]` |
| taurine | `[C:1](=[O:2])[O;-,H1:3].[NX4+,NX3;H2,H3:4][CH2:5][CH2:6][S:7]>>[C:1](=[O:2])[NH;+0:4][C:5][C:6][S:7]` |
| L-carnitine | `[C:1](=[O:2])[O;-,H1:3].[OX2H1:4][CX4:5]>>[C:1](=[O:2])[O:4][C:5]` |

**Structures written by hand:**

| Compound | SMILES | Why |
| --- | --- | --- |
| `MAM02441` | `[O-]/C=C/C=O` | enolate of malondialdehyde |
| `MAM02357` | `C[C@@H]1O[C@H](O)[C@H](O[C@H]2OC(C(=O)[O-])=C[C@H](O)[C@H]2O)[C@H](O)[C@H]1O` | Na+ counterion removed |

## Appendix H. The virtual people

The scores s of (E14), one per person and flux with a mean. The value of a person is μ + σ·s, with μ and σ of the table in [6.4](#64-the-23-measured-fluxes).

| Flux | p00 | p01 | p02 | p03 | p04 | p05 | p06 | p07 | p08 | p09 | p10 | p11 | p12 | p13 | p14 | p15 | p16 | p17 | p18 | p19 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `MAR09048` | -0.54 | 0.30 | 0.01 | -0.73 | 1.41 | -2.00 | -0.97 | -0.15 | -0.84 | -0.61 | -0.23 | -1.50 | -0.01 | 0.17 | -0.73 | -1.03 | -1.46 | 0.69 | 1.18 | -1.43 |
| `MAR09034` | 0.36 | -0.38 | -0.68 | -1.32 | -0.18 | -0.05 | -0.72 | -0.61 | -1.59 | -1.50 | 0.34 | 1.42 | -1.46 | 0.90 | 0.82 | -1.69 | -0.77 | 0.81 | 0.45 | -0.75 |
| `LIV_GNG` | 0.75 | 2.00 | 0.11 | -1.20 | -0.22 | 0.25 | 0.19 | 2.00 | -0.07 | 1.17 | 0.13 | -0.13 | -1.00 | -0.70 | -0.25 | 0.79 | 0.64 | 0.33 | 0.37 | 0.24 |
| `MAR09135` | -1.60 | -0.64 | -1.34 | 2.00 | -0.07 | -0.63 | -0.09 | -0.48 | -0.34 | 1.52 | -0.68 | -1.25 | -1.24 | -1.74 | -0.71 | 1.47 | 1.22 | 0.30 | -1.22 | 1.20 |
| `MAR09061` | -0.12 | 0.83 | 1.12 | -0.55 | -0.19 | 0.32 | 0.73 | -1.14 | -0.39 | 0.92 | -0.38 | -0.02 | 1.03 | -0.23 | -1.47 | -0.32 | -2.00 | -1.44 | -0.56 | 0.29 |
| `MAR09085` | 1.08 | 0.57 | 0.87 | 0.15 | 1.57 | -0.44 | -0.08 | -1.25 | -0.16 | -0.01 | 0.07 | -0.90 | 1.46 | 0.66 | -0.41 | 0.12 | 0.30 | 1.51 | 1.20 | 0.38 |
| `MAR09033` | 0.71 | 0.80 | 0.62 | -0.53 | -0.97 | -0.28 | 0.31 | 0.16 | 1.69 | -0.31 | -1.70 | -0.80 | 0.72 | -1.17 | -0.23 | -0.59 | -1.54 | -0.32 | 0.51 | 0.12 |
| `LIV_KB` | 0.47 | -0.07 | 0.20 | 0.16 | 0.45 | -1.27 | -0.62 | -0.81 | 0.64 | 0.09 | 0.92 | -0.86 | 0.31 | -0.82 | 0.66 | 0.34 | -0.58 | -0.55 | -0.17 | -1.62 |
| `MAR09134` | 0.10 | -0.69 | -0.96 | -0.30 | 1.66 | -0.45 | -0.21 | 1.59 | -1.13 | -1.30 | -1.05 | 1.25 | -0.09 | 1.98 | 0.35 | -0.16 | 1.56 | 1.02 | 0.08 | 2.00 |
| `MAR09438` | -1.23 | -2.00 | -0.57 | -0.36 | 0.27 | 0.02 | 0.58 | -0.53 | -0.74 | 1.80 | -0.83 | -0.16 | -1.00 | -1.68 | 0.87 | 0.67 | -0.10 | 1.49 | -0.62 | -0.85 |
| `LIV_AA` | -0.61 | 1.60 | 2.00 | -1.08 | -1.45 | -0.20 | -0.84 | -0.63 | -0.03 | 0.41 | 1.03 | -0.93 | -0.21 | -1.80 | -0.00 | 0.03 | 0.15 | -0.41 | 0.98 | -0.96 |
| `MAR09730` | 1.47 | 0.80 | -1.37 | 0.47 | -0.79 | -0.81 | -1.98 | -0.54 | -1.89 | -0.20 | -1.17 | 1.31 | -1.41 | -0.28 | -1.47 | -0.66 | -0.17 | 1.54 | 0.74 | 0.32 |
| `MAR04117` | -1.35 | -0.15 | -1.13 | 2.00 | 1.79 | -0.52 | -0.51 | -0.30 | -0.72 | 0.96 | 1.03 | -2.00 | 0.24 | 0.41 | -0.25 | -0.92 | -1.05 | -0.65 | 1.07 | -0.41 |
| `MAR04140` | 0.94 | 0.75 | 0.56 | 1.40 | -0.88 | 0.04 | -0.08 | 0.06 | 0.52 | -1.33 | 0.35 | -0.18 | 0.55 | -1.06 | -1.35 | 0.41 | -1.31 | -1.45 | -1.36 | -0.97 |
| `MAR04110` | 0.58 | 2.00 | -0.39 | -1.48 | -0.47 | -1.00 | -2.00 | 0.38 | -1.93 | -0.12 | 0.16 | 0.18 | 0.47 | -1.53 | 0.68 | 1.49 | -2.00 | 2.00 | 1.29 | -0.26 |
| `MAR04104` | -1.43 | -1.36 | 0.86 | -0.53 | -0.08 | -0.81 | -0.96 | -0.43 | -1.02 | -0.18 | 1.05 | -0.46 | 0.24 | -1.49 | 0.08 | 0.65 | 0.24 | -0.52 | 0.19 | 0.35 |
| `MAR09049` | -0.78 | 0.26 | -1.54 | 1.13 | -1.49 | -0.80 | -0.90 | 0.02 | 0.95 | 0.27 | 2.00 | -0.77 | 1.20 | -0.65 | -0.28 | -0.21 | -0.17 | 0.95 | 0.32 | -1.74 |
| `MAR04145` | -0.32 | 0.64 | -0.01 | -0.14 | -1.22 | 1.24 | -0.77 | -0.96 | -0.38 | 0.82 | -1.78 | -0.23 | -0.35 | -0.41 | -0.33 | 0.27 | -1.72 | -0.81 | 0.11 | -0.85 |
| `MAR04143` | 1.09 | 0.52 | -0.05 | 1.30 | -0.39 | -1.67 | 0.21 | 1.87 | -0.30 | -0.44 | 0.76 | -0.56 | -0.65 | -0.59 | -0.27 | -0.88 | -0.86 | -0.25 | 0.30 | -0.60 |
| `MAR08539` | -0.67 | 1.42 | -0.27 | -1.98 | 0.19 | -1.46 | 0.14 | -1.84 | -1.02 | -2.00 | 0.11 | -0.27 | -0.31 | -0.70 | 0.16 | 0.01 | 1.53 | -0.10 | 0.40 | 0.30 |
| `MAR09043` | -0.55 | 1.40 | -1.88 | 0.33 | -1.20 | -1.45 | 0.66 | -0.35 | -1.06 | 0.30 | -0.94 | 0.16 | 1.59 | -1.34 | -0.40 | 0.71 | -0.34 | 0.59 | 0.70 | -0.26 |
| `MAR09064` | -0.71 | 0.08 | -1.02 | -1.49 | -0.79 | 1.49 | -0.78 | -0.30 | 0.71 | 0.04 | 0.52 | -2.00 | -0.97 | 1.52 | -0.39 | 0.92 | -0.14 | -0.56 | -1.03 | -0.92 |
| `MAR06725` | 0.84 | 1.49 | -0.02 | -0.39 | -1.33 | -1.43 | -0.91 | 1.27 | 0.56 | 0.06 | 2.00 | 0.48 | -1.04 | -1.43 | 0.21 | -0.57 | -0.27 | -0.16 | 0.89 | 1.47 |

The three fluxes with other means in PKU use the same score with the PKU mean. The nearest state (E15) then moves some values; the values used are in the table `measured_flux`.
