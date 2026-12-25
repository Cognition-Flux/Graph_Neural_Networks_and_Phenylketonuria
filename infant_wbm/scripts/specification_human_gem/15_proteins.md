## 15. Proteins and their structures

### 15.1 From gene to protein

A gene of the model is an Ensembl identifier. The release links it to entries of UniProt, and each entry becomes a protein node: {{ f"{len(rows_of('protein')):,}" }} proteins, joined to their genes by the relation `encodes`. UniProt release 2026_04 serves 2,851 of them, 2,848 reviewed by its curators. The other accession has been withdrawn (`served` = 0).

A protein is a chain of residues s₁ s₂ … s_L, with L from tens to 5,537 (median 475). It is written with one letter per residue; the sequence is in the table `protein` with its checksums, function, catalytic activity, cofactor, pathway, domains, keywords and identifiers in other databases.

### 15.2 The predicted structure

The models of AlphaFold DB (version 6) give coordinates for each residue. A model is taken **only if its residues are the sequence of the entry**, one by one, because a model of another isoform would put a mutation in the wrong place. 2,807 proteins have one.

| Array, one row per residue | Type | Content |
|---|---|---|
| `residue_xyz` | float32 [5, 3] | positions in Å of N, Cα, C, O and Cβ. Glycine has no Cβ: unknown |
| `residue_plddt` | float32 | confidence of the prediction, 0 to 100 |
| `residue_aa` | uint8 | code 0 to 22 of the amino acid: {{ residues() }} |

All models together have {{ kb(int(tensor('ragged/protein/residue_ptr', 'structures')[-1])) }} residues. The mean confidence of a protein is {{ f"{np.nanmean(tensor('node/protein/plddt_mean')):.1f}" }} on average, and 20.5 % of the residues are below 70, where the position means little; many of these are loose tails. The models have no ligand, no metal, no partner chain and no movement.

A check of geometry: two neighbouring Cα atoms of a real chain are 3.8 Å apart. Over all models together, 98 % of the steps are within 0.3 Å of it. 149 models have less than 95 %, and the worst, `P30414`, has 72 %; 92 % of all the odd steps are at residues with a confidence below 70.

### 15.3 A vector that stands for the sequence

`emb_prott5` has 1,024 numbers per protein, float16. They are the mean over the residues of the last layer of ProtT5, a language model trained on protein sequences, as published by UniProt. Proteins of similar family and function get similar vectors. No single coordinate has a meaning. UniProt has no vector for 6 of the proteins: `A0A087WZU1`, `Q3LFD5`, `O96033`, `A0A087X009`, `A0A6Q8PGB0` and `P0DPB5`.

### 15.4 Measured structures of PAH

Two crystal structures of the human enzyme are kept apart, in `ragged/experimental/*`:

| Entry | What it is | Chains and residues |
|---|---|---|
| 6N1K, 3.06 Å | resting tetramer, without activator | {{ chains('6N1K') }} |
| 6HYC, 3.18 Å | with tetrahydrobiopterin bound; two half tetramers in the unit | {{ chains('6HYC') }} |

`residue_number` gives the place of each residue in the sequence, since measured structures lack the parts that are disordered. `residue_b_factor` tells how much an atom moves or how uncertain it is; it is the opposite of a confidence.

### 15.5 Enzymes

An enzyme node is one alternative of a gene rule: the least set of genes that catalyses the reaction, by (E:dnf). Genes join it by `part_of`, and it joins reactions by `catalyses`. The graph has {{ f"{len(rows_of('enzyme')):,}" }} enzymes. The relation says which genes must be there together; it does not say how many copies of each. PAH, for example, is one node with one gene, although four copies of the chain form the enzyme.

### 15.6 Expression

`hpa_ntpm` is the amount of messenger RNA of each gene in 51 tissues, in normalised transcripts per million, from the consensus table of the Human Protein Atlas. `liver_ntpm` is its liver column. PAH has 1,317 in the liver, the highest of all tissues; the kidney follows with 464. Only the liver column enters the limits, and only through the threshold of 1 nTPM of [5.4](#54-expression-and-which-reactions-the-liver-lacks). No value scales a flux.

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

In phenylketonuria changes in this gene make the enzyme unstable or slow. The runs express that only as a narrow window at a lower flux of `MAR08539`, together with the other limits of [6.8](#68-what-differs-between-healthy-and-pku). They do not model a particular mutation.
