## 2. Notation, units, data types and placeholders

### 2.1 Symbols

Counting starts at 0, as in the files. Vectors are columns. Inequalities between vectors hold entry by entry. The table gives the letters that keep their meaning in the whole text. Any other letter is defined where it appears and holds only in that section.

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
| x | flux of a group, measured by one of its members | G |
| T | table of a basis: how the G − d dependent groups follow from the d free ones | (G − d) × d |
| B | number of bases that a run mixes | 12 |
| C | chains of a run | 64 |
| Q, q | draws of a run; index of a draw | Q = 10,240; q = 0 … Q − 1 |
| ζ | room of a polytope: how far its best point stays from the limits, as a share of their width | 0 to 1 |
| J | reactions that can run in a loop with every exchange closed | 1,815 in the liver |
| σ | standard deviation | – |
| ς | sign of a flux that has a limit at zero: +1 or −1 | – |
| R̂, ESS | convergence factor; effective sample size | see (E:rhat), (E:ess) |
| k | virtual person | p00 … p19 |
| ⌊·⌋ | rounding down | – |
| Φ⁻¹ | quantile function of the standard normal law | – |

Without the gene rules the liver is larger: d = 2,966, \|K\| = 6,431, \|Z\| = 2,751, G = 4,395 and \|J\| = 1,975. HepG2 has n = 12,677, m = 8,349, d = 3,798, G = 5,824 and \|J\| = 1,982.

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
| Body | 70 kg | assumption (H:body) |
| Liver | 1,500 g wet; dry share 0.27; so 405 g dry | assumption (H:body) |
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

The draws are rounded to float32 when they are saved. That is why the largest entry of S v computed from the files is about 4·10⁻⁷, and 1.9·10⁻⁶ in the two runs with a cap, whose loops are large. In the calculation it was about 10⁻⁹.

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
| NaN, without a mask | `atom_pos`, `atom_partial_charge`, `residue_xyz` of the models and `residue_xyz` of the measured structures, all in `structures.safetensors` | unknown: the atom has no coordinates or no partial charge |
| code 0 | attributes that end in `_code` | unknown. The other codes are in [appendix F](#appendix-f-labels-of-codes-and-columns) |
| −1 | `ragged/gpr/tree` | "no gene" in a row that is an operator, "no parent" in the root |
| R, X, Y | formulas; columns 22 to 24 of `elements` | a group of atoms that the release does not specify, such as a fatty acid chain |
| z = 0, `is_cap` = 1 | `ragged/compound/atom_feat` | the atom that stands for such a group in a structure |
| empty text or null | tables | the source has nothing |
| exact 0 | `flux` columns left out of `active_rows` | the reaction carries no flux in that run. This is a result, not a placeholder |
| ±1,000 | limits | no limit |
| `{run_id}`, `<case>` | file names in this text | to be replaced by a name of [appendix C](#appendix-c-the-83-runs) |
