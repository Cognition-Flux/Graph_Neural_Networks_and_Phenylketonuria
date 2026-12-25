## 16. Texts, ontologies and diseases

These columns are for reading and searching. None of them is a number that enters a run.

### 16.1 The rule for outside identifiers

The release gives identifiers of other databases for many compounds. Those are kept as they are, or replaced by their successors if the database has retired them. An identifier that the release does not give is added only if that entry has the same atoms, hydrogen aside; among several, those with the same charge come first. The charge and the formula of a compound always come from Human-GEM, since ChEBI often describes another state of protonation. `chebi_from` and `metanetx_from` tell the route: "release" ({{ kb(int((rows_of('compound')['chebi_from'] == 'release').sum())) }} compounds for ChEBI, {{ kb(int((rows_of('compound')['metanetx_from'] == 'release').sum())) }} for MetaNetX) or "via" another database ({{ kb(int(rows_of('compound')['chebi_from'].fillna('').str.startswith('via').sum())) }} and {{ kb(int(rows_of('compound')['metanetx_from'].fillna('').str.startswith('via').sum())) }}).

{{ kb(rows_of('compound')['chebi_current'].notna().sum()) }} compounds have an entry of ChEBI and {{ kb(rows_of('compound')['metanetx_current'].notna().sum()) }} one of MetaNetX. {{ kb(rows_of('compound')['definition'].notna().sum()) }} have a definition in words and {{ kb(rows_of('compound')['roles'].notna().sum()) }} a list of roles, such as "human metabolite". If the entry lacks one, it is taken from its conjugate acid or base, and `definition_from` says so.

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
| – | none | {{ kb(int(rows_of('reaction')['description'].isna().sum())) }} |

The text of row 6 describes a gene, not the reaction. Summaries of OMIM are under copyright: the column `summary_public` marks them, and row 6 leaves them out.

### 16.3 What a gene does

- **Gene Ontology.** `gene_go` has {{ kb(len(rows_of('gene_go'))) }} rows, one per gene and term, for {{ kb(rows_of('gene_go')['gene'].nunique()) }} genes and {{ kb(len(rows_of('go_term'))) }} terms. `aspect` is P (process), F (molecular function) or C (place in the cell). `evidence` is the code of the annotation and `experimental` tells if it rests on an experiment ({{ f"{100 * rows_of('gene_go')['experimental'].mean():.0f}" }} %). When a gene has the same term with several kinds of evidence, the experimental one is kept. Statements that a gene does **not** do something are left out.
- **Comments of UniProt.** `protein_comment` has {{ kb(len(rows_of('protein_comment'))) }} rows by type: function, catalytic activity, regulation, tissue, disease and others, with the articles that support them.

### 16.4 Diseases

`gene_disease` has {{ kb(len(rows_of('gene_disease'))) }} links between {{ kb(rows_of('gene_disease')['gene'].nunique()) }} genes and rare diseases, from Orphadata (1,915) and ClinGen (988). ClinGen adds how strong the evidence is and the inheritance. For PAH:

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
| `metabolic_task` | {{ kb(len(rows_of('metabolic_task'))) }} | the tests of Human-GEM: what a cell must, or must not, be able to make |
| `measured_flux` | {{ kb(len(rows_of('measured_flux'))) }} | the measured value of each case and flux, with its deviation and score z |
| `history` | {{ kb(len(rows_of('history'))) }} | past changes of the release: field, before, after |
| `deprecated_metabolite`, `deprecated_reaction` | 2,456 and 645 | retired identifiers |
| `source` | {{ kb(len(rows_of('source'))) }} | the sources of the data with licence and link |

[Appendix E](#appendix-e-dictionary-of-the-tables) lists every column.
