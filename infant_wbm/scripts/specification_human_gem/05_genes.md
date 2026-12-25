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
\qquad\text{(E:dnf)}
```

Order is kept and repeats are dropped. With a set P of genes that are present, the rule holds when some alternative is complete:

```math
\mathrm{holds}(e,P)\iff \exists\,A\in D(e):\ A\subseteq P
\qquad\text{(E:holds)}
```

**Algorithm (A:gpr). Read a rule.**

```text
input   text of a rule, split into the words "(", ")", "and", "or" and genes
read_or(parent):                                   read_and(parent):
    parts <- [read_and]; while the next word is        parts <- [read_atom]; while the next word is
    "or": skip it, add read_and                        "and": skip it, add read_atom
    one part: return it; else an "or" node             one part: return it; else an "and" node
read_atom(parent):
    "(" -> read_or, then expect ")";   gene -> a leaf
output  rows (kind, gene, parent) in reading order; D(rule) by (E:dnf)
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
\qquad\text{(E:expressed)}
```

- Reactions without a rule stay open.
- 504 genes of the model are below 1 nTPM, and 2 are not in the atlas and count as present.
- `MAR06916` (ATP synthase) and `MAR06914` (cytochrome c oxidase) are exempt, because their rules ask for forms of a subunit that the liver replaces by others.
- In the healthy average liver the rule closes 421 reactions that were still open. The threshold of 1 nTPM is a common convention, assumption (H:expression).

Messenger RNA says whether an enzyme may be there. It is not used to scale any flux, and no other tissue enters the limits.

### 5.5 The example

The rule of PAH is a single gene, `ENSG00000171759`, symbol PAH. Its tree is one row, (0, 2196, −1): a gene, number 2,196 among the genes, without parent. Its only enzyme is `ENZ02382`, and its protein is `P00439`. In the liver it has 1,316.7 nTPM, far above the threshold. In PKU the gene is still transcribed. The disease lies in variants of the protein, so PKU enters through the limits of the flux (section 6) and not through expression.
