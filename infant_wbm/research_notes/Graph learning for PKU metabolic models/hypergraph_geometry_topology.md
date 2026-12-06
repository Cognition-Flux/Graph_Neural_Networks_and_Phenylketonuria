# Geometry and topology of metabolic / chemical reaction networks viewed as (directed) hypergraphs, and higher-order, multi-scale and temporal deep learning on such structures (state on 6 December 2026)

Reading conventions for the report writer:

- Each bullet under "Cited Findings" was checked at the linked source during this research session (ending 6 December 2026), on the abstract page or the HTML full text. Where I could not open the source, or saw the fact only in a search snippet, the bullet says "(not verified)".
- Sub-bullets share the source links given on their parent bullet. A table takes its source from the sentence that introduces it.
- "(preprint)" means the source page showed no peer-reviewed venue. "(venue not verified)" means I did not see the venue on a page I opened.
- Numbers are copied from the sources. Anything I calculated is marked "(my arithmetic)".
- "Inferences" are my reasoning from the cited findings. They are not statements made by the sources.
- Sections 1-7 follow the seven key questions. Section 8 is the closing synthesis the assignment asked for: (a) the findings that matter most for choosing one application to test and (b) the open questions.
- Reference scale used to judge relevance: a whole-body metabolic model of about 60,000 metabolites and 86,000 reactions (about 500,000 metabolite-reaction incidences), 28-30 organs joined through biofluid compartments, one model per day for days 1-180, a steady-state flux v with S v = 0, a healthy versus single-enzyme knock-out comparison, and a test budget of 1-2 hours on one 12 GB GPU, 123 GB RAM and 20 CPU threads.

## 1. Hypergraph models of chemical reaction networks and their Laplacians: what did spectra reveal for metabolic networks?

### Takeaway
The chemical-hypergraph Laplacian programme (Jost and Mulas, 2019, and successors) is mathematical: it gives definitions, eigenvalue bounds and spectral classes, and I found no paper that computes these spectra on a real metabolic network. Empirical results on metabolic hypergraphs use other descriptors (reciprocity, percolation robustness, communicability, search information) on single-organism models of about 10^2 to 10^3 metabolites.

### Cited Findings

Theory of the chemical (oriented) hypergraph Laplacian:

- Jost and Mulas, "Hypergraph Laplace Operators for Chemical Reaction Networks", Advances in Mathematics 351 (2019) 870-896 (arXiv posted 4 April 2018). A chemical hypergraph is a pair (V, H) in which each hyperedge is a pair (V_h, W_h) of input and output vertex sets that need not be disjoint. The paper defines a vertex Laplacian `L^V = δ*δ` and a hyperedge Laplacian `L^H = δδ*`. — [arXiv:1804.01474](https://arxiv.org/abs/1804.01474); [DOI 10.1016/j.aim.2019.05.025](https://doi.org/10.1016/j.aim.2019.05.025)
  - The operators are chosen symmetric with real eigenvalues. The two sides of a hyperedge are therefore not told apart as "input" and "output"; only the split of the hyperedge's vertices into two classes is kept.
  - For graphs, the multiplicity of eigenvalue 0 of the vertex operator counts connected components and that of the edge operator counts cycles. The largest eigenvalue is maximal exactly for bipartite hypergraphs (a notion the paper generalises).
  - The paper is theoretical. It analyses no empirical network.
- Jost and Mulas, "Normalized Laplace Operators for Hypergraphs with Real Coefficients", Journal of Complex Networks 9(1) (2021). Each vertex-hyperedge incidence carries a real coefficient, and the paper studies how symmetries of the hypergraph act on the spectrum. — [arXiv:2010.10100](https://arxiv.org/abs/2010.10100); [DOI 10.1093/comnet/cnab009](https://doi.org/10.1093/comnet/cnab009)
- Mulas and Zhang, "Spectral Theory of Laplace Operators on Oriented Hypergraphs", Discrete Mathematics 344(6) (2021) 112372. Contents: Courant nodal domain theorems, a generalised Cheeger constant with Cheeger bounds for some classes of hypergraphs, a lower bound on the largest eigenvalue from a geometric quantity, and a Hoffman-like bound from a generalised colouring number. — [arXiv:2004.14671](https://arxiv.org/abs/2004.14671); [DOI 10.1016/j.disc.2021.112372](https://doi.org/10.1016/j.disc.2021.112372)
- Mulas, "Sharp bounds for the largest eigenvalue", Mathematical Notes 109(1):102-109 (2021). A vertex in a hyperedge may be an input, an output, or both (a catalyst). — [arXiv:2004.02154](https://arxiv.org/abs/2004.02154); [DOI 10.1134/S0001434621010120](https://doi.org/10.1134/S0001434621010120)
- Mulas, "Spectral classes of hypergraphs", Australasian Journal of Combinatorics 79(3):495-514 (2021), and Andreotti and Mulas, "Signless Normalized Laplacian for Hypergraphs", Electronic Journal of Graph Theory and Applications 10(2) (2022). Both are theoretical. — [arXiv:2007.04273](https://arxiv.org/abs/2007.04273); [arXiv:2005.14484](https://arxiv.org/abs/2005.14484)
- Mulas, Kuehn, Böhle and Jost, "Random walks and Laplacians on hypergraphs: When do they match?" (22 June 2021; preprint, no journal reference on the arXiv page). Random-walk Laplacians and the chemically motivated normalised Laplacians coincide on graphs but are conceptually different objects on hypergraphs. — [arXiv:2106.11663](https://arxiv.org/abs/2106.11663)
- Chitra and Raphael, "Random Walks on Hypergraphs with Edge-Dependent Vertex Weights", ICML 2019 (PMLR 97). A spectral theory for hypergraphs in which vertex v has a weight γ_e(v) for each incident hyperedge e. The authors state that methods with edge-independent vertex weights "do not utilize higher-order relationships in the data". — [PMLR 97](https://proceedings.mlr.press/v97/chitra19a.html)

Empirical descriptors computed on metabolic hypergraphs (none is a Laplacian spectrum):

- Pearcy, Crofts and Chuzhanova, "Hypergraph models of metabolism" (2014; DOI 10.5281/zenodo.1094246). Directed hypergraphs and a "hyper-network reciprocity" measure, applied to 115 bacterial metabolic hyper-networks built from KEGG (12 October 2013) in 6 habitat classes. Reciprocity rises with environmental variability (Kruskal-Wallis p < 10^-4). — [repository PDF](https://irep.ntu.ac.uk/id/eprint/8866/1/217264_PubSub679_Crofts.pdf)
- Pearcy, Chuzhanova and Crofts, "Complexity and robustness in hypernetwork models of metabolism", Journal of Theoretical Biology (online 26 June 2016). Percolation on hypernetworks of 115 species: 224-1308 nodes (median 748) and 143-1199 hyperedges (median 695); the E. coli hypernetwork has 1097 vertices and 1117 hyperedges. Currency metabolites are retained. Organisms from more variable environments are more robust and more complex. — [DOI 10.1016/j.jtbi.2016.06.032](https://doi.org/10.1016/j.jtbi.2016.06.032)
- Traversa, Ferraz de Arruda, Vazquez and Moreno, "Robustness and Complexity of Directed and Weighted Metabolic Hypergraphs", Entropy 25(11):1537 (11 November 2023). The model is a directed hypergraph with edge-dependent vertex weights that "captures ... the directionalities of reactions and stoichiometric weights", with incidence `I = I_H − I_T`. Measures are hypergraph communicability and search information, on the E. coli core model plus 30 further models. Quoted result: "antibiotic resistance is associated with high structural robustness, while the complexity can distinguish between eukaryotic and prokaryotic organisms". — [Entropy 25(11):1537](https://www.mdpi.com/1099-4300/25/11/1537)

Later directed-hypergraph Laplacians, introduced for neural networks (results in section 6):

- GeDi-HNN (Fiorini, Coniglio, Ciavotta, Del Bue, "Let There Be Direction in Hypergraph Neural Networks", TMLR 2024) builds its convolution on a "Generalized Directed Laplacian", a complex-valued Hermitian matrix for hypergraphs with both directed and undirected hyperedges. — [ML Anthology, TMLR 2024](https://mlanthology.org/tmlr/2024/fiorini2024tmlr-let)
- DSHN (Mule, Fiorini, Purificato, Siciliano, Coniglio, Silvestri, "Directional Sheaf Hypergraph Networks: Unifying Learning on Directed and Undirected Hypergraphs"; preprint, v2 revised 1 March 2026) defines a "Directed Sheaf Hypergraph Laplacian", a complex-valued Hermitian operator. Per the paper it generalises the sheaf Laplacian of Hansen and Gebhart, the magnetic Laplacian, the undirected hypergraph Laplacian of Zhou et al. and the Generalized Directed Laplacian. — [arXiv:2510.04727](https://arxiv.org/abs/2510.04727)

### Inferences
- Stoichiometry fits these formalisms directly. The signed incidence with real coefficients (Jost and Mulas 2021) and the edge-dependent vertex weights (Chitra and Raphael; Traversa et al.) are, in a metabolic model, the stoichiometric matrix S. Vertex-type operators are then normalised forms of S Sᵀ and hyperedge-type operators of Sᵀ S. I did not check the exact normalisations against the papers.
- The Jost-Mulas operators are unchanged when the two sides of a hyperedge are swapped. Their spectra cannot encode reaction direction or reversibility. Direction enters only through the complex Hermitian Laplacians (GeDi-HNN, DSHN) or through flux weighting (section 3).
- A single-enzyme knock-out removes a few reactions (the enzyme's reactions in each organ that carries it) out of about 86,000 columns of S. This is a very low-rank change, so whole-spectrum summaries of the healthy and knock-out structures should be almost identical. A spectral contrast between the two conditions would need flux-weighted operators, for which I found no precedent.
- No source says what these spectra reveal biologically. Using them on a whole-body model would be exploratory, with no published reference result to compare against.

### Gaps
- I found no paper that computes the Jost-Mulas chemical-hypergraph Laplacian spectrum, or its real-coefficient or signless variants, on a real metabolic network. Searches returned theory only. Treat this as "no reliable source found", not as proof of absence.
- I found no maintained software package for these Laplacians. I did not search code hosts exhaustively.
- Journal details for the Jost-Mulas and Mulas papers come from arXiv journal-reference fields and DOI metadata. I did not open every publisher page.

## 2. Discrete curvature on directed hypergraphs: definitions, applications to metabolic and other biological networks, robustness and disease, and cost at about 100,000 nodes

### Takeaway
Two families exist for directed hypergraphs: Forman-type curvature (counts of degrees; near-instant) and Ollivier-type curvature (optimal transport; expensive). Both were applied to E. coli metabolic hypergraphs of at most about 1,300 hyperedges, where they flag currency-metabolite reactions as bottleneck or redundant and measure the presence of alternative routes. The evidence for curvature as a robustness marker that changes in disease comes from undirected gene and protein networks, and I found no curvature analysis of a flux-weighted directed hypergraph or of a wild-type versus enzyme-knock-out pair. Exact Ollivier-type curvature timed out beyond a few tens of thousands of nodes; Forman-type and "lower Ricci" variants take under a second at that size.

### Cited Findings

Forman-type curvature for directed hypergraphs:

- Leal, Restrepo, Stadler and Jost, "Forman-Ricci Curvature for Hypergraphs" (arXiv 19 November 2018). The journal version is in Advances in Complex Systems; the publisher page gives the publication date 30 September 2021 and DOI 10.1142/S021952592150003X (volume and article number not seen). The curvature is defined for directed and undirected hypergraphs so that the graph case is recovered. — [arXiv:1811.07825](https://arxiv.org/abs/1811.07825); [HTML full text](https://ar5iv.labs.arxiv.org/html/1811.07825); [publisher page](https://www.worldscientific.com/doi/abs/10.1142/S021952592150003X)
  - Formulas (arXiv version), for a hyperarc e with tail set e_i and head set e_j: `F(→e) = |e_i| − Σ_{i∈e_i} in(i)`; `F(e→) = |e_j| − Σ_{j∈e_j} out(j)`; flow-through `F(→e→) = |e_i| + |e_j| − Σ in(i) − Σ out(j)`; flow-loss `F(←e←) = |e_i| + |e_j| − Σ_{i∈e_i} out(i) − Σ_{j∈e_j} in(j)`.
  - Data: E. coli K-12 model iJR904 with 625 metabolites and 1,176 hyperarcs (686 non-reversible reactions, plus 245 reversible reactions split in two).
  - `F(→e)`: minimum −735 (four reactions with four educts); most frequent value 0 (73 reactions, about 6%).
  - `F(e→)`: minimum −729 for adp + h + pi → atp + h + h2o; 96% of reactions are negative.
  - `F(→e→)`: minimum −1,463 for the same reaction; several others lie below −1,000. `F(←e←)`: minimum −1,463 for ATP hydrolysis.
  - Authors' reading: ADP phosphorylation is "the metabolic bottle neck reaction"; ATP hydrolysis is redundant because its dephosphorylation "can be achieved by many other reactions (12% of the reactions)".
  - The paper does not discuss computational cost.

Ollivier-type curvature for directed hypergraphs:

- Eidi and Jost, "Ollivier Ricci curvature of directed hypergraphs", Scientific Reports 10:12466 (27 July 2020). For a hyperedge e: A → B, `κ(e) = 1 − W(μ_A^in, μ_B^out)`, the Wasserstein-1 distance between a measure on the in-neighbourhood of the tail ("masses") and one on the out-neighbourhood of the head ("holes"). The decomposition is `κ = μ0 − μ2 − 2μ3`, by the share of mass moved at distance 0, 2 and 3. The paper has no empirical network and no cost discussion. — [PMC7385181](https://pmc.ncbi.nlm.nih.gov/articles/PMC7385181/); [DOI 10.1038/s41598-020-68619-6](https://doi.org/10.1038/s41598-020-68619-6)
- Leal, Eidi and Jost, "Ricci curvature of random and empirical directed hypernetworks", Applied Network Science 5:65 (15 September 2020). — [Applied Network Science 5:65](https://appliednetsci.springeropen.com/articles/10.1007/s41109-020-00309-8)
  - Definitions used: Forman `F(e) = |e_i| + |e_j| − Σ in-deg(tail) − Σ out-deg(head)`; Ollivier `O(e) = m0 − m2 − 2m3`, in [−2, 1]; the distance between a mass and a hole is at most 3.
  - The abstract states that the two curvatures "complement each other in the identification of specific connectivity motifs".
  - Baseline: a random directed-hypergraph model with 500 vertices and 250, 500, 1000 or 2000 hyperedges.
  - E. coli iJR904 (625 metabolites, 1,176 hyperarcs): 90% of reactions have at most three reactants and three products. "frequent values of curvature were found to distinguish bottle neck and redundant reactions".
  - Masses and holes number in the hundreds; for some reactions they cover almost the whole substrate set. The vast majority of reactions have O > −0.5; fewer than 10% of incoming and outgoing neighbours are at distance 3; only four reactions have curvature −2.
  - Shuffling the hypergraph while keeping the degree sequence and the tail and head sizes changes both curvature distributions. Curvature therefore detects wiring changes that degree statistics miss.
  - Authors' reading: Forman curvature "detects the difference of the flow in the direction of the hyperedge under consideration and its size"; Ollivier curvature "informs on the existence of shorter alternative paths from incoming to outgoing neighbors".
  - Data availability is given as "to be announced". There is no cost statement.
- Eidi, Farzam, Leal, Samal and Jost, "Edge-based analysis of networks: curvatures of graphs and hypergraphs", Theory in Biosciences 139, 337-348 (2020). The abstract says the curvatures are applied to protein-protein interaction, transcriptional regulatory and metabolic networks. I read the abstract only. — [arXiv:2010.16366](https://arxiv.org/abs/2010.16366)

Undirected hypergraph curvature and newer variants:

- Coupette, Dalleiger and Rieck, "Ollivier-Ricci Curvature for Hypergraphs: A Unified Framework" (ORCHID), ICLR 2023. `κ(i,j) = 1 − Agg(μ_i, μ_j)/d(i,j)` for undirected hypergraphs, with three random-walk measures (equal-nodes, equal-edges, weighted-edges) and three aggregations (Agg_A average of pairwise distances, Agg_B Wasserstein barycentre, Agg_M maximum). — [arXiv:2210.12048](https://arxiv.org/abs/2210.12048); [HTML full text](https://ar5iv.labs.arxiv.org/html/2210.12048)
  - No formal complexity bound is given. Agg_A and Agg_M scale better than Agg_B.
  - Largest datasets: dblp (3,108,658 nodes; 6,011,388 hyperedges) and aps-a (505,827; 688,707); also ndc-ai (7,090; 131,450), ndc-pc (1,263; 70,101) and collections totalling 4,321 hypergraphs.
  - Hardware: AMD EPYC 7702 CPUs "with up to 256 cores". The text I read reports no runtimes.
  - No metabolic data. The curvature is used to cluster and compare hypergraphs, not to find bottlenecks.
- ORCHID code repository: MIT licence, 19 stars, last push 14 June 2023. — [GitHub](https://github.com/aidos-lab/orchid)
- Yang, Chen and Li, "Lower Ricci Curvature for Hypergraphs" (4 June 2025; preprint). HLRC is a closed-form curvature of a hyperedge: `HLRC(e) = Σ_{v∈e} 1/n_v + (n_e + d_e/2 − 1)/max_{v∈e} n_v + (n_e + d_e/2 − 1)/min_{v∈e} n_v − 1`, with n_v the neighbour count of node v, n_e the neighbour count of hyperedge e and d_e the size of e. It is bounded between −1 and 1; positive values mark tightly knit groups and negative values mark bridges. No biological data. Timings are in the cost table below. — [arXiv:2506.03943](https://arxiv.org/html/2506.03943v1)
- Tian and Zhao, "Lin-Lu-Yau Ricci curvature on hypergraphs" (July 2025; preprint). Covers directed hypergraphs; states that the curvature of a directed hyperedge cannot always be bounded from above by the supremum of the edge curvatures of the corresponding directed graph. — [arXiv:2507.04109](https://arxiv.org/abs/2507.04109)
- Sengupta, Azarhooshang, Albert and DasGupta, "Finding Influential Cores via Normalized Ricci Flows in Directed and Undirected Hypergraphs with Applications", Physical Review E 111, 044316 (2025). — [arXiv:2502.16382](https://arxiv.org/html/2502.16382v1); [DOI 10.1103/PhysRevE.111.044316](https://doi.org/10.1103/PhysRevE.111.044316)
  - Curvature of a directed hyperedge: `Ric(e) = 1 − Emd_H(P_left, P_right)/w`. Flow: `w(t+1) = w(t) − w(t)·Ric(t)`, with renormalisation and "surgery" (removing the top 8% of weights every 2 iterations; 40 iterations; convergence threshold 0.005).
  - Data: seven metabolic hypergraphs from BiGG (nodes; hyperedges; core size): E. coli (762; 1335; 326), H. sapiens (343; 672; 144), H. pylori (486; 740; 230), M. barkeri (629; 905; 254), M. tuberculosis (826; 1297; 377), S. elongatus (769; 849; 305), Synechocystis (796; 863; 305).
  - All core p-values are far below 10^-5. For S. elongatus, removing the core cut the path for about 73% of connected ordered node pairs, and the surviving distances rose by about 272%.
  - The convergence threshold was first met at iteration 4 for all seven networks.
  - No runtimes: the runs finished "within reasonable time" on "a single older (slower) laptop" (Python with Gurobi). The authors note that speed "could become an issue for larger hypergraphs".
  - An enzyme knock-out design is sketched but not run, because enzyme data were unavailable. The text I read does not name the core metabolites.
- Hacquard, "Hypergraph clustering using Ricci curvature: an edge transport perspective" (preprint on arXiv; listed in TMLR, venue not verified at the journal page). On the Pubmed hypergraph the flow took 7,890 s (node transport) and 31,500 s (edge transport), and the Mushroom dataset did not finish in 72 h on an 8-core laptop. Stated conclusion: "Ricci-flow based methods are more suited to dealing with rather small hypergraphs." — [arXiv:2412.15695](https://arxiv.org/abs/2412.15695)
- "Community detection of hypergraphs by Ricci flow" (HyperRCD; May 2025; preprint; authors not captured). Defines a hypergraph Ricci flow with a proof of long-time existence; best on 2 of 7 clustering datasets; its results table contains out-of-memory and out-of-time entries (I did not record for which methods). — [arXiv:2505.12276](https://arxiv.org/abs/2505.12276)
- Kang and Park, arXiv:2405.13302 (first version 22 May 2024; the version dated 30 October 2026 is titled "Transport-Free Lower Bounds for Ollivier-Ricci Curvature in Higher-Order Networks: Scope, Tightness, and Computational Applications"; preprint). The workloads reach only 1,251 vertices and 65,436 hyperedges and, in the authors' words, "establish feasibility on those inputs, not large-vertex-network scalability"; the dense distance matrix needs quadratic storage. — [arXiv:2405.13302](https://arxiv.org/abs/2405.13302)
- "Ricci Flow-guided Hypergraph Neural Diffusion" (RFHND; 2026; preprint, stated as submitted to the IEEE; authors not captured). Uses discrete Ricci flow to regulate diffusion in a hypergraph network against over-smoothing. — [arXiv:2603.15696](https://arxiv.org/abs/2603.15696)

Curvature as an indicator of robustness, and its change in disease (all on undirected gene or protein networks, none on reaction hypergraphs):

- Sandhu, Georgiou, Reznik, Zhu, Kolesov, Senbabaoglu and Tannenbaum, "Graph Curvature for Differentiating Cancer Networks", Scientific Reports 5:12323 (14 July 2015). — [PMC4500997](https://pmc.ncbi.nlm.nih.gov/articles/PMC4500997/)
  - Ollivier-Ricci curvature on networks weighted by TCGA co-expression. One network is a metabolic gene network from Recon2 with about 1,600 genes, 33,843 edges and average degree 43, over six tumour types. The cancer-gene network has about 500 genes and 8,162 edges.
  - Argument: "entropy and curvature are positively correlated", and through the fluctuation theorem higher curvature indicates higher robustness.
  - Mean curvature change (cancer minus normal) in the metabolic networks, all with p < 1e-25: BRCA 0.0195; HNSC 0.0186; KIRP 0.0229; LIHC 0.0035; LUAD 0.0075; THCA 0.0117. Cancer networks have higher curvature than normal ones.
  - Largest gene-pair changes: RNF43-RSPO3 +0.3504 and RNF43-TP53 −0.3651.
- Pouryahya, Oh, Mathews, Deasy and Tannenbaum, "Characterizing Cancer Drug Response and Biological Correlates: A Geometric Network Approach", Scientific Reports (17 April 2018). A geometric network approach, from the group of the 2015 paper, to drug response in the NCI-60 cell lines. — [DOI 10.1038/s41598-018-24679-3](https://doi.org/10.1038/s41598-018-24679-3)
- Simhal et al., "Measuring robustness of brain networks in autism spectrum disorder with Ricci curvature", Scientific Reports (2 July 2020). Changes in curvature of brain networks correlated with clinical improvement and were not found by standard network analysis. — [Scientific Reports](https://www.nature.com/articles/s41598-020-67474-9)
- Elkin et al., "Geometric network analysis provides prognostic information in patients with high grade serous carcinoma of the ovary treated with immune checkpoint inhibitors", npj Genomic Medicine (24 November 2021). With n = 45, total curvature separated survival with log-rank p = 0.00047, against p = 0.03153 for tumour mutational burden; it was not predictive in patients without immunotherapy. — [npj Genomic Medicine](https://www.nature.com/articles/s41525-021-00259-9)
- Murgas, Saucan and Sandhu, "Hypergraph geometry reflects higher-order dynamics in protein interaction networks", Scientific Reports (3 December 2022). Forman-Ricci curvature on a 2-dimensional simplicial complex built from STRING protein interactions. The 2D model separates cancer from normal cells in 12 of 12 melanoma patients, against 10 of 12 for the 1D graph model. — [Scientific Reports](https://www.nature.com/articles/s41598-022-24584-w)
  - Inconsistency to flag: the abstract says "increased network curvature in pluripotent stem cells and cancer cells", while a results sentence reports "on average more negative curvature globally in cancer cells relative to normal cells in both models". I could not reconcile the two from the text I read.
- Murgas et al., "Multi-scale geometric network analysis identifies melanoma immunotherapy response gene modules", Scientific Reports (13 March 2024). Mean curvature is 0.451 on 20,289 within-cluster edges and 0.054 on 4,970 between-cluster edges. — [Scientific Reports](https://www.nature.com/articles/s41598-024-56459-7)
- Simhal, Weistuch, Murgas, Grange, Zhu, Oh, Elkin and Deasy, "ORCO: Ollivier-Ricci Curvature-Omics: an unsupervised method for analyzing robustness in biological systems", Bioinformatics 41(3):btaf093 (2025). The tool needs an undirected, simple, connected network and reports no runtime benchmarks. — [PMC11893153](https://pmc.ncbi.nlm.nih.gov/articles/PMC11893153/); [code](https://github.com/aksimhal/ORC-Omics)
- A BIBM 2026 conference paper on liver gene co-expression networks in NAFLD and NASH (title truncated in the fetched text as "...Co-expression Networks Using Discrete Ricci..."; authors not seen). On 183 genes, mean Ollivier-Ricci curvature is 0.110 in healthy and 0.352 in advanced NASH, the share of negative edges falls from 33.3% to 9.6%, and the effect size is Cohen's d 0.87 for Ollivier against 0.56 for Forman. — [conference PDF](https://www3.cs.stonybrook.edu/~bibm2026/documents/MainConference/sec2/papers/B523.pdf)

Cost:

- Yang, Chen and Li report these complexities, with m the number of hyperedges, n the number of nodes, d̄ the average hyperedge size and D_v the maximum node degree: HLRC O(m·d̄·n), hypergraph Forman curvature (HFRC) O(m·d̄), hypergraph Ollivier curvature (HORC) O(m·d̄²·D_v³). HLRC and HFRC ran in single-thread Python and HORC in Julia. Their timings are in the table that follows. — [arXiv:2506.03943](https://arxiv.org/html/2506.03943v1)

| Dataset | Nodes | Hyperedges | HLRC | HFRC | HORC |
|---|---|---|---|---|---|
| Contact High School | 327 | 7,818 | 40 ms | 6 ms | 3,252 ms |
| MADStat | 47,311 | 83,331 | 311 ms | 93 ms | more than 3 h (timeout) |
| MAG-10 | 80,198 | 51,888 | 326 ms | 56 ms | more than 3 h (timeout) |
| Stex collection | not given | not given | 192 s | 10 s | 11,714 s |
| Mus collection | not given | not given | 3 s | 1 s | 146 s |

- "Graph Pooling via Ricci Flow" (2024; authors not captured). On graphs, exact Ollivier-Ricci curvature by earth mover's distance costs O(|E| m³) in the worst case, with m the maximum degree; Sinkhorn costs O(|E| m²); a combinatorial approximation costs O(|E| m). Reported runtimes on PubMed (units as in the paper's Table 3): 571.11 exact, 904.38 Sinkhorn, 548.43 approximation. Sinkhorn was slower than the exact method there. — [arXiv:2407.04236](https://arxiv.org/html/2407.04236)
- Fei, Zhou, Hao and Li, "Efficient Curvature-aware Graph Network" (3 November 2025; preprint). Ollivier-Ricci CPU time on 96 and 24 threads: Cora 3.564 and 4.881 s; PubMed 70.666 and 66.392 s; Amazon Photo 190.561 and 169.635 s; Coauthor Physics 370.953 and 333.013 s; Amazon Computers 896.576 and 754.096 s. An effective-resistance curvature on GPU took 0.04 to 5.9 s. The authors say Ollivier-Ricci time "depends mainly on the number of edges". — [arXiv:2511.01443](https://arxiv.org/abs/2511.01443)
- "Edgewise Envelopes Between Balanced Forman and Ollivier-Ricci Curvature" (2026; preprint; authors not captured). Bounds Ollivier-Ricci curvature from Balanced Forman curvature with a worst-case per-edge cost of O(max degree^2.5), avoiding the transport solver; exact evaluation is two orders of magnitude slower on random graphs up to about 15,000 nodes. — [arXiv:2603.13535](https://arxiv.org/html/2603.13535v4)

Curvature inside learning pipelines:

- Pellegrin, Fesser and Weber, "Enhancing the Utility of Higher-Order Information in Relational Learning" (preprint February 2025; NeurIPS 2025 version titled "Higher-Order Learning with Graph Neural Networks via Hypergraph Encodings"). Hypergraph-level encodings, including curvature profiles, do not significantly improve hypergraph architectures but give substantial gains when combined with graph-level models (more than 10% on social networks). — [arXiv:2502.09570](https://arxiv.org/abs/2502.09570); [NeurIPS 2025 PDF](https://proceedings.neurips.cc/paper_files/paper/2025/file/fe2223207c5801afa8c4325bd831e159-Paper-Conference.pdf)
- The TopoBench library ships a graph-to-hypergraph lifting based on Forman-Ricci curvature. — [TopoBench repository](https://github.com/geometric-intelligence/TopoBench)
- Yadav and Xia, "A roadmap for curvature-based geometric data analysis and learning" (October 2025; preprint survey). — [arXiv:2510.22599](https://arxiv.org/abs/2510.22599)

### Inferences
- What curvature identified, by network type: on E. coli reaction hypergraphs, Forman curvature singles out reactions around currency metabolites (ADP phosphorylation as bottleneck, ATP hydrolysis as redundant), and Ollivier curvature measures whether shorter alternative routes exist. Ricci flow isolates "cores" whose removal disconnects the network. On gene and protein graphs, curvature tracks robustness and hub-rich modules. Bridges and tight groups were shown only on non-biological hypergraphs (HLRC).
- The published Forman curvature is purely combinatorial. Its extreme values come from the degree sums of ATP, ADP, protons and phosphate, so on a whole-body model it would mostly re-rank currency-metabolite and transport reactions.
- A knock-out removes a few hyperedges per organ. A topological curvature then changes only on hyperedges that share metabolites with the removed reactions, which says nothing about system-wide rerouting. To see where and how the network is disrupted, the degree sums or transport measures must be weighted by flux, or curvature must be computed on a flux-weighted graph (section 3). I found no published example of either, so this is novel and unvalidated.
- By extrapolation from the HLRC timing table (93 ms and 311 ms at 47,311 nodes and 83,331 hyperedges), Forman-type and HLRC curvature on an 86,000-hyperedge model should take seconds at most, including a pass over 180 daily models.
- Exact hypergraph Ollivier curvature is not feasible on the full model in 1-2 hours (timeout after 3 h at 47,311 nodes). The realistic options are a sub-network of the size used in all published metabolic studies (at most about 1,300 hyperedges), an organ- or pathway-level restriction, lower bounds, or graph Ollivier curvature on a sparse flux graph (hundreds of seconds on 24-96 CPU threads for the benchmark graphs in Fei et al.).
- The robustness reading (higher curvature, more robust) was established on undirected, expression-weighted gene networks. Whether it transfers to directed, flux-weighted reaction hypergraphs is untested.

### Gaps
- No paper applies any curvature to a flux-weighted directed hypergraph, or compares curvature between a wild-type and an enzyme-knock-out metabolic model. Sengupta et al. describe a knock-out design but did not run it.
- No runtime is published for the directed-hypergraph Ollivier curvature of Eidi and Jost at any scale. Leal, Eidi and Jost released no data or code that I could find.
- ORCHID and Sengupta et al. give no runtimes in the text I read.
- Not verified: the volume and article number of the Advances in Complex Systems version; the body of Eidi et al. 2020 (abstract only); the authors of "Graph Pooling via Ricci Flow", "Edgewise Envelopes..." , HyperRCD and RFHND; the full title and authors of the BIBM 2026 paper; the sizes of the benchmark graphs in Fei et al.; the TMLR venue of Hacquard.
- The direction of the curvature change in cancer cells in Murgas et al. 2022 is stated inconsistently between abstract and results.
- No curvature study of whole-body or multi-organ metabolic models was found.

## 3. Flux-weighted graph constructions (mass flow graphs, flux-based Markov chains and similar): what comparisons between conditions did they enable?

### Takeaway
The Mass Flow Graph of Beguerisse-Díaz et al. (2018) is the only construction I found with a verified wild-type versus enzyme-knock-out comparison for an inborn error of metabolism (Primary Hyperoxaluria Type 1). It turns a flux vector into a directed, weighted reaction-to-reaction graph on which PageRank and community detection are run, and it exposed reactions whose centrality changed although their flux barely did. It has since become the input of graph neural networks for gene essentiality; a November 2026 preprint argues that it distorts stoichiometry and replaces it with a directed hypergraph.

### Cited Findings
- Beguerisse-Díaz, Bosque, Oyarzún, Picó and Barahona, "Flux-dependent graphs for metabolic networks", npj Systems Biology and Applications 4:32 (14 August 2018). — [npj Syst Biol Appl 4:32](https://www.nature.com/articles/s41540-018-0067-y); [PMC6092364](https://pmc.ncbi.nlm.nih.gov/articles/PMC6092364/)
  - Reactions are the nodes. Reversible reactions are unfolded into two directions, giving 2m reaction nodes, with production and consumption matrices S2m+ and S2m−.
  - Normalised Flow Graph (no flux needed): `D = (1/n) W+† S2m+ᵀ W−† S2m−`.
  - Mass Flow Graph for a flux vector v*: `M(v*) = (S2m+ V*)ᵀ Jv† (S2m− V*)`. Edge weights are mass flows in mmol/gDW/h from a producing reaction to a consuming reaction.
  - E. coli core model (72 metabolites, 95 reactions, 11 pathways; the Normalised Flow Graph has 154 nodes and 1,604 directed weighted edges): four growth conditions were compared against aerobic glucose with PageRank and Markov Stability community detection. Example: under aerobic ethanol the graph has three communities, carbon processing switches to gluconeogenic reactions and the pentose phosphate pathway gains importance.
  - Human hepatocyte model (777 metabolites, 2,589 reactions): wild type against Primary Hyperoxaluria Type 1, modelled as the loss of reaction r2541. For each condition 442 FBA solutions were computed and their Mass Flow Graphs averaged; each averaged graph has 3,810 nodes.
  - Communities: seven in the wild type, largely preserved in the disease model; the main change is that one community gains 60 mostly peroxisomal reactions.
  - Centrality: the largest PageRank increases are citrate and oxalate transfer reactions (r0916, r1088, r2384, r2374). The largest decreases are VLDL-pool reactions (r1228, r1195, r1220) and hydroxypyruvate and alanine transfers (r2581, r2543).
  - Complementarity with flux: the citrate and oxalate reactions show a large centrality change but a small flux change, read as a global rearrangement. Reactions near the removed enzyme show a large flux change but a small centrality change. Several transport reactions (r0857, r2577, r2583, r2543) change in both.
- Dusad, Thiel, Barahona, Keun and Oyarzún, "Opportunities at the Interface of Network Science and Metabolic Modeling", Frontiers in Bioengineering and Biotechnology (25 January 2021). On the same study: "some of the changes in PageRank centrality did not correlate with changes in flux, providing strong evidence that metabolic graphs can encode information that cannot inferred from FBA alone". The review also cites Li et al. 2013 for combining PageRank with flux to find candidate biomarker genes (original not opened, not verified). — [Frontiers review](https://www.frontiersin.org/articles/10.3389/fbioe.2020.591049/full)
- Hasibi, Michoel and Oyarzún, FlowGAT, npj Systems Biology and Applications 10:24 (2024). A graph attention network on the Mass Flow Graph of the wild-type FBA solution of E. coli iML1515 predicts gene essentiality. The glucose graph has 444 nodes, of which 255 are labelled (191 essential, 64 non-essential). The model gains at least 6% in PR-AUC over the no-skill baseline across ten carbon sources. Against FBA it found about 19 essential genes on average that FBA misclassified, and it did worse than FBA on non-essential genes. — [PMC10917767](https://pmc.ncbi.nlm.nih.gov/articles/PMC10917767/)
- Sharma, Marucci and Abdallah, "FluxGAT: Integrating Flux Sampling with Graph Neural Networks for Unbiased Gene Essentiality Classification" (27 March 2024; preprint). Replaces the single FBA optimum by flux sampling. — [arXiv:2403.18666](https://arxiv.org/abs/2403.18666)
- Ioannou, Duta, Verma, Cicuta, Liò and Angione, "HyperGenie: A method for predicting enzymatic gene essentiality using hypergraph neural networks and genome-scale metabolic models" (bioRxiv, 17 November 2026; preprint; abstract read). — [DOI 10.64898/2026.11.15.766798](https://doi.org/10.64898/2026.11.15.766798)
  - States that mass flow graphs "decompose multi-component biochemical reactions into pairwise interactions, misrepresenting complex stoichiometry and limiting interpretability".
  - Represents metabolites as nodes and reactions as directed hyperedges of iML1515 (2712 reactions, 1877 metabolites), with wild-type flux features.
  - Reports a 13% PR-AUC improvement over earlier objective-dependent methods; against an MLP, more than 2% on glucose and more than 4% across six other carbon sources; more than 90% PR-AUC with 40% of the training data.
- Chitpin and Perkins, "A Markov constraint to uniquely identify elementary flux mode weights in unimolecular metabolic networks", Journal of Theoretical Biology (2023). A cycle-history Markov chain fixes unique weights of elementary flux modes and is used to compare a healthy and an Alzheimer's disease lipid network. It applies only to unimolecular networks, which are graphs and not hypergraphs. — [DOI 10.1016/j.jtbi.2023.111632](https://doi.org/10.1016/j.jtbi.2023.111632)
- Sarathy, Breuer, Kutmon, Adriaens and Evelo, "Comparison of metabolic states using genome-scale metabolic models" (ComMet), PLOS Computational Biology (8 November 2021). Compares the flux spaces of two conditions through principal components and modules. It is a flux-space method and builds no graph. — [DOI 10.1371/journal.pcbi.1009522](https://doi.org/10.1371/journal.pcbi.1009522)
- Context on the models in question. Zaunseder et al., "Personalized metabolic whole-body models for newborns and infants predict growth and biomarkers of inherited metabolic diseases", Cell Metabolism (2024): 360 organ-resolved, sex-specific models over the first 180 days of life. The phenylketonuria knock-out deletes the reactions with identifiers r0399 and PHETHPTOX2 in all organs that carry the phenylalanine hydroxylase gene. The phenylalanine flux is predicted to increase 300% and the tyrosine flux to fall 91% (female) and 97% (male), while the other newborn-screening metabolite fluxes change by less than 3%. — [Cell Metabolism](https://www.cell.com/cell-metabolism/fulltext/S1550-4131%2824%2900182-7)
- Context. Thiele et al., "Personalized whole-body models integrate metabolism, physiology, and the gut microbiome", Molecular Systems Biology (28 May 2020): the adult reconstructions cover 26 organs and six blood cell types, with over 80,000 biochemical reactions each. — [DOI 10.15252/msb.20198982](https://doi.org/10.15252/msb.20198982)

### Inferences
- The hyperoxaluria analysis is a template that transfers one-to-one to phenylketonuria: knock out one enzyme, solve both models, build both Mass Flow Graphs, and compare PageRank per reaction and per pathway, plus the community structure. It answers "where" (which reactions, pathways and, in a whole-body model, organs change role) and "how" (local flux change against global rearrangement).
- The published biomarker result for the infant models is narrow (phenylalanine and tyrosine move, almost nothing else among screening metabolites). A centrality comparison is aimed at exactly the changes that a flux-difference table misses, as in the hyperoxaluria case.
- The formula `M = (S2m+ V*)ᵀ Jv† (S2m− V*)` is a product of sparse and diagonal matrices. PageRank needs only matrix-vector products, so it can be computed from the factors without forming M, at a memory cost proportional to the number of non-zeros of S. Community detection needs the explicit graph.
- If M is formed, a metabolite with p active producers and c active consumers contributes p × c edges. Hub and blood-compartment metabolites could make the graph dense at whole-body scale. Restricting to reactions with non-zero flux reduces this, by an amount I cannot estimate from the sources.
- Flux solutions are not unique. The hyperoxaluria study averaged 442 solutions per condition, and FluxGAT moved to sampling for the same reason. A whole-body test needs a stated rule for choosing the flux vector (one optimum, a minimal-norm solution, or several solutions).
- HyperGenie's criticism applies here too: the Mass Flow Graph is a pairwise projection that loses the multi-way stoichiometric structure. That is the argument for adding a hypergraph-native descriptor (section 2) next to it.

### Gaps
- No graph, hypergraph or geometric analysis of whole-body or multi-organ metabolic models was found. The whole-body papers I opened report flux changes only.
- No runtime or memory figure exists for a Mass Flow Graph beyond 3,810 nodes.
- HyperGenie: only the abstract was read; the full text may contain a direct comparison with Mass Flow Graph models on identical splits.
- Li et al. 2013 (PageRank with flux for biomarker genes) was not opened.

## 4. Hodge theory and topological signal processing for edge flows and conservation laws: applied to chemical or metabolic networks, or to hypergraphs?

### Takeaway
Hodge decomposition and topological signal processing are mature for flows on the edges of graphs, simplicial complexes and cell complexes. For reaction hypergraphs the nearest formal work comes from non-equilibrium thermodynamics and chemical reaction network topology, where S acts as a divergence, cycles are ker S and conserved quantities are coker S. I found no application of either to flux vectors of genome-scale models, and a steady-state flux is by definition already divergence-free.

### Cited Findings

Reaction networks and hypergraphs:

- Dal Cengio, Lecomte and Polettini, "Geometry of Nonequilibrium Reaction Networks", Physical Review X 13, 021040 (27 June 2023). — [Phys. Rev. X 13, 021040](https://journals.aps.org/prx/abstract/10.1103/PhysRevX.13.021040); [arXiv:2208.01290](https://arxiv.org/abs/2208.01290)
  - Builds cycle and cocycle bases on hypergraphs (multi-molecular reactions), with Sᵀ acting as a gradient and S as a divergence.
  - The decomposition of the thermodynamic affinities (their Eq. 29) "can be viewed as a generalization of the Helmholtz-Hodge decomposition of the affinities on a hypergraph"; the authors note that "this decomposition is not orthogonal".
  - The stationary current obeys S J* = 0 (Kirchhoff's current law), so it is a combination of cycles. The cocycle currents "are transient and ... vanish at the steady state".
  - Proposes an algorithm to reconstruct large metabolic networks consistently with both Kirchhoff laws, in the linear regime.
- Hirono, Okada, Miyazaki and Hidaka, "Structural reduction of chemical reaction networks based on topology", Physical Review Research 3, 043123 (2021). — [arXiv:2102.07687](https://arxiv.org/abs/2102.07687); [HTML full text, truncated](https://ar5iv.labs.arxiv.org/html/2102.07687); [journal page](https://journals.aps.org/prresearch/abstract/10.1103/PhysRevResearch.3.043123)
  - A reaction network is a quadruple (V, E, s, t) that can equivalently be seen as a hypergraph. Chains are spanned by species (C0) and reactions (C1), with boundary operator ∂1 = S.
  - Homology: H1 = ker S (cycles; steady-state rates lie there) and H0 = coker S (conserved charges).
  - "Influence index" of an output-complete subnetwork γ: `λ(γ) = −|V_γ| + |E_γ| − |(ker S)_supp γ| + |P⁰_γ(coker S)|`. When λ(γ) = 0 the subnetwork is a "buffering structure": a perturbation of parameters inside it does not change the steady state outside it (their Theorem 1).
  - A remark states that Laplacians can be defined as for topological spaces, giving a Hodge decomposition. Appendix A is titled "Laplace operators and Hodge decomposition". Its body, and the section applying the reduction to E. coli central carbon metabolism, could not be read because both HTML renderings were cut off (not verified).
- Kobayashi, Loutchko, Kamimura, Horiguchi and Sughiyama, "Information geometry of dynamics on graphs and hypergraphs", Information Geometry (22 December 2023). An information-geometric Helmholtz-Hodge-Kodaira decomposition that covers chemical reaction networks as hypergraphs. — [Information Geometry](https://link.springer.com/article/10.1007/s41884-023-00125-w)
- Chen, Liu, Wu and Wei, "Persistent hyperdigraph homology and persistent hyperdigraph Laplacians", Foundations of Data Science 5(4):558-588 (2023). Applied to molecules and a protein-ligand complex. Its directed hyperedges are ordered vertex sequences, not tail-set to head-set reactions. — [PMC11452150](https://pmc.ncbi.nlm.nih.gov/articles/PMC11452150/)
- Follow-ups of that line: TopoFormer (Chen, Liu and Wei, Nature Machine Intelligence, 21 June 2024) converts 3D protein-ligand complexes into sequences with persistent topological hyperdigraph Laplacians; "PHL: Persistent Hyperdigraph Learning for Protein-Protein Binding Affinity Prediction" (27 September 2026; preprint). Both work at molecular scale. — [DOI 10.1038/s42256-024-00855-1](https://doi.org/10.1038/s42256-024-00855-1); [arXiv:2609.33122](https://arxiv.org/abs/2609.33122)

Foundations for edge flows on graphs and complexes (abstracts read):

- Lim, "Hodge Laplacians on graphs" (published in SIAM Review). Hodge Laplacian `L_k = B_kᵀB_k + B_{k+1}B_{k+1}ᵀ` and the split of an edge flow into gradient, curl and harmonic parts. — [arXiv:1507.05379](https://arxiv.org/abs/1507.05379)
- Schaub, Benson, Horn, Lippner and Jadbabaie, on random walks on simplicial complexes and the normalised Hodge 1-Laplacian, SIAM Review 62(2):353-391 (2020). — [DOI 10.1137/18M1201019](https://doi.org/10.1137/18M1201019)
- Barbarossa and Sardellitti, "Topological Signal Processing over Simplicial Complexes", IEEE Transactions on Signal Processing (2020). — [DOI 10.1109/TSP.2020.2981920](https://doi.org/10.1109/TSP.2020.2981920)
- Sardellitti and Barbarossa, "Topological Signal Processing over Generalized Cell Complexes" (applied to traffic flows), and Roddenberry, Schaub and Hajij, "Signal Processing on Cell Complexes", ICASSP 2022. Cell complexes drop the inclusion constraint of simplicial complexes. — [arXiv:2201.08993](https://arxiv.org/abs/2201.08993); [DOI 10.1109/icassp43922.2022.9747233](https://doi.org/10.1109/icassp43922.2022.9747233)
- Hoppe and Schaub, "Representing Edge Flows on Graphs via Sparse Cell Complexes", PMLR 231. Augmenting a graph with cells so that the Hodge Laplacian eigenvectors represent the observed edge flows sparsely is shown to be NP-hard; the paper introduces an efficient approximation algorithm. — [PMLR 231](https://proceedings.mlr.press/v231/hoppe24a.html)
- Roddenberry, Glaze and Segarra, "Principled Simplicial Neural Networks for Trajectory Prediction" (2021; venue not verified), and Yang, Borovitskiy and Isufi, "Hodge-Compositional Edge Gaussian Processes" (2023; venue not verified). Learning models for edge flows that use the Hodge split. — [arXiv:2102.10058](https://arxiv.org/abs/2102.10058); [arXiv:2310.19450](https://arxiv.org/abs/2310.19450)
- Chung, El-Yaagoubi and Ombao, "Vector Space of Cycles" (6 June 2026; preprint), applied to brain imaging networks. — [arXiv:2606.08202](https://arxiv.org/abs/2606.08202)
- Casadei, "A Unified Framework for Structured Flow Modeling: From Representation to Verification and Model Discovery" (2026; preprint). A conceptual paper without experiments; it names metabolic networks only as an example class of data. — [arXiv:2605.18250](https://arxiv.org/abs/2605.18250)

### Inferences
- With S as the boundary map from reactions to metabolites, any vector on reactions splits orthogonally into a part in the image of Sᵀ (a "gradient" driven by metabolite potentials) and a part in ker S (cycles). A steady-state flux satisfies S v = 0, so it lies wholly in the cycle part, and so does the healthy-minus-knock-out difference when S is the same and the knock-out is imposed as a zero bound. A plain Hodge split of the flux therefore returns nothing.
- A finer split of the cycle part (curl against harmonic) needs 2-cells, that is, a choice of which cycles count as "filled". That choice is not canonical for a reaction hypergraph, and choosing cells for sparsity is NP-hard (Hoppe and Schaub).
- The decompositions that carry information act on quantities that are not conserved: thermodynamic forces or affinities (Dal Cengio et al.), or metabolite-space signals split against coker S. They need data beyond an FBA flux.
- Projecting the flux difference onto a cycle basis is possible in principle with the constructions of Dal Cengio et al., but the null space of an 86,000-column S has a very large dimension. I do not see this fitting a 1-2 hour test without restricting to a sub-network.
- The "buffering structure" of Hirono et al. is a training-free topological statement about where a perturbation can propagate. It was derived for kinetic steady states under parameter perturbation, not for FBA optima or complete knock-outs, so its transfer to this setting is an open lead, not a result.

### Gaps
- I found no paper applying a Hodge decomposition or topological signal processing to FBA or sampled flux vectors of genome-scale metabolic models.
- I found no software for Hodge-type analysis of hypergraph flows with stoichiometric coefficients. A Python package for topological signal processing on simplicial complexes (PyTSPL) appeared in search results but was not opened (not verified).
- The body of Appendix A of Hirono et al. and their E. coli section were not readable. A search summary said the appendix splits 1-cochains into a harmonic and a gradient component (not verified).
- The structural sensitivity literature behind buffering structures was not researched beyond this one paper.
- No architecture was found that enforces flux conservation (S v = 0) on a hypergraph as a hard constraint. The closest are the Hodge-aware models for edge flows on graphs and simplicial complexes listed above.

## 5. Topological deep learning: simplicial and cell-complex networks, combinatorial complexes, sheaf networks, position papers; evidence of benefit over GNNs, scale limits, and the status of TopoX in 2026

### Takeaway
Topological deep learning offers a principled container for the hierarchy metabolite, reaction, pathway, organ (a combinatorial complex with a rank function) and sheaf models for heterophilic data, but the evidence of benefit over graph networks is mixed, tied to small benchmarks, and comes with higher memory and time. On 6 December 2026 the TopoX libraries are actively developed but contain no model for directed or stoichiometrically weighted hypergraphs, and the first methods that reach graphs of 10^5 to 10^6 nodes appeared only in 2026.

### Cited Findings

Position, definitions, surveys:

- Papamarkou et al. (22 authors), "Position: Topological Deep Learning is the New Frontier for Relational Learning", ICML 2024 (PMLR 235). Lists eleven open problems, among them scarce higher-order datasets, benchmarks, software, cost-benefit and scalability. Statements: "TDL models increase space and time complexity in comparison to GNNs."; "Lack of scalability impedes progress in TDL."; "Building scalable TDL models, which work across multiple higher-order domains, remains an open problem." A transformer architecture for the field is listed as undeveloped. — [PMLR 235](https://proceedings.mlr.press/v235/papamarkou24a.html); [arXiv:2402.08871](https://arxiv.org/abs/2402.08871)
- Hajij et al., "Topological Deep Learning: Going Beyond Graph Data" (1 June 2022; preprint). Introduces combinatorial complexes: relations are free as in a hypergraph, and a rank function "induces a hierarchy of relations". — [arXiv:2206.00606](https://arxiv.org/abs/2206.00606)
- Papillon, Sanborn, Hajij and Miolane, "Architectures of Topological Deep Learning: A Survey of Message-Passing Topological Neural Networks" (April 2023; venue not verified). — [arXiv:2304.10031](https://arxiv.org/abs/2304.10031)
- Bodnar et al., "Weisfeiler and Lehman Go Topological: Message Passing Simplicial Networks" (ICML 2021), "Weisfeiler and Lehman Go Cellular: CW Networks" (NeurIPS 2021) and "Neural Sheaf Diffusion: A Topological Perspective on Heterophily and Oversmoothing in GNNs" (NeurIPS 2022). — [arXiv:2103.03212](https://arxiv.org/abs/2103.03212); [arXiv:2106.12575](https://arxiv.org/abs/2106.12575); [arXiv:2202.04579](https://arxiv.org/abs/2202.04579)
- Eitan et al., "Topological Blindspots: Understanding and Extending Topological Deep Learning Through the Lens of Expressivity", ICLR 2025. Studies the expressivity of higher-order message passing and proposes more expressive models. The abstract says the most expressive model "can reach full expressivity, but scaling it to large data objects can be computationally expansive" (wording as in the source). It also adds benchmarks on learning topological properties. — [ICLR 2025](https://proceedings.iclr.cc/paper_files/paper/2025/hash/ca3b1f24fc0238edf5ed1ad226b9d655-Abstract-Conference.html)
- Rieck, "Have Graph — Will Lift? The Case for Higher-Order Benchmarks", PMLR 325:109-119 (2026). An opinion paper: natively higher-order datasets are scarce, and the paper makes the case for dedicated higher-order benchmarks in place of lifted graphs. — [PMLR 325](https://proceedings.mlr.press/v325/rieck26a.html)

Sheaf models on hypergraphs:

- Duta, Cassarà, Silvestri and Liò, "Sheaf Hypergraph Networks", NeurIPS 2023. Best accuracy on five of eight node-classification datasets. The linear sheaf Laplacian uses |e|(|e|−1)/2 edges per hyperedge. Experiments ran on one 48 GB GPU; no runtime or memory numbers are given. Accuracies against ED-HNN are in the table that follows. — [arXiv:2309.17116](https://arxiv.org/abs/2309.17116); [HTML full text](https://ar5iv.labs.arxiv.org/html/2309.17116)

| Dataset | SheafHyperGNN | ED-HNN |
|---|---|---|
| Cora | 81.30 | 80.31 |
| Citeseer | 74.71 | 73.70 |
| Pubmed | 87.68 | 89.03 |
| Cora-CA | 85.52 | 83.97 |
| DBLP-CA | 91.59 | 91.90 |
| Senate | 68.73 | 64.79 |
| House | 73.84 | 72.45 |
| Congress | 91.81 | 95.00 |

Benchmarks of benefit over graph networks, and scale:

- Telyatnikov et al., "TopoBench", Journal of Data-centric Machine Learning Research (2025). Higher-order networks achieve the best result on fifteen of twenty-two datasets, graph networks on six, with one tie. Graph networks are best on five of seven node-regression tasks. In nine of sixteen datasets the higher-order networks beat graph networks by more than one standard deviation. Higher-order networks "tend to be less efficient in terms of memory usage and computational time". Out-of-memory failures occur when large, densely connected graphs are lifted to simplicial or cell complexes. — [arXiv:2406.06642](https://arxiv.org/html/2406.06642)
- Papillon, Bernárdez, Battiloro and Miolane, "TopoTune: A Framework for Generalized Combinatorial Complex Neural Networks" (October 2024; venue not verified). Across 16 combinations of domain and dataset, the new networks beat the best earlier combinatorial-complex network by more than one standard deviation in 11 and are beaten by the best graph network in 2. They slow down on larger datasets because of on-the-fly graph expansion. — [arXiv:2410.06530](https://arxiv.org/abs/2410.06530)
- Bernárdez et al., "HOPSE: Scalable Higher-Order Positional and Structural Encoder for Combinatorial Representations", NeurIPS 2026 Main Track (per the arXiv journal-reference field). Replaces learned higher-order message passing by positional and structural encodings with linear scaling. On graph datasets it is up to 7 times faster, for example 130 s against 904 s on NCI1. These times exclude preprocessing. — [arXiv:2505.15405](https://arxiv.org/abs/2505.15405)
- Leko, Benić, Bernárdez, Miolane, Fink and Telyatnikov, "Batch Before You Lift: Scalable Topological Deep Learning on Large Graphs" (Cluster-TNN; 8 October 2026; preprint). — [arXiv:2610.12247](https://arxiv.org/abs/2610.12247)
  - Partitions the graph before lifting. Peak GPU memory falls in all 21 matched comparisons, by 83.2% on average.
  - A cell-complex network on Cora Full (19,793 nodes) drops from 24.1 GB to 3.7 GB.
  - On Reddit, the full simplicial features alone are estimated at 20.3 TB; full-graph preprocessing for TopoTune takes 6,965.2 s with 480.1 GB peak CPU memory, against 500.4 s and 11.81 GB with 7,000 partitions.
  - ED-HNN on the Questions dataset (48,921 nodes) trains in 19.5 s instead of 203.1 s.
  - On OGBN Products a simplicial network reaches 88.63% against 85.81% for GCN. On Coauthor Physics the six higher-order models reach 94.97-96.31% against 96.68% for GCN, and GCN is also best on Reddit.

Biology and chemistry uses of combinatorial or simplicial complexes (all at molecule or protein scale):

- Wang, Jamasb, Hajij, Morehead, Braithwaite and Liò, "Topotein: Topological Deep Learning for Protein Representation Learning" (September 2025; preprint). A protein combinatorial complex with ranks 0-3; fold classification accuracy 0.433 against 0.384 for the baseline. — [arXiv:2509.03885](https://arxiv.org/abs/2509.03885)
- "Higher-Order Message Passing for Glycan Representation Learning" (GIFFLAR; authors not captured; venue not verified). Combinatorial complexes represent glycans at three levels (atoms, bonds, monosaccharides) in one model. — [arXiv:2409.13467](https://arxiv.org/abs/2409.13467)
- "Multiscale higher-order molecular simplicial complex embedding for drug response prediction" (MolDr), Bioinformatics 42(8), btag539 (2026; authors not captured). — [Bioinformatics PDF](https://academic.oup.com/bioinformatics/article-pdf/42/8/btag539/69799161/btag539.pdf)

Software status on 6 December 2026 (repository metadata, package index records and documentation):

| Package | Status | Source |
|---|---|---|
| TopoModelX | 351 stars; 1,369 commits; last push 28 November 2026; not archived; described as "still under development"; one release on the package index, 0.0.1 (20 October 2024); the README pins torch 2.0.1 | [repository](https://github.com/pyt-team/TopoModelX); [package index](https://pypi.org/pypi/TopoModelX/json) |
| TopoModelX model files | Hypergraph module: allset, allset_transformer, dhgcn, hmpnn, hnhn, hypergat, hypersage, unigcn, unigcnii, unigin, unisage. Combinatorial module: hmc only | [hypergraph module](https://api.github.com/repos/pyt-team/TopoModelX/contents/topomodelx/nn/hypergraph); [combinatorial module](https://api.github.com/repos/pyt-team/TopoModelX/contents/topomodelx/nn/combinatorial) |
| TopoNetX | Version 0.4.0 (21 January 2026); needs Python 3.12 or later | [package index](https://pypi.org/pypi/TopoNetX/json) |
| TopoBench | 263 stars; 2,770 commits; last push 5 December 2026. Hypergraph models: AllDeepSet, AllSetTransformer, EDGNN, UniGNN, UniGNN2. Combinatorial-complex models: HOPSE, GCCN (TopoTune), SaNN. Liftings include a hypergraph-to-combinatorial one and a graph-to-hypergraph one based on Forman-Ricci curvature | [repository](https://github.com/geometric-intelligence/TopoBench) |
| DHG (DeepHypergraph) | 896 stars; last push 29 October 2026; version 0.9.7 (2 August 2026); metadata require torch >= 1.12.1, while the README says "PyTorch >= 1.12.1, < 2.0" | [repository metadata](https://api.github.com/repos/iMoonLab/DeepHypergraph); [package index](https://pypi.org/pypi/dhg/json) |
| PyTorch Geometric HypergraphConv | `X′ = D⁻¹ H W B⁻¹ Hᵀ X Θ` with a binary incidence H; the input `hyperedge_index` has one column per incidence; optional attention; undirected | [documentation](https://pytorch-geometric.readthedocs.io/en/latest/generated/torch_geometric.nn.conv.HypergraphConv.html) |

- The TopoX suite is described in Hajij et al., "TopoX: A Suite of Python Packages for Machine Learning on Topological Domains" (February 2024; journal venue not verified). — [arXiv:2402.02441](https://arxiv.org/abs/2402.02441)

### Inferences
- A whole-body model maps onto a combinatorial complex without any lifting: rank 0 metabolites, rank 1 reactions, rank 2 pathways or subsystems, rank 3 organs. Topotein (ranks 0-3) and GIFFLAR (three levels) use the same pattern, but on objects of at most thousands of cells. There is no evidence at 10^5 cells.
- The out-of-memory failures in TopoBench and Cluster-TNN come from lifting large graphs to simplicial or cell complexes. A natively higher-order structure skips that step, so memory would be set by the roughly 500,000 incidences and the model width.
- None of the listed libraries offers a layer for directed hyperedges or for incidence weights such as stoichiometric coefficients (the model lists show none; I did not check what "dhgcn" stands for). A test of that kind needs a custom layer.
- All benefit claims come from supervised node- or graph-level benchmarks. A single healthy and knock-out pair has no labels, so a topological network is usable only with a self-supervised task or labels produced by simulation.
- The sheaf result (ahead of ED-HNN on five of eight datasets, and within about 4 points of it either way) is not strong enough to justify the memory cost reported elsewhere (section 7).

### Gaps
- I found no topological deep learning model beyond plain hypergraph networks applied to a metabolic network.
- Whether TopoModelX runs on a current PyTorch 2.x and CUDA stack is untested here; the README pin (torch 2.0.1) and the single 2024 release suggest caution.
- No sheaf-type model is benchmarked above about 50,000 nodes; SheafHyperGNN runs out of memory at larger sizes (section 7).
- The page range of the Papamarkou et al. paper (39529-39555) was seen only in a search snippet (not verified).

## 6. Hypergraph neural networks and transformers, directed hypergraph networks, hierarchical or multi-scale models, and temporal or dynamic hypergraph networks; which were used in biology or chemistry?

### Takeaway
Standard hypergraph networks take a binary, undirected incidence and ignore both direction and stoichiometry; directed variants (2020-2026) and models that separate substrates from products report clear gains on reaction data, but an independent comparison finds that graph models on expansions often match or beat hypergraph models. In metabolism they are used for gap-filling by hyperlink prediction, gene essentiality and growth prediction on single-cell models with thousands of labelled examples. I found no hierarchical or temporal hypergraph model applied to metabolic models, and temporal hypergraph networks model appearing hyperedges, not a fixed topology with changing signals.

### Cited Findings

Core architectures:

- HGNN: Feng, You, Zhang, Ji and Gao, "Hypergraph Neural Networks" (accepted at AAAI 2019). — [arXiv:1809.09401](https://arxiv.org/abs/1809.09401)
- HyperGCN: Yadati, Nimishakavi, Yadav, Nitin, Louis and Talukdar, "HyperGCN: A New Method of Training Graph Convolutional Networks on Hypergraphs" (2018; venue not verified). — [arXiv:1809.02589](https://arxiv.org/abs/1809.02589)
- UniGNN: Huang and Yang, "UniGNN: a Unified Framework for Graph and Hypergraph Neural Networks" (accepted at IJCAI 2021). — [arXiv:2105.00956](https://arxiv.org/abs/2105.00956)
- AllSet: Chien, Pan, Peng and Milenkovic, "You are AllSet: A Multiset Function Framework for Hypergraph Neural Networks" (ICLR 2022). — [arXiv:2106.13264](https://arxiv.org/abs/2106.13264)
- ED-HNN: Wang, Yang, Liu, Wang and Li, "Equivariant Hypergraph Diffusion Neural Operators" (2022; venue not verified). — [arXiv:2207.06680](https://arxiv.org/abs/2207.06680)
- PhenomNN: Wang, Gan, Qiu, Huang and Wipf, "From Hypergraph Energy Functions to Hypergraph Neural Networks" (accepted at ICML 2023). — [arXiv:2306.09623](https://arxiv.org/abs/2306.09623)
- TF-HNN: Tang, Liu, Jiang, Chen and Dong, "Training-Free Message Passing for Learning on Hypergraphs" (2024; venue not verified). Message passing is precomputed once and only a classifier is trained. — [arXiv:2402.05569](https://arxiv.org/abs/2402.05569)
- LightHGNN: Feng, Luo, Ying and Gao, "LightHGNN: Distilling Hypergraph Neural Networks into MLPs for 100× Faster Inference" (2024). The arXiv comment field reads "Some details are missing. The method of this paper is not complete", so treat it with caution. — [arXiv:2402.04296](https://arxiv.org/abs/2402.04296)

Surveys:

- Kim, Lee, Gao, Antelmi, Polato and Shin, "A Survey on Hypergraph Neural Networks: An In-Depth and Step-By-Step Guide", KDD 2024. Applications listed include bioinformatics and medical science. — [arXiv:2404.01039](https://arxiv.org/abs/2404.01039)
- Antelmi, Cordasco, Polato, Scarano, Spagnuolo and Yang, "A Survey on Hypergraph Representation Learning", ACM Computing Surveys (26 August 2023). Dynamic hypergraphs are usually treated as sequences of snapshots. — [DOI 10.1145/3605776](https://dl.acm.org/doi/10.1145/3605776)
- Yang and Xu, "Recent Advances in Hypergraph Neural Networks" (11 March 2025; preprint). — [arXiv:2503.07959](https://arxiv.org/abs/2503.07959)
- Gao, Feng, Han, Wang and Du, "Hypergraph Neural Networks: Theoretical Foundations and Applications", IEEE Transactions on Pattern Analysis and Machine Intelligence (early access, 15 October 2026). — [IEEE Xplore](https://ieeexplore.ieee.org/document/11738718/)

Models for information attached to incidences (the place where stoichiometry would enter):

- Choe, Kim, Yoo and Shin, WHATsNet, KDD 2023. Classifies labels of a node that depend on the hyperedge, by modelling relations among the nodes inside each hyperedge. — [DOI 10.1145/3580305.3599274](https://doi.org/10.1145/3580305.3599274)
- Zheng and Worring, "Modeling Edge-Specific Node Features through Co-Representation Neural Hypergraph Diffusion" (CoNHD; May 2024; a CIKM 2025 venue was seen only in a secondary listing, not verified). Learns one representation per node-hyperedge pair. — [arXiv:2405.14286](https://arxiv.org/abs/2405.14286)

Directed hypergraph networks:

- Tran and Tran, "Directed hypergraph neural network" (2020; preprint). — [arXiv:2008.03626](https://arxiv.org/abs/2008.03626)
- Fiorini, Coniglio, Ciavotta and Del Bue, GeDi-HNN, TMLR 2024. Relative improvement of 7% on average (maximum 23.19%) on real datasets and 65.3% on synthetic ones, attributed to the use of direction. — [ML Anthology, TMLR 2024](https://mlanthology.org/tmlr/2024/fiorini2024tmlr-let)
- Fiorini et al., "DLGNet: Hyperedge Classification through Directed Line Graphs for Chemical Reactions" (October 2024; preprint). Classifies chemical reactions as directed hyperedges. Mean F1 on its three datasets against the best competitor: 60.55 against 46.04; 83.67 against 59.31; 99.75 against 68.10. Average relative improvement 33.01%. Run on an A100 (40 GB) and an RTX 4090. — [arXiv:2410.06969](https://arxiv.org/abs/2410.06969)
- Mule et al., DSHN (preprint). Gains of 2-20% over 13 baselines on seven real datasets. Its complexity matches that of SheafHyperGNN, and DSHN itself runs out of memory on the Roman-empire dataset; a lighter variant detaches gradients when building the Laplacian. — [arXiv:2510.04727](https://arxiv.org/abs/2510.04727)
- Jain, Belotti, Coniglio, Liò and Fiorini, "PANDA: Prior-guided Attentional Dual-path Architecture" (9 October 2026; accepted at NeurIPS 2026 per the arXiv comment). An add-on module: across four directed and undirected hypergraph networks it adds 5.18 percentage points on average over eight datasets. — [arXiv:2610.13635](https://arxiv.org/abs/2610.13635)

Applications to metabolic models and chemistry:

| Work | Task | Data | Use of direction or stoichiometry | Headline result | Source |
|---|---|---|---|---|---|
| NHP (Yadati, Nitin, Nimishakavi, Yadav, Louis, Talukdar; CIKM 2020) | Hyperlink (reaction) prediction | iJO1366 (1805 vertices, 2253 hyperlinks), iAF1260b (1668, 2084) and others | Has a directed variant | Evaluation includes metabolic reaction datasets | [paper](https://malllabiisc.github.io/publications/papers/nhp_cikm20.pdf) |
| CHESHIRE (Chen, Liao, Liu; Nature Communications 14:2375, 2023) | Gap-filling of metabolic models | 926 models | Ignores direction and stoichiometry | Outperforms other topology-based methods at recovering removed reactions | [PMC10130184](https://pmc.ncbi.nlm.nih.gov/articles/PMC10130184/) |
| DSHCNet (Briefings in Bioinformatics 25(5):bbae383, 2024) | Gap-filling | Metabolic models | Separates substrates from products | Recovery rate at least 11.7% above the previous best | [PMC11299038](https://pmc.ncbi.nlm.nih.gov/articles/PMC11299038/) |
| CLOSEgaps (2024; preprint) | Gap-filling | Metabolic models | Hypergraph convolution with attention | Automated gap-filling workflow | [arXiv:2409.13259](https://arxiv.org/abs/2409.13259) |
| Multi-HGNN (Huang, Liang, Lin, Liu; Information Sciences, 2025) | Gap-filling | Metabolic models | Multi-modal node features | Second best in two later comparisons | [DOI 10.1016/j.ins.2025.121960](https://doi.org/10.1016/j.ins.2025.121960) |
| MuSHIN (Communications Biology 9:531, 2026) | Gap-filling | 926 models (108 BiGG, 818 AGORA) and 24 draft models | Direction not used | Up to 17% above the previous best; median F1 93.69% | [PMC13083950](https://pmc.ncbi.nlm.nih.gov/articles/PMC13083950/) |
| HGLMA (Briefings in Bioinformatics 27(3):bbag314, 2026) | Gap-filling | 108 BiGG models | Directional graph network followed by a hypergraph network | Mean AUPRC 0.956 against 0.910 (Multi-HGNN) and 0.861 (CHESHIRE) | [PMC13275026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13275026/) |
| GHCN-SE (Qu and Wang; Metabolites 16(4):258, 2026) | Gap-filling | 108 BiGG models | Graph plus hypergraph convolution | Recovery rates 22.1-35.7% above Multi-HGNN | [PMC13118254](https://pmc.ncbi.nlm.nih.gov/articles/PMC13118254/) |
| FlowGAT (2024) | Gene essentiality | E. coli iML1515 | Graph (Mass Flow Graph) | See section 3 | [PMC10917767](https://pmc.ncbi.nlm.nih.gov/articles/PMC10917767/) |
| HyperGenie (bioRxiv, November 2026; preprint) | Gene essentiality | E. coli iML1515 | Directed hyperedges with flux features | 13% PR-AUC improvement; see section 3 | [DOI](https://doi.org/10.64898/2026.11.15.766798) |
| CytoGem-XAI (Chen, Chen, Xu, Zhang, Gao; bioRxiv 2026; preprint) | Growth prediction with attribution of carbon sources, bottleneck reactions and pathways | 17,400 E. coli growth conditions | Reactions as hyperedges | R² 0.862 against 0.81 for the AMN baseline and 0.62 for FBA | [bioRxiv](https://www.biorxiv.org/content/10.64898/2026.06.05.730334v1.full) |
| DLGNet (2024; preprint) | Reaction classification | Three reaction datasets | Directed | See above | [arXiv:2410.06969](https://arxiv.org/abs/2410.06969) |

- The MuSHIN paper states that graph-based methods were left out of its comparison "due to their inferior performance without using hypergraph representations", and that optimisation-based gap-filling recovers missing reactions poorly compared with learning-based methods. — [PMC13083950](https://pmc.ncbi.nlm.nih.gov/articles/PMC13083950/)

Temporal and dynamic hypergraph networks:

- Behrouz, Hashemi and co-authors, "CAt-Walk: Inductive Hypergraph Learning via Set Walks", NeurIPS 2023. Predicts hyperedges in temporal hypergraphs from set-based walks. — [arXiv:2306.11147](https://arxiv.org/abs/2306.11147)
- Liu, Ma and Li, "Neural Predicting Higher-order Patterns in Temporal Networks", WWW 2022. — [DOI 10.1145/3485447.3512181](https://doi.org/10.1145/3485447.3512181)
- Gracious and Dukkipati, "Dynamic Representation Learning with Temporal Point Processes for Higher-Order Interaction Forecasting", AAAI 2023. — [DOI 10.1609/aaai.v37i6.25939](https://doi.org/10.1609/aaai.v37i6.25939)
- Gracious, Gupta and Dukkipati, "Neural Temporal Point Processes for Forecasting Directional Relations in Evolving Hypergraphs", AAAI 2025. Directed hyperedges; gains of 32% and 41% over pairwise and hyperedge event-forecasting baselines for event-type prediction. — [DOI 10.1609/aaai.v39i16.33856](https://doi.org/10.1609/aaai.v39i16.33856)
- Xu, Zhang, Zhang, Xu and Lin, "Fast and Accurate Temporal Hypergraph Representation for Hyperedge Prediction", KDD 2025. Up to two orders of magnitude faster than baselines, with an average accuracy gain of 5.1%. — [DOI 10.1145/3690624.3709327](https://doi.org/10.1145/3690624.3709327)
- All five model a stream of hyperedges that appear over time (interaction events). None treats a fixed hypergraph whose node or hyperedge signals change over time.

Hierarchical and multi-scale models:

- Combinatorial complexes with a rank function, and their protein, glycan and drug applications, are listed in section 5.
- Wang, Jiang and Qiu, "HMHGT: Hierarchical Multi-Scale Hypergraph Representation for Histopathology Whole Slide Images", IEEE Access (2026). A hierarchy over image regions, unrelated to reaction networks. — [DOI 10.1109/access.2026.3655215](https://doi.org/10.1109/access.2026.3655215)
- Barbiero, Viñas Torné and Liò, "Graph Representation Forecasting of Patient's Medical Conditions: Toward a Digital Twin" (16 September 2021). A graph-network "digital twin" that models the patient's body as a whole. — [PMC8481902](https://pmc.ncbi.nlm.nih.gov/articles/PMC8481902/)

Evidence against a general advantage of hypergraph models:

- Pellegrin, Fesser and Weber: "graph-level architectures applied to hypergraph expansions often outperform hypergraph-level ones, even on inputs that are naturally parametrized as hypergraphs". — [arXiv:2502.09570](https://arxiv.org/abs/2502.09570)
- In the DHG-Bench benchmark, on the largest dataset most hypergraph networks that run "fail to deliver satisfactory predictive performance": only two exceed 60% accuracy (details in section 7). — [arXiv:2508.12244](https://arxiv.org/html/2508.12244v1)

### Inferences
- A metabolic model is a directed hypergraph with edge-dependent vertex weights. The mainstream layers (HGNN, HypergraphConv, UniGNN, AllSet, ED-HNN) would see only which metabolites take part in which reaction. Three low-cost ways to restore the lost information have precedents: two incidence matrices for substrates and products (DSHCNet, HyperGenie), a complex Hermitian Laplacian (GeDi-HNN), or a bipartite metabolite-reaction graph whose edges carry the signed stoichiometric coefficient, which any graph library handles.
- The reported gains from direction on reaction data are large (11.7% recovery, 33% relative F1, 13% PR-AUC), but each comes from the paper proposing the method. The one independent comparison found (Pellegrin et al.) is on other domains and favours graph models on expansions. A bipartite graph baseline is therefore a necessary control in any test.
- Every metabolic application found is supervised with thousands of examples (reactions present or absent, essential or non-essential genes, growth rates). None takes one healthy and one diseased model as input. A neural test on the whole-body models needs either labels from many simulated perturbations or a self-supervised objective.
- For the 180 daily models there is no ready architecture. If the daily models share one topology and differ in bounds and coefficients, the natural encoding is a fixed hypergraph with a 180-step signal per node or hyperedge, handled by a temporal encoder per element or by tracking a descriptor over days. The temporal hypergraph literature does not cover this case.

### Gaps
- No dedicated survey of temporal or dynamic hypergraph neural networks was found; coverage is a section inside general surveys.
- No hierarchical or multi-scale hypergraph or combinatorial-complex model was found for metabolic models of any size, and no graph-learning study of whole-body metabolic models.
- No independent benchmark compares directed hypergraph networks with a bipartite graph network that carries stoichiometric edge features on a metabolic task.
- Not verified: the venues of HyperGCN, ED-HNN, TF-HNN and CoNHD; the authors of DSHCNet, CLOSEgaps, MuSHIN (journal version), HGLMA, GIFFLAR and MolDr; the full author list of CAt-Walk; a 2025 Applied Sciences article on directed higher-order networks seen only in a search snippet.
- The AMN baseline named in the CytoGem-XAI abstract was not researched.

## 7. Practical: which methods can process about 150,000 nodes and 500,000 incidences on a 12 GB GPU within an hour, according to reported benchmarks?

### Takeaway
Published benchmarks at a comparable or larger size (the Trivago hypergraph: 172,738 nodes and 233,202 hyperedges) show that simple and decoupled hypergraph networks train in seconds to minutes within a few gigabytes, while sheaf, energy-based, tensor and several attention-heavy models run out of memory on 24 GB cards. Among training-free descriptors, Forman-type and lower-Ricci curvature take under a second at 47,000-80,000 nodes and exact Ollivier-type curvature does not finish in three hours. No benchmark was run on a 12 GB card, so the fit is inferred.

### Cited Findings
- Reference dataset. The Trivago clicks hypergraph has 172,738 nodes and 233,202 hyperedges; mean hyperedge size 4.1, median 3.0, maximum 86. — [dataset page](https://www.cs.cornell.edu/~arb/data/trivago-clicks/)
- TF-HNN paper, Trivago, on an RTX 3090. Node classification, accuracy and training time: TF-HNN 94.03% in 38.09 s; ED-HNN 48.38% in 143.92 s; Deep-HGNN 84.06% in 3352.35 s. Hyperlink prediction, training time: TF-HNN 484.00 s; ED-HNN 1311.01 s; Deep-HGNN 1873.67 s. — [arXiv:2402.05569](https://arxiv.org/html/2402.05569)
- DHG-Bench (Li, Wang, Zhang, Zhang and Lin, "DHG-Bench: A Comprehensive Benchmark for Deep Hypergraph Learning"; preprint August 2025, with an ICLR 2026 proceedings version), on a 24 GB Quadro RTX 6000, 16 methods. — [arXiv:2508.12244](https://arxiv.org/html/2508.12244v1); [ICLR 2026 PDF](https://proceedings.iclr.cc/paper_files/paper/2026/file/4f25c9511feb3d6496450d68ca21efb9-Paper-Conference.pdf)
  - Datasets include Walmart (88,860 nodes; 69,906 hyperedges), Yelp (50,758; 679,302) and Trivago.
  - Out of memory on Trivago: PhenomNN, SheafHyperGNN, HJRL, DPHGNN, EHNN, T-HyperGNN.
  - Out of memory on Yelp: LEGCN, HyperND, PhenomNN, SheafHyperGNN, HJRL, DPHGNN, T-HyperGNN.
  - TF-HNN on Trivago uses "no more than 1.6 GB of memory and under 30 seconds".
  - On Trivago ten networks run, but "Only TF-HNN (90.79%) and HyperND (87.19%) achieve accuracy above 60%".
  - On Yelp, ED-HNN and EHNN take more than 9 and 23 times the training time of HGNN. The tensor-based T-HyperGNN scales only to the medium-sized DBLP-CA dataset.
  - Clique-expansion GCN and GAT struggle on Yelp and Trivago.
  - Per-method peak memory is shown only in a figure, so I have no numbers beyond those quoted.
- "Ada-HGNN: Adaptive Sampling for Scalable Hypergraph Neural Networks" (2024; preprint; 40 GB A100). On Trivago, older baselines (clique-expansion GCN and GAT, HNHN, HGNN) fit in memory, but SetTransformer, ED-HNN and PhenomNN "can not scale to it"; no conventional method scales to OGBN-MAG (over 700,000 nodes and 1 million hyperedges). — [arXiv:2405.13372](https://arxiv.org/abs/2405.13372); contradicted for ED-HNN on Trivago by [TF-HNN](https://arxiv.org/html/2402.05569) and [DHG-Bench](https://arxiv.org/html/2508.12244v1), which both run it
- Kim et al., "Datasets, tasks, and training methods for large-scale hypergraph learning", Data Mining and Knowledge Discovery (2023). Partition-based contrastive training on a 48 GB GPU: OGBN-MAG (736,389 nodes) uses 2.344 GB at 20.1 s per epoch; AMiner (13.3 million nodes) 10.573 GB; MAG (27.3 million nodes) 23.942 GB. — [DOI 10.1007/s10618-023-00952-6](https://doi.org/10.1007/s10618-023-00952-6); [author PDF](http://dmlab.kaist.ac.kr/~kijungs/papers/pclDAMI2023.pdf)
- Cluster-TNN (preprint): with partitioned batches, a cell-complex network on 19,793 nodes needs 3.7 GB instead of 24.1 GB, and ED-HNN on 48,921 nodes trains in 19.5 s instead of 203.1 s. — [arXiv:2610.12247](https://arxiv.org/abs/2610.12247)
- Sheaf Hypergraph Networks were developed on a 48 GB GPU, with no memory or runtime reported. DSHN runs out of memory on one of its seven real datasets (Roman-empire). — [arXiv:2309.17116](https://arxiv.org/abs/2309.17116); [arXiv:2510.04727](https://arxiv.org/abs/2510.04727)
- Training-free curvature, single-thread CPU: at 47,311 nodes and 83,331 hyperedges, hypergraph Forman curvature takes 93 ms and HLRC 311 ms, and hypergraph Ollivier curvature exceeds 3 h; at 80,198 nodes and 51,888 hyperedges the figures are 56 ms, 326 ms and more than 3 h. — [arXiv:2506.03943](https://arxiv.org/html/2506.03943v1)
- Graph Ollivier-Ricci curvature on 24-96 CPU threads takes between about 4 s (Cora) and 750-900 s (Amazon Computers). — [arXiv:2511.01443](https://arxiv.org/abs/2511.01443)
- Hypergraph Ricci flow took 7,890 s to 31,500 s on the Pubmed hypergraph on an 8-core laptop. — [arXiv:2412.15695](https://arxiv.org/abs/2412.15695)
- Input format of the PyTorch Geometric layer: `hyperedge_index` has one column per incidence. — [documentation](https://pytorch-geometric.readthedocs.io/en/latest/generated/torch_geometric.nn.conv.HypergraphConv.html)

### Inferences
- Size comparison. Trivago has about 233,202 × 4.1 ≈ 0.96 million incidences (my arithmetic). The whole-body model has about 60,000 nodes, 86,000 hyperedges and 0.5 million incidences; as a bipartite graph it has about 146,000 nodes and 0.5 million edges, which matches the "150,000 nodes and 500,000 incidences" of the question. The target is therefore about half of Trivago by incidences.
- Expected to fit 12 GB and finish in minutes: training-free descriptors on CPU (Forman-type and HLRC curvature; PageRank on a factorised flux graph), decoupled models of the TF-HNN type (1.6 GB on Trivago), full-batch HGNN, HNHN, UniGNN and AllSet-type layers through a sparse incidence, and a bipartite graph network with edge features.
- Likely to fit with care: ED-HNN (run on Trivago by two benchmarks, reported as not scaling by a third) and set-transformer variants, with small hidden sizes or partitioned batches.
- Not expected to fit or to finish: SheafHyperGNN, PhenomNN, EHNN, T-HyperGNN, HJRL and DPHGNN (out of memory at this size on 24 GB), DSHN (out of memory on one of its own benchmark datasets), liftings to simplicial or cell complexes, exact Ollivier-type curvature on the whole hypergraph, and Ricci flow.
- Metabolic hypergraphs have small hyperedges (90% of iJR904 reactions have at most three reactants and three products) but hub metabolites of very high degree. Expanding hyperedges into cliques is cheap. The dual view, where a metabolite links all reactions that touch it (line graphs, Mass Flow Graphs), grows with the square of the hub degree and needs hub handling.
- For 180 daily models the natural plan is sequential processing, one model at a time, which multiplies per-model times of seconds by 180 and stays within the budget for the first tier only.

### Gaps
- No benchmark was run on a 12 GB card or on a directed, stoichiometrically weighted hypergraph of this size. All numbers come from 24-48 GB GPUs and undirected benchmarks.
- No timing or memory figure exists for directed hypergraph networks (GeDi-HNN, DLGNet, DSHN, PANDA) at 10^5 nodes.
- Per-method peak memory in DHG-Bench is available only as a figure.
- The benchmark tasks are node classification and hyperlink prediction. Accuracy on them (for example ED-HNN at 48% on Trivago) says nothing about performance on flux-related targets.
- The time to obtain flux solutions for the whole-body models was outside my scope and is not included in any estimate here.

## 8. Synthesis for choosing one application to test: the findings that matter most, and open questions

### Takeaway
The best-supported single test is training-free and flux-aware: a flux-weighted reaction graph compared between healthy and knock-out models has a direct precedent for an inborn error of metabolism, and a Forman-type curvature on the directed hypergraph can add a hypergraph-native geometric descriptor at negligible cost, though its flux-weighted form is unpublished. Neural routes fit the hardware only in their simplest forms and lack both labels and independent evidence of benefit.

### Cited Findings

(a) The eight findings that matter most for choosing one application:

1. A flux-weighted graph with PageRank and community detection is the only verified training-free method already used to compare a wild-type model with an enzyme knock-out for an inborn error of metabolism. It identified reactions whose centrality changed although their flux barely did, and a later review describes this as information that "cannot inferred from FBA alone" (wording as in the source). — [Beguerisse-Díaz et al. 2018](https://www.nature.com/articles/s41540-018-0067-y); [Dusad et al. 2021](https://www.frontiersin.org/articles/10.3389/fbioe.2020.591049/full)
2. Forman-type curvature exists for directed reaction hypergraphs and costs milliseconds at 47,000-80,000 nodes. In its published, unweighted form it mainly ranks currency-metabolite reactions (ADP phosphorylation, ATP hydrolysis). — [Leal et al. 2018/2021](https://arxiv.org/abs/1811.07825); [Yang, Chen, Li 2025](https://arxiv.org/html/2506.03943v1)
3. Ollivier-type curvature measures what a knock-out destroys, namely alternative routes, and has a robustness interpretation backed by disease studies on gene networks. Exact computation timed out after 3 h at 47,311 nodes, and every metabolic use stops near 1,300 hyperedges. — [Leal, Eidi, Jost 2020](https://appliednetsci.springeropen.com/articles/10.1007/s41109-020-00309-8); [Sandhu et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4500997/); [Yang, Chen, Li 2025](https://arxiv.org/html/2506.03943v1); [Sengupta et al. 2025](https://arxiv.org/html/2502.16382v1)
4. For reaction networks S is the divergence, steady-state currents are combinations of cycles, and the formal Hodge-type decompositions on hypergraphs are non-orthogonal and were not applied at genome scale. — [Dal Cengio et al. 2023](https://journals.aps.org/prx/abstract/10.1103/PhysRevX.13.021040); [Hirono et al. 2021](https://arxiv.org/abs/2102.07687)
5. Using direction and the substrate-product split improves learned models on reaction data (recovery at least 11.7% higher; 13% PR-AUC; 33% relative F1; 7% average), while an independent study finds that graph models on expansions "often outperform" hypergraph models, and benchmark authors report higher memory and time for higher-order models. — [DSHCNet](https://pmc.ncbi.nlm.nih.gov/articles/PMC11299038/); [HyperGenie](https://doi.org/10.64898/2026.11.15.766798); [DLGNet](https://arxiv.org/abs/2410.06969); [GeDi-HNN](https://mlanthology.org/tmlr/2024/fiorini2024tmlr-let); contradicted in part by [Pellegrin et al.](https://arxiv.org/abs/2502.09570); cost statement in [TopoBench](https://arxiv.org/html/2406.06642)
6. At a size about twice the target, decoupled and simple hypergraph networks train in under a minute within 1.6 GB, and sheaf, energy-based and tensor models run out of memory on 24 GB. — [DHG-Bench](https://arxiv.org/html/2508.12244v1); [TF-HNN](https://arxiv.org/html/2402.05569); [Trivago dataset](https://www.cs.cornell.edu/~arb/data/trivago-clicks/)
7. Every neural application to metabolic models found is supervised on thousands of labelled reactions, genes or growth conditions from single-cell models. None works from one healthy and one diseased model. — [CHESHIRE](https://pmc.ncbi.nlm.nih.gov/articles/PMC10130184/); [FlowGAT](https://pmc.ncbi.nlm.nih.gov/articles/PMC10917767/); [CytoGem-XAI](https://www.biorxiv.org/content/10.64898/2026.06.05.730334v1.full)
8. For the organ hierarchy and the 180 days there is no ready architecture. Combinatorial complexes encode hierarchy through a rank function but are demonstrated only on proteins and glycans, temporal hypergraph networks model appearing hyperedges, and the main libraries have no directed or stoichiometric hypergraph layer. — [Hajij et al. 2022](https://arxiv.org/abs/2206.00606); [Topotein](https://arxiv.org/abs/2509.03885); [Gracious et al. 2025](https://doi.org/10.1609/aaai.v39i16.33856); [TopoBench repository](https://github.com/geometric-intelligence/TopoBench); [TopoModelX hypergraph module](https://api.github.com/repos/pyt-team/TopoModelX/contents/topomodelx/nn/hypergraph)

### Inferences
- Candidate applications, as I would rank them from the evidence above. The ranking is my judgement.

| Candidate | What it would show | Evidence that it works | Cost at the target scale | Main risk |
|---|---|---|---|---|
| A. Flux-weighted reaction graph with PageRank and communities, healthy against knock-out, summed by pathway and organ and tracked over days | Reactions, pathways and organs whose role changes, including those with small flux change | Direct precedent for an inborn error (finding 1) | CPU, minutes, if PageRank is computed from the sparse factors | Pairwise projection loses multi-way stoichiometry; hub metabolites; choice of flux vector |
| B. Forman-type curvature on the directed hypergraph, weighted by flux | Shift of bottleneck and redundancy per reaction between conditions | Unweighted version shown on E. coli (finding 2); weighted version unpublished | Seconds per model | Dominance of currency metabolites; no reference result to validate against |
| C. Ollivier-type curvature on a sub-network or on a sparse flux graph | Loss of alternative routes around the defect | Interpretation shown on E. coli; robustness reading from gene networks (finding 3) | Infeasible on the whole hypergraph; feasible near 10^3-10^4 hyperedges | Choice of sub-network; runtime |
| D. Cycle-space or Hodge-type decomposition of the flux difference | Which cycles carry the rerouting | Formal framework only (finding 4) | Very large null space | Does not fit a 1-2 hour test |
| E. Directed hypergraph network trained on simulated knock-outs or self-supervised | A learned embedding of disruption | Gains on gap-filling and essentiality in single-cell models (finding 5) | Simple models fit 12 GB (finding 6) | Labels need many flux solutions (finding 7); advantage over a bipartite graph network unproven |
| F. Combinatorial-complex network across metabolite, reaction, pathway and organ | A hierarchical representation | Precedents at molecule scale only (finding 8) | Unknown; needs custom layers | Highest of the six |

- A and B share inputs (S and two flux vectors) and can run in one test: A gives the validated baseline, B adds the hypergraph-native "geometric" descriptor, and the comparison between them shows whether curvature adds anything beyond centrality and flux differences.
- If a neural component is wanted later, findings 5-7 point to a bipartite or two-incidence directed model with curvature or centrality as input features, trained on simulated single-reaction knock-outs, with a bipartite graph network as the control.

### Gaps

(b) Open questions I could not resolve:

- Does a flux-weighted curvature on a directed hypergraph carry information beyond flux differences and beyond centrality on a flux-weighted graph? No source addresses it.
- Which flux vector should represent each condition? The precedent averaged 442 FBA solutions. The cost of obtaining even one solution per daily whole-body model was outside my scope.
- Do the 180 daily models share one topology? If so, every purely topological descriptor is identical across days and only flux-weighted descriptors can show a time course. This must be checked in the models themselves.
- How dense is a Mass Flow Graph at whole-body scale, given hub and blood-compartment metabolites? No published figure exists beyond 3,810 nodes.
- How should currency metabolites be treated in curvature? The 2014-2016 hypernetwork studies kept them and the curvature studies show that they dominate, but no source tests their removal or down-weighting.
- Can the buffering structures of Hirono et al. localise the effect of a knock-out in a constraint-based model? The theory is for kinetic steady states, and I could not read the relevant appendix or the E. coli application.
- Is there any independent benchmark of directed hypergraph networks against a bipartite graph network with stoichiometric edge features? I found none.
- What is the runtime of the Eidi-Jost directed-hypergraph Ollivier curvature? No source reports it and no public implementation was found.
- Which direction does curvature move in disease on higher-order models? Murgas et al. 2022 is internally inconsistent on this, and the other disease studies use undirected gene networks.
- Do TopoModelX (README pinned to torch 2.0.1) and DHG (README "PyTorch >= 1.12.1, < 2.0") install and run on a current PyTorch and CUDA stack? Not tested, since this was web research only.
- Items seen only in search results and not opened: Li et al. 2013 on PageRank with flux; a 2025 Applied Sciences article on directed higher-order networks; the PyTSPL package; a 2016 article on Hodge decomposition of information flow on small-world networks.
