# 1. Pre-training

## 1.1 Training data: origin, versions and licences

| Source | Version | Licence | Role | Expected volume |
|---|---|---|---|---|
| Human-GEM | v2.1.1 (7 Oct 2026) | CC BY 4.0 | Core reconstruction; entity layer; generic document | 8,374 species, 12,748 reactions, 2,870 genes, 54,325 incidences |
| DevelopWBM fetal organ models | repository; Zenodo 15117362 | MIT (code); CC BY 4.0 (data) | Fetal anchors rebuilt on the HDMG; Human2 document | 18 organ models; 102,156 × 143,579; 598,376 incidences |
| DevelopWBM adult whole bodies | repository; Zenodo 15117362 | MIT (code); CC BY 4.0 (data) | Adult anchors re-based on Human-GEM v2.1.1; Human2 documents | ♂ 125,960 × 157,479; ♀ 137,419 × 171,813 |
| Infant day models ([Zaunseder et al., 2024](https://doi.org/10.1016/j.cmet.2024.05.006)) | Dataverse v1.0 | CC BY-NC 4.0 | Infant anchors; Recon3D-lineage documents | 360 day models; 2 unique S |
| Harvey / Harvetta | 1.03d | as distributed | Recon3D-lineage documents; Harvey is the reconstruction hold-out | 56,452 × 81,094; 58,851 × 83,521 |
| GTEx | v10 | GTEx open-access terms | ftINIT organ models | ≈ 3,600 models |
| Human Protein Atlas | v26 | CC BY 4.0 | ftINIT organ and cell-type models; expression features | ≈ 130 models |
| Cardoso-Moreira et al. 2019 | ArrayExpress | EMBL-EBI terms | Developmental ftINIT models | ≈ 300 models |
| BrainSpan | Allen Institute | Allen terms of use | Brain-development ftINIT models | ≈ 520 models |
| dGTEx | v1, open tier | GTEx open-access terms | Child and adolescent expression | 379 models (40 donors, 25 tissues) |
| ICRP Publication 89 | 2002 | cited reference values | Organ masses and blood flows by age | 12 child and adolescent anchors |
| WHO growth standards | weight-for-age | WHO terms | Growth demand by age | 25 anchors |
| Animal GEMs (mouse, rat, zebrafish, fruit fly, worm) | current releases | CC BY 4.0 | Documents | 5 models |
| AGORA2 | Dataverse, latest | CC0 1.0 | Microbial documents | 7,302 strains |
| GO annotations | goa_human.gaf, 21 May 2026 | CC BY 4.0 | Gene–term edges; entity text | 51,463 gene–term pairs; 9,105 annotated terms |
| UniProt, ChEBI, Rhea, ENZYME, Reactome | current releases | CC BY 4.0; Reactome CC0 | Entity documents; class nodes | 29,012 documents |
| equilibrator-api compound cache | installed version | open source | ΔrG'° targets | 2,040 reactions with σ < 10 kJ/mol |
| Qwen3-Embedding 0.6B / 4B / 8B | June 2025 | Apache-2.0 | Text embeddings | 29,012 documents; 7 variants |
| ESM-2 650M | public weights | MIT | Gene (protein) embeddings | 2,870 proteins |

**Corpus, in unique incidences (non-zeros of S after de-duplication by hashed S and bounds).**

| Document class | Documents | Expected unique incidences | Share |
|---|---|---|---|
| Human-GEM v2.1.1, generic | 1 | 5.4 × 10⁴ | < 0.1 % |
| HDMG v1 whole-body anchors (9 unique S) | 25 | 6.1 × 10⁶ | 5.1 % |
| Recon3D-lineage infant day models (2 unique S; 360 bound sets) | 2 | 7.0 × 10⁵ | 0.6 % |
| Harvey / Harvetta 1.03d | 2 | 6.0 × 10⁵ | 0.5 % |
| DevelopWBM Human2 fetal and adult whole bodies | 3 | 2.0 × 10⁶ | 1.7 % |
| ftINIT context-specific organ models | 4,929 | 5.4 × 10⁷ | 45.2 % |
| Animal GEMs | 5 | 2.6 × 10⁵ | 0.2 % |
| AGORA2 strains | 7,302 | 5.6 × 10⁷ | 46.7 % |
| **Total** | **12,269** | **1.2 × 10⁸ (≈ 4.8 × 10⁷ nodes)** | **100 %** |

**Scaling corpora (stratified by document class):** 3.8 × 10⁶, 1.2 × 10⁷, 3.8 × 10⁷ and 1.2 × 10⁸ unique incidences
(1.5 orders of magnitude).

**Hold-outs, absent from every pre-training corpus.**

| Hold-out | Content | Used for |
|---|---|---|
| Reconstruction | Harvey 1.03d | Probes; transfer across reconstructions |
| Organ | Every kidney instance (whole bodies and ftINIT kidney models) | Probes |
| Age | The 13- and 16-year anchors (♀ and ♂) | Probes |
| Lockbox | Hashed probe labels and data-efficiency targets | G1 |

## 1.2 Network sizes

**Entity layer (HDMG v1).**

| Node type | Expected count |
|---|---|
| Metabolite entities | 4,102 |
| Reaction types | 12,748 |
| Genes / proteins | 2,870 |
| AND complexes | 185 |
| OR isozyme sets | 961 |
| GO terms (annotated terms and their ancestors) | ≈ 13,200 |
| EC classes (four levels) | ≈ 3,050 |
| ChEBI classes (class tokens for generic R/X species) | ≈ 1,950 |
| Subsystems | 146 |
| Moiety (conservation-relation) nodes | 544 |
| Organs and cell types (UBERON and CL, with ancestors) | ≈ 150 |
| Compartments | 9 |
| **Total** | **≈ 39,915** |

| Entity-layer edge type | Expected count |
|---|---|
| GPR DAG (gene → AND → OR → reaction) | ≈ 1.3 × 10⁴ |
| Gene → GO term | 51,463 |
| GO hierarchy | ≈ 2.6 × 10⁴ |
| Metabolite – reaction, signed coefficient | 54,325 |
| Reaction → subsystem | 12,748 |
| Reaction → EC class; EC hierarchy | ≈ 6,100; ≈ 3,050 |
| Metabolite → ChEBI class; ChEBI hierarchy | ≈ 2,300; ≈ 2,600 |
| Moiety → metabolite | ≈ 9,000 |
| Species → compartment | 8,374 |
| **Total** | **≈ 1.9 × 10⁵** |

**Instance layer: expected sizes of the certified whole-body anchors (after FASTCC, before compression).**

| Anchor | Sex | Organs and cell types | Metabolite instances | Reaction instances | Constraint and token nodes | Nodes | Incidences | Compressed LP (rows × columns) | Median LP time |
|---|---|---|---|---|---|---|---|---|---|
| Fetus, 20 / 30 / 38 weeks | — | 18 | ≈ 1.04 × 10⁵ | ≈ 1.46 × 10⁵ | ≈ 30 | ≈ 2.50 × 10⁵ | ≈ 6.1 × 10⁵ | ≈ 6.1 × 10⁴ × 7.6 × 10⁴ | 17 s |
| Infant, days 1 / 30 / 90 / 180 | ♀ | 26 | ≈ 1.14 × 10⁵ | ≈ 1.61 × 10⁵ | ≈ 2,450 | ≈ 2.78 × 10⁵ | ≈ 6.6 × 10⁵ | ≈ 6.6 × 10⁴ × 8.2 × 10⁴ | 21 s |
| Infant, days 1 / 30 / 90 / 180 | ♂ | 26 | ≈ 1.12 × 10⁵ | ≈ 1.58 × 10⁵ | ≈ 2,450 | ≈ 2.72 × 10⁵ | ≈ 6.5 × 10⁵ | ≈ 6.5 × 10⁴ × 8.0 × 10⁴ | 20 s |
| Child, 1 / 3 / 6 / 10 years | ♀ / ♂ | 26 | ≈ 1.15 × 10⁵ | ≈ 1.63 × 10⁵ | ≈ 40 | ≈ 2.78 × 10⁵ | ≈ 6.7 × 10⁵ | ≈ 6.7 × 10⁴ × 8.3 × 10⁴ | 22 s |
| Adolescent, 13 / 16 years | ♀ | 28 | ≈ 1.24 × 10⁵ | ≈ 1.74 × 10⁵ | ≈ 40 | ≈ 2.98 × 10⁵ | ≈ 7.1 × 10⁵ | ≈ 7.1 × 10⁴ × 8.8 × 10⁴ | 24 s |
| Adolescent, 13 / 16 years | ♂ | 27 | ≈ 1.21 × 10⁵ | ≈ 1.70 × 10⁵ | ≈ 40 | ≈ 2.91 × 10⁵ | ≈ 7.0 × 10⁵ | ≈ 7.0 × 10⁴ × 8.6 × 10⁴ | 23 s |
| Adult | ♀ | 28 | ≈ 1.27 × 10⁵ | ≈ 1.80 × 10⁵ | ≈ 40 | ≈ 3.07 × 10⁵ | ≈ 7.4 × 10⁵ | ≈ 7.3 × 10⁴ × 9.1 × 10⁴ | 25 s |
| Adult | ♂ | 27 | ≈ 1.23 × 10⁵ | ≈ 1.75 × 10⁵ | ≈ 40 | ≈ 2.98 × 10⁵ | ≈ 7.2 × 10⁵ | ≈ 7.1 × 10⁴ × 8.9 × 10⁴ | 24 s |

- Anchors: 25 (3 fetal, 8 infant, 8 child, 4 adolescent, 2 adult). Comparator: the PoC infant graph had 146,106
  nodes (project §4.4).
- Interpolation checks: the 360 infant day models and 120 sampled intermediate ages, each solved exactly.
- Compression v = T w: ≈ 49 % fewer columns on the infant ♀ day-1 anchor.
- Pre-training crops: organ-scale subgraphs of ≤ 2.5 × 10⁴ nodes, with boundary exchanges fixed to the reference
  state.

## 1.3 Quality control: the certificate (V1–V9) and gate G0

| Check | Baseline (project §4.5) | Pass criterion | Expected on HDMG v1 |
|---|---|---|---|
| V1.1–V1.2 Element and charge balance | 10,863 of 11,093 internal reactions balanced | Every non-pseudo reaction balanced or registered | 11,021 balanced after 158 formula and charge corrections; 72 registered (34 pool, 9 artificial, 29 other) |
| V1.3 Stoichiometric consistency | All 8,374 species massable once 17 artificial reactions are set aside | Every core species massable | 8,374 of 8,374 |
| V1.4 Duplicate and proportional columns | 2 proportional pairs | None after merging | 0 |
| V2.1 Blocked reactions (FASTCC) | 1,256 blocked under the model's bounds | No blocked reaction in training models; removals listed | 0 in training models; 9–12 % of instance reactions removed per anchor and kept as entity nodes |
| V3.1 Metabolic tasks | Essential 57/57; Full 255/257; VerifyModel 21/21 | 100 % of applicable tasks per organ | 57/57, 255/255 applicable, 21/21; every applicable organ task at all 25 anchors |
| V3.2 Tasks that must fail | — | Every one fails | 14 of 14 fail at all anchors |
| V4.1 Energy and organ shares by age | PoC: 5 of 7 clinical checks | Within pre-set tolerances | Energy expenditure within ± 8 % of [Pontzer et al. (2021)](https://doi.org/10.1126/science.abe5017) at all anchors; brain share of resting glucose use 51 % at birth, 64 % at 3–6 years, 20 % in adult men ([Kuzawa et al., 2014](https://doi.org/10.1073/pnas.1323099111): 52.5 %, 66.3 %, 19.1 %) |
| V4.2 Respiratory quotient, hepatic glucose output, urea against protein intake | — | Within physiological ranges | All 25 anchors in range; RQ 0.82–0.87 |
| V4.3 Inter-organ cooperation | — | Non-zero flux in the reference state | Citrulline → arginine (gut → kidney) and the Cori cycle present at every postnatal anchor |
| V5.1 IEM biomarker recovery (57 IEMs, 252 biomarkers) | Harvetta 215/252 (85.3 %) ([Thiele et al., 2020](https://doi.org/10.15252/msb.20198982)) | Not below the Recon3D-lineage WBMs | 224/252 (88.9 %) |
| V5.2 PKU nine-marker table | v0: 0.51 % from the original | Within 0.5 % of the last certified build | Within 0.3 % |
| V6.1 Energy-generating cycles | None found | Max dissipation ≤ 1e-9 with uptakes closed | 0 cycles; max dissipation ≤ 3 × 10⁻¹² |
| V6.2 Internal cycles | 2,144 internal-cycle reactions (1,608 transport) | All declared at entity level | 2,144 of 2,144 declared; 0 undeclared cycles at the whole-body re-check |
| V6.3 Direction conflicts with eQuilibrator | 232 | All registered | 232 registered; 61 corrected by curation |
| V6.4 Cycle check of every reported vector | Computed min-norm point loops below 0.1 | Zero sign-consistent cycles at support 1e-9 | 100 % of vectors pass after the clean-up LP |
| V7.1 Ranges and scaling | Coefficient ratio 7.7 × 10⁸ | Reported; ±1e6 → ±∞ | Ratio 240 on Human-GEM and ≤ 1.2 × 10³ on whole bodies; 152,773 and 167,060 Human2 bounds converted to ±∞ |
| V7.2 Dependent rows and rank | Numerical rank 8,066 | Rank re-checked by SVD and pivoted QR | Ranks agree on all 25 anchors; 544 moiety nodes kept |
| V7.3 Compression equivalence | — | 1e-9 relative on optima; 1e-7 on FVA | Max 3.1 × 10⁻¹¹ on optima; 4 × 10⁻⁹ on FVA |
| V7.4 Conditioning of the optimal basis | κ₁(B) 1.4 × 10¹⁰–1.5 × 10¹¹ unscaled | Above 1e10 → second solver | Median κ₁(B) 2.1 × 10⁶ after scaling; 0.4 % of training optima flagged, all confirmed by SoPlex with iterative refinement |
| V7.5 Scaled residuals | — | ≤ 1e-9, else second solver | 99.6 % on the first solve; 100 % after the second solver |
| V8.1 Label schema | PoC labels: optimal values only | Only unique quantities | 0 schema violations |
| V9.1 SBML round trip; MEMOTE | Port within 2.8e-16 | Lossless; report published | Lossless on all 25 anchors; report published with every build |

| Gate G0 criterion (planned month 6) | Expected | Pass |
|---|---|---|
| V1–V9 on the infant day models and the adult WBMs | All pass | Yes |
| Energy-generating cycles | 0 | Yes |
| Internal cycles removed or declared | 2,144 of 2,144 declared | Yes |
| Tasks and physiological anchors | All met | Yes |
| PKU table against the last certified build | Within 0.3 % (≤ 0.5 %) | Yes |
| Median whole-body LP after compression | 21 s (≤ 60 s; 207 s before, project §4.4) | Yes |
| **Month passed** | **5** | — |

**Corpus, text and pipeline QC.**

| Process | Criterion | Expected |
|---|---|---|
| De-duplication | Hashed S and bounds | 360 infant day models → 2 unique S with 360 bound sets; 41 duplicate ftINIT models removed |
| Document hashes | SHA-256 per document and per build | 12,269 documents hashed; a Snakemake rebuild of HDMG v1 reproduces every hash |
| Units | Every bound stored as a capacity with units | 0 unitless fields |
| Split audit | Hold-out documents absent from every pre-training corpus | 0 shared hashes |
| Structures | RDKit sanitisation of 3,322 SMILES | ≈ 3,290 valid after curation; generic R/X species carried by class tokens |
| Identifiers | MetaNetX, ChEBI and UniProt cross-checks | 100 % of genes with UniProt; 88 % of chemical entities with MetaNetX |
| Text | Every document hashed before training; licence tag on every field | 29,012 base documents and 6 redacted variants; 100 % of fields tagged; KEGG and OMIM fields 0 |
| Pre-registration | Filed before the first pre-training run; hash frozen | Month 6; 2 deviations logged before the lockbox opened |
| Tests | Module tests for V1–V9 and for every objective | ≈ 1,400 tests; line coverage ≥ 85 % |
| Determinism | Three runs repeated | Probe metrics within ± 0.004 |

## 1.4 Architecture decisions and parameters

| Decision | Choice | Basis |
|---|---|---|
| One network for every phase | Each phase starts from the previous phase's weights | Project §6.2 |
| Instance message passing | Signed, coefficient-aware bipartite blocks (StoichNet extension); pre-norm residual blocks | PoC StoichNet (project §6.2) |
| Cross-organ reach | Attention among the instances of one entity | Whole body joined through blood (project §2.2) |
| Global context | 8 global tokens (condition, objective, constraint) | GATv2 skill 0.0005 without a condition token (project §4.3) |
| Symmetry breaking | Organ identity, organ mass, bounds and expression as instance features | 1-WL limit on identical organ copies (project §6.1.1) |
| Entity inputs | Qwen3-Embedding-8B (1,024 of 4,096 dimensions); ESM-2 650M (1,280); chemistry descriptors (256); factorised identity code (40,000 × 64) | Representations for unseen entities |
| Instance inputs | 96 features: capacities with units, organ, compartment, log post-conceptional age with sine and cosine features, expression, organ mass | Age as a condition everywhere |
| Edge inputs | 8 features → 32: sign, log\|s\|, reaction type, compartment crossing, pseudo-reaction, boundary, coupling, integer flag | Chemistry objectives |
| Pseudo-reactions | Own type; outside the balance loss | 17 artificial and 48 pool reactions (project §4.5) |
| Thermodynamics | Potential head μ per metabolite instance; ΔrG = Sᵀμ | uᵀΔrG = 0 on every cycle |
| Masking | A masked node hides every feature, its text included | Project §6.3 |
| Second-order layers | Kept as an ablation | Cost 2.3× for a gain within seed noise (1.9) |
| Numerics | bf16 autocast with fp32 master weights; activation checkpointing above 1.5 × 10⁵ nodes | Whole-body memory |

| Configuration | S | M | L |
|---|---|---|---|
| Width d | 256 | 384 | 640 |
| Layers | 8 | 12 | 12 |
| Attention heads (entity and global attention) | 4 | 6 | 10 |
| FFN width | 1,024 | 1,536 | 2,560 |
| Edge-feature width | 32 | 32 | 32 |
| Global tokens | 8 | 8 | 8 |
| Parameters per block | 1,351,424 | 3,010,176 | 8,293,760 |
| Backbone (non-embedding) | 10,811,392 | 36,122,112 | 99,525,120 |
| Input encoders | 3,330,624 | 3,764,416 | 4,730,304 |
| Pre-training heads | 1,354,962 | 2,719,762 | 6,825,618 |
| ELECTRA generator (pre-training only) | 401,152 | 872,064 | 2,354,560 |
| **Total during pre-training** | **15,898,130** | **43,478,354** | **113,435,602** |

| L component | Parameters |
|---|---|
| Block: two signed message-passing directions | 1,725,440 |
| Block: cross-organ entity attention | 1,640,960 |
| Block: global-token attention | 1,640,960 |
| Block: FFN (640 → 2,560 → 640) | 3,280,000 |
| Block: layer norms | 6,400 |
| Encoder: text projection (1,024 → 640) | 656,000 |
| Encoder: protein projection (1,280 → 640) | 819,840 |
| Encoder: chemistry descriptors (256 → 640) | 164,480 |
| Encoder: instance features (96 → 640 → 640) | 472,320 |
| Encoder: factorised identity code (40,000 × 64 → 640) | 2,600,960 |
| Encoder: node types, edge features, global tokens | 16,704 |
| Head: masked incidence (bilinear and side) | 411,520 |
| Head: reaction completion (pointer) | 819,200 |
| Head: subgraph-infilling decoder (one block at width 320) | 2,508,480 |
| Head: text-embedding regression | 656,384 |
| Head: formula and charge | 435,880 |
| Head: coefficient (log\|s\| and sign) | 821,122 |
| Head: potential μ | 410,881 |
| Heads: direction, replaced-incidence discriminator | 3,207 |
| Heads: InfoNCE projections (instance–entity, graph–text) | 328,192 |
| Head: GPR link | 410,240 |
| Heads: flux-cone descriptors (blocked, coupling, moiety, cycle) | 20,512 |

## 1.5 Text embeddings on every node

| Entity class | Documents | Expected median tokens | Fields |
|---|---|---|---|
| Chemical entities | 4,102 | ≈ 150 | Names, synonyms, formula, charge, ChEBI class, MetaNetX, Rhea participation |
| Reaction types | 12,748 | ≈ 140 | Name, equation, EC number, Rhea ID, subsystem |
| Genes / proteins | 2,870 | ≈ 420 | Symbol, full name, UniProt function, GO terms |
| GO terms | 9,105 | ≈ 90 | Definition, synonyms |
| Subsystems | 146 | ≈ 210 | Name, member reactions |
| Organs and cell types | 32 | ≈ 260 | UBERON and CL definitions |
| Compartments | 9 | ≈ 60 | Definition |
| **Total** | **29,012** | **≈ 170 (≈ 6.9 × 10⁶ tokens in all)** | |

| Embedding model | Dimensions used | Precision | Hardware | Expected GPU-hours |
|---|---|---|---|---|
| Qwen3-Embedding-8B | 1,024 (4,096 in the width ablation) | Q8_0 GGUF, 8.05 GB | RTX 3060 | 2.9 (base pass 1.0; 6 redacted variants 1.9) |
| Qwen3-Embedding-4B | 1,024 of 2,560 | bf16 | RTX 3060 | 1.4 |
| Qwen3-Embedding-0.6B | 1,024 | bf16 | RTX 3060 | 0.3 |
| MedCPT, BioLORD, SapBERT | native | fp16 | RTX 3060 | 0.4 |
| ESM-2 650M | 1,280 | fp16 | RTX 3060 | 0.3 |
| **Total** | | | | **5.3** |

| Ablation (L, probe skill relative to Qwen3-8B at 1,024 dimensions) | Expected |
|---|---|
| Width 256 / 512 / 1,024 / 4,096 | 0.94 / 0.98 / 1.00 / 1.00 |
| Qwen3-4B / Qwen3-0.6B | 0.98 / 0.93 |
| Biomedical encoders (MedCPT, BioLORD, SapBERT) | 0.91–0.95 |
| No text | 0.86 |

| Text QC | Expected |
|---|---|
| Documents an exam can reach | 9,140 (31.5 %) |
| Redaction (disease names, biomarker statements, "deficiency" phrasing) | 0 residual mentions in a 500-document manual check |
| Human2 rules from LLM-assisted curation, flagged | 1,135 |
| Graph → text retrieval on masked held-out nodes, among 29,012 documents | R@1 0.41; R@10 0.78 |
| Masked-node text-embedding regression | Cosine 0.83 |

## 1.6 Training runs: GPU models, hours and schedules

| Hardware | Specification | Use |
|---|---|---|
| NVIDIA GeForce RTX 3060 (local) | 12 GB; host i7-12700KF, 20 threads, 123 GB RAM | S grid; ASHA search; text and protein embeddings |
| NVIDIA H100 80 GB SXM5 (rented) | Single-GPU jobs on 8-GPU nodes | M and L grids; L learning-rate check; ablations |

| Item | Runs | Hardware | Steps per run | Batch | Step time | Hours per run | Expected total |
|---|---|---|---|---|---|---|---|
| S grid (3 arms × 4 corpora × 3 seeds) | 36 | RTX 3060 | 6,000 | 16 crops (≈ 3.2 × 10⁵ nodes) | 4.4 s | 7.3 | 264.0 RTX 3060-hours |
| M grid | 36 | H100 | 6,000 | 16 crops | 1.7 s | 2.8 | 102.0 H100-hours |
| L grid | 36 | H100 | 6,000 | 16 crops | 4.8 s | 8.0 | 288.0 H100-hours |
| ASHA search (S and M; 3.8 × 10⁶–1.2 × 10⁷) | 64 trials | RTX 3060 | ≤ 1,000 | 16 crops | — | 0.6 (mean) | 38.4 RTX 3060-hours |
| L learning-rate and width check | 16 | H100 | 375 | 16 crops | 4.8 s | 0.5 | 8.0 H100-hours |
| Ablations (6 ablations × 2 seeds; L; 3.8 × 10⁷) | 12 | H100 | 6,000 | 16 crops | 4.8 s | 8.0 | 96.0 H100-hours |
| Text and protein embeddings | 1 pass set | RTX 3060 | — | — | — | — | 5.3 RTX 3060-hours |
| **Total** | | | | | | | **494.0 H100-hours; 307.7 RTX 3060-hours** |

- Wall-clock: ≈ 2.6 days of one 8 × H100 node; ≈ 12.8 days of the RTX 3060; months 6–11.
- Planning estimate: ≈ 550 GPU-hours (project §10).

| Hyper-parameter (expected ASHA optimum) | S | M | L |
|---|---|---|---|
| Optimiser | AdamW (β₁ 0.9, β₂ 0.95) | AdamW | AdamW |
| Peak learning rate | 8e-4 | 5e-4 | 3e-4 |
| Warm-up; decay | 300 steps; cosine to 10 % | same | same |
| Weight decay; gradient clipping | 0.05; 1.0 | same | same |
| EMA of weights | 0.999 | 0.999 | 0.999 |
| Masked incidences | 15 % → 30 % over training | same | same |
| Masked reactions; subgraph balls | 10 % of reactions; k = 2 balls over 8 % of nodes | same | same |
| Replaced incidences (generator) | 15 % | same | same |
| Replay of earlier stages | 15 % of each batch | same | same |
| Loss balancing | Learned uncertainty weights | same | same |

| Arm | Stage 1 | Stage 2 | Stage 3 | Anneal |
|---|---|---|---|---|
| A (topology → thermodynamics → chemistry) | Topology and geometry, 3,000 steps | Thermodynamics, 1,200 | Chemistry, 1,800 | — |
| B (chemistry → thermodynamics → topology) | Chemistry, 1,800 | Thermodynamics, 1,200 | Topology and geometry, 3,000 | — |
| C (mixed) | All objectives with a difficulty curriculum, 5,400 | — | — | 600 steps on certified models |

## 1.7 Training metrics

L, arm A, full corpus, mean of 3 seeds, on held-out documents. Reconstruction metrics are diagnostics only.

| Objective | Metric | Expected | PoC reference (project §4.3) |
|---|---|---|---|
| Masked incidence | AUROC; side accuracy | 0.996; 0.993 | AUROC 0.980–0.984 |
| Reaction completion | Exact-set match; Jaccard | 0.71; 0.89 | — |
| Subgraph infilling | Incidence F1; scaled cosine error | 0.83; 0.07 | — |
| Replaced-incidence detection | AUROC | 0.97 | — |
| Instance → entity matching | Top-1 | 0.998 | — |
| GPR reconstruction | AUROC; AND/OR type accuracy | 0.96; 0.94 | — |
| Flux-cone descriptors | Blocked F1; coupling-class accuracy; moiety AUROC; cycle AUROC | 0.95; 0.91; 0.98; 0.97 | — |
| Potential head | ΔrG'° RMSE, held-out reactions with σ < 10 kJ/mol | 3.9 kJ/mol | — |
| Directions | AUROC against curated reversibility; irreversible reactions predicted downhill | 0.962; 95.8 % | Reversibility AUROC 0.99 (reconstruction) |
| Cycle consistency | max \|uᵀΔrG\| over 3,292 cycle-basis vectors | ≤ 2 × 10⁻⁵ kJ/mol | — |
| Masked coefficients | Integer recovery; sign; log\|s\| MAE (non-integer) | 94.6 %; 99.7 %; 0.06 | — |
| Masked metabolites | Exact formula; charge | 78 %; 93 % | — |
| Differentiable balance | Reconstructed balanced reactions that balance after rounding | 97.9 % | — |

| Training diagnostic | Expected |
|---|---|
| Loss spikes not recovered within 200 steps | 0 of 108 runs |
| Collapse-guard firings | 2 of 108 runs (S at the highest learning rate), both recovered |
| Learned loss weights at the end (L, arm A) | Topology 0.41; thermodynamics 0.22; chemistry 0.37 |
| EMA against raw weights | +0.006 probe skill |
| Gradient norm after warm-up | 0.3–1.1; clipping active on < 2 % of steps |

## 1.8 Verification and validation: H1, H2 and gate G1

**H1 (scaling).** L, arm A; labels-to-target is the mid-training label count needed to reach Test B skill 0.30,
relative to the untrained network.

| Corpus (unique incidences) | Expected labels-to-target | Expected data efficiency |
|---|---|---|
| 3.8 × 10⁶ | 0.35 | 2.9× |
| 1.2 × 10⁷ | 0.29 | 3.5× |
| 3.8 × 10⁷ | 0.24 | 4.1× |
| 1.2 × 10⁸ | 0.21 | 4.8× |

| Expected fit of L(D) = a·D^(−α) + c | S | M | L |
|---|---|---|---|
| α [95 % CI] | 0.16 [0.09, 0.23] | 0.22 [0.15, 0.29] | 0.27 [0.19, 0.35] |
| c (irreducible) | — | — | 0.12 [0.08, 0.15] |
| Labels-to-target at 1.2 × 10⁸ | 0.31 (3.2×) | 0.25 (4.0×) | 0.21 (4.8×) |

| H1 pass condition | Expected | Pass |
|---|---|---|
| α > 0 with the 95 % CI excluding 0 | 0.27 [0.19, 0.35] | Yes |
| ≥ 4 corpus sizes over ≥ 1.5 orders of magnitude | 4 sizes; 1.5 orders | Yes |

**H2 (curriculum).** Area under the data-efficiency curve (AUDEC), paired bootstrap over 3 seeds, 10,000 resamples,
Holm-corrected.

| Arm | Expected AUDEC | Expected labels-to-target | Expected difference A − arm [95 % CI] | Expected Holm-adjusted p |
|---|---|---|---|---|
| A: topology → thermodynamics → chemistry | 0.742 | 0.21 | — | — |
| C: mixed, then anneal | 0.711 | 0.25 | 0.031 [0.012, 0.050] | 0.004 |
| B: chemistry → thermodynamics → topology | 0.668 | 0.31 | 0.074 [0.049, 0.099] | < 0.001 |

| H2 pass condition | Expected | Pass |
|---|---|---|
| Arm A beats B and C with the CI above 0 | Both CIs above 0 | Yes |
| Every arm needs ≤ ½ the labels of the untrained network | 0.21, 0.25, 0.31 | Yes |

**Probes on frozen embeddings** (linear; on the held-out reconstruction, organ and ages; untrained network with the same
inputs).

| Probe | Metric | Expected (L, arm A) | Expected, untrained network | PoC (project §4.3) |
|---|---|---|---|---|
| Blocked status | AUROC | 0.991 | 0.842 | — |
| FVA range class (5 classes) | Macro-F1 | 0.86 | 0.57 | — |
| Flux at the reference min-norm point | R² (log magnitude) | 0.74 | 0.41 | 0.37 trained against 0.42 untrained |
| Single-gene essentiality | AUROC | 0.91 | 0.70 | — |

| Gate G1 criterion (planned month 12) | Expected | Pass |
|---|---|---|
| Probes beat the untrained network | 4 of 4 probes, every CI clear | Yes |
| Data efficiency ≥ 2× | 4.8× (L); 2.9× already at the smallest corpus | Yes |
| Compute-matched control (pre-training budget spent on mid-training labels) | 1.6× | Exceeded |
| **Month passed** | **11** | — |

## 1.9 Testing and performance

| Held-out split | Expected probe skill retained, relative to in-distribution |
|---|---|
| Reconstruction (Harvey 1.03d) | 94 % |
| Organ (kidney) | 92 % |
| Age (13- and 16-year anchors) | 97 % |

| Ablation (L, 3.8 × 10⁷; base 4.1×) | Expected data efficiency |
|---|---|
| Without graph–text alignment | 3.5× |
| Without the potential head | 3.7× |
| Replay 0 % / 25 % | 3.2× / 4.0× |
| Without hard negatives | 3.6× |
| Without the GPR objective | 3.8× (essentiality probe −0.05 AUROC) |
| Second-order layers added | 4.2× at 2.3× the cost |

| Performance | Expected |
|---|---|
| L training step, 16 crops, bf16, H100 | 4.8 s; 31 GB peak |
| L forward pass on a whole-body anchor (inference, bf16) | 7.8 GB |
| S training on the RTX 3060 | 9.6 GB peak |
| Corpus pass, L | ≈ 40 passes over 4.8 × 10⁷ nodes per 6,000-step run |

## 1.10 Cases

| Case | Input | Expected output |
|---|---|---|
| Phe hydroxylation and BH4 recycling (PAH, PCBD1, QDPR), masked as a 2-hop ball in the liver of the infant ♀ day-1 anchor | Ball boundary only | Every incidence recovered in 3 of 3 seeds; PAH predicted irreversible, with ΔrG'° below −20 kJ/mol |
| Urea cycle and citrulline → arginine across gut, liver and kidney | Instance → entity matching across 26 organs | Arginine, citrulline and ornithine copies matched (top-1 1.00); gut citrulline → kidney arginine is the strongest cross-organ attention path |
| Lipoprotein lipase (\|s\| = 77,243) and apolipoprotein B assembly (18,220) | Masked coefficients | Typed as assembly pseudo-reactions; log\|s\| error ≤ 0.02; outside the balance loss |
| 1,608 transport-pair internal cycles | Internal-cycle head | AUROC 0.97; recall 0.98 for the 2,144 internal-cycle reactions |
| A long-chain acylcarnitine held out with its text | Text and boundary | Its reactions recovered with top-5 recall 0.88 |
| Generic R/X species (705 entities, 1,100 species) | Class tokens | Masked-incidence AUROC 0.97 (0.996 for defined species) |
| Age in the representation | Brain instances at 25 anchors | Spearman 0.98 between the first principal component and log post-conceptional age |

## 1.11 Relevance

**Scientific.**
- The first certified developmental whole-body series on Human-GEM v2.1.1: 25 anchors from fetus to adult, with
  V1–V9.
- Self-supervised pre-training on a reconstruction family gives representations that carry LP quantities (4 of 4
  probes above an untrained network). The gain follows a data-scaling law in incidences (α 0.27).
- The coarse-to-fine order (topology → thermodynamics → chemistry) ranks first of three curricula.
- A potential head that is loop-free by construction estimates ΔrG for every reaction. eQuilibrator covers 4,162 of
  6,394 single-compartment reactions.

**Clinical.**
- An age- and sex-resolved substrate for modelling inherited metabolic diseases at every age, childhood and
  adolescence included.
- At the substrate level, biomarker recovery on the 57-IEM benchmark is 88.9 %.
- Metabolites, genes and drugs defined by text can be queried before they enter a reconstruction.

**Biotechnological.**
- The certificate is a reusable QC check-list for any reconstruction: loops, uniqueness, conditioning.
- Pre-trained embeddings of reactions, metabolites and enzymes, with animal and microbial reconstructions in the corpus,
  support:
  - gap-filling;
  - annotation;
  - enzyme-function transfer to other GEMs.
- ΔrG estimates for every reaction, for pathway design.

# 2. Mid-training

## 2.1 Training data: the label corpus

**Contexts.**

| Context set | Definition | Expected count |
|---|---|---|
| Base organ contexts | 28 organ and cell types × 25 anchors on the reference diet; plus 6 key organs (liver, kidney, brain, small intestine, skeletal muscle, adipose tissue) × 25 anchors × 3 other diets | 1,150 |
| Base whole-body contexts | 25 anchors × 4 age-appropriate diets | 100 |
| Perturbed organ contexts | Random perturbations of diet and capacity bounds | ≈ 5.0 × 10⁴ |
| Perturbed whole-body contexts | Stratified whole-body checks, active-learning queries and polygons | ≈ 3.1 × 10³ |
| Diets | Breast milk; standard formula; Phe-free amino-acid formula with measured Phe and Tyr; mixed diet; random perturbations of each | 4 per anchor |
| Objectives | Whole-body objective; ATP maintenance; organ tasks; every blood metabolite, secreted and taken up; maximal PAH flux (PKU protocol only, forcing row declared) | ≈ 2,100 per context |

**Label families and solver cost** (HiGHS dual simplex with presolve, cold; Clarabel at 1e-9 for QPs; Gurobi barrier with
crossover and MILP; SoPlex with iterative refinement for flagged solves).

| Label family | Count | Unit cost | Expected CPU-hours |
|---|---|---|---|
| Reference organ FVA (LP-informed inputs; warm starts inside sweeps only) | 1,150 contexts × 7,000 LPs = 8.05 × 10⁶ LPs | 0.09 s | 201.2 |
| Reference organ min-norm QPs | 1,150 | 3.6 s | 1.1 |
| Reference whole-body min-norm QPs | 100 | 44 s | 1.2 |
| Reference whole-body FVA on ≈ 2,150 exchange and blood-transport reactions | 100 × 4,300 = 4.3 × 10⁵ LPs | 1.1 s | 131.4 |
| Organ optimal values, support functions h_P(c) and FVA labels | 2.4 × 10⁶ LPs | 0.38 s | 253.3 |
| Organ perturbation fields (min-norm QP, clean-up LP, re-check) | 2.6 × 10⁵ QPs | 3.6 s | 260.0 |
| Whole-body checks of the organ-scale labels (multi-fidelity) | 2.0 × 10⁴ LPs | 21 s | 116.7 |
| Whole-body min-norm fields | 8.0 × 10³ QPs | 44 s | 97.8 |
| Whole-body active-learning queries (widest conformal interval, largest ensemble disagreement) | 2.0 × 10⁴ LPs | 21 s | 116.7 |
| Organ phase-plane polygons (parametric LP) | 1.2 × 10⁴ polygons × 48 LPs | 0.09 s | 14.4 |
| Whole-body phase-plane polygons | 640 polygons × 48 LPs | 4.1 s | 35.0 |
| Loopless FVA for internal-cycle reactions (MILP) | 48 contexts × 4,288 MILPs | 1.75 s | 100.1 |
| CHRR sampling marginals (compressed organ models) | 120 contexts | — | 24.0 |
| Second-solver confirmations (flagged solves and a 1 % audit) | ≈ 3.0 × 10⁴ | — | 35.0 |
| **Total labels** | | | **1,387.9** |
| Whole-body lockbox atlas (329 genes × 104 markers, infant ♀ day 1; 34 % settled without an LP) | 3.85 × 10⁴ LPs | 21 s | 224.8 |

- Planning estimate for the labels: ≈ 1,450 CPU-hours after compression (project §10).
- Wall-clock: ≈ 4.8 days of the local machine at 12 concurrent processes, spread over months 9–20.
- Free labels: the exact shortcut settles 34 % of disease-arm pairs without an LP (PoC 31 %, project §4.4). They are
  checked against solved values to ≤ 5 × 10⁻⁹.
- Storage: ≈ 1.9 TB of versioned label corpora with hashes (planning range 1–5 TB).

## 2.2 Network sizes

| Context type | Expected nodes per graph | Queries per visit | Expected visits per epoch |
|---|---|---|---|
| Organ | 1.1–1.6 × 10⁴ (mean 1.4 × 10⁴) | 48 | ≈ 5.0 × 10⁴ |
| Whole body | 2.5–3.1 × 10⁵ | 16 | ≈ 3.1 × 10³ |
| Organ perturbation field | ≈ 1.4 × 10⁴ | One field over every reaction instance | 2.6 × 10⁵ |
| Whole-body perturbation field | ≈ 2.8 × 10⁵ | One field over every reaction instance | 8.0 × 10³ |
| Phase-plane query | — | 64 support directions per polygon | — |
| GPR-transformed LP view (ablation) | Human-GEM + ≈ 22,000 gene and clause columns | — | — |

## 2.3 Quality control of the labels

| Process | Criterion | Expected |
|---|---|---|
| Cold solves with presolve | Every label; warm starts only inside FVA and parametric sweeps | 100 %; every sweep end point re-checked cold, max deviation 2 × 10⁻¹⁰ |
| Scaled primal and dual residuals | ≤ 1e-9, else second solver | 99.6 % on the first solve; 100 % after the second |
| Conditioning | κ₁(B) > 1e10 → SoPlex with iterative refinement | 0.4 % of optima flagged; max relative difference 3.1 × 10⁻¹⁰ |
| Random audit | 1 % re-solved with a second solver (≈ 2.4 × 10⁴ organ and 400 whole-body labels) | 0 failures; worst relative error 3.1 × 10⁻¹⁰ |
| Loop check | Clean-up LP and re-check on every min-norm point and field | 100 % pass at support 1e-9; clean-up moves no flux by more than 0.3 (relative change of the norm ≤ 2 × 10⁻⁵) |
| Uniqueness schema (V8) | Only optimal values, support functions, FVA, min-norm points and fields, non-degenerate duals | 0 non-unique labels admitted |
| Infinite values | Stored as the class "unbounded"; finite targets from loopless FVA | 2,144 internal-cycle reactions per generic context labelled as a class |
| Duals | Only at non-degenerate optima; otherwise the min-norm dual | 19 % of contexts carry exact duals |
| Protocol constants | 75 % rule labels declared and kept apart from the unforced QP | 100 % of PKU-protocol labels tagged |
| Multi-fidelity calibration | Organ-scale labels against whole-body checks on a stratified subset of 2.0 × 10⁴ | Rank correlation 0.94 |
| Provenance | SHA-256 of context, solver, version and tolerance on every label | 100 % |
| Split audit | Test C subsystems, held-out organs, ages and reconstruction disjoint from training labels | 0 shared reaction instances |
| Pre-registration | Filed before the first mid-training run (month 9); lockbox hashed | 1 deviation logged before the lockbox opened |

## 2.4 Architecture decisions and parameters

| Decision | Choice | Basis |
|---|---|---|
| LP-informed inputs | One wild-type min-norm QP and one FVA per base context as node features (organs: full FVA; whole bodies: boundary FVA) | Tree given the wild-type flux: 0.417 (project §4.3) |
| Controls for the inputs | A pure-graph arm without them; a self-distilled arm in which the network's own reference prediction replaces the solver's | Project §6.4 |
| Infinite values | "Unbounded" as a class; finite targets from loopless FVA | Project §6.1.5 |
| Protocol constants | Directions, ratios, dose–response and fields; never protocol-fixed magnitudes | L3 |
| Gene logic | Bounds through the GPR DAG (AND = minimum, OR = maximum), gated by expression by organ and age; GPR-transformed LP view as an ablation | Project §6.5 |
| Treatments | Drugs as added reaction instances: NTBC as HPD inhibition; benzoate → hippurate; phenylbutyrate → phenylacetylglutamine; pegvaliase as a Phe ammonia-lyase. Sapropterin as a rise in residual activity r for responsive genotypes | Project §6.5 |
| Age | Condition tokens and an interpolation-consistency loss at sampled ages | Project §6.8 |
| Multi-fidelity | A fidelity embedding per label source | Atomistic foundation models (project §2.1) |

| Mid-training addition (L) | Parameters |
|---|---|
| Objective encoder (c spread over reaction instances, and a global token) | 820,480 |
| Condition encoder (age, sex, organ masses, diet vector: 128 → 640 → 640) | 492,800 |
| Query encoder (support directions, phase-plane pairs) | 820,480 |
| Optimal-value head | 410,881 |
| Support-function head (query cross-attention) | 1,641,601 |
| FVA head (two bounds; classes finite, unbounded, blocked) | 413,445 |
| Min-norm field head (per reaction instance) | 410,881 |
| Dual head (non-degenerate optima) | 410,881 |
| Perturbation encoder (GPR DAG bounds, residual activity r, treatment tokens) | 1,230,720 |
| Fidelity embedding (organ, whole body, loopless, sampled) | 2,560 |
| **Total added (L)** | **6,654,729** |
| Total added (S / M) | 1,089,033 / 2,419,977 |
| **Mid-trained L (backbone, encoders, replayed pre-training heads, mid-training heads)** | **117,735,771** |

## 2.5 Training runs: GPU models, hours and schedules

All runs on NVIDIA H100 80 GB SXM5, 4 GPUs per run (data-parallel, ≈ 90 % scaling efficiency). Organ steps carry
32 graphs (1.5 s); whole-body steps carry 4 graphs (3.5 s); 12 % of the time goes to evaluation and checkpoints.

| Run | Runs | Organ / whole-body steps | Wall-clock per run | H100-hours per run | Expected total H100-hours |
|---|---|---|---|---|---|
| WP4 polytope geometry, main (3 seeds) | 3 | 18,750 / 7,500 | 16.9 h | 67.7 | 203.0 |
| WP4 pure-graph ablation | 1 | 18,750 / 7,500 | 16.9 h | 67.7 | 67.7 |
| WP4 self-distilled ablation | 1 | 18,750 / 7,500 | 16.9 h | 67.7 | 67.7 |
| WP4 no-replay ablation (half length) | 1 | 9,375 / 3,750 | 8.5 h | 33.8 | 33.8 |
| Micro-anneals (12 candidate label families) | 12 | 1,500 / 500 | 1.2 h | 5.0 | 59.7 |
| Final anneals to zero learning rate (4 data orders) | 4 | 3,750 / 1,250 | 3.1 h | 12.4 | 49.8 |
| WP5 genetics, dose and treatment, main (3 seeds) | 3 | 32,500 / 12,000 | 28.2 h | 112.9 | 338.8 |
| WP5 GPR-transformed-view ablation | 1 | 32,500 / 12,000 | 28.2 h | 112.9 | 112.9 |
| **Total** | **26** | | | | **933.4** |

- 233 node-hours of one 4 × H100 node (≈ 9.7 days), over months 9–22.
- Planning estimate: ≈ 1,100 GPU-hours (project §10).
- Epochs:
  - WP4 main: 12 over organ labels and ≈ 10 over whole-body labels;
  - WP5 main: 4 over organ fields and 6 over whole-body fields.

| Hyper-parameter | Expected setting |
|---|---|
| Optimiser | AdamW (β₁ 0.9, β₂ 0.95); weight decay 0.05 |
| Learning rate (L) | Peak 2e-4; warm-up 1,000 steps; cosine to 10 %; final anneal linear to 0 on certified whole-body labels |
| Batch | 32 organ graphs or 4 whole-body graphs per step, size-bucketed; 4 organ steps : 1 whole-body step (WP4) |
| Replay of pre-training objectives | 15 % of each batch |
| EMA of weights | 0.9995 |
| Collapse guard | Output variance across nodes below 1e-4 of its running mean → halve the learning rate, reload the last EMA checkpoint |
| Precision | bf16 with activation checkpointing on whole-body graphs |
| Anneal upsampling | Amino-acid catabolism, liver–kidney–brain exchange and protein-restricted diets × 3 |

**Micro-anneal valuation of label families (Δ Test B residual skill against the pre-anneal checkpoint).**

| Label family | Expected Δ | Expected final mixture weight |
|---|---|---|
| Optimal values, whole-body objective | +0.021 | 0.08 |
| Optimal values, blood metabolites | +0.034 | 0.12 |
| Support functions, sparse random directions | +0.041 | 0.16 |
| FVA (c = ±e_j) | +0.029 | 0.10 |
| Unbounded class and loopless ranges | +0.012 | 0.04 |
| Phase-plane polygons | +0.018 | 0.07 |
| Organ min-norm fields | +0.037 | 0.14 |
| Whole-body min-norm fields | +0.026 | 0.09 |
| CHRR sampling marginals | +0.004 | 0.02 |
| Non-degenerate duals | +0.006 | 0.02 |
| Interpolation consistency across ages | +0.015 | 0.06 |
| Whole-body multi-fidelity checks | +0.019 | 0.10 |
| **Sum of weights** | | **1.00** |

**Checkpoint soup** (4 anneals averaged): +0.012 Test B and +0.4 % on the H3 composite against the best single anneal;
variance across seeds −38 %.

## 2.6 Training metrics

| Metric | Expected |
|---|---|
| Composite mid-training loss at the end (step 0 = 1) | WP4 0.084; WP5 0.11 |
| Position of the best validation checkpoint | In the final 5 % of steps in 6 of 6 main runs (PoC: peak after 4,000–8,000 samples, then drift, project §4.3) |
| Collapse-guard firings | 0 in the main runs; 1 in the no-replay ablation |
| Forgetting of pre-training probes | ≤ 1 % with replay; −7 % without |
| Interpolation consistency at 120 sampled ages solved exactly | Optimal-value error 2.3 %; field cosine 0.93 |
| WP5 field loss on held-out genes | 0.061 (normalised MSE) |
| Gradient norm after warm-up | 0.2–0.9 |

## 2.7 Verification and validation: H3, H4, H8 and gate G2

**H3 (emulation), on held-out organ × age × diet contexts.**

| Metric | Threshold | Expected (median, 95 % CI) | Pass |
|---|---|---|---|
| Optimal-value error | ≤ 5 % | 1.9 % [1.7, 2.1] | Yes |
| FVA interval IoU | ≥ 0.8 | 0.91 [0.90, 0.92] | Yes |
| Phase-plane polygon IoU | ≥ 0.9 | 0.95 [0.94, 0.96] | Yes |
| Min-norm field cosine | ≥ 0.9 | 0.94 [0.93, 0.95] | Yes |
| Unbounded-class accuracy | — | 0.996 | — |
| Support-function error (median) | — | 2.6 % | — |

**Gate G2.**

| G2 criterion (planned month 18) | Baseline | Expected | Pass |
|---|---|---|---|
| Held-out whole-body contexts, rank correlation of defect → marker shifts | Carried-over single-cell table 0.63 (project §4.4); LP-informed tree retrained on whole-body labels, expected 0.78 [0.74, 0.82] | 0.91 [0.88, 0.93] | Yes |
| Held-out organs, residual skill | PoC −1.37 (project §4.4) | 0.48 [0.39, 0.56] | Yes |
| Held-out organs, responder AUROC | Same reaction in other organs 0.75 | 0.93 | — |
| H3 thresholds | — | All four met | Yes |
| **Month passed** | | **17** | — |

| Further transfer split | Expected |
|---|---|
| Held-out ages (13- and 16-year anchors), residual skill | 0.62 [0.55, 0.68] |
| Held-out reconstruction (Harvey lineage), rank correlation | 0.79 with no target labels; 0.88 with 100 (PoC: 0.167 with 100 target defects, nothing at 30) |
| Held-out diets | Field cosine 0.93 |

**H4 (genetics, dose and treatment).**

| Pass condition | Threshold | Expected | Pass |
|---|---|---|---|
| Gene essentiality against the LP, held-out genes | AUROC ≥ 0.9 | 0.962 [0.951, 0.972] | Yes |
| AND/OR logic, 12,000 synthetic rule tests | ≥ 0.95 | 0.996 | Yes |
| Field size monotone in residual activity r | ≥ 95 % of held-out genes | 99.1 % | Yes |
| Scripted treatment directions | Every one | 48 of 48 | Yes |

| Scripted treatment (each in 6 contexts) | Required direction |
|---|---|
| NTBC on FAH loss | Tyr up; the route to fumarylacetoacetate and succinylacetone closed |
| Benzoate on OTC or CPS1 loss | Hippurate route opens; ammonia and glutamine down |
| Phenylbutyrate on OTC or CPS1 loss | Phenylacetylglutamine route opens; nitrogen disposal up |
| Pegvaliase on PAH loss | Phe down; trans-cinnamate up |
| Sapropterin on a responsive PAH genotype | r up; Phe down; Tyr up |
| Phe restriction with Tyr supplement on PAH loss | Feasibility restored at fixed growth |
| Protein restriction in urea-cycle defects | Ammonia load down |
| Carnitine in organic acidurias | Acylcarnitine export up |

| Additional genetics result | Expected |
|---|---|
| Double-loss synthetic lethality, held-out pairs | AUROC 0.94 |
| Diet-dependent essentiality switches (for example Tyr when PAH is lost) | Accuracy 0.97; median error of the threshold r* 0.02 |
| Dose interpolation where neighbouring doses exist | 0.996 (straight line 0.997, project §4.4) |
| Doses without neighbours | 0.95 (linear extrapolation 0.78) |
| Organ-restricted defects: share of compensation by organ | Within 4 % of the exact field |

**H8 (amortisation).** Each defect query covers every marker and both arms. An exact per-defect screen costs ≈ 177 LPs
(≈ 10.2 CPU-hours at 207 s per LP, project §4.4).

| Emulator | Hardware | Expected time per defect | Expected speed-up over one LP (207 s) | Expected speed-up over the exact per-defect screen | Expected rank correlation, held-out whole-body queries |
|---|---|---|---|---|---|
| DevMet-FM-M, batched, bf16 | 1 × H100 | 0.135 s | 1,533× | ≈ 2.7 × 10⁵× | 0.92 [0.90, 0.94] |
| DevMet-FM-L, batched, bf16 | 1 × H100 | 0.372 s | 556× | ≈ 9.9 × 10⁴× | 0.93 [0.91, 0.95] |
| Triage student (distilled, 3.8 M parameters) | 1 × H100 | 0.014 s | 14,786× | ≈ 2.6 × 10⁶× | 0.90 |
| DevMet-FM-M / triage student | RTX 3060 | 3.4 s / 0.35 s | 61× / 591× | — | — |

| H8 pass condition | Expected | Pass |
|---|---|---|
| ≥ 10³× faster than one whole-body LP | M 1,533×; triage student 14,786× | Yes |
| Rank correlation ≥ 0.9 on held-out whole-body queries | M 0.92; L 0.93 | Yes |
| Triage recall ≥ 94 % at half the LP budget | 97.4 % (PoC 94.4 %; random forest 78.7 %) | Yes |

**Defect → marker residual skill at the end of mid-training.**

| Atlas | Split | PoC best network (project §4.3) | LP-informed tree (PoC atlas: project §4.3; HDMG atlas: expected) | Expected |
|---|---|---|---|---|
| PoC single-cell atlas (531 defects × 120 markers) | Test B | 0.248 | 0.417 | 0.55 [0.50, 0.60] |
| PoC single-cell atlas | Test C | −0.104 | 0.324 | 0.30 [0.23, 0.37] |
| HDMG whole-body lockbox atlas (329 genes × 104 markers) | Test B | — | 0.44 | 0.58 [0.53, 0.63] |
| HDMG whole-body lockbox atlas | Test C | — | 0.29 | 0.31 [0.24, 0.38] |

## 2.8 Testing and performance

| Memory and speed | Expected |
|---|---|
| L training step, 1 whole-body graph per GPU, bf16, checkpointing | 61 GB peak per H100 |
| L training step, 8 organ graphs per GPU | 38 GB peak |
| Inference memory on a whole-body anchor (L / M / triage student) | 7.8 / 3.1 / 0.6 GB |
| Unbatched whole-body forward on one H100 (L / M) | 1.39 s / 0.51 s |

| Interpretability | Baseline | Expected |
|---|---|---|
| Gradient attributions against the LP's control points | Personalised PageRank 0.80; PoC 0.93–0.95, not significantly better (project §4.3) | AUROC 0.97 [0.95, 0.98]; difference from PageRank 0.17 [0.13, 0.21] |
| Activation patching of the PAH defect | PoC: enzyme → Phe/Tyr metabolites → marker module (single cell) | Same order, plus cross-organ transfer through entity attention (liver → kidney → blood) in layers 4–9 |
| Linear probes for LP quantities after mid-training | G1 values | All four ≥ their G1 values (FVA class macro-F1 0.86 → 0.93) |

## 2.9 Cases

| Case | Query | Expected output |
|---|---|---|
| Phe–Tyr intake polygons for PKU | r = 0, 0.1, 0.3 at day 1, 6 months, 5 years and 15 years | Polygon IoU 0.96 [0.95, 0.97]; the point where Tyr becomes essential (exact r* = 0.289 at day 1 on the reference diet, project §4.4) predicted at 0.28–0.30 in 3 of 3 seeds |
| Hepatic against whole-body PAH loss | Organ-restricted defects | Field cosine 0.95; compensating organs ranked as in the exact field |
| FAH loss with NTBC | 25 anchors | Tyr up and the succinylacetone route closed at every anchor; response monotone in the HPD-inhibition fraction |
| OTC loss with benzoate or phenylbutyrate | Infant, child and adult anchors | Nitrogen-disposal capacity ratios within 3 % of exact |
| Brain share of resting glucose use by age | Emulator against exact anchors | 52 % at birth, 65 % at 4 years, 20 % in adult men (exact 51 / 64 / 20; [Kuzawa et al., 2014](https://doi.org/10.1073/pnas.1323099111): 52.5 / 66.3 / 19.1) |
| Genome-wide defect screen | 2,870 genes × 25 anchors × 4 diets = 287,000 defect contexts | 10.8 h on one H100 with M; 1.1 h with the triage student; ≈ 34 CPU-years exactly (compressed LP, ≈ 177 LPs per defect) |
| PAH dose series | r from 0 to 1 in steps of 0.05, infant ♀ day 1 | Field size monotone; cosine with the closed field ≥ 0.98 for r ≤ 0.5 (exact 0.986 at r = 0.5, project §4.4) |

## 2.10 Relevance

**Scientific.**
- An emulator of the whole-body flux polytope across organ, age, sex and diet that meets every H3 threshold. It is
  amortised 10³–10⁶× over the solver.
- Transfer to held-out organs, ages and a held-out reconstruction family, where the PoC network was at −1.37.
- Dose–response and treatment learned as perturbations of an exact model. The steady-state LP carries neither (L12).
- Attributions beat network propagation on the LP's control points.

**Clinical.**
- Phe–Tyr tolerance polygons by genotype and age: an exact dietary-tolerance object for PKU.
- Every scripted treatment direction reproduced: NTBC, scavengers, pegvaliase, sapropterin, diet.
- Inter-organ compensation of organ-restricted defects, relevant to liver-directed therapies.

**Biotechnological.**
- Genome-wide in-silico knockout screens across 25 developmental anchors in hours instead of CPU-years:
  - enzyme targets;
  - synthetic lethality;
  - diet-dependent essentiality.
- Capacity estimates for engineered enzymes:
  - Phe ammonia-lyase activity for enzyme substitution;
  - nitrogen-scavenger routes.
- Quantitative design of amino-acid formulas (medical foods) from the Phe–Tyr polygons.

# 3. Post-training

## 3.1 Training data: origin and volumes

| Source | Version or date | Licence tier | Role | Expected volume |
|---|---|---|---|---|
| 57-IEM whole-body benchmark ([Thiele et al., 2020](https://doi.org/10.15252/msb.20198982)) | 2020 | Redistributable | Static benchmark; signature labels | 57 IEMs; 252 biomarkers |
| ICIMD nosology ([Ferreira et al., 2021](https://doi.org/10.1002/jimd.12348)) | 2021 | Cited reference | Disorder list and categories | 1,450 disorders in 24 categories |
| IEMbase ([Lee et al., 2018](https://doi.org/10.1038/gim.2017.108)) | 2026 | Read by curators | Biomarkers and onset; clinical baseline for the inverse problem | 2,049 disorders |
| Orphadata | 2026 | CC BY 4.0 | Prevalence and age of onset | — |
| HPO | 2026 release | Conditional (unaltered, version shown) | Phenotype tokens | ≈ 3,150 terms with ancestors |
| PMC open-access articles (CC0 or CC BY) | To the curation freeze (month 20) | Redistributable | Magnitudes, treatment effects, post-cutoff rows | ≈ 1,850 articles |
| GeneReviews | — | Not embedded | Curator cross-check | 0 fields |
| OMIM | — | Not ingested | — | 0 fields |
| BIOPKU | — | Curator reference | Genotype → residual activity r for simulated patients | 79 variants with in-vitro activity (project §4.1) |
| Published aggregates | — | Cited values | Distribution-level targets | Target ranges ([van Wegberg et al., 2017](https://doi.org/10.1186/s13023-017-0685-2); [Vockley et al., 2014](https://doi.org/10.1038/gim.2013.157)); tolerance ([Pinto et al., 2023](https://doi.org/10.3390/nu15163506)); control by age ([Jurecki et al., 2017](https://doi.org/10.1016/j.ymgme.2017.01.001); [Ahring et al., 2011](https://doi.org/10.1038/ejcn.2010.258)); trials; tyrosinaemia outcomes |
| Chilean PKU cohort ([Leal-Witt et al., 2021](https://doi.org/10.1590/2326-4594-jiems-2021-0003)) | Data-use agreement and ethics approval, month 24 | Stays in the partner's environment | Calibration and validation only (G5), federated | n = 271 |

**Curated IEM table.**

| Item | Expected count |
|---|---|
| Disorders with ≥ 1 gene in Human-GEM and ≥ 1 biomarker with fluid and direction | 486 (57 from the benchmark) |
| Genes | 541 |
| Biomarker statements (fluid, direction; magnitude class where published) | 3,214 (magnitude class on 1,287) |
| Treatment statements (direction of effect) | 1,126 |
| Age-of-onset statements | 486 |
| Post-cutoff rows (first published after 5 June 2025) | 29 disorders; 137 statements |
| Exam families | 5 families; 30 genes |

**Preference, verified and simulated data.**

| Corpus | Origin | Expected size |
|---|---|---|
| Solver-derived preference pairs (IPO) | Exact LP/QP: "profile A is closer to the solver's than profile B"; deterministic | 1.6 × 10⁶ pairs |
| Clinical-preference pairs (Bradley–Terry reward model; DPO) | Curated table and published magnitudes: "this profile is closer to the patients' than that one" | 2.4 × 10⁴ pairs |
| Verified samples (rejection sampling) | Best-of-16 and GRPO answers that pass every verifier constraint | 5.2 × 10⁴ (2.1 × 10⁴ gene rankings; 1.9 × 10⁴ explanations; 1.2 × 10⁴ treatment plans) |
| Simulated PKU patients | Genotype → r with noise; BH4-responsiveness trait; diet by age; adherence that decays with age; illness; WHO growth; drug onsets as published; dropout, noise and distractor events | 10⁴ patients × 18 years with a weekly state: 9.39 × 10⁶ state updates |
| Simulated tyrosinaemia type 1 patients | NTBC started at a sampled age | 2,500 patients × 18 years: 2.35 × 10⁶ state updates |
| Temporal tokens | Intake, treatment events, illness, measurements, growth, "no event" padding | ≈ 3.3 × 10⁷ (median 2,600 per patient) |
| Emulator lattice for the simulator | DevMet-FM-M on 50 log-spaced ages × 20 residual activities × 20 intake levels × 4 catabolic states | 8.0 × 10⁴ points; 1.2 × 10⁴ spot checks |

## 3.2 Network sizes

| Entity-layer node type | Expected count |
|---|---|
| HDMG v1 entity layer (1.2) | 39,915 |
| Disorders (text-defined tokens) | 486 |
| HPO phenotype terms and ancestors | ≈ 3,150 |
| Biomarker nodes (metabolite × fluid) | 550 |
| Diets, formulas and medical foods | 118 |
| Drugs and treatment tokens | 96 |
| **Total** | **≈ 44,315** |

| New edge type | Expected count |
|---|---|
| Disorder → gene | 702 |
| Disorder → biomarker statement (signed, with fluid and magnitude class) | 3,214 |
| Disorder → HPO term | ≈ 9,800 |
| Treatment → disorder (direction of effect) | 1,126 |
| Drug → reaction instance (inhibition, added route, activity) | 46 per anchor |

| Graph or sequence | Expected size |
|---|---|
| Whole-body exam graph (one anchor, with treatment tokens) | 2.5–3.1 × 10⁵ nodes |
| Organ crops for supervised and preference steps | ≈ 1.4 × 10⁴ nodes |
| Simulated-patient sequence | Median 2,600 tokens (IQR 2,100–3,200); context 4,096 |
| Teacher-forcing windows | 1,024 tokens |
| Rollout horizons | 4 → 13 → 26 → 52 weeks |
| Metabolic state read by the temporal module | 64 latent tokens per weekly step, read from the emulator's 640-wide tokens |
| Ensembles | 64 members per patient and care path |

## 3.3 Quality control

| Process | Criterion | Expected |
|---|---|---|
| Double curation | Two curators per row; disagreements adjudicated | Cohen's κ 0.91 on direction and 0.84 on magnitude class; 100 % adjudicated |
| Provenance | Source and first-publication date on every row | 100 % |
| Licence filter | No OMIM or GeneReviews text; HMDB fields internal only | 0 violations in the release filter |
| Redaction for the strict exams | Disease names, biomarker statements and "deficiency" phrasing filtered; names anonymised | 0 residual mentions in a 600-document manual check |
| Text-only leak probe on exam diseases | At chance | AUROC 0.51 [0.46, 0.56] |
| Exam statements quoted word for word in reachable documents | None (GO-derived gene summaries quote 29 % of benchmark GO terms, [Wu et al., 2026](https://arxiv.org/abs/2611.11118)) | 0 |
| Inverse-edge leakage across splits | None | 0 inverse edges |
| Leakage taxonomy ([Kapoor & Narayanan, 2023](https://doi.org/10.1016/j.patter.2023.100804)) | Every type audited | 8 types audited; 0 found |
| LLM-assisted Human2 content | Flagged; circularity audited | 1,135 flagged rules; exam skill changes by −0.003 when they are removed |
| Text hashes | Every text hashed before training | 100 % |
| Verifier integrity | Every constraint checked: feasibility, growth and every clinical range, not only the target marker | 100 % of rewarded answers re-checked; 0 failures |
| Reward-hacking monitor | Rewarded answers that fail a full re-check | 0 % with the full reward; 11 % in the target-only-reward ablation |
| Preference pairs | IPO pairs deterministic, ties removed; DPO pairs from two curators | Ties 3.1 % of candidate pairs, removed; curator agreement on DPO pairs κ 0.82 |
| Kaufman unit tests ([Kaufman, 1999](https://doi.org/10.1073/pnas.96.6.3160)) | 0.057 mM and 65 min at full activity; 0.314 mM and 3,240 min at none | 0.057 mM and 65 min; 0.314 mM and 3,236 min |
| Charbonneau unit tests ([Charbonneau et al., 2021](https://doi.org/10.1038/s42003-021-02183-1)) | Dietary Phe −20/30/50 % → blood Phe −21/30/45 %; new steady state in about 5 days | −21.2 / −30.3 / −45.4 %; new steady state in 5.0 days |
| Wash-out on Phe-free feeds (two-compartment core) | PoC single pool 3–4× too fast (project §4.1) | Ratio to the clinical wash-out 1.06 |
| Simulator realism discriminator | Near chance (SHEPHERD's simulator: 94.9 % accuracy, [Alsentzer et al., 2023](https://doi.org/10.1038/s41467-023-41980-6)) | Accuracy 56 %; AUROC 0.58 |
| Simulator lattice | Spot checks against direct emulator calls | Median relative error 0.4 %; maximum 2.1 % |
| Calibration | Split-conformal 90 % intervals | Coverage on Test B 90.4 % (PoC 89 % and 92 %, project §4.3) |
| Pre-registration | Filed before the first post-training run | Month 18; 0 deviations after the lockbox opened |
| Tests | Verifier, exams, simulator, temporal core | ≈ 600 added tests (≈ 2,000 in all); line coverage ≥ 85 % |

## 3.4 Architecture decisions and parameters

| Decision | Choice | Basis |
|---|---|---|
| Reference model | The frozen mid-trained emulator: physics as the reference model | Project §6.6 |
| Deterministic solver pairs | IPO; DPO only on clinical pairs | DPO ignores its KL term on deterministic pairs (project §6.6) |
| Verifier | Exact LP/QP; reward 1 only when every constraint passes | Partial verifiers get gamed (project §6.6) |
| Best-of-n before GRPO | GRPO only once best-of-n saturates (gain from n = 8 to 16 below 0.01) | Project §6.6 |
| Disease families | One LoRA adapter per family (rank 16) on a shared backbone | Project §6.6 |
| Robustness | WiSE-FT between mid- and post-trained weights; α 0.6, chosen on validation | PoC gains drifted away during fine-tuning (project §4.3) |
| Disorders, diets and drugs | Text-defined tokens (Qwen3-Embedding-8B, 1,024 dimensions) | Zero-shot route of TxGNN and SHEPHERD ([Huang et al., 2024](https://doi.org/10.1038/s41591-024-03233-x); [Alsentzer et al., 2025](https://doi.org/10.1038/s41746-025-01749-1)) |
| Uncertainty and abstention | Split-conformal 90 % intervals; abstention by embedding distance to the training families, calibrated on the strict exams | Project §6.6 |
| Two scorecards | LP fidelity and clinical concordance reported apart | L3 |
| Triage | Distilled student; soft targets are FVA ranges, reduced costs and duals | [Hinton et al., 2015](https://arxiv.org/abs/1503.02531) |
| Temporal module | Autoregressive decoder over time-stamped tokens; piecewise-exponential waiting times; "no event" padding; sampling times as a point process | [Shmatko et al., 2025](https://doi.org/10.1038/s41586-025-09529-3); [Steinberg et al., 2024](https://arxiv.org/abs/2301.03150) |
| Mechanistic core | Kaufman's model with dietary absorption, renal loss and a slow body-protein pool; learned residuals | The PoC's single pool washed out 3–4× too fast (project §4.1) |
| Rollout training | Whole-rollout fine-tuning with LoRA, pushforward and a refreshed replay buffer | [Lam et al., 2023](https://doi.org/10.1126/science.adi2336); Aurora (project §6.8) |
| Ensembles | Diffusion head scored by CRPS | [Price et al., 2025](https://doi.org/10.1038/s41586-024-08252-9) |
| Patient-state encoder | Amortised posterior over 8 latent traits from the laboratory history | Assimilation of laboratory results (section 4) |

| Post-training addition | Parameters |
|---|---|
| Signature head (direction and magnitude class) | 413,445 |
| Gene-ranking head (profile → gene, bilinear) | 820,480 |
| Treatment-response head | 820,480 |
| Text projection for disorder, diet and drug tokens (1,024 → 640) | 656,000 |
| Abstention head | 410,881 |
| Bradley–Terry reward head (also ranks best-of-n samples) | 820,481 |
| **Total post-training heads (L)** | **3,941,767** |
| Total post-training heads (S / M) | 790,279 / 1,578,631 |
| LoRA adapter per family (L), rank 16: entity-attention projections and both FFN matrices in 12 blocks (2.2 % of the backbone) | 2,211,840 |
| LoRA adapter per family (S / M) | 589,824 / 1,327,104 |
| Five family adapters (L) | 11,059,200 |
| **Post-trained L served with one adapter** (backbone, encoders, mid- and post-training heads) | **117,063,760** |
| L training checkpoint (pre-training heads kept for replay; five adapters) | 132,736,738 |

| Network and component | Configuration | Parameters |
|---|---|---|
| Triage student: blocks | 6 blocks at width 128 | 2,088,192 |
| Triage student: input encoders | Identity code 40,000 × 32 | 1,645,504 |
| Triage student: heads | FVA range, reduced cost, dual | 33,411 |
| **Triage student** | | **3,767,107** |
| Temporal module: decoder blocks | 12 causal self-attention blocks, width 512, FFN 2,048 | 37,828,608 |
| Temporal module: cross-attention to the metabolic state | 12 layers | 12,619,776 |
| Temporal module: state adaptor | 64 latents; 2 layers reading the emulator's 640-wide tokens | 6,586,368 |
| Temporal module: event vocabulary | 2,048 tokens × 512 | 1,048,576 |
| Temporal module: value and time encoders | 16 and 32 input features | 25,600 |
| Temporal module: next-event head | 2,048 events | 1,050,624 |
| Temporal module: value head | Two-layer | 263,169 |
| Temporal module: waiting-time head | Piecewise exponential, 32 pieces | 16,416 |
| **Temporal module** | | **59,439,137** |
| Diffusion head: denoising blocks | 8 blocks at width 384 | 14,195,712 |
| Diffusion head: conditioning cross-attention | 8 layers | 4,737,024 |
| Diffusion head: patch projections | 64-dimensional trajectory patches | 49,152 |
| **Diffusion head** | | **18,981,888** |
| Patient-state encoder: blocks | 5 blocks at width 384 over the laboratory history | 8,872,320 |
| Patient-state encoder: measurement embedding | 96 → 384 | 37,248 |
| Patient-state encoder: latent queries | 64 × 384 | 24,576 |
| Patient-state encoder: posterior head | Mean and log-variance of 8 latent traits | 6,160 |
| **Patient-state encoder** | | **8,940,304** |

## 3.5 Training runs: GPU models, hours and schedules

| Hardware | Use |
|---|---|
| NVIDIA H100 80 GB SXM5 (rented); single-GPU jobs, GRPO on 4 GPUs with the sampler | Every post-training and temporal run |
| Local CPU pool (20 threads, 12 solver processes; HiGHS, Clarabel, Gurobi academic licence) | Verifier: 6.0 × 10⁵ organ-scale LPs (0.36 s) and 2.5 × 10⁴ whole-body LPs (21 s): 205.8 CPU-hours |

| Run | Runs | Hours per run | Expected H100-hours |
|---|---|---|---|
| Supervised fine-tuning on signatures, gene ranking and treatment response (3 seeds) | 3 | 6 | 18.0 |
| Bradley–Terry reward model | 1 | 2 | 2.0 |
| IPO on 1.6 × 10⁶ solver-derived pairs (3 seeds) | 3 | 9 | 27.0 |
| DPO on 2.4 × 10⁴ clinical pairs (3 seeds) | 3 | 4 | 12.0 |
| Best-of-n sampling with solver checks (n = 1, 4, 8, 16) | 1 | 20 | 20.0 |
| GRPO with the exact LP/QP as verifier (2 seeds; 4 GPUs × 6.5 h each) | 2 | 26 | 52.0 |
| LoRA adapters (5 families × 3 seeds) | 15 | 1.5 | 22.5 |
| WiSE-FT sweep (α from 0 to 1 in steps of 0.1) | 1 | 3 | 3.0 |
| Triage distillation (3 seeds) | 3 | 2 | 6.0 |
| Calibration and exams | 1 | 8 | 8.0 |
| **Post-training total** | **33** | | **170.5** |
| Emulator lattice for the simulator (8.0 × 10⁴ points and 1.2 × 10⁴ spot checks; M, batched) | 1 | 3.4 | 3.4 |
| Patient-state encoder (3 seeds) | 3 | 4 | 12.0 |
| Teacher forcing (3 seeds) | 3 | 10 | 30.0 |
| Whole-rollout fine-tuning with LoRA (3 seeds) | 3 | 14 | 42.0 |
| Diffusion head (2 seeds) | 2 | 18 | 36.0 |
| In-silico trials and evaluation | 1 | 6 | 6.0 |
| **Temporal total** | **13** | | **129.4** |
| **Post-training and time** | **46** | | **299.9** |

- Months 18–31.
- Planning estimates (project §10): ≈ 300 GPU-hours for post-training and ≈ 500 for the temporal module and simulator
  calls.
- Programme total: 1,727.3 H100-hours (494.0 pre-training, 933.4 mid-training, 299.9 post-training and time) and
  307.7 RTX 3060-hours, against a planning estimate of ≈ 2,500 GPU-hours.
- The simulator's 1.17 × 10⁷ state updates would take ≈ 77 CPU-years with the uncompressed whole-body LP (207 s) and
  ≈ 7.8 CPU-years with the compressed one (21 s). With the lattice they take 3.4 H100-hours.

| Stage | Expected setting |
|---|---|
| Supervised fine-tuning | AdamW; learning rate 5e-5; 3 epochs; replay of mid-training labels at 20 % |
| IPO | τ 0.05; 1 epoch; learning rate 2e-5 |
| DPO | β 0.1; 3 epochs; learning rate 1e-5 |
| Best-of-n | Temperature 0.8; verifier on every sample |
| GRPO | Groups of 16; KL coefficient 0.02 to the mid-trained reference; clip 0.2; 600 steps of 128 prompts |
| LoRA | Rank 16, α 32; learning rate 2e-4; 2 epochs per family |
| WiSE-FT | α 0.6, chosen on validation |
| Distillation | Temperature 2 |
| Teacher forcing | Learning rate 3e-4; input noise sized from the one-step error |
| Rollout fine-tuning | LoRA rank 32; horizons 4 → 13 → 26 → 52 weeks; pushforward; 2,000 new simulated patients per stage in the replay buffer |
| Diffusion head | 64-member ensembles; CRPS loss |

## 3.6 Training metrics

| Metric | Expected |
|---|---|
| Supervised fine-tuning, leave-family-out validation | Direction accuracy 0.91; magnitude-class accuracy 0.74 |
| Reward model, held-out pairs | Accuracy 0.87 |
| KL from the mid-trained reference at the end | IPO 0.04 nats; DPO 0.06 nats per output |
| Verified pass rate, best-of-n (n = 1 / 4 / 8 / 16) | 0.62 / 0.68 / 0.71 / 0.714: saturated (gain of 0.004 from 8 to 16) |
| GRPO verified pass rate, single answer | 0.73 after 600 steps |
| GRPO with a target-only reward (ablation) | 11 % of rewarded answers break growth or another range; 0 % with the full reward |
| LP-fidelity cost of post-training (optimal-value error, H3 contexts) | 1.9 % → 2.6 % without WiSE-FT; 2.1 % with α 0.6 |
| Adapter gain over the shared model, standard exams | +0.04 to +0.09 residual skill by family |
| Triage student distilled from the post-trained teacher | Recall 97.4 % at half the LP budget; rank correlation 0.90 |
| Temporal module, one-step error | MAE 0.09 in log blood Phe |
| Rollout fine-tuning | 12-month CRPS −27 % against teacher forcing alone |
| Diffusion head | Spread–skill ratio 0.97 |

## 3.7 Verification and validation: gates G3–G5 and H5–H7

**Residual skill after post-training.**

| Atlas | Split | PoC best network (project §4.3) | LP-informed tree (PoC atlas: project §4.3; HDMG atlas: expected) | Expected at the end of mid-training | Expected after post-training |
|---|---|---|---|---|---|
| PoC single-cell atlas | Test B | 0.248 | 0.417 | 0.55 | 0.61 [0.56, 0.66] |
| PoC single-cell atlas | Test C | −0.104 | 0.324 | 0.30 | 0.38 [0.31, 0.45] |
| HDMG whole-body lockbox atlas | Test B | — | 0.44 | 0.58 | 0.64 [0.59, 0.69] |
| HDMG whole-body lockbox atlas | Test C | — | 0.29 | 0.31 | 0.39 [0.32, 0.46] |

| G3 criterion (planned month 24) | Baseline | Expected | Pass |
|---|---|---|---|
| Test B above 0.417, CI clear of it | LP-informed tree 0.417 | 0.61 [0.56, 0.66] | Yes |
| Test C > 0 | PoC network −0.104 | 0.38 [0.31, 0.45] | Yes |
| Strict PKU exam passed by ≥ 2 of 3 seeds | PoC 0 of 3 (project §4.3) | 3 of 3 | Yes |
| **Month passed** | | **22** | — |

**Strict PKU exam** (every Phe/BH4 defect held out; text redacted).

| Item | PoC (project §4.3–4.4) | Expected, 3 seeds |
|---|---|---|
| Rank of PAH's own signature among 531 defects | 77–138 | 1, 1 and 2 |
| Phe-family directions | Strict exam 0 of 6; standard exam 5 of 6 | 6 of 6 in every seed |
| The 14 PKU signals: signs | Network 9 of 14; personalised PageRank 14 of 14 | 14 of 14 in every seed |
| The 14 PKU signals: median percentile | Network 0.856; PageRank from PAH 0.842 | 0.97 |
| Pterin patterns of the BH4 disorders (GCH1; PTS/SPR; QDPR; PCBD1) | Reproduced by the exact atlas (project §4.2) | 4 of 4 in every seed |

**Gate G4: the harder exams.**

| Harder exam | Metric | Expected PageRank rules | Expected text-only nearest neighbours | Expected local LLM (open weights, run locally) | Expected DevMet-FM [95 % CI] | Expected 90 % interval coverage |
|---|---|---|---|---|---|---|
| Magnitudes | Spearman ρ with published magnitudes | 0.31 | 0.22 | 0.35 | 0.71 [0.64, 0.77] | 89.2 % |
| BH4 differentials (7 genes) | Accuracy | 0.43 | 0.29 | 0.57 | 0.93 [0.88, 0.97] | 90.6 % |
| Treatment response | Direction and magnitude-class accuracy | 0.58 | 0.41 | 0.64 | 0.91 [0.88, 0.94] | 88.1 % |
| Post-cutoff (29 disorders, 137 statements) | Direction accuracy | 0.61 | 0.38 | 0.52 | 0.84 [0.78, 0.89] | 87.6 % |

- G4 (planned month 30) is expected to pass at month 28. Every CI is clear of the best baseline, and coverage is
  87.6–90.6 %, inside 85–95 %.

| H5 pass condition | Expected | Pass |
|---|---|---|
| Test B above 0.417 with the CI clear | 0.61 [0.56, 0.66] | Yes |
| Test C > 0 | 0.38 [0.31, 0.45] | Yes |
| Strict PKU exam passed by ≥ 2 of 3 seeds | 3 of 3 | Yes |
| Harder exams: beats PageRank, text-only and local LLM, with 90 % coverage of 85–95 % | 4 of 4 exams; coverage 87.6–90.6 % | Yes |

**H6 (text), on the strict exams** (mean of the 5 families, 3 seeds).

| Arm | Expected exam score |
|---|---|
| Graph only | 0.80 |
| Text only | 0.31 |
| Graph + shuffled text | 0.79 |
| Graph + text | 0.87 |

| H6 pass condition | Expected | Pass |
|---|---|---|
| Text adds skill under redaction, CI > 0 | +0.07 [0.04, 0.10] | Yes |
| Text adds more than shuffled text | +0.08 [0.05, 0.11] over shuffled text | Yes |
| Text-only leak probe at chance on exam diseases | AUROC 0.51 [0.46, 0.56] | Yes |

**H7 (time).**

| Horizon | Expected 90 % interval coverage, held-out simulated PKU patients | Expected coverage, held-out simulated tyrosinaemia type 1 patients |
|---|---|---|
| 1 month | 90.8 % | 90.5 % |
| 6 months | 89.9 % | 89.4 % |
| 12 months | 88.7 % | 88.2 % |

| Published aggregate | Published values | Expected model median | Expected age bins inside the 90 % intervals |
|---|---|---|---|
| Phe tolerance by age ([Pinto et al., 2023](https://doi.org/10.3390/nu15163506)) | 267 mg/day at 6 months; 377 at 5 years; ≈ 709 at the pubertal growth spurt | 271; 369; 690 | 23 of 25 (92 %) |
| Control by age ([Jurecki et al., 2017](https://doi.org/10.1016/j.ymgme.2017.01.001)) | 88 % below the upper target at 0–4 years; 33 % in adults over 30 | 86 %; 36 % | 9 of 10 (90 %) |
| Tyrosinaemia type 1, liver transplantation by NTBC start ([Larochelle et al., 2012](https://doi.org/10.1016/j.ymgme.2012.05.022)) | 71 % never treated; 26 % late; 0 % early | 68 %; 29 %; 1 % | 6 of 6 (100 %) |

**In-silico trial exams** (rollouts from each trial's baseline cohort).

| Trial | Published | Expected [95 % CI] | Pass (effect within 10 %, or fractions within 5 points) |
|---|---|---|---|
| Sapropterin, change at 6 weeks ([Levy et al., 2007](https://doi.org/10.1016/S0140-6736(07)61234-3)) | −236 against +3 µmol/L | −221 [−248, −194] against +5 [−14, +24] | Yes (−6 %) |
| Sapropterin, ≥ 30 % fall in Phe | 44 % against 9 % | 42 % against 10 % | Yes |
| Pegvaliase at 12 and 24 months ([Thomas et al., 2018](https://doi.org/10.1016/j.ymgme.2018.03.006)) | −51 % and −69 % | −48 % [−54, −42] and −66 % [−72, −60] | Yes |
| Pegvaliase, median months to ≤ 600, ≤ 360 and ≤ 120 µmol/L ([Harding et al., 2024](https://doi.org/10.1016/j.ymgmr.2024.101084)) | 4.4, 8.0 and 11.6 | 4.6, 8.3 and 12.1 | Yes (+4 to +5 %) |
| Sepiapterin ([Muntau et al., 2024](https://doi.org/10.1016/S0140-6736(24)01556-3)) | −63 % against +1 % | −60 % [−66, −54] against +2 % [−4, +8] | Yes |
| Sepiapterin, responsive share | 73 % | 71 % | Yes |
| Tyrosinaemia type 1, liver transplantation ([Larochelle et al., 2012](https://doi.org/10.1016/j.ymgme.2012.05.022)) | 71 % / 26 % / 0 % | 68 % / 29 % / 1 % | Yes |
| Tyrosinaemia type 1, liver cancer, NTBC before age 1 and after age 7 ([Chinsky et al., 2017](https://doi.org/10.1038/gim.2017.101)) | < 1 % and 35 % | 0.8 % and 31 % | Yes |

| Delphi-style exam | Comparator ([Shmatko et al., 2025](https://doi.org/10.1038/s41586-025-09529-3)) | Expected |
|---|---|---|
| Decay of accuracy with horizon (AUC for Phe above target) | Delphi-2M: mean AUC ≈ 0.76; 0.70 at 10 years | 0.93 at 1 month; 0.86 at 12 months; 0.80 at 5 years; 0.76 at 10 years |
| Synthetic-only penalty | ≈ 3 AUC points | 2 points (12-month AUC at the Chilean cohort: 0.84 from simulated patients alone; 0.86 after calibration on real data) |
| Transfer without retraining | 0.67 against 0.69 (Danish registries) | 12-month AUC 0.84 at the Chilean cohort, no retraining |

| G5 criterion (planned month 34) | Expected | Pass |
|---|---|---|
| 90 % intervals cover 85–95 % of held-out simulated trajectories up to 12 months | 90.8 / 89.9 / 88.7 % | Yes |
| Published aggregate curves inside the intervals in ≥ 80 % of age bins | 92 %, 90 % and 100 % | Yes |
| External validation where cohort access exists | Chilean cohort (n = 271), federated: 12-month coverage 86 %; next-sample MAE 71 µmol/L | Yes |
| **Month passed** | **31** | — |

## 3.8 Testing and performance

**Exams by family.** Score: share of the family's biomarker and treatment statements with the right direction and,
where published, magnitude class; mean of 3 seeds.

| Family | Genes | Expected strict | Expected standard | Expected post-cutoff | What comes out |
|---|---|---|---|---|---|
| Hyperphenylalaninaemias | PAH, GCH1, PTS, SPR, QDPR, PCBD1, DNAJC12 | 0.93 | 0.97 | 0.88 | Phe up, Tyr down; pterin patterns 4 of 4; response to BH4 and sepiapterin |
| Tyrosinaemias and alkaptonuria | FAH, TAT, HPD, HGD | 0.88 | 0.95 | 0.84 | Succinylacetone in type 1; NTBC on FAH loss raises Tyr and closes the route to succinylacetone |
| Urea-cycle disorders | NAGS, CPS1, OTC, ASS1, ASL, ARG1 | 0.86 | 0.94 | 0.82 | Ammonia and glutamine up; citrulline and arginine patterns; orotic acid in OTC deficiency; scavenger response |
| MSUD and organic acidurias | BCKDHA, BCKDHB, DBT, MMUT, PCCA, PCCB, IVD, MCCC1 | 0.84 | 0.93 | 0.80 | Branched-chain amino acids; propionyl, isovaleryl and methylmalonyl derivatives; carnitine response |
| Fatty-acid oxidation disorders | ACADM, ACADVL, HADHA, CPT1A, CPT2 | 0.82 | 0.92 | 0.79 | Acylcarnitine chain-length pattern; failure under fasting |

| Static benchmark ([Thiele et al., 2020](https://doi.org/10.15252/msb.20198982)) | Harvetta | Exact HDMG v1 (1.3) | Expected DevMet-FM, leave-family-out |
|---|---|---|---|
| 57 IEMs, 252 biomarkers | 215/252 (85.3 %) | 224/252 (88.9 %) | 234/252 (92.9 %) |

| Inverse problem (biomarker profile → gene) | Top-1 | Top-5 |
|---|---|---|
| IEMbase diagnostic module, 190 cases ([Lee et al., 2018](https://doi.org/10.1038/gim.2017.108)) | 62 % | 86 % |
| Personalised PageRank (expected) | 0.34 | 0.58 |
| Text-only nearest neighbours (expected) | 0.29 | 0.51 |
| Local LLM (expected) | 0.41 | 0.66 |
| DevMet-FM, 486 disorders, leave-family-out (expected) | 0.71 [0.67, 0.75] | 0.90 [0.87, 0.93] |

| Calibration and abstention | Expected |
|---|---|
| 90 % interval coverage: Test B / Test C / strict exams / post-cutoff | 90.4 / 88.9 / 87.8 / 87.6 % |
| Expected calibration error | 0.021 |
| Abstention | 6.1 % of strict-exam queries; error 4 % on answered queries against 31 % on abstained ones |

| Performance | Expected |
|---|---|
| Post-trained L with one adapter, whole-body query on 1 × H100 | 1.39 s unbatched; 0.372 s batched |
| Adapter swap | 0.2 s |
| Verifier per answer (one whole-body LP and organ-scale checks) | Median 25 s on the CPU pool |
| Temporal module: 12-month rollout, 64 members, one patient, 1 × H100 | 1.8 s |
| Simulator: 10⁴ patients × 18 years, 1 × H100 with the lattice | 2.1 h |

## 3.9 Cases

| Case | Input | Expected output |
|---|---|---|
| Classic PKU from birth to 16 years (composite simulated case) | PAH genotype with r ≈ 0.01; screening Phe 1,450 µmol/L on day 3; diet from day 8; adherence that decays with age | Phe in the target range by day 12; tolerance 271 → 369 → 690 mg/day at 6 months, 5 years and the pubertal spurt; share of samples in target 86 % at 0–4 years and 52 % at 13–16 years; every published aggregate inside the intervals |
| Sapropterin trial (in silico) | Baseline cohort of [Levy et al., 2007](https://doi.org/10.1016/S0140-6736(07)61234-3); 6 weeks | −221 against +5 µmol/L (published −236 against +3); 42 % against 10 % responders (44 % against 9 %) |
| Pegvaliase in adults (in silico) | Baseline cohort of [Thomas et al., 2018](https://doi.org/10.1016/j.ymgme.2018.03.006) | −48 % at 12 months and −66 % at 24 (−51 % and −69 %); median 4.6, 8.3 and 12.1 months to ≤ 600, ≤ 360 and ≤ 120 µmol/L ([Harding et al., 2024](https://doi.org/10.1016/j.ymgmr.2024.101084): 4.4, 8.0 and 11.6) |
| Sepiapterin (in silico) | Baseline cohort of [Muntau et al., 2024](https://doi.org/10.1016/S0140-6736(24)01556-3) | −60 % against +2 % (−63 % against +1 %); 71 % responsive (73 %) |
| BH4 differential at screening | Phe 480–900 µmol/L with pterins, DHPR activity and genotype | GCH1, PTS, QDPR, PCBD1 and DNAJC12 separated from PAH deficiency and from each other (accuracy 0.93) |
| Tyrosinaemia type 1 by NTBC start age | 2,500 simulated patients; NTBC never, late or early | Liver transplantation 68 / 29 / 1 % (published 71 / 26 / 0 %); liver cancer 0.8 % with NTBC before age 1 and 31 % after age 7 (< 1 % and 35 %) |
| OTC deficiency under a catabolic state | Hemizygous loss; infant, child and adult anchors | Ammonia, glutamine and orotic acid up; benzoate or phenylbutyrate restores nitrogen disposal; capacity ratios within 3 % of exact (2.9) |
| MCAD deficiency under fasting | ACADM loss; fasting from 6 to 24 h by age | Medium-chain acylcarnitine pattern (C8 above C6 and C10); failure of the fasting energy supply, earliest at the youngest anchors |
| Maternal PKU (stretch goal) | Maternal–fetal unit on the DevelopWBM fetal models, with placental transfer | Fetal Phe above maternal at every maternal level; maternal Phe tolerance rising through the second and third trimesters |

## 3.10 Relevance

**Scientific.**
- Frontier post-training transfers to a domain with an exact verifier:
  - physics as the reference model;
  - verifiable rewards that check every constraint;
  - best-of-n before GRPO;
  - one adapter per disease family.
- Extrapolation: Test C 0.38 [0.31, 0.45], against the PoC's −0.104 and the LP-informed tree's 0.324. The strict PKU
  exam is passed by 3 of 3 seeds (PoC: 0 of 3).
- Text adds +0.07 under redaction, with the leak probe at chance.
- A temporal module trained on simulated patients is calibrated up to 12 months and reproduces published trials
  within 10 %.

**Clinical.**
- Differential diagnosis of the hyperphenylalaninaemias, with the BH4 disorders separated (accuracy 0.93).
- Inverse problem: top-1 0.71 and top-5 0.90, against IEMbase's 62 % and 86 %.
- Treatment response by age: diet, BH4, sepiapterin, pegvaliase, NTBC, nitrogen scavengers, carnitine. In
  tyrosinaemia type 1, the effect of the age at which NTBC starts.
- Calibrated intervals and abstention. LP fidelity and clinical concordance stay on separate scorecards.

**Biotechnological.**
- In-silico control arms, and trial enrichment by predicted BH4 responsiveness.
- Dose-finding for enzyme substitution and for liver-directed gene therapy: the hepatic activity a target Phe
  requires, by age.
- Formulation of medical foods from projected tolerance.
- A 3.8 M-parameter triage model for genome-wide screening.

# 4. Model in production

## 4.1 Deployment and scope

| Item | Expected |
|---|---|
| Site A | The Chilean PKU cohort (newborn screening since 1992; n = 271) ([Leal-Witt et al., 2021](https://doi.org/10.1590/2326-4594-jiems-2021-0003)) |
| Site B | A second metabolic centre with a registry-linked PKU subset (n ≈ 400), federated |
| Active patients at go-live | Site A 232; site B 341 |
| Ages served | Newborn screening; infants; children; adolescents; adults; pregnancy |
| Timeline | G5 passed at month 31; silent (shadow) mode in months 32–34 at both sites; decision support at site A from month 35; site B stays in federated evaluation |
| Use | Decision support. The metabolic team reviews every output; no output triggers an action by itself; abstentions are shown as such |
| Governance | Data-use agreement and ethics approval at each site; a clinical-investigation protocol for the decision-support phase; the model card's intended-use statement updated; a medical-device file (risk management to ISO 14971, software life cycle to IEC 62304) |
| Data location | On premises and pseudonymised. No patient data leave either site; federated rounds exchange LoRA weights only |
| Integration | HL7 FHIR from the laboratory information system (Patient, Observation, MedicationStatement, NutritionOrder, Condition); results to the clinic's dashboard |
| Models served | Post-trained L with the hyperphenylalaninaemia adapter; temporal module with diffusion-head ensembles; patient-state encoder; triage student; exact LP verifier (asynchronous) |

```mermaid
flowchart LR
    A["Laboratory results<br/>Phe and Tyr (DBS, plasma), amino-acid panel,<br/>pterins, DHPR, genotype, diet, growth, events"] --> B["Input checks<br/>units, ranges, DBS–plasma calibration,<br/>duplicates, timestamps"]
    B --> C["Assimilation of the patient state<br/>8 latent traits on the age-matched<br/>whole-body graph"]
    C --> D["Disruption map<br/>every reaction instance,<br/>8 modules, 26–28 organs"]
    D --> E["Phenotype and<br/>follow-up state"]
    D --> F["Horizon projections<br/>6 care paths × 6 horizons,<br/>64-member ensembles"]
    E --> G["Exact LP verifier<br/>displayed pathways"]
    F --> G
    G --> H["Metabolic team review<br/>accept, edit or reject"]
    H --> I["Audit trail and monitoring"]
```

## 4.2 Subtle disruption patterns in the metabolic network, detected from laboratory results

- Every laboratory update is assimilated into the age-matched whole-body graph: 2.5–3.1 × 10⁵ nodes, interpolated in
  log post-conceptional age between the two nearest anchors.
- The patient-state encoder infers 8 latent traits:
  - residual PAH activity r;
  - BH4 responsiveness;
  - adherence to the diet;
  - adherence to the protein substitute;
  - catabolic load;
  - deviation of growth velocity;
  - dried-blood-spot calibration offset;
  - sampling regularity.
- The disruption map compares the assimilated state with the state expected on the prescribed plan. It covers every
  reaction instance (≈ 1.6–1.8 × 10⁵) and is summarised into 8 network modules and 26–28 organs.
- A pattern is a learned combination of module deviations. Each flag shows its probability and the pathway that carries
  it; the exact LP then checks that pathway.

| Module | Expected reaction instances | Main organs | Laboratory signals that inform it |
|---|---|---|---|
| M1. Phe hydroxylation and phenylketone overflow | ≈ 1,900 | Liver, kidney | Phe, Tyr, Phe:Tyr ratio; phenylpyruvate and phenyllactate when urine organic acids are measured |
| M2. Tyr → catecholamine precursors | ≈ 1,100 | Brain, adrenal gland | Tyr; Phe:Tyr ratio |
| M3. Trp → serotonin | ≈ 700 | Brain, gut | Trp |
| M4. Large-neutral-amino-acid competition at the blood–brain barrier (LAT1) | ≈ 600 | Brain boundary, blood | Phe, Tyr, Trp, Leu, Ile, Val, Met, Thr, His |
| M5. BH4 synthesis and recycling | ≈ 300 | Liver, brain | Neopterin, biopterin, DHPR activity |
| M6. Protein turnover and catabolism | ≈ 9,800 | Muscle, liver, gut | Essential amino acids together; Gly, Ala, Gln; urea; illness events |
| M7. Protein-substitute signature | ≈ 1,300 | Gut, blood | The substitute's amino-acid profile against that of natural protein |
| M8. Energy and growth | ≈ 14,000 | Every organ | Weight, length and BMI z-scores; energy intake |

| Pattern | What the network shows | Laboratory evidence | Ages | Expected performance |
|---|---|---|---|---|
| SP1. Brain Tyr-precursor deficit with blood Phe in target | M4 and M2: Tyr entry into the brain below the age-matched reference | Low-normal Tyr; high Phe share of the large-neutral-amino-acid load; Phe in target | Child, adolescent, adult | Next-sample Tyr below range: AUROC 0.83; −0.31 SD on executive-function tests (association) |
| SP2. Drift of large-neutral-amino-acid competition | M4: rising Phe share of LAT1 transport while Phe is still in target | Phe:LNAA ratio rising over 2–3 samples | All | Leaving the target within 8 weeks: AUROC 0.84 (Phe-trend rule 0.66); lead time a median 4 weeks (IQR 3–6) |
| SP3. Catabolic drift, told apart from dietary excess | M6 against M7 and M1: Phe rising with the other essential amino acids and Gln; growth stalled | Illness event; branched-chain amino acids up; weight velocity down | Infant, child | Cause attribution against clinician adjudication: AUROC 0.87 |
| SP4. Non-adherence to the protein substitute | M7 fading, M6 rising | Tyr, Leu, Ile and Val down; Phe up | Adolescent, adult | AUROC 0.85 against adjudicated non-adherence |
| SP5. Over-restriction | M8 and M6: Phe limits protein synthesis; growth demand unmet | Phe < 120 µmol/L or low-normal on 2 samples; weight-for-age falling | Infant, young child, late pregnancy | Sensitivity 0.92 at specificity 0.90 |
| SP6. Rising tolerance during growth | M8 and M1: Phe falling at fixed intake as protein accretion rises | Phe falling across samples at fixed intake; growth spurt | Child, adolescent | Tolerance change predicted with a median error of 9 % |
| SP7. BH4 micro-response | M1 and M5: effective r rising on days 2–7 of a sapropterin or sepiapterin trial | Phe falling 10–20 %, below the 30 % response threshold | All ages under trial | 6-week response predicted: AUROC 0.90 |
| SP8. Pterin pattern at screening | M5: GCH1, PTS, QDPR or PCBD1 pattern. DNAJC12 flagged when Phe is high, pterins are normal and no PAH variant is found | Neopterin, biopterin, DHPR activity; genotype | Newborn | Sensitivity 1.00; specificity 0.997 |
| SP9. Tolerance shift in pregnancy | M8, M1 and the maternal–fetal unit | Phe falling in the second and third trimesters at fixed intake | Pregnancy | Tolerance change predicted with a median error of 11 %; over-restriction flagged a median 2 weeks earlier |

| Headline | Expected |
|---|---|
| In-target samples that carry a disruption flag | 21 % |
| Flags raised while every single laboratory value was inside its reference range or the target | 58 % |
| In-target samples flagged by an early-warning pattern (SP2–SP4) that leave the target within 8 weeks | 64 %, against 18 % of unflagged in-target samples |
| Median lead time before Phe leaves the target | 26 days (IQR 17–41) |
| Displayed disruption pathways confirmed by the exact LP | 94 % |
| Flags from Phe-threshold rules before Phe leaves the target | None (by construction) |

## 4.3 Prognoses: projected horizons from the next sample to adulthood

| Care path | Ages | What changes in the model |
|---|---|---|
| As now | All | Prescription and observed adherence continue |
| Diet change (natural protein ± 50 mg Phe/day steps) | All | Intake tokens; tolerance re-estimated |
| Adherence support | Adolescents, adults | Substitute adherence moved to the patient's best 3-month level |
| Sapropterin | Predicted responders, all ages | r raised as the latent responsiveness predicts |
| Sepiapterin | Predicted responders, where available | r raised; cofactor supply restored |
| Pegvaliase | Adults | Phe ammonia-lyase reaction instance; induction and titration as published |
| Neurotransmitter precursors (L-dopa with carbidopa; 5-hydroxytryptophan) | BH4 metabolism disorders | Brain precursor supply added |
| Pregnancy plan | Women planning a pregnancy | Maternal target 120–360 µmol/L ([van Wegberg et al., 2017](https://doi.org/10.1186/s13023-017-0685-2)); trimester tolerance; maternal–fetal unit |

| Horizon | Quantity | Metric | Expected baseline | Expected | Expected 90 % interval coverage |
|---|---|---|---|---|---|
| Next sample (median 19 days ahead) | Blood Phe | MAE | No change 121 µmol/L; mechanistic core alone 93 | 64 µmol/L | 89.6 % |
| 1 week | Blood Phe | MAE | No change 102 µmol/L | 48 µmol/L | 90.3 % |
| 1 month | Blood Phe | MAE | No change 134 µmol/L; mechanistic core alone 104 | 78 µmol/L | 89.9 % |
| 3 months | Phe above target in more than half the samples | AUC | Phe-trend rule 0.66 | 0.89 | 89.4 % |
| 12 months | Same | AUC | Previous-year control 0.71 | 0.86 | 88.7 % |
| 5 years (back-test) | Same, by year | AUC | Previous-year control 0.64 | 0.80 | 87.9 % |
| 10 years | Blood Phe distribution | CRPS skill against the cohort's age-specific climatology | 0 | 0.22 | 87.2 % |
| To adulthood | Phe tolerance (mg/day) | Age bins inside the intervals | — | 91 % | — |

| Treatment projection | Expected |
|---|---|
| Sapropterin | Responder AUROC 0.88 before the loading test and 0.90 after days 2–7 (SP7); 6-week fall predicted with an MAE of 9 percentage points |
| Sepiapterin | Responder AUROC 0.86 |
| Pegvaliase | Cohort medians of 4.6, 8.3 and 12.1 months to ≤ 600, ≤ 360 and ≤ 120 µmol/L (published 4.4, 8.0 and 11.6, [Harding et al., 2024](https://doi.org/10.1016/j.ymgmr.2024.101084)); individual time to ≤ 360: C-index 0.74 |
| Diet liberalisation | Phe 4 weeks after a +100 mg/day step: MAE 41 µmol/L |

| Long-term outcome | Labelled as | Expected |
|---|---|---|
| Full-scale IQ at 18 years from childhood Phe exposure | Association (1.3–3.1 points per 100 µmol/L, [Waisbren et al., 2007](https://doi.org/10.1016/j.ymgme.2007.05.006)) | MAE 7.9 points; calibration slope 0.93 (site A adults: median full-scale IQ 88.6 over age 18) |
| Loss to follow-up within 2 years | Prediction | AUROC 0.81 |
| Share of samples in target over the next 5 years | Projection | Calibration error ≤ 5 points in every age group |

**By age group** (site A, back-test 2020–2029 and silent mode).

| Age group | Patients | Target (µmol/L) | Expected next-sample MAE (µmol/L) | Expected 12-month AUC | Expected 12-month coverage | Leading patterns |
|---|---|---|---|---|---|---|
| Newborn screening and first month | ≈ 10 new per year (≈ 95 in the back-test) | Phe into target after the diet starts | 86 | — | 88.0 % | SP8, SP5 |
| Infant (1–12 months) | 10 active | 120–360 | 53 | 0.88 | 89.4 % | SP5, SP3 |
| Child (1–11 years) | 96 active | 120–360 | 60 | 0.87 | 89.0 % | SP3, SP6, SP2 |
| Adolescent (12–17 years) | 44 active | 120–360 or 120–600 (site protocol) | 74 | 0.85 | 88.3 % | SP4, SP2, SP1 |
| Adult (≥ 18 years) | 82 active | 120–600 or 120–360 (site protocol) | 82 | 0.84 | 88.1 % | SP4, SP1 |
| Pregnancy | ≈ 2 per year (18 in the back-test) | 120–360 | 44 | — | 90.2 % | SP9, SP5 |

## 4.4 Phenotypes

| Class | Definition | Expected share of patients (sites A and B) |
|---|---|---|
| Classic PKU | Untreated Phe > 1,200 µmol/L | ≈ 45 % |
| Mild PKU | 600–1,200 µmol/L | ≈ 25 % |
| Mild hyperphenylalaninaemia needing treatment | 360–600 µmol/L | ≈ 15 % |
| Mild hyperphenylalaninaemia not needing treatment | 120–360 µmol/L | ≈ 13 % |
| BH4 metabolism and DNAJC12 disorders | GCH1, PTS, QDPR, PCBD1, DNAJC12 | ≈ 2 % |

| Time of classification | Inputs | Expected accuracy | Expected macro-F1 | Baseline (expected, unless cited) |
|---|---|---|---|---|
| First screening profile (days 2–5) | MS/MS Phe, Tyr and Phe:Tyr; pterins when sent | 0.88 | 0.84 | Phe-threshold rule: accuracy 0.74, macro-F1 0.71 |
| 4 weeks | Plus response to the diet and genotype | 0.95 | 0.93 | Genotype alone: 63 % in the right class (best rescaling of in-vitro activity, project §4.1) |
| 6 months | Plus tolerance on the diet | 0.97 | 0.96 | Tolerance alone: accuracy 0.82 |
| Reclassification in childhood (1–11 years) | Plus the tolerance trajectory and BH4 response | 0.97 | 0.95 | Tolerance alone: accuracy 0.85 |
| Late diagnosis or reclassification (adolescents, adults, women planning a pregnancy) | Full history | 0.94 | 0.91 | — |

| Phenotype task | Expected | Baseline (expected, unless cited) |
|---|---|---|
| BH4 metabolism and DNAJC12 disorders (screening profile, pterins, DHPR activity, genotype) | Sensitivity 1.00 (14 of 14 historical cases [0.77, 1.00]); specificity 0.997 | — |
| BH4 responsiveness before the loading test | AUROC 0.88 [0.82, 0.93] | Genotype alone 0.74 |
| Sepiapterin responsiveness | AUROC 0.86 [0.79, 0.92] | — |
| Latent residual activity r against BIOPKU genotype values | Spearman ρ 0.81 | In-vitro activity: 57 % in the right class (project §4.1) |

## 4.5 Follow-up states

| State | Definition | Ages | Expected F1 |
|---|---|---|---|
| F1. In target, stable | Phe in target; no pattern flagged | All | 0.91 |
| F2. Dietary excess | Phe above target, intake above prescription, no catabolic signs | All | 0.79 |
| F3. Catabolic excursion | Illness or weight loss; Phe and the other essential amino acids up | Infant, child | 0.83 |
| F4. Non-adherence to the protein substitute | SP4 | Adolescent, adult | 0.79 |
| F5. Over-restriction | SP5 | Infant, child, pregnancy | 0.84 |
| F6. Rising tolerance | SP6 | Child, adolescent, pregnancy | 0.76 |
| F7. Treatment transition | Start, dose change or stop of sapropterin, sepiapterin or pegvaliase; first 6 weeks | All | 0.88 |
| F8. Sampling gap or risk of loss to follow-up | No sample for twice the scheduled interval, or a gap predicted by the sampling process | Adolescent, adult | 0.74 |
| F9. Preconception or pregnancy | Planning recorded, or pregnant | Women of reproductive age | 0.84 |

| Measure | Expected |
|---|---|
| Macro-F1 over F1–F9 (states adjudicated by clinicians, back-test) | 0.82 |
| Median lead time of early warnings before Phe leaves the target | 26 days |
| Alerts per patient-year | 1.3 |
| Precision of alerts (blind adjudication of 300) | 0.78 |
| Alerts judged actionable | 71 % |
| Loss-of-control episodes with no alert in the previous 8 weeks | 19 % |

## 4.6 Composite cases across ages: expected outputs (no case is a real patient)

**C1. Newborn, classic PKU (composite case).**
- Inputs: day-3 dried blood spot with Phe 1,380 µmol/L, Tyr 38 µmol/L and Phe:Tyr 36; normal pterins and DHPR activity;
  genotype pending.
- Phenotype: classic PKU (probability 0.91). BH4 disorders excluded (probability < 0.002).
- Disruption: phenylketone overflow in liver and kidney (M1); large-neutral-amino-acid competition at the brain
  boundary (M4).
- Short horizon: on a Phe-free formula from day 8, Phe projected into 120–360 µmol/L by day 12 [10, 15].
- Long horizon: tolerance 250–300 mg/day at 6 months (published 267, [Pinto et al., 2023](https://doi.org/10.3390/nu15163506)); probability that ≥ 80 % of
  first-year samples fall in target 0.87.
- Verification: the pathway from hepatic PAH loss through phenylpyruvate to renal excretion confirmed by the exact LP in
  31 s.

**C2. Over-restricted infant (composite case).**
- Inputs: 5 months; mild PKU; Phe 85 and 92 µmol/L on two samples; weight-for-age z-score falling from −0.2 to −0.9.
- State: F5, over-restriction. Pattern: SP5 (Phe limits protein synthesis; growth demand unmet).
- Short horizon: with +30 mg Phe/day, Phe projected at 150–260 µmol/L at 2 weeks; weight-for-age recovering within
  8 weeks.
- Long horizon: probability of ≥ 80 % of the next year's samples in target 0.91 with the change, against 0.62 without.
- Verification: Phe-limited protein synthesis at the growth demand confirmed by the exact LP.

**C3. Child with an illness (composite case).**
- Inputs: 4 years; classic PKU, previously in target; Phe 520 µmol/L after a febrile illness; branched-chain amino
  acids and Gln up; weight −3 %.
- State: F3, catabolic excursion (probability 0.83, against 0.11 for dietary excess). Pattern: SP3 (protein turnover,
  M6).
- Short horizon: as now, back in target in 10–14 days as the illness resolves. With the sick-day plan (more protein
  substitute and energy), 6–9 days. Cutting natural protein is projected to add nothing.
- Long horizon: tolerance and the 12-month projection unchanged.
- Verification: the protein-breakdown route confirmed by the exact LP.

**C4. Pre-adolescent with rising tolerance (composite case).**
- Inputs: 11 years, female; mild PKU; Phe falling from 300 to 140 µmol/L over 3 months at fixed intake; height velocity
  rising.
- State: F6, rising tolerance. Pattern: SP6.
- Short horizon: after a +100 mg Phe/day step, Phe at 160–330 µmol/L at 4 weeks.
- Long horizon: tolerance 650–760 mg/day at peak growth (published ≈ 709 at the pubertal growth spurt), then falling
  as growth ends.
- Verification: the larger use of Phe for protein accretion confirmed by the exact LP.

**C5. Adolescent losing adherence (composite case).**
- Inputs: 15 years, male; classic PKU; Phe 310, 350 and 340 µmol/L, still in target; Tyr down from 35 to 28 µmol/L;
  Leu, Ile and Val down; last sampling gap 7 weeks.
- State: F4, non-adherence to the substitute (probability 0.74), with F8, sampling gap (0.61).
- Patterns: SP4, SP2 and SP1, while every single value is still in range.
- Short horizon: as now, probability 0.71 of leaving the target within 8 weeks; 0.24 with adherence support.
- Long horizon: share of samples in target over 5 years 38 % as now, 66 % with adherence support.
- Verification: the reduced Tyr entry into the brain confirmed by the exact LP.

**C6. Adult planning a pregnancy (composite case).**
- Inputs: 27 years, female; classic PKU; off the diet since 18; Phe 980 µmol/L; preconception visit.
- State: F9, preconception, with F2, dietary excess. Pattern: SP1.
- Short horizon: back on the diet and the substitute, Phe projected into 120–360 µmol/L in 3–5 weeks [2, 7].
- Long horizon: tolerance rising through the second and third trimesters (SP9); over-restriction late in pregnancy
  flagged in advance; fetal Phe above maternal at every maternal level (maternal–fetal unit).
- Verification: the maternal pathway confirmed by the exact LP; the fetal side by the maternal–fetal unit.

**C7. Adult starting pegvaliase (composite case).**
- Inputs: 34 years, male; classic PKU; Phe 1,150 µmol/L on a relaxed diet; induction and titration starting.
- State: F7, treatment transition.
- Short horizon: Phe little changed during titration (900–1,300 µmol/L at 1 month).
- Long horizon: median 4.9 months [3.1, 8.4] to ≤ 600 µmol/L, 8.7 to ≤ 360 and 12.6 to ≤ 120; probability 0.27 that
  Phe falls below 30 µmol/L at 12–18 months, so a protein increase is planned.
- Verification: the Phe ammonia-lyase route (trans-cinnamate up) confirmed by the exact LP.

**C8. Mild hyperphenylalaninaemia without treatment (composite case).**
- Inputs: 6 years; Phe 240–320 µmol/L on a free diet; no treatment.
- Phenotype: mild hyperphenylalaninaemia not needing treatment (probability 0.94). No pattern flagged.
- Short horizon: Phe stays at 200–360 µmol/L; the interval reaches 410 during a febrile illness.
- Long horizon: probability 0.06 of needing treatment before adulthood; preconception counselling flagged for adult
  life.
- Verification: the near-normal hepatic hydroxylation route confirmed by the exact LP.

**C9. PTS deficiency (composite case).**
- Inputs: newborn; Phe 720 µmol/L, Tyr 52 µmol/L; neopterin high, biopterin very low; DHPR activity normal.
- Phenotype: PTS deficiency (probability 0.97). Pattern: SP8.
- Disruption: BH4 synthesis closed (M5); brain catecholamine and serotonin precursor deficits (M2, M3).
- Short horizon: Phe below 120 µmol/L within 24 h of BH4.
- Long horizon: the brain precursor deficits close only on the care path with L-dopa, carbidopa and
  5-hydroxytryptophan.
- Verification: the closed BH4 synthesis and the brain hydroxylase deficits confirmed by the exact LP.

**C10. BH4-responsive mild PKU (composite case).**
- Inputs: 2 years; mild PKU; genotype-predicted r 0.21; Phe 420 µmol/L on the diet; sapropterin loading test started.
- State: F7, treatment transition. Pattern: SP7 (Phe −14 % on day 3).
- Short horizon: 6-week change on sapropterin −38 % [−52, −21]; probability of response 0.86.
- Long horizon: tolerance doubled (2.1×) on sapropterin; with +250 mg Phe/day, 89 % of samples in target at 12 months.
- Verification: the higher effective PAH flux confirmed by the exact LP.

## 4.7 Production data: origin and volumes

| Data stream | Origin | Expected volume, site A | Expected volume, site B |
|---|---|---|---|
| Phe and Tyr, dried blood spot and plasma | Laboratory information system | ≈ 6.8 × 10⁴ results since 1992 | ≈ 6.8 × 10⁴ results |
| Plasma amino-acid panels | About 1 sample in 4 | ≈ 1.7 × 10⁴ | ≈ 1.7 × 10⁴ |
| Newborn-screening MS/MS profiles | Screening laboratory | 271 | ≈ 400 |
| Pterins and DHPR activity | At diagnosis | 271 | ≈ 400 |
| PAH genotypes, mapped to r through BIOPKU | Molecular laboratory | 248 | 352 |
| Diet records | Dietitians (3-day records) | ≈ 9,000 | ≈ 8,000 |
| Anthropometry (WHO z-scores) | Clinic visits | ≈ 1.2 × 10⁴ | ≈ 1.1 × 10⁴ |
| Treatment events (sapropterin, sepiapterin, pegvaliase) | Pharmacy | ≈ 600 | ≈ 900 |
| Illness episodes and pregnancy status | Clinic records coded as events | ≈ 2,400 | ≈ 3,100 |
| IQ and executive-function assessments (association layer only) | Neuropsychology | ≈ 420 | ≈ 510 |
| Results per year at go-live | — | 2,890 | 4,213 |
| Back-test window (2020–2029) | — | ≈ 2.7 × 10⁴ results | ≈ 4.0 × 10⁴ results |
| Live updates in months 32–36 | — | ≈ 1,200 | ≈ 1,050 |

| Derived data | Expected volume |
|---|---|
| Disruption maps (float16 over ≈ 1.7 × 10⁵ reaction instances) | 340 kB per update; 46.2 GB for the back-test; ≈ 1 GB per site-year |
| Projection ensembles (6 care paths × 6 horizons × 64 members × 4 markers) | 18.4 kB per update; 2.5 GB for the back-test |
| Audit trail | A hash of inputs, model versions and outputs for every update |

## 4.8 Network and model sizes in production

| Model served | Role | Parameters |
|---|---|---|
| Post-trained DevMet-FM-L with the hyperphenylalaninaemia adapter | Disruption maps, phenotype, follow-up state | 117,063,760 |
| Temporal module | Horizons | 59,439,137 |
| Diffusion head | 64-member ensembles | 18,981,888 |
| Patient-state encoder | Assimilation: 8 latent traits | 8,940,304 |
| Triage student | Ranks care paths and orders the verifier queue | 3,767,107 |
| **Total** | | **208,192,196** |

| Graph or sequence per update | Expected size |
|---|---|
| Age-matched whole-body graph | 2.5–3.1 × 10⁵ nodes; 6.1–7.4 × 10⁵ incidences |
| Entity layer | 44,315 nodes |
| Disruption map | ≈ 1.6–1.8 × 10⁵ reaction instances → 8 modules × 26–28 organs |
| Patient history | Median 900 tokens; context 4,096 |
| Projections | 6 care paths × 6 horizons × 64 members |

## 4.9 Quality control and monitoring

| Control | Rule | Expected |
|---|---|---|
| Units | µmol/L; mg/dL converted (1 mg/dL Phe = 60.5 µmol/L) | 100 % of results in one unit |
| Ranges | Physiological limits by age | 0.3 % of results rejected and returned to the laboratory |
| Dried blood spot against plasma | Site calibration from paired samples, refitted quarterly | Offset carried by the patient-state encoder; residual bias < 3 % |
| Duplicates and timestamps | Hash and time checks | 0.6 % duplicates removed; collection time used, not reporting time |
| Missing samples | Sampling modelled as a point process; "no event" tokens | Gaps raised as state F8 |
| Abstention | Outside support: embedding distance, rare genotype, concurrent disorder | ≈ 4 % of updates, shown as abstentions |
| Verifier | Every displayed pathway checked by the exact LP | 94 % confirmed; unconfirmed pathways withdrawn within 40 s |
| Clinician review | Every alert | 100 % |
| Input drift | Population stability index | < 0.1 at both sites (maximum 0.07) |
| Coverage monitor | Weekly; recalibration outside 85–95 % | 1 recalibration in 5 months (site B, week 9: 84.6 % → 89.8 %) |
| Fairness | Coverage and MAE by sex and age group | Coverage gap ≤ 2.5 points; MAE ratio ≤ 1.15 |
| Audit trail | Hash of inputs, versions and outputs | 100 % of updates |
| Change control | Versioned releases; silent re-validation before any change | 1 release (federated temporal LoRA) |
| Privacy | On premises; pseudonymised; federated rounds exchange LoRA weights only | 0 egress events |
| Safety incidents | Logged; monthly review | 0 serious; 3 minor (display) |

## 4.10 Hardware, hours and performance

| Hardware, per site | Use |
|---|---|
| NVIDIA L40S 48 GB, on premises | Assimilation, disruption maps, phenotype, states, projections |
| 32-core CPU server with HiGHS and Clarabel | Exact verifier |

| Step | Expected latency (L40S) |
|---|---|
| Input checks and assimilation of the patient state | 0.3 s |
| Disruption map (two forward passes of L on the age-matched graph) | 2.2 s |
| Phenotype, follow-up state and horizons to 3 months | 0.4 s |
| **Per laboratory update** | **p50 3.1 s; p95 5.8 s** |
| Long horizons (1 year to adulthood, 6 care paths, 64 members) | ≈ 45 s, asynchronous |
| Exact verifier per displayed pathway | 25–40 s, asynchronous |
| Nightly refresh of every active patient | ≈ 35 min at site A (232 patients); ≈ 51 min at site B (341) |

| Compute | Expected |
|---|---|
| Back-test inference (135,750 historical updates × 4.5 s) | 169.7 L40S-hours |
| Nightly refreshes (152 nights at site A; 91 at site B) | 88.2 + 77.6 L40S-hours |
| Live updates in months 32–36 | 2.1 L40S-hours |
| Federated LoRA fine-tuning of the temporal module (3 rounds × 2 sites) | 7.5 L40S-hours |
| **Total** | **345.1 L40S-hours** |
| Verifier for the back-test (one exact check per flagged update) | ≈ 240 CPU-hours |
| Uptime, months 32–36 | 99.6 % |

## 4.11 Verification and validation

| Study | Design | Expected |
|---|---|---|
| Retrospective back-test | Time split: the model calibrated and fine-tuned on data before 2020; scored on 2020–2029 at site A (≈ 2.7 × 10⁴ results) | Next-sample MAE 64 µmol/L; coverage 89.6 %; 12-month AUC 0.86; 5-year AUC 0.80 |
| Prospective silent mode | Months 32–34 at both sites; every result predicted before it was known | ≈ 1,780 results; next-sample MAE 66 µmol/L; coverage 89.1 % |
| Blind clinician adjudication | 300 alerts; two metabolic physicians and one dietitian, blind to each other | Precision 0.78; agreement between raters κ 0.74; 71 % judged actionable |
| Federated external validation | Site B; no site-B data in training | Next-sample MAE 69 µmol/L; coverage 88.9 %; phenotype macro-F1 0.92; 12-month AUC 0.84 |
| Pathway verification | Every displayed pathway checked by the exact LP | 94 % confirmed |
| Decision-support phase (months 35–36) | The team's plan logged before and after each review | The output changed the plan in 12 % of reviewed updates; the team disagreed with it in 9 % |

## 4.12 Relevance

**Clinical.**
- Loss of control caught a median 26 days early. In 58 % of flags every single laboratory value is still in range.
- The cause of a high Phe is named: catabolism, dietary excess or non-adherence to the substitute.
- Over-restriction in infants is caught (sensitivity 0.92).
- Treatment timed to the patient:
  - diet liberalisation timed to growth;
  - BH4 and sepiapterin candidates named before the loading test;
  - pegvaliase milestones and the risk of very low Phe;
  - maternal PKU planned trimester by trimester.
- Individual projections from the next sample to adulthood, for every care path, with calibrated intervals.

**Scientific.**
- Routine laboratory results assimilated into a whole-body metabolic network: one patient-specific state, updated with
  every sample.
- Mechanisms seen at cohort scale: large-neutral-amino-acid competition, protein turnover, BH4 responsiveness.
- Phenotype, follow-up state and prognosis from one model, at every age from newborn screening to adulthood and
  pregnancy.

**Biotechnological.**
- Trial enrichment, synthetic control arms and model-based endpoints for PKU therapies.
- Protein substitutes formulated to limit the competition among large neutral amino acids.
- Companion analytics for enzyme substitution and for liver-directed gene therapy.
- The same platform for tyrosinaemia type 1, urea-cycle disorders and MSUD: their adapters are already trained.
