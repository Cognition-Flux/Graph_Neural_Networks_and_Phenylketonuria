# A developmental foundation graph model of human whole-body metabolism for inherited metabolic diseases

**Working name:** DevMet-FM · **Type:** research project, 36 months · **Status:** proposal (December 2026) ·
**Builds on:** `infant_wbm/` (pass 1 of the PKU whole-body study and the graph-learning programme)

## Summary

Inherited metabolic diseases (IEMs) are individually rare and collectively many: the international classification
lists 1,450 disorders. Whole-body metabolic models can already predict many of their biomarkers from stoichiometry
alone. But they are costly, static and silent about time, dose and treatment. This project builds **DevMet-FM**: a
graph foundation model of human whole-body metabolism, from fetus to adolescent. It is trained in the phases that
frontier language and diffusion models use, re-derived for a domain where an exact solver supplies the labels.

**Substrate.**
- A certified Human Developmental Metabolic Graph on Human-GEM v2.1.1, with genes and their AND/OR logic, organs,
  ages and a text description on every node.
- A certificate that every model in its LP family is feasible, meaningful, numerically healthy, and loop-free where it
  matters.

**Training phases.**
1. **Self-supervised pre-training** on masked incidences, reactions and subgraphs, in the order requested
   (topology, then thermodynamics, then chemistry). It is tested against the causal order and a mixed curriculum.
2. **Mid-training** on exact solver labels:
   - optimal values, support functions, phenotypic phase planes and min-norm fields under many objectives, diets and
     ages;
   - then gene knockouts, partial activities and treatments.
3. **Post-training** for IEMs. It uses the toolbox of language-model alignment: supervised fine-tuning, preference
   optimisation anchored to the physics, and the solver as verifier. It is scored on leakage-controlled exams by
   disease family.
4. **Text embeddings** (Qwen3-Embedding-8B) give every entity, and every unseen one, a representation.
5. **Time** runs through all phases:
   - age is a condition everywhere;
   - an autoregressive module, trained on simulated patients around a mechanistic Phe core, forecasts trajectories
     under diet and treatment.

**Preliminary results** from this repository shape the design:
- exact whole-body machinery;
- an exact defect → marker atlas of 256,007 LPs;
- the measured failure of graph networks to extrapolate at small scale;
- a measurement pass on Human-GEM v2.1.1, which shows that S is rank-deficient by construction and that optima are
  degenerate, and that min-norm points need a loop clean-up in floating point.

Every phase must beat a named baseline at a pre-registered gate (G0–G5) or be dropped.

**Keywords:** graph foundation model; whole-body metabolic model; Human-GEM; flux balance analysis; self-supervised
learning; post-training; inherited metabolic diseases; phenylketonuria; tyrosinaemia; developmental metabolism

```mermaid
flowchart LR
  SRC["Human-GEM v2.1.1<br/>WBMs, expression,<br/>GO, ChEBI, UniProt"] --> WP1["WP1 HDMG<br/>graph + LP family<br/>+ certificate"]
  WP1 --> LF["Label factory<br/>exact LP/QP,<br/>loop clean-up"]
  WP1 --> PT["WP2-3 Pre-training<br/>topology, then<br/>thermodynamics, then chemistry"]
  TXT["WP7 Text embeddings<br/>Qwen3-Embedding-8B"] --> PT
  PT --> MT1["WP4 Mid-training<br/>polytope geometry:<br/>optima, FVA, phase planes"]
  LF --> MT1
  MT1 --> MT2["WP5 Mid-training<br/>knockouts, dose,<br/>treatment"]
  LF --> MT2
  MT2 --> POST["WP6 Post-training<br/>IEM alignment,<br/>solver as verifier"]
  POST --> TIME["WP8 Temporal module<br/>trajectories under<br/>diet and treatment"]
  AGE["Age as a condition<br/>(all phases)"] -.-> PT
  AGE -.-> MT1
  AGE -.-> POST
  AGE -.-> TIME
  EVAL["WP9 Evaluation<br/>gates G0-G5,<br/>baseline ladder"] -.-> WP1
  EVAL -.-> PT
  EVAL -.-> MT2
  EVAL -.-> POST
  EVAL -.-> TIME
```

## Contents

1. [Problem and rationale](#1-problem-and-rationale)
2. [State of the art](#2-state-of-the-art)
3. [Where the frontier-model analogy holds, and where it breaks](#3-where-the-frontier-model-analogy-holds-and-where-it-breaks)
4. [Preliminary results](#4-preliminary-results-what-infant_wbm-established)
5. [Objectives and hypotheses](#5-objectives-and-hypotheses)
6. [Methods by work package](#6-methods-by-work-package)
7. [Work plan](#7-work-plan)
8. [Risks and mitigations](#8-risks-and-mitigations)
9. [Ethics, data governance and licences](#9-ethics-data-governance-and-licences)
10. [Resources and the label budget](#10-resources-and-the-label-budget)
11. [Expected outcomes and open science](#11-expected-outcomes-and-open-science)
12. [References](#12-references)
- Appendices: [A. Concept map](#appendix-a-concept-map) · [B. WP1 certificate checklist](#appendix-b-wp1-certificate-checklist) ·
  [C. Pre-registration](#appendix-c-pre-registration-template) · [D. Data sources and licences](#appendix-d-data-sources-versions-and-licences) ·
  [E. Notation](#appendix-e-notation)

## 1. Problem and rationale

**The clinical problem.** Inherited metabolic diseases are defects of single enzymes, transporters or cofactors.
- The ICIMD lists 1,450 of them in 24 categories ([Ferreira et al., 2021](https://doi.org/10.1002/jimd.12348)). IEMbase now describes 2,049 ([IEMbase, 2026](https://www.iembase.org)).
- Many are screened at birth. Chile, for example, has screened for PKU since 1992 ([Leal-Witt et al., 2021](https://doi.org/10.1590/2326-4594-jiems-2021-0003)), and Quebec for
  tyrosinaemia type 1 since 1970 ([Giguère & Berthier, 2017](https://doi.org/10.1007/978-3-319-55780-9_13)).
- Treatment is mostly lifelong diet, cofactors or drugs. The outcome depends on what happens over years:
  - how blood Phe tracks its targets as tolerance changes with age ([van Wegberg et al., 2017](https://doi.org/10.1186/s13023-017-0685-2); [Pinto et al., 2023](https://doi.org/10.3390/nu15163506));
  - how adherence decays in adolescence ([Jurecki et al., 2017](https://doi.org/10.1016/j.ymgme.2017.01.001));
  - how early a drug such as nitisinone starts ([Larochelle et al., 2012](https://doi.org/10.1016/j.ymgme.2012.05.022); [Chinsky et al., 2017](https://doi.org/10.1038/gim.2017.101)).

Clinicians reason about these diseases through biochemistry: which reactions are lost, which metabolites back up,
which organs compensate. A computable model of that biochemistry would support:
- differential diagnosis (the BH4 disorders that mimic PKU, for example);
- treatment design;
- the hundreds of IEMs too rare for trials.

**What whole-body models already do.** Organ-resolved constraint-based models of the whole human body join organ
models through blood and excretion:
- Harvey and Harvetta ([Thiele et al., 2020](https://doi.org/10.15252/msb.20198982));
- the infant day models ([Zaunseder et al., 2024](https://doi.org/10.1016/j.cmet.2024.05.006));
- the Human2 fetal and adult whole bodies ([Luo et al., 2026](https://doi.org/10.1073/pnas.2516511123)).

They predict known biomarkers of many IEMs from stoichiometry alone: Harvetta got 215 of 252 right across 57 disorders
([Thiele et al., 2020](https://doi.org/10.15252/msb.20198982)). This project's pass 1 rebuilt the infant models in Python and reproduced the PKU signature exactly
(4.1).

**Where they stop.** Pass 1 and the graph-learning programme measured the limits:
1. **Cost.** One whole-body LP takes 207 s on this project's machine, and an exact screen of 329 genes × 104 markers
   about 560 h (4.4).
2. **No time, dose or treatment.**
   - The models are steady states. Residual enzyme activity acts linearly (within 0.3 %).
   - Below a threshold the PAH problem is simply infeasible on a normal diet.
   - A clinical layer with one Phe pool washes out 3–4× too fast (4.1, 4.4).
3. **Magnitudes are set by the protocol.** The famous "+300 % Phe" of the PKU simulation is 1/(1 − 0.75), a constant
   of the 75 % rule (4.1).
4. **Answers are not unique.** FBA optima are degenerate: 5,871 of 7,180 basic variables sit at zero in Human-GEM's
   optimum (4.5). A vertex can carry loops; the unique min-norm point needs a clean-up in floating point (4.5, 6.1).
5. **No generalisation.** Each new organ, age, diet or genotype is a new LP. Nothing learned from one transfers to the
   next.

**Why a foundation model, and why now.** A network that has absorbed the solver's behaviour across organs, ages,
diets and perturbations could answer in 0.2 s what the solver answers in 207 s (4.4). It could generalise to contexts
never solved, and carry text and time that the LP cannot. Four developments make this feasible now:
- Human-GEM v2.1.1 is released, and DevelopWBM provides fetal and adult whole bodies on it ([SysBioChalmers Human-GEM contributors, 2026b](https://github.com/SysBioChalmers/Human-GEM/releases/tag/v2.1.1); [Luo & Li, 2025a](https://github.com/LiLabTsinghua/DevelopWBM)).
- Emulators trained on solver output outperform operational systems in weather ([Lam et al., 2023](https://doi.org/10.1126/science.adi2336); [Price et al., 2025](https://doi.org/10.1038/s41586-024-08252-9); [Bodnar et al., 2025](https://doi.org/10.1038/s41586-025-09005-y)) and
  scale in chemistry ([Batatia et al., 2025](https://doi.org/10.1063/5.0297006); [Merchant et al., 2023](https://doi.org/10.1038/s41586-023-06735-9)).
- Language-model post-training has a toolbox for aligning a pre-trained model with a verifier ([Ouyang et al., 2022](https://doi.org/10.52202/068431-2011); [Rafailov et al., 2023](https://doi.org/10.52202/075280-2338); [Guo et al., 2025](https://doi.org/10.1038/s41586-025-09422-z)).
- Open text embeddings strong enough to describe every metabolite, gene and disease are available ([Zhang et al., 2025](https://doi.org/10.48550/arXiv.2506.05176)).

The PoC also shows what does **not** work at small scale. Graph networks interpolated but did not extrapolate, and a
tree given one wild-type flux beat them (4.3). The design takes those failures as its starting constraints.

**The eight requested points, and where each is answered.**

| # | Requested | Work package | Objective | Hypothesis | Gate | Section |
|---|---|---|---|---|---|---|
| 0 | Map frontier training phases (LLMs, diffusion) to geometric deep learning | — | — | — | — | 2.1, 3, App. A |
| 1 | An exhaustive whole-body, multi-organ graph on Human-GEM v2.1.1 with enzymes, transporters and GPR. FBA-validated: feasible and meaningful per organ, realistic states, no infeasible loops, well-defined solutions, a healthy S. Semantic information on every node | WP1 | O1 | (certificate V1–V9) | G0 | 4.5, 6.1, App. B |
| 2 | Self-supervised pre-training on topology and geometry by masking zones and subgraphs | WP2 | O2 | H1 | G1 | 6.3 |
| 3 | Then thermodynamics (direction, reversibility), then chemistry (coefficients, charge) | WP2–WP3 | O2 | H2 | G1 | 6.3 |
| 4 | Mid-training on flux distributions under many objectives and steady states (phenotypic phase planes) | WP4 | O3 | H3, H8 | G2 | 6.4 |
| 5 | Mid-training on knockouts and deletions | WP5 | O4 | H4 | G2 | 6.5 |
| 6 | Post-training for IEMs (PKU, tyrosinaemia, others), drawing on LLM and diffusion post-training | WP6 | O5 | H5 | G3, G4 | 2.1, 6.6 |
| 7 | Text embeddings (Qwen3 8B) on every node: GO, literature, descriptions | WP7 | O6 | H6 | G4 | 6.7 |
| 8 | Time across all training (fetus → adolescent); autoregression for trajectories under treatment and diet, or their absence | WP8 | O7 | H7 | G5 | 6.8 |

Two points needed reframing, and the reframing is stated where it applies:
- **A healthy S cannot be non-singular.** S is rectangular and rank-deficient by construction. What must be
  non-singular and well-conditioned is the optimal basis. Section 6.1.3 gives the healthy form.
- **The requested order of pre-training is kept as the main arm,** reframed as a coarse-to-fine curriculum, and tested
  against two alternatives (6.3).

## 2. State of the art

Sources for this section:
- five literature reviews made for this proposal, with every reference checked against a primary record (DOI,
  Crossref, PubMed, arXiv or the publisher);
- the six reviews of the graph-learning programme (`infant_wbm/research_notes/`).

Preprints and abstract-only sources are flagged in section 12.

### 2.1 How frontier models are trained, phase by phase

**Pre-training.** Language models learn from text by masked prediction (BERT ([Devlin et al., 2019](https://doi.org/10.18653/v1/N19-1423))), by replaced-token
detection (ELECTRA ([Clark et al., 2020](https://openreview.net/forum?id=r1xMH1BtvB))) or by next-token prediction. Loss falls as a power law in parameters, data and
compute ([Kaplan et al., 2020](https://arxiv.org/abs/2001.08361)). Chinchilla's 400 models showed that parameters and tokens should grow together: a 70B model
trained on 1.4T tokens beat a 280B model trained with the same compute ([Hoffmann et al., 2022](https://doi.org/10.52202/068431-2176)).

Two results matter for a domain whose corpus is small:
- **Repetition.** Up to 4 epochs of repeated data are almost as good as fresh data. Returns fade after about 16, and
  no amount of repetition beats fresh data ([Muennighoff et al., 2023](https://doi.org/10.52202/075280-2191)).
- **Recycled labels.** Models trained on their own outputs degrade over generations ([Shumailov et al., 2024](https://doi.org/10.1038/s41586-024-07566-y)). A solver that
  labels exactly has no such loop, and DevMet-FM's labels come from one.

**Mid-training.** The term is recent and loosely defined:
- OLMo 2 calls its second stage mid-training. It takes 5–10 % of training FLOPs, decays the learning rate linearly to
  zero, and is "used to infuse new knowledge and patch deficiencies" ([Team OLMo et al., 2025](https://openreview.net/forum?id=2ezugTT9kU)).
- Surveys describe a phase between pre-training and fine-tuning. It keeps the pre-training objective while upsampling
  curated data ([Tu et al., 2025](https://arxiv.org/abs/2510.23081); [Mo et al., 2025](https://arxiv.org/abs/2510.06826)). Mixing specialised with general data beats continued pre-training on the
  specialised data alone ([Liu et al., 2026](https://openreview.net/forum?id=5PfEQzE9bf)).
- Llama 3 annealed its learning rate to zero on upsampled high-quality data at the end of pre-training. On the 8B model
  this raised GSM8k by 24.0 % and MATH by 6.4 %; on the 405B model the gain was negligible ([Grattafiori et al., 2024](https://arxiv.org/abs/2407.21783)).
- OLMo 2 averaged checkpoints annealed on different data orders. Merging "consistently produces equal or better
  performance than any individual training run" ([Team OLMo et al., 2025](https://openreview.net/forum?id=2ezugTT9kU)).
- Replay of a few per cent of old data limits forgetting in continued pre-training ([Ibrahim et al., 2024](https://openreview.net/forum?id=DimPeeCxKO)).

**Post-training.**

| Method | What it is | What the source shows |
|---|---|---|
| SFT + RLHF ([Ouyang et al., 2022](https://doi.org/10.52202/068431-2011)) | About 13k SFT prompts, a 6B reward model trained on 33k prompts, PPO with a KL penalty (β = 0.02) | Outputs of the 1.3B InstructGPT model were preferred to those of 175B GPT-3. The "alignment tax" on public benchmarks was reduced by mixing pre-training gradients into PPO, not by raising the KL coefficient 100× |
| DPO ([Rafailov et al., 2023](https://doi.org/10.52202/075280-2338)) | Preference optimisation without a reward model, against a frozen reference | Now the standard step between SFT and RL ([Lambert et al., 2025](https://openreview.net/forum?id=i1uGbfHHpH)) |
| Constitutional AI ([Bai et al., 2022](https://arxiv.org/abs/2212.08073)) | Written principles in place of human labels | Preprint |
| RL with verifiable rewards; GRPO ([Shao et al., 2024](https://arxiv.org/abs/2402.03300); [Lambert et al., 2025](https://openreview.net/forum?id=i1uGbfHHpH); [Guo et al., 2025](https://doi.org/10.1038/s41586-025-09422-z)) | Rewards from an automatic checker; the baseline is estimated from a group of samples, with no critic | DeepSeek-R1-Zero raised AIME pass@1 from 15.6 % to 77.9 % with rule-based rewards only, because "neural reward models are susceptible to reward hacking". Tülu 3 found partial verifiers gamed when the KL coefficient was low |
| Reward over-optimisation ([Gao et al., 2023](https://arxiv.org/abs/2210.10760); [Skalse et al., 2022](https://doi.org/10.52202/068431-0687)) | Proxy reward rises while true quality falls | The main risk of every reward-based step |
| Distillation ([Hinton et al., 2015](https://arxiv.org/abs/1503.02531)) | Small student, large teacher | Fast triage models |
| WiSE-FT and model merging ([Wortsman et al., 2022b](https://doi.org/10.1109/CVPR52688.2022.00780); [Wortsman et al., 2022a](https://arxiv.org/abs/2203.05482)) | Interpolate fine-tuned with base weights | Keeps robustness that fine-tuning loses |
| LoRA ([Hu et al., 2022](https://openreview.net/forum?id=nZeVKeeFYf9); [Biderman et al., 2024](https://openreview.net/forum?id=aloEru2qCG)) | Low-rank adapters | "Learns less and forgets less" than full fine-tuning |

**Diffusion and flow models** learn distributions, not point estimates ([Ho et al., 2020](https://arxiv.org/abs/2006.11239); [Song et al., 2021](https://openreview.net/forum?id=PxTIG12RRHS); [Lipman et al., 2023](https://openreview.net/forum?id=PqvMRDCJT9t)).
- Classifier-free guidance trades diversity for fidelity ([Ho & Salimans, 2022](https://openreview.net/forum?id=qw8AKxfYbI)).
- Reward fine-tuning comes in several forms:
  - policy gradients (DDPO ([Black et al., 2024](https://arxiv.org/abs/2305.13301)));
  - backpropagation through sampling (DRaFT ([Clark et al., 2024](https://openreview.net/forum?id=1vmSEVL19f)));
  - preference pairs (Diffusion-DPO ([Wallace et al., 2024](https://doi.org/10.1109/CVPR52733.2024.00786))).
- DRaFT names the failure that matters here: under reward hacking, "the fine-tuned model loses diversity and collapses
  to generate a certain high-reward image". In metabolic terms that is the loss of alternative optima.

**Scientific emulators** are the closest template, because they too are trained on simulation output.

| Model | Recipe | Result |
|---|---|---|
| GraphCast ([Lam et al., 2023](https://doi.org/10.1126/science.adi2336)) | A 36.7M-parameter encode–process–decode GNN. One-step training, then 11,000 updates with roll-outs growing from 2 to 12 steps | Beats the best operational deterministic system on 90 % of 1,380 targets. Longer MSE roll-outs blur |
| GenCast ([Price et al., 2025](https://doi.org/10.1038/s41586-024-08252-9)) | A conditional diffusion model of the next 12-h state, never trained on its own roll-outs | Ensembles more skilful than ECMWF's on 97.2 % of 1,320 targets; spread/skill close to 1 |
| Aurora ([Bodnar et al., 2025](https://doi.org/10.1038/s41586-025-09005-y)) | 1.3B parameters, pre-trained on over a million hours of mixed Earth-system data, then short-lead fine-tuning, then LoRA roll-out fine-tuning with the pushforward trick and a replay buffer | Beats operational systems on several tasks at orders of magnitude lower cost |
| NeuralGCM ([Kochkov et al., 2024](https://doi.org/10.1038/s41586-024-07744-y)) | A differentiable dynamical core with learned physics, trained end to end on roll-outs growing from 6 h to 5 days | Stable in 35 of 37 two-year runs; learned parts trained offline risk drift |
| GNS, MeshGraphNets ([Sanchez-Gonzalez et al., 2020](https://arxiv.org/abs/2002.09405); [Pfaff et al., 2021](https://openreview.net/forum?id=roNqYL0_XP)) | Input noise sized from the one-step error | Stable over hundreds to thousands of steps |
| ClimaX, MPP, Poseidon ([Nguyen et al., 2023](https://arxiv.org/abs/2301.10343); [McCabe et al., 2024](https://doi.org/10.52202/079017-3791); [Herde et al., 2024](https://doi.org/10.52202/079017-2311)) | Pre-trained on many simulated systems | Transfer to physics not seen in pre-training |

Atomistic foundation models supply the closest recipe for solver labels, and the strongest evidence that it scales:
- MACE-MP-0, UMA and GNoME ([Batatia et al., 2025](https://doi.org/10.1063/5.0297006); [Wood et al., 2025](https://doi.org/10.52202/085713-4310); [Merchant et al., 2023](https://doi.org/10.1038/s41586-023-06735-9)) train one graph network on a
  consistent solver corpus.
- They give each label source its own fidelity embedding, fine-tune on about a hundred new labels, and replay old data
  to prevent forgetting.
- Label-free denoising before solver labels gave improvements "between 17 % and 70 %" ([Neumann et al., 2024](https://arxiv.org/abs/2410.22570)) (preprint).

### 2.2 Graph foundation models and graph self-supervised learning

**Objectives.** Graph self-supervision has two families:
- **masked and generative** methods: GraphMAE and GraphMAE2 reconstruct masked features with a scaled cosine error;
  MaskGAE masks edges and paths; S2GAE; GPT-GNN ([Hou et al., 2022](https://doi.org/10.1145/3534678.3539321); [Hou et al., 2023](https://doi.org/10.1145/3543507.3583379); [Li et al., 2023](https://doi.org/10.1145/3580305.3599546); [Tan et al., 2023](https://doi.org/10.1145/3539597.3570404); [Hu et al., 2020a](https://doi.org/10.1145/3394486.3403237));
- **contrastive and bootstrapped** methods: DGI, GraphCL, BGRL ([Veličković et al., 2019](https://arxiv.org/abs/1809.10341); [You et al., 2020](https://arxiv.org/abs/2010.13902); [Thakoor et al., 2022](https://arxiv.org/abs/2102.06514)).

**Pre-training can hurt.**
- In the founding study, naive strategies transferred negatively on 2 of 8 molecular datasets and 13 of 40 protein
  tasks. Only combined node- and graph-level objectives avoided it ([Hu et al., 2020c](https://arxiv.org/abs/1905.12265)).
- A later benchmark found pre-training "not always" significantly better than none, with hyperparameters mattering more
  than the pretext task ([Sun et al., 2022](https://neurips.cc/virtual/2022/poster/53060)).
- Probing studies recommend judging representations by frozen-feature probes ([Akhondzadeh et al., 2023](https://proceedings.mlr.press/v206/akhondzadeh23a.html); [Wang et al., 2023](https://proceedings.neurips.cc/paper_files/paper/2023/hash/d6dc15cc2442a40904e704d624d1fbe8-Abstract.html)). The PoC reached the same conclusion the hard way (L5).

**Transfer.** Two results mark the limits of transfer:
- When a model's vocabulary does not depend on the graph, transfer works. ULTRA has 177k parameters and reaches
  zero-shot MRR 0.395 against 0.344 for per-graph supervised models over 40 knowledge graphs ([Galkin et al., 2024](https://arxiv.org/abs/2310.04562)).
- When the link between graphs is text alone, it can fail: One-for-All scores zero-shot AUC 35.67 on HIV, below
  chance ([Liu et al., 2024](https://arxiv.org/abs/2310.00149)).

**Biomedical knowledge graphs** supply two evaluation designs that carry over to inherited metabolic diseases:
- TxGNN holds out whole disease areas, metabolic disorders among them. It gained 49.2 % on indications and 35.1 % on
  contraindications in zero-shot drug repurposing ([Huang et al., 2024](https://doi.org/10.1038/s41591-024-03233-x)).
- SHEPHERD trained only on simulated patients: 42,680 of them, 20 per disorder. It ranked the causal gene first for
  40 % of 465 real patients of the Undiagnosed Diseases Network ([Alsentzer et al., 2023](https://doi.org/10.1038/s41467-023-41980-6); [Alsentzer et al., 2025](https://doi.org/10.1038/s41746-025-01749-1)).

**Scaling.**
- Data should be counted in edges, depth matters, and models too large for their data collapse
  ([Liu et al., 2025](https://proceedings.mlr.press/v269/liu25c.html)).
- MolGPS scaled supervised molecular pre-training to 3B parameters. Width drove the gains, label count came second,
  and one label source (L1000) hurt ([Sypetkowski et al., 2024](https://neurips.cc/virtual/2024/poster/93869)).
- The first fitted scaling law for a billion-parameter heterogeneous graph transformer, pre-trained by masked link
  prediction alone, gives exponents α_N ≈ 0.70 and α_D ≈ 0.19 ([Bechler-Speicher et al., 2026](https://arxiv.org/abs/2602.04768)) (preprint).

**Architectures.**
- Heterogeneous graph transformers ([Hu et al., 2020b](https://doi.org/10.1145/3366423.3380027)) and GraphGPS ([Rampášek et al., 2022](https://arxiv.org/abs/2205.12454)) mix local message passing with global
  attention.
- Sign-invariant spectral encodings ([Lim et al., 2023](https://arxiv.org/abs/2202.13013)) and learnable positional encodings ([Dwivedi et al., 2022](https://arxiv.org/abs/2110.07875)) add
  position.
- Over-squashing limits how far messages travel through bottlenecks ([Alon & Yahav, 2021](https://arxiv.org/abs/2006.05205); [Topping et al., 2022](https://arxiv.org/abs/2111.14522)),
  which is the case for a whole body joined through blood.
- For LPs specifically, message-passing networks can represent feasibility, optimal value and an optimal solution when
  the inputs separate the instances ([Chen et al., 2023a](https://arxiv.org/abs/2209.12288)). Some mixed-integer and quadratic properties need more expressive
  networks ([Chen et al., 2023b](https://arxiv.org/abs/2210.10759); [Chen et al., 2024c](https://arxiv.org/abs/2406.05938)).

### 2.3 Human metabolic reconstructions, whole-body models and their validation

**Human-GEM.** Human-GEM unified the human reconstructions ([Robinson et al., 2020](https://doi.org/10.1126/scisignal.aaz1482)). Version 2 ("Human2") added curation
assisted by GPT-4 ([Luo et al., 2026](https://doi.org/10.1073/pnas.2516511123)):
- 26,246 gene–reaction pairs were screened against UniProt and HPA text: 7,774 consistent, 2,195 inconsistent and
  16,277 inconclusive;
- every inconsistent call was reviewed by hand, 210 of them were false negatives, and the net result was 1,135
  updated rules and 203 genes removed.

Version 2.1.1 (12,748 reactions, 8,374 metabolites, 2,870 genes) is the current release; v2.1.0 corrected 211
stoichiometries relative to v2.0.1 ([SysBioChalmers Human-GEM contributors, 2026a](https://github.com/SysBioChalmers/Human-GEM/releases/tag/v2.1.0); [SysBioChalmers Human-GEM contributors, 2026b](https://github.com/SysBioChalmers/Human-GEM/releases/tag/v2.1.1)).

**Upstream checks.** Human-GEM's continuous-integration gates are YAML round-trips, the 57 essential tasks, a COBRApy
check, MEMOTE and MACAW. None tests loops, uniqueness or LP conditioning ([Luo et al., 2026](https://doi.org/10.1073/pnas.2516511123)). Context-specific models come
from tINIT and ftINIT, which protect metabolic tasks ([Agren et al., 2014](https://doi.org/10.1002/msb.145122); [Gustafsson et al., 2023](https://doi.org/10.1073/pnas.2217868120); [Richelle et al., 2019](https://doi.org/10.1371/journal.pcbi.1006867)).

**Whole-body models.**
- Harvey and Harvetta joined 26 organs and 6 blood cell types with more than 80,000 reactions. They predicted
  215 of 252 known biomarkers across 57 IEMs for Harvetta (85.3 %), against 50.2 % for Recon3D alone ([Thiele et al., 2020](https://doi.org/10.15252/msb.20198982)).
- Infant whole-body models cover days 1–180 ([Zaunseder et al., 2024](https://doi.org/10.1016/j.cmet.2024.05.006)).
- DevelopWBM provides fetal, adult (20–49 years) and elderly (60–79 years) Human2 whole bodies ([Luo & Li, 2025a](https://github.com/LiLabTsinghua/DevelopWBM); [Luo et al., 2026](https://doi.org/10.1073/pnas.2516511123)).
- **No public model covers infancy to adolescence on Human-GEM.**

**Loops and energy.**
- Energy-generating cycles were found in 238 of 350 published models. They typically inflate maximal biomass by
  25 % ([Fritzemeier et al., 2017](https://doi.org/10.1371/journal.pcbi.1005494)).
- Component contribution estimates ΔrG'° for 72 % of Recon 1's internal reactions ([Noor et al., 2013](https://doi.org/10.1371/journal.pcbi.1003098); [Beber et al., 2022](https://doi.org/10.1093/nar/gkab1106)). A compound
  without a structure gets no estimate.
- Exact loopless FBA is NP-hard ([Müller & Bockmayr, 2013](https://doi.org/10.1093/bioinformatics/btt059)), and full enumeration of infeasible cycles did not finish in a week on
  Recon3D ([Pavan Kumar & Bhatt, 2025](https://doi.org/10.1016/j.isci.2025.113005)). What scales is per-solution removal with one extra LP (CycleFreeFlux ([Desouki et al., 2015](https://doi.org/10.1093/bioinformatics/btv096))) and
  loopless constraints ([Schellenberger et al., 2011](https://doi.org/10.1016/j.bpj.2010.12.3707)).

**Numerics.**
- Whole-body LPs are badly scaled: in one, coefficients span 1e-6 to 2e4, and quad precision is still recommended
  after lifting ([COBRA Toolbox developers, n.d.](https://opencobra.github.io/cobratoolbox/stable/tutorials/analysis/numCharact/tutorial_numCharactWBM.html)).
- Double-precision solvers have reported false infeasibility on multiscale models ([Sun et al., 2013](https://doi.org/10.1186/1471-2105-14-240)). DQQ (one double, then
  two quad-precision solves) ([Ma et al., 2017](https://doi.org/10.1038/srep40863)) and SoPlex iterative refinement ([Gleixner et al., 2016](https://doi.org/10.1287/ijoc.2016.0692)) give reference solutions.
- GPU first-order methods (PDLP ([Applegate et al., 2021](https://proceedings.neurips.cc/paper/2021/hash/a8fbbd3b11424ce032ba813493d95ad7-Abstract.html)), cuPDLP ([Lu & Yang, 2025](https://doi.org/10.1287/opre.2024.1069))) are benchmarked at a default relative tolerance
  of 1e-4 ([Blin, 2024](https://developer.nvidia.com/blog/accelerate-large-linear-programming-problems-with-nvidia-cuopt)). On GEMs, a GPU solver without per-constraint checks returned 372,156 mass-balance
  violations ([Zare et al., 2026](https://arxiv.org/abs/2610.24106)) (preprint).

**Uniqueness and geometry.**
- L2-regularised FBA has a unique solution; parsimonious (L1) FBA "does not, however, necessarily" ([Kim et al., 2016](https://doi.org/10.1371/journal.pone.0157101)).
- Geometric FBA returns a unique, central, loop-free optimum ([Smallbone & Simeonidis, 2009](https://doi.org/10.1016/j.jtbi.2009.01.027)).
- FBApro projects onto the null space of S in closed form, but enforces no bounds ([Bruner & Singh, 2026](https://doi.org/10.4230/LIPIcs.WABI.2026.26)).
- FVA ([Mahadevan & Schilling, 2003](https://doi.org/10.1016/j.ymben.2003.09.002)), phenotypic phase planes ([Edwards et al., 2002](https://doi.org/10.1002/bit.10047)), MOMA ([Segrè et al., 2002](https://doi.org/10.1073/pnas.232349399)) and ROOM ([Shlomi et al., 2005](https://doi.org/10.1073/pnas.0406346102)) are the
  classical descriptors of the polytope and of its response to perturbation.
- GPR rules can be made stoichiometric, so that genes become variables of the LP ([Machado et al., 2016](https://doi.org/10.1371/journal.pcbi.1005140)).

**Physiology by age.**
- Reference organ masses from birth to adulthood ([ICRP, 2002](https://www.icrp.org/publication.asp?id=ICRP+Publication+89)).
- The brain's share of resting glucose use: 52.5 % at birth, peaking at 66.3 % near age 4, 19.1 % in adult men
  ([Kuzawa et al., 2014](https://doi.org/10.1073/pnas.1323099111)).
- Total and basal energy expenditure across the life course ([Pontzer et al., 2021](https://doi.org/10.1126/science.abe5017)); infant energy requirements ([FAO/WHO/UNU, 2004](https://www.fao.org/4/y5686e/y5686e00.htm)).

### 2.4 Machine learning on metabolic models

The graph-learning programme's review found four families ([`gnn_on_metabolic_models.md`](../research_notes/Graph%20learning%20for%20PKU%20metabolic%20models/gnn_on_metabolic_models.md)):
- attention networks on flux-weighted reaction graphs for gene essentiality (FlowGAT, FluxGAT, HyperGenie);
- hypergraph link prediction for gap-filling (CHESHIRE and successors);
- hybrid networks that carry stoichiometric constraints in a layer or a loss, without being graph networks (AMN,
  MINN, NEXT-FBA);
- flux sampling fed to classical classifiers.

Gains over FBA are real but modest, depend on experimental labels and are rarely tested on unseen knockouts or
models.

Results in this area are fragile:
- A reported Recon3D reaction-activity AUROC of 0.9864 came from released features that were all zeros
  ([Phongwattana & Chan, 2026](https://doi.org/10.64898/2026.09.02.748315)) (preprint).
- On a Recon3D flux-range task, XGBoost beat a graph network (RMSE 81.55 against 122.16) ([Can et al., 2026](https://doi.org/10.1186/s12859-026-06500-5)).

The closest precedents are not what DevMet-FM proposes:
- **Canopy**, a heterograph foundation model for metabolic engineering ([Bowden et al., 2026](https://arxiv.org/abs/2607.06224)) (workshop paper):
  - four self-supervised objectives on a 6.86M-node knowledge graph with frozen ESM-2, MoLFormer and PubMedBERT
    features;
  - one downstream task (titre, R² 0.413 against 0.236 for XGBoost);
  - no graph-free control.
- A poster pre-trained by masked-flux prediction for one yeast strain ([Li et al., 2026](https://neurips.cc/virtual/2026/loc/atlanta/poster/150995)) (abstract only).
- Learned thermodynamics: dGbyG predicts ΔrG with a graph network ([Fan et al., 2025](https://doi.org/10.1016/j.cels.2025.101393)).

**No neural surrogate, embedding or graph model built on an organ-resolved human whole-body model was found.** Nor
was any model mid-trained on exact LP/QP labels across organs and ages, or post-trained for inherited metabolic
diseases.

### 2.5 Text and multimodal embeddings

**Qwen3-Embedding** ([Zhang et al., 2025](https://doi.org/10.48550/arXiv.2506.05176)) comes in 0.6B, 4B and 8B sizes, with 1,024, 2,560 and 4,096 dimensions:
- Matryoshka truncation to any width from 32 up; a 32k-token context; Apache-2.0; released 5 June 2025;
- the 8B model was first on MMTEB at release (70.58).

No training-data cutoff is published for it or for Qwen3 ([Yang et al., 2025](https://arxiv.org/abs/2505.09388); [Stanford CRFM, 2025](https://crfm.stanford.edu/fmti/December-2025/company-reports/Alibaba_FinalReport_FMTI2025.html)).

**Alternatives** are compared as ablations:
- biomedical encoders: MedCPT, BioLORD, SapBERT ([Jin et al., 2023](https://doi.org/10.1093/bioinformatics/btad651); [Remy et al., 2024](https://doi.org/10.1093/jamia/ocae029); [Liu et al., 2021](https://doi.org/10.18653/v1/2021.naacl-main.334));
- protein models: ESM-2 ([Lin et al., 2023](https://doi.org/10.1126/science.ade2574));
- molecular encoders: MoLFormer, Uni-Mol ([Ross et al., 2022](https://doi.org/10.1038/s42256-022-00580-7); [Zhou et al., 2023](https://iclr.cc/virtual/2023/poster/11617));
- structure–text alignment: MoleculeSTM ([Liu et al., 2023](https://doi.org/10.1038/s42256-023-00759-6)).

**Text with graphs.**
- Frozen sentence embeddings are the robust default when labels are scarce: 82.56 against 59.23 for a fine-tuned
  language model on Cora ([Chen et al., 2024a](https://doi.org/10.1145/3655103.3655110)).
- LLM-written explanations as node text help (TAPE: ogbn-arxiv 0.7083 → 0.7750) ([He et al., 2024](https://iclr.cc/virtual/2024/poster/18640)).
- Bridging frozen unimodal encoders through a knowledge graph works (BioBridge, about 76 % above the best
  knowledge-graph-embedding baseline in cross-modal retrieval) ([Wang et al., 2024](https://proceedings.iclr.cc/paper_files/paper/2024/hash/4a5a9f5c15632e9f52c9c1ba4134f13c-Abstract-Conference.html)).
- Gene-text embeddings such as GenePT are strong features ([Chen & Zou, 2025](https://doi.org/10.1038/s41551-024-01284-6); [Istrate et al., 2024](https://doi.org/10.1101/2024.10.23.619972)).
- Simple text baselines beat text-space graph foundation models zero-shot ([Chen et al., 2024b](https://proceedings.neurips.cc/paper_files/paper/2024/hash/0e0b39c69663e9c073739adf547ed778-Abstract-Datasets_and_Benchmarks_Track.html); [Li et al., 2024](https://neurips.cc/virtual/2024/poster/97881)).

**Leakage** is now measured, and section 6.7 builds its controls from these results:
- node text that restates the label ([Wu et al., 2026](https://arxiv.org/abs/2611.11118)) (preprint);
- knowledge stored in the model's weights: gene symbols alone recover more than 64 % of pathways
  ([Cai et al., 2025](https://doi.org/10.64898/2025.12.19.695582));
- the general taxonomy ([Kapoor & Narayanan, 2023](https://doi.org/10.1016/j.patter.2023.100804)) and inverse-edge leakage in knowledge graphs ([Dettmers et al., 2018](https://doi.org/10.1609/aaai.v32i1.11573)).

### 2.6 Models of health trajectories in time

**Generative transformers over clinical events.**
- Delphi-2M models the natural history of over 1,000 diseases ([Shmatko et al., 2025](https://doi.org/10.1038/s41586-025-09529-3)):
  - age as continuous sine and cosine features;
  - a waiting-time head, and "no event" padding;
  - mean AUC about 0.76, falling to 0.70 at 10 years ahead;
  - trained on synthetic data alone it lost about three points, and it transferred to Danish registries without
    retraining (0.67 against 0.69).
- Foresight, ETHOS, CEHR-GPT and BEHRT use event or interval tokens ([Kraljevic et al., 2024](https://doi.org/10.1016/S2589-7500(24)00025-6); [Renc et al., 2024](https://doi.org/10.1038/s41746-024-01235-0); [Pang et al., 2024](https://arxiv.org/abs/2402.04400); [Li et al., 2020](https://doi.org/10.1038/s41598-020-62922-y)).
- MOTOR showed that time-to-event pre-training beats plain autoregression ([Steinberg et al., 2024](https://arxiv.org/abs/2301.03150)).

**Continuous time and hybrids.**
- Neural and latent ODEs ([Chen et al., 2018](https://arxiv.org/abs/1806.07366); [Rubanova et al., 2019](https://arxiv.org/abs/1907.03907)); latent ODEs also model observation times as a point process.
- Neural CDEs ([Kidger et al., 2020](https://arxiv.org/abs/2005.08926)).
- Universal differential equations, which keep a mechanistic core and learn residuals ([Rackauckas et al., 2020](https://arxiv.org/abs/2001.04385)) (preprint).
- Dynamic FBA, which calls an LP at each step ([Mahadevan et al., 2002](https://doi.org/10.1016/S0006-3495(02)73903-9)).

**Phe kinetics.**
- Kaufman's whole-body model gives the PAH and transamination constants. It maps residual activity to steady-state Phe
  and clearance half-life ([Kaufman, 1999](https://doi.org/10.1073/pnas.96.6.3160)).
- Charbonneau et al. added dietary absorption and renal loss. Blood Phe settles about 5 days after a diet change
  ([Charbonneau et al., 2021](https://doi.org/10.1038/s42003-021-02183-1)).

### 2.7 Natural history and treatment of inherited metabolic diseases

**Catalogues and registries.**
- The ICIMD classifies 1,450 disorders in 24 categories ([Ferreira et al., 2021](https://doi.org/10.1002/jimd.12348)). IEMbase lists 2,049 ([Lee et al., 2018](https://doi.org/10.1038/gim.2017.108); [IEMbase, 2026](https://www.iembase.org)).
- Orphanet counts 6,172 rare diseases, 71.9 % of them genetic ([Nguengang Wakap et al., 2020](https://doi.org/10.1038/s41431-019-0508-0)).
- The registries hold longitudinal data under consortium governance:
  - E-IMD, over 1,100 patients with organic acidurias and urea-cycle disorders ([Kölker et al., 2015](https://doi.org/10.1007/8904_2015_408); [E-IMD, 2026](https://www.e-imd.org/e-imd-registry));
  - U-IMD, 3,861 registered ([Opladen et al., 2021](https://doi.org/10.1186/s13023-021-01726-3); [MetabERN, 2026](https://metab.ern-net.eu/uimd-2/)). In U-IMD the median diagnostic delay is 270 days
    ([Teinert et al., 2026](https://doi.org/10.1016/j.gim.2026.102554)).

**PKU over the life course.**
- Targets: 120–360 µmol/L under 12 years and 120–600 after in Europe ([van Wegberg et al., 2017](https://doi.org/10.1186/s13023-017-0685-2)); 120–360 for life in the US
  ([Vockley et al., 2014](https://doi.org/10.1038/gim.2013.157)).
- Phe tolerance rises from 267 mg/day at 6 months to about 709 at the pubertal growth spurt ([Pinto et al., 2023](https://doi.org/10.3390/nu15163506)).
- Control worsens with age ([Walter et al., 2002](https://doi.org/10.1016/S0140-6736(02)09334-0); [Ahring et al., 2011](https://doi.org/10.1038/ejcn.2010.258); [Jurecki et al., 2017](https://doi.org/10.1016/j.ymgme.2017.01.001)).
- Each 100 µmol/L in the critical period costs 1.3–3.1 IQ points ([Waisbren et al., 2007](https://doi.org/10.1016/j.ymgme.2007.05.006)).
- Treatment effects are published as trials: sapropterin ([Levy et al., 2007](https://doi.org/10.1016/S0140-6736(07)61234-3)), pegvaliase ([Thomas et al., 2018](https://doi.org/10.1016/j.ymgme.2018.03.006); [Harding et al., 2024](https://doi.org/10.1016/j.ymgmr.2024.101084)),
  sepiapterin ([Muntau et al., 2024](https://doi.org/10.1016/S0140-6736(24)01556-3)).
- In Chile, screening began in 1992. The follow-up cohort has 271 patients, and the protein substitute has been
  subsidised for life since 2017 ([Leal-Witt et al., 2021](https://doi.org/10.1590/2326-4594-jiems-2021-0003)).

**Tyrosinaemia type 1** is the treatment-response exemplar.
- NTBC blocks HPD upstream of the defect ([Lindstedt et al., 1992](https://doi.org/10.1016/0140-6736(92)92685-9)).
- In Quebec, liver transplantation was needed in 71 % of never-treated and 26 % of late-treated patients, and in none
  of the early-treated ([Larochelle et al., 2012](https://doi.org/10.1016/j.ymgme.2012.05.022)).
- Liver cancer occurs in < 1 % when NTBC starts before age 1, and in 35 % when it starts after age 7 ([Chinsky et al., 2017](https://doi.org/10.1038/gim.2017.101)).
- Quebec moved from tyrosine to succinylacetone as the first-tier screening marker after missing four cases with
  tyrosine screening ([Giguère & Berthier, 2017](https://doi.org/10.1007/978-3-319-55780-9_13)).

### 2.8 The gap

| Needed for DevMet-FM | Exists | Missing |
|---|---|---|
| A certified whole-body human model from fetus to adolescent on the latest reconstruction | Human-GEM v2.1.1; fetal and adult Human2 WBMs; Recon3D-lineage infant WBMs | Infant-to-adolescent models on Human-GEM; any certificate for loops, uniqueness and conditioning |
| A foundation model trained on the solver | Atomistic and Earth-system emulators; LP-GNN theory | Any graph model mid-trained on exact LP/QP labels of a human whole body |
| Self-supervised pre-training on metabolic networks | Canopy (microbial, one task); graph SSL methods | Pre-training on Human-GEM with probes against an untrained network |
| IEM post-training | TxGNN and SHEPHERD designs; the 57-IEM benchmark | A model aligned to IEMs with a solver as verifier and leakage-controlled exams |
| Text on every node | Qwen3-Embedding; leakage controls | Their use on a metabolic graph with redacted, time-split exams |
| Time | Delphi-2M, MOTOR, dFBA, Kaufman's model | A developmental, treatment-aware trajectory model coupled to a whole-body metabolic emulator |

## 3. Where the frontier-model analogy holds, and where it breaks

**The phases transfer; the reasons behind them must be re-checked.** A frontier model is trained in phases. Each
phase has its own data and objective:
1. self-supervised pre-training on a very large corpus ([Kaplan et al., 2020](https://arxiv.org/abs/2001.08361); [Hoffmann et al., 2022](https://doi.org/10.52202/068431-2176));
2. mid-training, which anneals on curated, higher-value data and extends context ([Grattafiori et al., 2024](https://arxiv.org/abs/2407.21783); [Team OLMo et al., 2025](https://openreview.net/forum?id=2ezugTT9kU));
3. post-training: supervised fine-tuning, preference optimisation, and reinforcement learning with verifiable
   rewards ([Ouyang et al., 2022](https://doi.org/10.52202/068431-2011); [Rafailov et al., 2023](https://doi.org/10.52202/075280-2338); [Guo et al., 2025](https://doi.org/10.1038/s41586-025-09422-z));
4. distillation into cheaper models.

The phases carry over to a graph model of human metabolism. Several of the reasons behind them do not, and the design
follows from where they break:

| Aspect | Frontier language model | DevMet-FM | Design consequence |
|---|---|---|---|
| Corpus | Trillions of tokens from independent documents | One reconstruction family: about 30,000 entities, instantiated in 20–32 organ and cell-type models, many ages, two sexes and a few other reconstructions; an unbounded space of conditions (objectives, diets, perturbations) | Structural pre-training data are small and will be repeated ([Muennighoff et al., 2023](https://doi.org/10.52202/075280-2191)). What scales is the number of solver-labelled conditions, i.e. mid-training |
| Labels | None in pre-training; human labels in post-training | Exact labels from an LP/QP solver. Cheap at single-cell scale (256,007 LPs in the PoC); 207 s per whole-body LP | A perfect teacher that costs money: labels carry no noise and cause no model collapse, but come with a cost curve. Amortising the solver is the payoff (H8) |
| Context | A window of tokens with mostly local dependencies | LP optima are global: closing one reaction can move an optimum anywhere in the body | A crop is a valid training example only if its boundary exchanges are fixed to a reference state; whole instances are needed for LP targets |
| Pre-training signal | Next-token loss tracks downstream skill | Incidence reconstruction reached AUROC 0.98 while probes stayed at the untrained level and the strict PKU exam failed (4.3) | Pre-training is scored by probes and data efficiency, never by reconstruction accuracy |
| Verifier | Unit tests and proof checkers for code and mathematics | The solver checks fidelity to the model, not to patients | LP fidelity and clinical concordance are separate scores; a solver reward aligns the network with the model, not with biology |
| Objective across phases | Mid-training keeps the pre-training objective and changes the data; a change of objective is reserved for post-training ([Tu et al., 2025](https://arxiv.org/abs/2510.23081)) | Mid-training switches from self-supervised losses to solver labels | The switch is made gradually: pre-training losses stay in the mix and the learning rate decays, so mid-training works as a bridge rather than as a new task ([Liu et al., 2026](https://openreview.net/forum?id=5PfEQzE9bf)) |
| Preferences | Human preferences are noisy | Preferences derived from the solver are deterministic; with deterministic preferences DPO ignores its KL regulariser ([Azar et al., 2024](https://arxiv.org/abs/2310.12036)) | Solver-derived pairs use IPO; DPO is kept for noisy clinical preferences (6.6) |
| Sequence data | Sequences are the corpus | No large public longitudinal IEM corpus exists | The temporal module trains on simulated rollouts. Published aggregates and partner cohorts calibrate and validate it (WP8) |

**The closer templates are scientific emulators.**
- **Weather and climate.** Graph and transformer emulators are pre-trained on reanalysis or simulation output, then
  fine-tuned on autoregressive rollouts ([Lam et al., 2023](https://doi.org/10.1126/science.adi2336); [Price et al., 2025](https://doi.org/10.1038/s41586-024-08252-9); [Bodnar et al., 2025](https://doi.org/10.1038/s41586-025-09005-y)). Hybrid models keep a differentiable
  physical core ([Kochkov et al., 2024](https://doi.org/10.1038/s41586-024-07744-y)).
- **Interatomic potentials.** Graph networks are pre-trained on large solver-labelled corpora (density-functional
  theory) and fine-tuned per system, with cheap and expensive labels mixed ([Batatia et al., 2025](https://doi.org/10.1063/5.0297006); [Merchant et al., 2023](https://doi.org/10.1038/s41586-023-06735-9)).

DevMet-FM takes the phase structure and the post-training toolbox from language models. From the emulators it takes:
- a solver-labelled corpus;
- multi-fidelity labels;
- rollout training;
- physics treated as a hard constraint rather than as a preference.

**What "foundation" means here (operational definition).** One backbone, used without retraining its body for each
task, must do four things:
1. **Emulate.** It reproduces the exact whole-body LP/QP outputs across organ, age, sex, diet, genotype and perturbation
   within a stated error (H3, H8).
2. **Adapt.** It learns a new downstream task (a new disease family, marker panel or reconstruction) with at least
   twice the label efficiency of training from scratch (H2, gate G1).
3. **Embed the unseen.** It gives useful representations of entities it never saw in training (a new metabolite, gene,
   drug or disease described by text) (H6).
4. **Know its limits.** It is calibrated and abstains outside its support (H5, H7).

**Each phase must earn its place.** A phase stays in the recipe only if it beats, on held-out data, the baseline it is
meant to replace:

| Phase | Baseline it must beat | Gate |
|---|---|---|
| Pre-training | An untrained network, on probes and data efficiency | G1 |
| Mid-training | The LP-informed tree (Test B 0.417) and the carried-over single-cell exact table (ρ 0.63) | G2, G3 |
| Post-training | The PageRank rules (14 of 14 PKU signs), text-only and local-LLM baselines | G4 |
| Temporal module | The mechanistic simulator it learns from, and a no-change forecast | G5 |

Where a phase fails, the programme keeps what already works: the exact solver, the LP-informed trees and the triage
model (section 4). The full concept map, from tokens to diffusion, is in Appendix A.

## 4. Preliminary results: what `infant_wbm/` established

Everything in this section was computed on this project's machine (one RTX 3060 with 12 GB, 20 CPU threads, 123 GB of
RAM) with HiGHS, Clarabel and PyTorch. Sources:
- [`REPORT.md`](../REPORT.md) (pass 1 of the PKU whole-body study);
- [`Graph learning programme results.md`](Graph%20learning%20programme%20results.md) (run `programme_2026-12-06`);
- the run notes in `$PKU_WBM_DATA/poc/` (`pah_fields_2026-12-07`, `flux_free_2026-12-07`, `wbm_quick_2026-12-07`);
- the read-only measurement pass made for this proposal (4.5).

The results are reported as measured, the negative ones included: the design in section 6 rests on them.

### 4.1 The whole-body machinery is exact, and its headline numbers are protocol constants

| Result | Number | What it means for the programme |
|---|---|---|
| Python port of the infant whole-body models of [Zaunseder et al. (2024)](https://doi.org/10.1016/j.cmet.2024.05.006) | Rebuilt day models equal the 180 published female models; every bound within 2.8e-16 relative. The 360 stored flux vectors are feasible (bounds ≤ 3.0e-6, \|Sv\| ≤ 1.5e-6). 58 of 59 recomputed stored values agree within 2.3e-4 relative. The exception cannot be an optimum of the authors' own LP | A MATLAB-free, solver-agnostic whole-body stack exists and is the label factory's base |
| PKU signature, female day 1 | Phe 2.234 → 8.915 mmol/day (+299 %), Tyr 9.732 → 0.845 (−91 %). Days 1/90/180: Phe +299/+296/+226 %, Tyr −91/−83/−73 % | Direction is clinical; magnitude is not (next row) |
| Why +300 % | Healthy arm forced to carry ≥ 75 % of maximal PAH flux z, so knockout / healthy = 1/(1 − 0.75) = 4. The Tyr change is set by two bounds | **Magnitudes fixed by the protocol must not be training targets** (lesson L3) |
| Residual PAH activity r inside the protocol | +213 %, +265 %, +299 % for r = 0.289, 0.116, 0: linear in r within 0.3 % | Steady-state LPs carry no kinetics; dose–response needs another layer (WP5, WP8) |
| Human-GEM v2.1.1 translation ("v0") | Same PKU table within 0.51 % on nine markers. 47,216 of 55,554 organ reactions (85 %) identical to their Human-GEM counterpart; 4,587 without one. Taking all 1,196 Human-GEM stoichiometries at once makes the day model infeasible | A Human-GEM-native whole body is feasible but has to be built in stages, with a growth test per change (WP1) |
| Clinical layer (one Phe and one Tyr pool per kg, BIOPKU genotypes) | 4 fitted parameters; 5 of 7 held-out checks pass. Classic PKU tolerates 69.8, 41.9 and 31.0 mg Phe/kg/day at 1, 3 and 6 months. Wash-out on Phe-free feeds is 3–4× too fast | A single pool lacks the slow protein-turnover store: the temporal model needs two compartments (WP8) |
| Genotype → residual activity | In-vitro activity puts 57 % of 79 BIOPKU variants in the right class; the best rescaling 63 % | Genotype is a noisy input; the genotype–phenotype value is better but lenient near the classic end |

### 4.2 An exact label factory exists at single-cell scale

The graph-learning programme built an exact defect → marker atlas on a reduced Recon3D-lineage single-cell network:
- **Size and accuracy.** 531 enzyme defects × 120 markers × 2 arms = 127,440 exact optima from **256,007 LPs**, plus
  45,904 values certified without an LP. Solver QA found 0 failures; the worst relative error was **1.6e-12** over
  1,274 cold re-solves and cross-checks with an interior-point method and GLPK.
- **Scale invariance.** The cap-free medium makes the labels independent of arbitrary caps: multiplying every
  nutrient cap by 10 multiplies every value by 10, with a maximum deviation of 1.1e-13.
- **Biology from stoichiometry alone.** The atlas reproduces the differential diagnosis of the
  hyperphenylalaninaemias:
  - **PAH:** phenylketone overflow (Phe, phenylpyruvate, phenyllactate +0.77; Tyr −0.54);
  - **GCH1:** loss of every pterin;
  - **PTS/SPR:** dihydroneopterin accumulation;
  - **QDPR:** BH2 accumulation;
  - **PCBD1:** qBH2 accumulation, not BH2.
- **A generic signal dominates.** One generic "drain" profile explains 90 % of the shift signal, because forcing any
  enzyme drains expensive products. Every learning metric therefore scores the gene-specific residual.

### 4.3 What graph networks learned on that atlas

All values are residual skill on the gene-specific residual: 1 is exact, 0 is the training mean. Test B holds out
random defect groups; Test C holds out whole subsystems. The strict exam holds out every Phe/BH4 defect.

| Predictor | Test B | Test C | Strict PKU exam |
|---|---|---|---|
| StoichNet (signed bipartite message passing), from scratch | 0.035 | −0.106 | — |
| StoichNet, self-supervised pre-training only | 0.213 | −0.116 | — |
| **StoichNet, pre- + mid-trained** (3 seeds) | **0.248** | −0.104 | 0 of 3 seeds pass; PAH's own signature ranked 77–138 of 531 |
| Random forest on topology features (train + val / train only) | 0.328 / 0.342 | 0.074 / 0.090 | fails |
| **Tree given the wild-type LP flux** | **0.417** | **0.324** | — |
| Subsystem mean | 0.211 | −0.029 | — |
| Control: degree-preserving rewired graph | 0.011, −0.008 | — | — |

What the programme shows beyond the table:
1. **Pre-training is the strongest lever measured.** Scratch to pre- + mid-trained is 0.035 → 0.248 on Test B. But
   the confidence interval of the difference is [−0.011, 0.380], and the gain is front-loaded: the curves peak after
   4,000–8,000 samples and drift down as fine-tuning continues.
2. **Reconstruction scores do not predict usefulness.** Held-out incidence AUROC was 0.98 on all three pre-training
   networks, reversibility AUROC 0.99. Yet:
   - linear probes found no LP quantity beyond what the input features carry (flux-range R² 0.37 trained against
     0.42 untrained);
   - no seed passed the strict exam.
3. **The networks interpolate; they do not extrapolate.**
   - They fail on held-out subsystems (Test C).
   - When pathway neighbours are seen (standard exam), they recover 5 of 6 Phe-family directions; on the strict exam,
     none.
4. **LP information beats wiring.** The wild-type flux is the strongest single input (0.417). Distance to the defect is
   the next cheapest signal: removing it drops the forest's validation skill from 0.239 to 0.079.
5. **Transfer across reconstructions needs target data.** Fine-tuning from the single-cell network to Human-GEM gives
   0.167 with 100 Human-GEM defects (−0.021 from scratch), but nothing at 30.
6. **Optimisation hygiene decides runs.**
   - Mid-training at a constant learning rate collapsed to constant outputs after 12 minutes. A warm-up/cosine rerun
     with a collapse guard was stable.
   - Without a condition token, markers far from the defect never received the perturbation (GATv2 skill 0.0005).
7. **Useful by-products already pass.**
   - Triage keeps 94.4 % of defect-arm responses at half the LP budget (random forest 78.7 %).
   - Split-conformal 90 % intervals cover 89 % and 92 % of Test B.
   - Gradient attributions recover the LP's control points (median AUROC 0.93–0.95), but not significantly better
     than personalised PageRank (0.80).

### 4.4 At whole-body scale: exact deviation fields, cost and carry-over

**Exact PAH deviation fields** (female day-1 infant model, 85,662 reactions; run `pah_fields_2026-12-07`). A defect
scales a gene's reactions to r times their reference flux. The body then reroutes as little as it can: least squares
from the unique min-norm reference, growth fixed. The resulting field Δ is unique.

| Finding | Number |
|---|---|
| QPs solved | 16 of 22 (median 156 s, Clarabel, 6 processes); PAH at r ≤ 0.289 is infeasible with the reference diet |
| Tyrosine becomes essential | Letting dietary Tyr rise restores feasibility; dietary Tyr uptake rises by 0.89 (from 0.43) |
| Reach | 12,855 of 85,662 reactions respond (\|Δ\| ≥ 0.001); 99 % of the squared change lies within 6 hops of PAH |
| Dose | The field's size follows the lost activity almost linearly; cosine with the closed field is 0.986 at r = 0.5 |
| Pathway grouping without labels | PCBD1 (pterin recycling) propagates like PAH (cosine 0.62; every other control ≤ 0.14); IVD and MCCC1 give nearly the same field (0.98) |
| Convention | The min-norm reference carries PAH flux in thyroid and stomach, so those organs, red cells and body fluids take 77 % of the squared change. This comes from the reference convention, not from physiology |

The network trained on 11 fields fits the organs it trains on: closed-PAH skill 0.57, with the sign right on 98 % of
responders. It does not generalise beyond them:

| Held out | Network | Simple reference |
|---|---|---|
| Organs | skill **−1.37**; AUROC 0.67 | same reaction in other organs: AUROC 0.75 |
| New genes | AUROC 0.72–0.79 | mean training field: AUROC 0.95–0.97 |
| PAH dose r = 0.116 | skill 0.23 | straight line between neighbouring doses: 0.997 |

With 11 fields, the network memorises.

**Flux-free test** (`flux_free_2026-12-07`). Fourteen known PKU signals were ranked from the graph alone, with no flux.
- A substrate-side rule gets all 14 signs right: personalised PageRank from Phe minus that from Tyr.
- The graph network gets 9 of 14.
- Median percentile: 0.856 for the network, 0.842 for personalised PageRank from PAH.

**Cost and carry-over** (`wbm_quick_2026-12-07`; LP 169,595 × 85,681, HiGHS dual simplex, 6 processes).

| Quantity | Value |
|---|---|
| Mean time of a solved whole-body LP | **207 s**; 19 of 45 LPs hit the 300 s limit |
| Exact screen, 329 genes × 104 markers | ≈ 58,382 LPs ≈ **560 h** on this machine, assuming every LP solves |
| Disease-arm pairs settled by the exact shortcut (no LP) | 31 %; checked against solved values to 5.1e-9 |
| Graph network on the whole-body graph (146,106 nodes) | **0.19 s per defect** (every marker, both arms), 1.08 GB; one training step 0.41 s and 4.6 GB |
| Single-cell exact table → whole-body exact shifts (11 pairs, 4 genes) | rank correlation **0.63**; AUROC 0.88 for responders; sign right in 83 % |
| Single-cell-trained network, unchanged, at whole-body scale | rank correlation −0.29 |

The amortisation case is real: a network is about 10³–10⁴ times cheaper per defect than the solver. So is the
bottleneck: the labels such a network needs cost days at whole-body scale.

### 4.5 Human-GEM v2.1.1 as a training substrate: a measurement pass

The plan for this proposal included a short, read-only pass over Human-GEM v2.1.1 (released 7 October 2026) and the
DevelopWBM whole-body models already on disk. It measured what the WP1 certificate will have to establish. Tools:
- SciPy/LAPACK for rank, null spaces and condition numbers;
- HiGHS and Clarabel for the LPs and QPs, on the cap-free medium of the PoC;
- the Python port of RAVEN 3 for metabolic tasks;
- the GO Consortium's `goa_human.gaf` of 21 May 2026 for GO terms;
- the offline compound cache of equilibrator-api for ΔrG'° estimates.

The scripts are working notes, not part of the repository; WP1 re-implements every check as a tested module.

| Measure | Result | Consequence for the design |
|---|---|---|
| Size | 8,374 metabolite species (4,102 chemical entities, 9 compartments), 12,748 reactions, 2,870 genes, 146 subsystems; 54,325 non-zeros in S. 1,654 boundary reactions; 4,646 reactions span two compartments. Bounds take only the values 0 and ±1,000; 5,668 reactions are reversible | The entity vocabulary is small (about 4,100 chemicals and 2,870 genes). The instances are what multiply: species × compartment × organ × age |
| Names and identifiers | Every metabolite and reaction has a name; 7 species lack a formula. Every gene has a UniProt accession, symbol and full name. Of the 4,102 chemical entities, 3,593 have a MetaNetX ID (88 %), 3,322 a SMILES (81 %), 2,901 an InChI (71 %), 2,210 a ChEBI ID (54 %) and 1,734 an HMDB ID (42 %). Reactions: 1,580 Rhea IDs (12 %), 5,695 EC numbers, PubMed references on 5,679 reactions (2,938 distinct PMIDs). 705 entities (1,100 species) carry generic R or X groups | Text can be written for every node. Structure-based chemistry covers 70–80 % of entities; generic species need a class token |
| Gene Ontology | 2,856 of the 2,859 genes with a distinct UniProt accession are annotated: 9,105 distinct terms and 51,463 gene–term pairs (8,065 terms and 40,216 pairs without electronic annotations). Median 5 process, 5 function and 4 component terms per gene | GO enters as entity nodes and as text. It is filtered where a term restates an exam label (WP7) |
| Gene–protein–reaction rules | 7,746 reactions carry a rule (61 %): 3,360 single-gene, 713 with AND, 3,802 with OR, 129 with both. The largest rule names 175 genes (an E2 ubiquitin-conjugating enzyme); nesting depth ≤ 3. In disjunctive normal form: median 1 clause, 99th percentile 22, maximum 192 (lysosomal V-type ATPase), 22,231 clauses in total. After hash-consing, 185 distinct AND nodes and 961 distinct OR nodes remain. A gene sits in a median of 2 reactions, at most 257 | Complexes and isozyme sets become graph nodes. A GPR-transformed LP view adds about 22,000 columns, which is affordable |
| Coefficients | \|s\| runs from 1e-4 to 77,243 (median 1, 99th percentile 51, 99.9th 1,866). 450 entries ≥ 100 sit in 67 reactions, led by lipoprotein lipase (77,243) and apolipoprotein B assembly (18,220). 2,484 entries in 65 reactions are not integers | Chemistry pre-training predicts log\|s\|; assembly and pool pseudo-reactions are typed separately |
| Balance | Of 11,093 internal reactions, 10,863 balance in elements and charge (R/X counted as pseudo-elements). 70 are unbalanced in an element other than H (34 pool and 9 artificial reactions among them) and 173 in charge. No exact duplicate columns; 2 proportional pairs. 623 dead-end species; 994 species occur in one reaction only | The balance loss trains on the balanced core; the imbalanced reactions go to the discrepancy register |
| Stoichiometric consistency (Gevorgyan LP) | Over all internal reactions only 1,887 of 8,374 species can carry a positive mass. Without the 17 "Artificial reactions" (lumped pseudo-reactions and biomass variants) all 8,374 can; without the 48 pool reactions alone, 1,950 | The core network is consistent. Pseudo-reactions form their own typed layer and stay out of the chemistry losses |
| Rank and null spaces | Full S: structural rank 8,100, numerical rank 8,066 (SVD; σ drops from 9.5e-3 to 1.2e-14 at the cut). Internal S: rank 7,802 by SVD and by pivoted QR; a 572-dimensional left null space (544 conservation relations once 28 rows that touch only boundary reactions are dropped); a 3,292-dimensional space of internal cycles | S is rectangular and rank-deficient by construction (6.1). Loop-freedom has to be built in |
| Conditioning | κ on the row space: 8.2e6 for the full S, 2.4e9 for the internal S. Geometric-mean plus equilibration scaling brings the coefficient ratio from 7.7e8 to 240 and κ to 1.6e4 and 8.0e5, about 500× and 3,000× better. Ranks are unchanged, and the rank decision stops depending on the tolerance (8,058 → 8,066 at 1e-6) | Scaling is part of the certificate. Models are stored scaled, with the map back to physical units |
| The optimum | The biomass LP is optimal under the model's own bounds and under the cap-free medium. The optimal bases have κ₁ ≈ 1.4e10 and 1.5e11 (LU with a 1-norm estimate). 5,871 of 7,180 and 5,188 of 7,541 basic reaction variables sit at zero, so the optimum is highly degenerate | Vertices and duals are not unique. Only unique quantities become labels (6.1, L2). κ above 1e10 triggers the second-solver check |
| Loops | The optimal vertex under the model's bounds carries 979 of its 1,984 active internal reactions inside sign-consistent internal cycles; the vertex HiGHS returned on the cap-free medium happened to carry none (0 of 2,136). No energy-generating cycle exists for ATP, CTP, GTP, UTP, ITP, NADH, NADPH, FADH₂, FMNH₂, ubiquinol, acetyl-CoA or glutamate (\|max dissipation\| ≤ 3e-12, with every boundary closed and with uptakes closed). Proton translocation e→c and c→m reaches the 1,000 bound through free proton transport; the intermembrane gradient that drives the ATP synthase (i→m) cannot be built for free | The reconstruction is free of energy-generating cycles. Whether a vertex loops depends on the bounds and on the solver's path, so nothing guarantees it does not |
| Blocked reactions (FVA, model bounds) | 1,256 reactions cannot carry flux (170 transport, 163 exchange, 136 "Isolated"); 9,203 reach the ±1,000 box, which is then their binding constraint. 25,496 LPs in 24 min on 10 processes, no failures | Blocked reactions leave the training LPs but stay as entity nodes (V2). The ±1,000 box is never a label |
| Internal cycles (FVA with every boundary closed, bounds ±1) | 2,144 reactions can still carry flux, 1,608 of them transport reactions | Most loops exchange one species between compartments through two transporters. They are declared at entity level (V6) |
| FVA at the cap-free optimum (internal bounds 0 or ±∞) | Stopped unfinished after 25 min on 10 processes, longer than the complete model-bounds FVA (25,496 LPs, so more than 0.6 s per LP per process). It is not needed to see that at least 2,144 of its ranges are infinite: once internal bounds are ±∞, every cycle of the row above scales without limit | An infinite range is a label class, not a number. Finite targets come from loopless FVA on the reactions that need it (6.1.5). The full run is WP1 work |
| Min-norm QP at the cap-free optimum (Clarabel, tolerance 1e-9) | Solved in 4.3 s: ‖v‖ = 5.9e4, largest flux 3.2e4, \|Sv\| ≤ 2.9e-5, bounds met to 1.5e-7. Fixing growth at exactly 1 − 1e-7 of the LP optimum made the QP infeasible; a window of 1e-6 was needed. An interior-point answer has no exact zeros: 10,763 fluxes exceed 1e-9, 4,660 exceed 1e-3. Its sign pattern still contains internal cycles: 504 reactions at a 1e-6 support threshold, 29 among fluxes of 0.01–0.1, none above 0.1. One CycleFreeFlux-type LP removes every cycle and moves no flux by more than 0.30 (relative change of the norm 1.3e-5) | Loop-freedom of min-norm points holds in exact arithmetic (6.1.3), not in floating point. Small fluxes are not resolved at an objective of 1.8e9. Labels are therefore min-norm points after a cleanup LP and a re-check, with a scaled norm (V7) |
| Metabolic tasks (RAVEN 3, Python port) | Essential 57/57; VerifyModel 21/21; Full 255/257. Both failures name a metabolite the model does not contain. Each list ran in 1–2 minutes | Task matrices are cheap enough to rerun after every build |
| Thermodynamics (equilibrator-api, offline cache) | 2,647 of 4,102 entities resolved. 4,162 of the 6,394 single-compartment reactions got an estimate; the 4,635 transport reactions were not attempted. Median σ 24.8 kJ/mol; only 2,040 reactions have σ < 10 kJ/mol (1,828 below 5). 232 irreversible reactions have ΔrG'° > 2σ with σ < 20 kJ/mol | Thermodynamic labels are sparse and noisy. The potential head is fitted only where σ is small. The 232 conflicts go to the register. Most direction learning rests on curated reversibility |
| Whole-body models on disk | DevelopWBM Human2 adult WBMs: 125,960 × 157,479 (male) and 137,419 × 171,813 (female), with 20 and 22 organ and cell-type models; structural ranks 115,977 and 126,687. 152,773 and 167,060 bounds sit at ±1e6, and the files store no coupling rows. Harvey and Harvetta 1.03d: 56,452 × 81,094 and 58,851 × 83,521, with 103,600 and 107,351 coupling rows (coefficients 1 to 20,000). The repository lists 125,360 and 135,322 reactions for these two models; the "withPSCM" files on disk are larger. The Human2 GEM inside DevelopWBM is 8,461 × 12,931, not Human-GEM 2.1.1. DevelopWBM has no infant, child or adolescent models ([Luo & Li, 2025a](https://github.com/LiLabTsinghua/DevelopWBM)) | ±1e6 is treated as infinite. Coupling rows are their own constraint type and are scaled. Each reconstruction is a separate, versioned "document" of the corpus |

Two findings shape the whole proposal.
- **S cannot be made non-singular, and does not need to be.** It has 4,682 more columns than its rank and 308 dependent
  rows. What has to be non-singular and well-conditioned is the optimal basis. Unscaled, that basis sits at
  κ ≈ 1e10–1e11; scaling S improves the row-space condition by 500–3,000×.
- **Neither the raw LP solution nor the raw QP solution is a finished training target.** The vertex is one of many
  optima (most of the basis is degenerate), and under the model's own bounds half of its active internal reactions
  can carry loops. The min-norm point is unique and, in exact arithmetic, loop-free. The computed one still contains
  small cycles below the solver's resolution, and one extra LP removes them. Section 6.1 defines the targets and the
  pipeline that makes them unique and loop-free.

### 4.6 Lessons L1–L12

| # | Lesson | Evidence | Design consequence |
|---|---|---|---|
| L1 | Exact labels are achievable and must stay exact | Port within 2.8e-16; atlas worst error 1.6e-12 over 1,274 re-solves; cap scaling exact to 1.1e-13 | The solver is the teacher; every label carries a certificate (WP1, WP4) |
| L2 | Only unique solver outputs are labels, and only after a loop check | Degenerate optima (5,871 of 7,180 basic variables at zero); 979 internal reactions in loops at a vertex; the computed min-norm point loops among fluxes below 0.1 until a cleanup LP | Targets: optimal values, FVA ranges, support functions, min-norm points and fields, each loop-checked (WP1, WP4) |
| L3 | Protocol constants are not targets | PKU +300 % = 1/(1 − 0.75); the Tyr change is set by two bounds | Train on directions, ratios, dose–response and deviation fields; never on protocol-fixed magnitudes (WP4, WP5) |
| L4 | A generic response dominates | One drain profile explains 90 % of the shift signal | Score and train on the gene-specific residual (WP9) |
| L5 | Reconstruction accuracy does not measure pre-training | Incidence AUROC 0.98 while probes match an untrained network and no seed passes the strict exam | Judge pre-training by probes and data-efficiency curves (WP2–3, G1) |
| L6 | LP information beats wiring | The tree given the wild-type flux reaches 0.417; distance to the defect carries most of the rest | Feed one wild-type min-norm QP and FVA per context as input (WP4) |
| L7 | The networks interpolate | Test C below 0; held-out organs −1.37; 11 PAH fields memorised; transfer to Human-GEM needs 100 target defects | Diversity of conditions and reconstructions; inductive splits; extrapolation measured, never assumed (WP4, WP9) |
| L8 | Simple baselines are strong | Phe-minus-Tyr PageRank 14/14; mean training field AUROC 0.95–0.97; dose interpolation 0.997; carried-over single-cell table ρ 0.63 | A fixed baseline ladder; every phase must beat it (WP9, gates) |
| L9 | Optimisation hygiene decides runs | Collapse at a constant learning rate; GATv2 skill 0.0005 without a condition token | Warm-up, cosine decay, EMA, collapse guards, explicit condition and objective tokens (WP4, WP10) |
| L10 | Whole-body labels are the bottleneck | 207 s per LP; 560 h per exact screen; network 0.19 s per defect; 31 % of pairs free by shortcut; triage keeps 94 % at half the budget | Cheap labels first, whole-body labels for checking; certified shortcuts; active learning (WP4, section 10) |
| L11 | Numerics and reconstructions need a certificate | \|s\| over 8.9 orders of magnitude; κ(B) 1e10–1e11; ±1e6 bounds; warm starts that skip presolve are slower; a min-norm objective of ≈ 5.4e8 leaves absolute errors of 1e-4 in Sv; 17 artificial reactions break consistency; all 1,196 Human-GEM stoichiometries at once make the day model infeasible; DevelopWBM's Human2 is not Human-GEM 2.1.1 | Scaling, presolve-only solves, versioned builds, staged integration with a growth test per change, the discrepancy register (WP1) |
| L12 | Dose and time lie outside the steady-state LP | Residual activity acts linearly within 0.3 %; at r ≤ 0.289 the PAH QP is infeasible on the reference diet (a switch, not a graded response); a single Phe pool washes out 3–4× too fast | Dose–response and treatment are a separate layer; the temporal model has two compartments and is trained on rollouts (WP5, WP8) |

## 5. Objectives and hypotheses

**General objective.** Build and test DevMet-FM: a graph foundation model of human whole-body metabolism from fetus to
adulthood. It is trained in the phases of frontier models (self-supervised pre-training, solver-supervised
mid-training, post-training for inherited metabolic diseases) and given text and time. It must emulate exact
constraint-based models at a fraction of their cost and generalise to unseen organs, ages, genes and diseases. It
must predict trajectories under diet and treatment, and say when it does not know.

| Objective | Work package | Deliverable |
|---|---|---|
| O1. A certified Human Developmental Metabolic Graph (HDMG) on Human-GEM v2.1.1, with GPR, organ, age and semantic layers, and the whole-body LP family it defines | WP1 | HDMG v1; developmental whole-body series; certificate V1–V9 |
| O2. Self-supervised pre-training on topology and geometry, then thermodynamics, then chemistry, against two alternative orders | WP2, WP3 | Pre-trained backbones; probe and data-efficiency report; scaling curves |
| O3. Mid-training on the geometry of the flux polytope under many objectives, diets and ages | WP4 | Label corpus; emulator of optimal values, support functions, FVA, phase planes and min-norm fields |
| O4. Mid-training on gene knockouts, deletions, partial activities and treatments | WP5 | Perturbation corpus; genetics-aware emulator |
| O5. Post-training for IEMs: signatures, inverse problem, treatment response, explanations | WP6 | IEM-aligned model; disease-family adapters; exams |
| O6. Text embeddings on every node, with leakage control | WP7 | Entity documents; embeddings; leakage audit |
| O7. Time: age as a condition in every phase, and an autoregressive module for trajectories under diet and treatment | WP8 | Temporal module; simulated-patient corpus; calibration report |
| O8. Pre-registered evaluation and a reproducible pipeline | WP9, WP10 | Lockbox benchmark; Snakemake pipeline; model and data cards |

**Hypotheses.** Each has a pass condition fixed before the run; Appendix C gives the analysis plan.

| Hypothesis | Statement | Pass condition |
|---|---|---|
| H1 Scaling | Downstream skill grows with pre-training data measured in incidences | Data-efficiency score follows L(D) = a·D^(−α) + c with α > 0, 95 % CI excluding 0, over ≥ 4 corpus sizes spanning ≥ 1.5 orders of magnitude |
| H2 Curriculum | The coarse-to-fine order (topology → thermodynamics → chemistry) is the best of the three arms | Arm A beats arms B and C on the area under the data-efficiency curve (paired bootstrap over 3 seeds, CI > 0); every arm needs ≤ ½ the labels of the untrained network for the same skill |
| H3 Emulation | Mid-training yields an emulator of the polytope on unseen contexts | On held-out organ × age × diet contexts: median optimal-value error ≤ 5 %; median FVA interval IoU ≥ 0.8; phase-plane polygon IoU ≥ 0.9; min-norm field cosine ≥ 0.9 |
| H4 Genetics | The model learns gene logic, dose and treatment | Gene-essentiality AUROC ≥ 0.9 against the LP on held-out genes; AND/OR logic ≥ 0.95 on synthetic rule tests; field size monotone in residual activity for ≥ 95 % of held-out genes; correct direction for every scripted treatment (for example NTBC on FAH loss: tyrosine up, succinylacetone route closed) |
| H5 IEMs | Post-training produces IEM understanding beyond interpolation | Test B residual skill above 0.417 with its 95 % CI clear of it; Test C > 0; strict PKU exam passed by ≥ 2 of 3 seeds; on harder exams, beats the PageRank, text-only and local-LLM baselines with 90 % interval coverage of 85–95 % |
| H6 Text | Text embeddings carry knowledge the graph lacks, without leaking labels | Under redaction, text adds skill on strict exams (CI > 0) and more than shuffled text does; the text-only leak probe is at chance on exam diseases |
| H7 Time | The temporal module forecasts calibrated trajectories | 90 % intervals cover 85–95 % of held-out simulated trajectories up to 12 months ahead; published aggregate curves (Phe tolerance by age, NTBC response in tyrosinaemia type 1) fall inside the model's intervals in ≥ 80 % of age bins |
| H8 Amortisation | The model replaces whole-body LPs where an approximation suffices | ≥ 10³× faster than the LP (0.2 s against 207 s) with rank correlation ≥ 0.9 on held-out whole-body queries, and triage recall ≥ 94 % at half the LP budget |

The PoC's pre-registered criteria for wiring, curriculum, the strict exam and transfer failed in miniature (4.3). The
hypotheses above are set so that the same failures would show again, early and cheaply.

## 6. Methods by work package

Section 6.1 builds the substrate and defines the labels; 6.2 fixes the backbone that every later phase trains. The
remaining subsections follow the training phases in order: pre-training (6.3), mid-training on the flux polytope (6.4)
and on genetics and treatment (6.5), post-training (6.6), text (6.7), time (6.8), evaluation (6.9) and infrastructure
(6.10).

### 6.1 WP1. The Human Developmental Metabolic Graph and its certificate (months 1–9)

**Aim.** One versioned graph of human metabolism on Human-GEM v2.1.1 ([Robinson et al., 2020](https://doi.org/10.1126/scisignal.aaz1482); [Luo et al., 2026](https://doi.org/10.1073/pnas.2516511123)). It carries:
- the gene, protein, organ, age and text layers the user asked for;
- the family of whole-body LPs it defines;
- a certificate that every member of that family is feasible, meaningful, loop-free where it matters and numerically
  healthy.

#### 6.1.1 Two linked layers

The graph has two layers. The **entity layer** holds what is shared across organs and ages. The **instance layer**
holds one constraint-based model per context. An instance node always points to its entity, so a model trained on
one organ or age can address the same metabolite or gene in another.

```mermaid
flowchart LR
  subgraph ENT["Entity layer: shared across organs and ages"]
    MET["Metabolite entity<br/>4,102"]
    RXT["Reaction type<br/>12,748"]
    GEN["Gene / protein<br/>2,870"]
    AND["AND complex<br/>185"]
    OR["OR isozyme set<br/>961"]
    GO["GO term<br/>9,105 annotated"]
    SUB["Subsystem<br/>146"]
    ORG["Organ or cell type<br/>20–32 per model"]
    CMP["Compartment<br/>9"]
    DIS["Disease, phenotype<br/>post-training only"]
    TRT["Diet, drug, supplement<br/>post-training only"]
  end
  subgraph INS["Instance layer: one LP per context (organ x age x diet x perturbation)"]
    MI["Metabolite instance<br/>entity x compartment x organ"]
    RI["Reaction instance<br/>type x organ; bounds, expression"]
    CN["Constraint node<br/>coupling, objective, condition"]
  end
  GEN --> AND
  GEN --> OR
  AND --> OR
  OR --> RXT
  AND --> RXT
  GEN -->|annotated with| GO
  RXT -->|belongs to| SUB
  MI -->|instance of| MET
  RI -->|instance of| RXT
  MI ---|"signed coefficient s_ij"| RI
  RI --- CN
  MI -->|located in| CMP
  RI -->|located in| ORG
  DIS -.-> GEN
  TRT -.-> RI
```

**Entity layer** (about 40,000 nodes once GO ancestors, organs and compartments are added).
- Metabolite entities, reaction types and genes.
- AND-complex and OR-set nodes, taken from the hash-consed GPR parse trees. They are never expanded to disjunctive
  normal form: the DAG is exact and small (185 AND and 961 OR nodes).
- GO terms (with their ancestors), organs (UBERON), compartments and subsystems. Subsystem nodes are removed from the
  inputs in any run that holds subsystems out.
- Diseases with their HPO phenotypes, and diets, drugs and supplements. These enter only at post-training (6.6), so
  that pre- and mid-training cannot learn disease labels.

**Instance layer** (the LP view).
- Reaction and metabolite instances, joined by edges that carry the signed stoichiometric coefficient. This is the
  bipartite LP graph of ([Chen et al., 2023a](https://arxiv.org/abs/2209.12288)), extended with types.
- Coupling rows that cannot be folded into bounds, the objective and condition tokens become constraint nodes.
- Bounds, expression per organ and age (minimum over AND, maximum over OR), organ mass and the organ's identity are
  instance features. Organ copies of the same reaction are otherwise identical, and a 1-WL message-passing network
  cannot tell identical copies apart ([Chen et al., 2023a](https://arxiv.org/abs/2209.12288); [Chen et al., 2023b](https://arxiv.org/abs/2210.10759)). These features break the symmetry.

**GPR-transformed view.** Where the DNF is small (median 1 clause, 99th percentile 22), a GPR-transformed LP puts one
variable per gene and per isozyme clause inside the stoichiometric matrix ([Machado et al., 2016](https://doi.org/10.1371/journal.pcbi.1005140)). A gene knockout then becomes
a bound change on one column, and a partial activity a scaled bound. Human-GEM needs about 22,000 extra columns; the
two rules above 100 clauses stay in reaction form.

#### 6.1.2 The developmental series

| Age anchor | Source | Status |
|---|---|---|
| Fetus | DevelopWBM fetal models (18 on disk) ([Luo et al., 2026](https://doi.org/10.1073/pnas.2516511123)) | Rebuilt on the HDMG and checked against their published tasks |
| Infant, days 1–180 | The 360 day models ([Zaunseder et al., 2024](https://doi.org/10.1016/j.cmet.2024.05.006)), first translated to Human-GEM ("v0", 0.51 % from the original on the PKU table), then rebuilt organ by organ with ftINIT ([Gustafsson et al., 2023](https://doi.org/10.1073/pnas.2217868120)) from expression | Pass-1 port exact; v1 built in stages (L11) |
| Child and adolescent | Organ masses and blood flows from ICRP Publication 89 reference values ([ICRP, 2002](https://www.icrp.org/publication.asp?id=ICRP+Publication+89)); energy expenditure by age; dGTEx samples where they exist (the open tier has 40 donors, 379 samples, 25 tissues) | Labelled extrapolation until controlled-access dGTEx data are granted |
| Adult | DevelopWBM Human2 adult WBMs (male 125,960 × 157,479; female 137,419 × 171,813) ([Luo et al., 2026](https://doi.org/10.1073/pnas.2516511123)) | Re-based on Human-GEM v2.1.1 |

Age enters every model as organ masses, energy and growth demands and expression-derived bounds. Every series is a
function of log post-conceptional age, so models can be interpolated between anchors and every interpolation can be
checked against an exact model.

#### 6.1.3 What "a healthy, non-singular S" means here

The request for a stoichiometric matrix that is non-singular and well-conditioned needs one correction and one
construction.

**The correction.** S is rectangular (m < n) and rank-deficient by construction:
- its rows are linked by conservation relations (moieties): 544 non-trivial relations in Human-GEM's internal network;
- its columns span cycles: 3,292 dimensions of internal cycles.

No healthy metabolic S is non-singular. Two other objects must be non-singular and well-conditioned:
- the **optimal basis B** that a simplex method factorises;
- the **normal matrix A D Aᵀ** of an interior-point step.

In Human-GEM, unscaled, B has κ₁ ≈ 1e10–1e11 (4.5).

**The construction: a healthy form, obtained in seven steps.** Each step stores its map back to the original model.
1. **Typing.** Pseudo-reactions (17 artificial, 48 pool, biomass variants, lipoprotein and protein assembly) form their
   own typed layer. They stay in the LP but leave the chemistry losses.
2. **Bounds.** ±1e6 means infinite. Bounds are stored as physical capacities with units, never as solver constants.
3. **Rows.** Empty rows, and rows that depend on others, are removed by a rank-revealing factorisation (LUSOL
   ([Gill et al., 1987](https://doi.org/10.1016/0024-3795(87)90112-1)) or SPQR ([Davis, 2011](https://doi.org/10.1145/2049662.2049670))). The dropped relations are kept as moiety nodes of the graph.
4. **Columns.** Blocked reactions (FASTCC ([Vlassis et al., 2014](https://doi.org/10.1371/journal.pcbi.1003424))) and duplicate or proportional columns are removed. Fully coupled
   reactions are merged (flux-coupling analysis ([Burgard et al., 2004](https://doi.org/10.1101/gr.1926504))), so that v = T w, where T is a sparse 0/±k matrix.
5. **Coupling.** Coupling constraints that bind at fixed growth are folded into bounds. Those that remain are scaled
   constraint rows. In the infant models, 2,430 sIEC rows remain.
6. **Scaling.** Geometric-mean scaling, then equilibration (S̃ = D_r S D_c, v = D_c ṽ). This takes the coefficient
   ratio from 7.7e8 to 240 and κ on the row space down by 500–3,000× (4.5).
7. **Equivalence certificate.** On a fixed panel of objectives (biomass, ATP, every blood metabolite in both
   directions, the organ tasks), the original and the healthy model must give the same optimal values to 1e-9
   relative, and the same FVA ranges to 1e-7.

**Why min-norm optima are loop-free (the result the labels rely on).** Let v* minimise ½‖v‖² over
{v : S v = 0, l ≤ v ≤ u, Gv = g}, where G collects the other linear constraints (fixed growth, fixed objective).
Suppose an internal cycle u exists with:
- S u = 0, and no exchange or objective reaction in its support;
- signs that match v*: sign(u_j) = sign(v*_j) and |u_j| ≤ |v*_j| for every j in its support.

Then v* − εu, for small ε > 0:
- satisfies S v = 0;
- moves every component of the cycle towards zero;
- leaves G v unchanged whenever G does not touch the cycle;
- has a squared norm smaller by 2ε Σ |u_j||v*_j| − ε²‖u‖², which is positive for small ε.

That contradicts optimality, unless the move breaks a bound. That happens only where a reaction sits at a bound
excluding zero (l_j > 0 or u_j < 0), or where a side constraint involves the cycle. Two cases matter in practice:
- the ATP-maintenance reaction, which is forced. A cycle through it is an energy-generating cycle, and the Fritzemeier
  test excludes those (4.5);
- the PKU protocol's "≥ 75 % of maximal PAH flux" row, which is a forcing constraint. It is declared and checked for
  each label.

The same strict-convexity argument makes the minimiser unique ([Kim et al., 2016](https://doi.org/10.1371/journal.pone.0157101)). Geometric FBA rests on the same idea
([Smallbone & Simeonidis, 2009](https://doi.org/10.1016/j.jtbi.2009.01.027)). Three consequences:
- In exact arithmetic, min-norm points and min-norm deviation fields are unique and loop-free. Raw vertices are
  neither: 979 internal reactions in the measured vertex can loop.
- **Floating point does not inherit the guarantee.** At an objective of 1.8e9, an interior-point tolerance of 1e-9
  did not resolve fluxes below about 0.1. The computed Human-GEM point kept sign-consistent cycles among such fluxes
  (4.5). The label pipeline is therefore: min-norm QP on the scaled model; one CycleFreeFlux-type LP ([Desouki et al., 2015](https://doi.org/10.1093/bioinformatics/btv096))
  with rows held to the QP's own residual; a re-check. On Human-GEM this removed every cycle and moved no flux by more
  than 0.30.
- The cycle check is run on every reported vector, as a test after the repair.

#### 6.1.4 The certificate V1–V9

Each check is a tested module. Its baseline is the measurement of 4.5. Its pass criterion is fixed now.

| Check | Method | Baseline (4.5) | Pass |
|---|---|---|---|
| V1 Chemistry | Element and charge balance (R/X as pseudo-elements); stoichiometric consistency ([Gevorgyan et al., 2008](https://doi.org/10.1093/bioinformatics/btn425)); duplicates; dead ends | 10,863 of 11,093 balanced; consistent once 17 artificial reactions are set aside; 2 proportional pairs | Every non-pseudo reaction balanced or registered; core consistent; duplicates merged |
| V2 Connectivity | FASTCC ([Vlassis et al., 2014](https://doi.org/10.1371/journal.pcbi.1003424)) per organ and on the whole body | 1,256 blocked under the model's own bounds | No blocked reaction in the training models; removals listed |
| V3 Tasks | Human-GEM Essential, Full and VerifyModel task lists; DevelopWBM organ tasks; tasks that must fail (for example glucose from fatty acids) | 57/57, 255/257, 21/21 | All applicable tasks pass per organ; every must-fail task fails |
| V4 Physiology | Pre-set tolerances on energy expenditure by age, organ energy shares, respiratory quotient, hepatic glucose output and urea against protein intake; organ cooperation (citrulline → arginine across gut and kidney, the Cori cycle) | PoC: 5 of 7 clinical checks | Every anchor within its tolerance (Appendix B) |
| V5 Disease biomarkers | Recovery of the known IEM biomarkers of ([Thiele et al., 2020](https://doi.org/10.15252/msb.20198982)) and of the PKU table | v0 at 0.51 % from the Recon3D-lineage PKU table | Recovery not below the Recon3D-lineage WBMs; PKU table within 0.5 % of the last certified build |
| V6 Loops | Closed-boundary FVA for internal-cycle reactions; cycle enumeration per organ (MILP), fixed at entity level, then a whole-body re-check; energy-generating cycles ([Fritzemeier et al., 2017](https://doi.org/10.1371/journal.pcbi.1005494)); direction conflicts with eQuilibrator ([Beber et al., 2022](https://doi.org/10.1093/nar/gkab1106)); CycleFreeFlux ([Desouki et al., 2015](https://doi.org/10.1093/bioinformatics/btv096)) on every reported flux vector | No energy-generating cycle; 2,144 internal-cycle reactions; 232 direction conflicts | Energy-generating cycles 0; every remaining internal cycle declared; reported vectors pass the cycle check |
| V7 Numerics | Scaling report; ±1e6 as infinity; dependent rows removed; compression with v = T w; a sparse null-space basis; degeneracy counts; κ(B) by LU and a 1-norm estimate; a second solver or higher precision (SoPlex with iterative refinement ([Gleixner et al., 2016](https://doi.org/10.1287/ijoc.2016.0692)) or DQQ ([Ma et al., 2017](https://doi.org/10.1038/srep40863))) when κ(B) > 1e10 or scaled residuals exceed 1e-9; one documented norm for the min-norm QP | κ(B) 1.4e10–1.5e11; ratio 7.7e8 → 240; min-norm objective ≈ 5.4e8 on the infant whole-body model (pass 1) | Every training model passes; every flagged solve is confirmed by the second solver |
| V8 Unique labels | Only optimal values, FVA ranges, support functions, min-norm points and fields, and duals at non-degenerate optima become labels | PoC labels: optimal values only | Enforced by the label factory's schema |
| V9 Regression and exchange | PKU regression after every change; SBML round trip; MEMOTE ([Lieven et al., 2020](https://doi.org/10.1038/s41587-020-0446-y)) report | Port 2.8e-16; v0 0.51 % | Every build passes; reports published with the build |

#### 6.1.5 Labels: what the solver may teach

Only quantities that a solver returns uniquely, whatever its path, become labels (L2):
- **optimal values** of an objective c;
- **support functions** h_P(c) = max {cᵀv : v ∈ P} of the flux polytope P, for sparse random directions c. FVA is the
  special case c = ±e_j;
- **min-norm points** and **min-norm deviation fields**: a perturbed context's QP solution minus the reference's.
  Both are unique, and loop-free once the cleanup LP has run (6.1.3);
- **phenotypic phase planes**: exact two-dimensional projections of P, such as uptake of Phe against uptake of Tyr at
  fixed growth ([Edwards et al., 2002](https://doi.org/10.1002/bit.10047)). They are computed as polygons by parametric LP;
- **duals and reduced costs**, only where the optimum is non-degenerate. At 69–82 % of basic variables on zero they are
  usually not unique, and are then replaced by the min-norm dual.

**An infinite value is a label class, not a number.**
- The cap-free medium sets every internal bound to 0 or ±∞. Each of the 2,144 internal-cycle reactions of 4.5 can
  then carry any flux at any growth rate, because its cycle scales without limit.
- So its FVA range is infinite, and so is h_P(c) for every direction c that one of these cycles increases.
- Such a value is stored as the class "unbounded", never as a large number. The finite target for these reactions is
  the loop-free range, from loopless FVA ([Schellenberger et al., 2011](https://doi.org/10.1016/j.bpj.2010.12.3707)) run only on the reactions that need it.

#### 6.1.6 Errors this WP is designed to avoid

| Error | Seen where | Rule |
|---|---|---|
| Training on raw FBA vertices | 4.5: degenerate and loopy optima | Only V8 labels |
| ±1e6 read as a real bound | Human2 adult WBMs: 152,773 such bounds | Converted to ±∞ on load |
| Warm starts that skip presolve | Pass 1: 5–40 min against 1 min cold | Cold solves with presolve for every label; warm starts only inside parametric sweeps, checked |
| All Human-GEM stoichiometries at once | v0: the day model becomes infeasible | Staged integration with a growth and task test per change |
| Capacities read as concentrations | Pass 1 and the PoC | Units and the word "capacity" in every schema field and figure |
| GPU first-order (PDLP) output used as labels | First-order methods reach high accuracy slowly ([Applegate et al., 2021](https://proceedings.neurips.cc/paper/2021/hash/a8fbbd3b11424ce032ba813493d95ad7-Abstract.html)) | First-order solvers for screening and warm starts only; labels from simplex or interior point with crossover |
| Applying the 75 % rule's magnitudes as targets | 4.1 | Directions, ratios, dose–response and fields only |

**Deliverables.** HDMG v1 (graph and LP family, versioned, with hashes); the developmental series; the certificate
reports; the discrepancy register. **Gate G0** (month 6) is passed when V1–V9 pass on the infant day models and the
adult WBMs, and the median whole-body LP solves in ≤ 60 s after compression. If the gate fails, labelling continues at
organ level.

### 6.2 The backbone

One architecture is trained through every phase, so that each phase starts from the weights of the previous one.
- **Inputs.**
  - Entity features: text embedding (6.7), chemistry descriptors, protein-language-model embedding for genes, a learned
    identity embedding.
  - Instance features: bounds, organ, compartment, age, expression, and the LP-informed features of 6.4.
- **Message passing on the instance layer.** A signed, coefficient-aware bipartite network between reaction and
  metabolite instances. This extends the PoC's StoichNet (`poc/pku_poc/models/stoichnet.py`), which already encodes
  the sign and magnitude of s_ij, with residual connections and normalisation for depth. Graph scaling studies find that
  depth matters ([Liu et al., 2025](https://proceedings.mlr.press/v269/liu25c.html)).
- **Cross-organ attention through the entity layer.** Every instance attends to the other instances of its entity.
  This is how a defect in the liver reaches the kidney's copy of the same metabolite in one step, not dozens.
- **Global tokens.** Condition, objective and constraint nodes attend to all nodes and are attended by all, like
  virtual nodes. LP optima are global, and the PoC needed an explicit condition token: without it, a GATv2 reached a
  skill of 0.0005 (L9).
- **Heads.** One per label family (6.4–6.6), plus the potential head of 6.3.
- **Size.** 10–100 M parameters, scaled with data in WP3 (H1). The whole-body graph has 146,106 nodes in the infant
  model; one PoC forward pass at that size took 0.19 s and 1.08 GB.

Theory sets two limits on the design.
- Message-passing networks can represent LP optima and feasibility, provided the inputs separate the instances
  ([Chen et al., 2023a](https://arxiv.org/abs/2209.12288)). That is why the instance features above exist.
- Some quadratic and mixed-integer properties need more expressive, second-order networks ([Chen et al., 2024c](https://arxiv.org/abs/2406.05938)). These are
  kept as an ablation, not as the default.

### 6.3 WP2–WP3. Self-supervised pre-training: topology, then thermodynamics, then chemistry (months 6–15)

WP2 builds the corpus and the objectives. WP3 runs the order experiment and the scaling study.

**Corpus.** The "documents" are reconstructions and their instances. Size is measured in incidences (non-zeros of S),
following the evidence that graph scaling should be measured in edges, not graphs ([Liu et al., 2025](https://proceedings.mlr.press/v269/liu25c.html)).

| Document class | Examples | Incidences (order) |
|---|---|---|
| Human-GEM v2.1.1 and its organ × age instances | HDMG v1 | 5.4e4 per generic model; about 3.5e5 per infant whole body |
| Other human reconstructions | Harvey/Harvetta 1.03d; the 360 infant day models; DevelopWBM fetal and adult WBMs | 2.8e5–7.4e5 per whole body |
| Context-specific organ models | ftINIT models from GTEx, HPA, Cardoso-Moreira and BrainSpan expression | about 1e4 each, thousands of them |
| Other species and microbes | Animal GEMs of the Human-GEM family ([Wang et al., 2021](https://doi.org/10.1073/pnas.2102344118)); AGORA2 ([Heinken et al., 2023](https://doi.org/10.1038/s41587-022-01628-0)) | 1e4–1e5 each |

The day models of one sex differ little from day to day. They are deduplicated by their hashed S and bounds, and the
corpus is reported in unique incidences.

**Objectives, by stage.**

| Stage | Objective | Target | Loss | LLM / graph analogue |
|---|---|---|---|---|
| T. Topology and geometry | Masked incidence, with hard negatives (same compartment, within 2 hops) | Does metabolite i take part in reaction j, and on which side? | Cross-entropy | Masked LM; MaskGAE ([Li et al., 2023](https://doi.org/10.1145/3580305.3599546)) |
| | Masked reaction completion | All incidences of a reaction from one kept incidence | Set prediction | Span infilling |
| | Masked subgraph infilling | The incidences inside a masked subsystem or k-hop ball, from its boundary | Cross-entropy, scaled cosine on features | GraphMAE ([Hou et al., 2022](https://doi.org/10.1145/3534678.3539321)) |
| | Replaced-incidence detection | Which incidences a small generator swapped | Binary cross-entropy | ELECTRA ([Clark et al., 2020](https://openreview.net/forum?id=r1xMH1BtvB)) |
| | Instance → entity matching | Which instances in different organs are copies of one entity | InfoNCE | Contrastive pre-training |
| | GPR reconstruction | The gene → AND → OR → reaction tree | Link prediction | Edge-level pre-training ([Hu et al., 2020c](https://arxiv.org/abs/1905.12265)) |
| | Flux-cone descriptors from S alone | Blocked status (FASTCC), flux-coupling class, moiety membership, internal-cycle membership | Cross-entropy | Graph-level properties ([Hu et al., 2020c](https://arxiv.org/abs/1905.12265)) |
| D. Thermodynamics | Potential head | μ per metabolite instance; ΔrG = Sᵀμ fitted to eQuilibrator estimates with σ < 10 kJ/mol (2,040 reactions) | Gaussian NLL weighted by 1/σ² | Physics-structured head |
| | Directions | Curated reversibility (5,668 reversible, 7,072 irreversible), with the sign of the predicted ΔrG as a consistency term | Noisy-label cross-entropy | Weak supervision |
| C. Chemistry | Masked coefficients | log\|s\| and sign | Huber on log\|s\| | Masked value regression |
| | Elements, charge and mass of masked metabolites | Formula vector, charge | Poisson / cross-entropy | Node attribute masking |
| | Differentiable balance | ‖E ŝ‖ and qᵀŝ on the 10,863 balanced reactions | Squared error | Physics-informed loss |
| | Optional structure alignment | SMILES encoder embedding (3,322 entities) | InfoNCE | Multimodal alignment |

**The potential head is loop-free by construction.** For any internal cycle u (S u = 0) the predicted energies satisfy
uᵀΔrG = uᵀSᵀμ = (S u)ᵀμ = 0. So no cycle can have every reaction running downhill, and the head cannot learn a
thermodynamically impossible loop. The head is fitted only where eQuilibrator's σ is small, and the 232 direction
conflicts of 4.5 are excluded from the fit. Under these rules thermodynamics is a constraint on the representation,
not only a label.

**Rules for every arm.**
- A masked node hides every feature, its text included (6.7).
- Earlier stages are replayed at 5–25 % of each batch, the range that matched full re-training in continued
  pre-training ([Ibrahim et al., 2024](https://openreview.net/forum?id=DimPeeCxKO)). Losses are balanced by learned uncertainty weights ([Kendall et al., 2018](https://doi.org/10.1109/CVPR.2018.00781)).
- Hard negatives and subgraph masks follow the measured structure: same compartment, 2 hops, whole subsystems.
- Pre-training is **never judged by reconstruction accuracy** (L5). It is judged by:
  - **linear probes** on frozen embeddings for LP quantities: blocked status, FVA range class, flux at the reference
    min-norm point, essentiality. They are scored against an untrained network with the same inputs;
  - **data-efficiency curves**: how many mid-training labels a pre-trained network needs to reach a fixed skill,
    against the untrained network and against a compute-matched network that spends the pre-training budget on
    mid-training.

**WP3: the order experiment.** The order the user asked for is the main arm. It is reframed as a coarse-to-fine
curriculum, from combinatorial structure, to signs, to real values. Two alternatives are run with the same compute
and corpus.

| Arm | Order | Rationale |
|---|---|---|
| A (main) | Topology and geometry → thermodynamics → chemistry | Coarse to fine: which species meet, then which way reactions run, then by how much |
| B | Chemistry → thermodynamics → topology | Causal order: atoms and charges fix coefficients, which fix ΔrG, which fixes feasible directions and so the polytope |
| C | All objectives mixed, with a difficulty curriculum (single incidence → reaction → subsystem) and a final anneal on certified models | The LLM recipe: one mixture, then a high-quality anneal ([Team OLMo et al., 2025](https://openreview.net/forum?id=2ezugTT9kU); [Grattafiori et al., 2024](https://arxiv.org/abs/2407.21783)) |

**Scaling study (H1).** Four or more corpus sizes spanning at least 1.5 orders of magnitude in unique incidences, three
model sizes, three seeds per cell. The data-efficiency score is fitted with L(D) = a·D^(−α) + c, as in language-model
scaling laws ([Kaplan et al., 2020](https://arxiv.org/abs/2001.08361); [Hoffmann et al., 2022](https://doi.org/10.52202/068431-2176)).

**Gate G1 (month 12).** It passes when probes beat the untrained network and data efficiency improves at least 2×. If
no arm passes, pre-training is frozen as it is and the programme continues from mid-training: the PoC's best gain
(0.035 → 0.248) came from pre- plus mid-training together, and mid-training does not depend on pre-training.

### 6.4 WP4. Mid-training on the geometry of the flux polytope (months 9–21)

**Aim.** Teach the backbone what the solver knows about the polytope P(context) = {v : S v = 0, l ≤ v ≤ u}:
- its optimal values under many objectives;
- its extent in many directions;
- its two-dimensional shadows;
- its min-norm points.

This is the emulator phase, in the sense of the Earth-system models that are trained on simulation output before
anything else ([Lam et al., 2023](https://doi.org/10.1126/science.adi2336); [Bodnar et al., 2025](https://doi.org/10.1038/s41586-025-09005-y)).

**P0. The label factory** comes first. It is built from the PoC's protocol code (`src/pku_wbm/screen/`,
`src/pku_wbm/lp/`), with presolve-only cold solves, certificates and hashes.

| Axis | Values |
|---|---|
| Context | Organ models and whole bodies × age (anchors plus sampled ages) × sex × diet |
| Diets | Breast milk, standard formula, Phe-free amino-acid formula with measured Phe and Tyr, mixed adult diet; random perturbations of each |
| Objectives | Growth or whole-body objective; ATP maintenance; organ tasks; each blood metabolite, secreted and taken up; maximal PAH flux (for the PKU protocol only) |
| Label families | Optimal values; support functions h_P(c) for sparse random c (FVA as the case c = ±e_j); min-norm points and fields under random bound perturbations; phase-plane polygons; sampling marginals on compressed organ models (CHRR ([Haraldsdóttir et al., 2017](https://doi.org/10.1093/bioinformatics/btx052))); duals where the optimum is non-degenerate |

**LP-informed inputs.** For each context, one wild-type min-norm QP and one FVA are computed and given to the network
as node features (L6). The tree that received the wild-type flux reached 0.417, the best PoC result. The network
should not have to rediscover what one QP per context gives it. Two ablations keep this honest:
- a pure-graph arm without the inputs;
- a self-distilled arm, in which the network's own prediction of the reference replaces the solver's. This is the
  route to contexts where no solve exists.

**Phenotypic phase planes as objects.** For a pair of exchanges (a, b), the exact projection of P onto (v_a, v_b) at
fixed growth is a convex polygon, computed by parametric LP ([Edwards et al., 2002](https://doi.org/10.1002/bit.10047)).
- The **Phe–Tyr intake polygon** of a PKU genotype at a given age is a dietary-tolerance object: its vertices say how
  much Phe can be tolerated at each Tyr intake.
- The network predicts polygons through their support functions on a fixed set of directions. It is scored by polygon
  IoU (H3).

**Interfaces.**
- Condition tokens: age, sex, organ masses, diet vector.
- An objective node: c spread over reaction instances, plus a global token.
- Query tokens: support-function directions and phase-plane pairs.

**Training.**
- Pre-training objectives stay in the mix at 5–25 % ([Ibrahim et al., 2024](https://openreview.net/forum?id=DimPeeCxKO)). This keeps mid-training a bridge from
  self-supervision to solver labels, not a new task ([Liu et al., 2026](https://openreview.net/forum?id=5PfEQzE9bf)).
- Warm-up, then cosine decay, with an exponential moving average of the weights and the PoC's collapse guard (L9).
- Each candidate label family is valued by a short micro-anneal before it enters the mix, as OLMo 2 did with 19
  micro-anneals ([Team OLMo et al., 2025](https://openreview.net/forum?id=2ezugTT9kU)).
- A final anneal of the learning rate to zero on the best-certified whole-body labels, upsampling the scenarios that
  matter for IEMs (amino-acid catabolism, liver–kidney–brain exchange, protein-restricted diets). Three or four
  anneals with different data orders are averaged into one checkpoint ([Team OLMo et al., 2025](https://openreview.net/forum?id=2ezugTT9kU)).

**Label budget.**
- **Cheap labels.** Organ and compressed models solve in seconds, and supply 10⁵–10⁶ labels.
- **Expensive labels.** Whole-body LPs cost 207 s before compression, or ≤ 60 s if G0 passes. They are spent where
  they teach most:
  - to check the cheap labels on a stratified subset (multi-fidelity calibration);
  - on active-learning queries, where conformal intervals are widest or an ensemble disagrees most.
- **Free labels.** The exact shortcut settles 31 % of disease-arm pairs without an LP. Triage keeps 94 % of responses
  at half the LP budget (4.3). Section 10 does the arithmetic.

**Gate G2 (month 18).** Held-out whole-body contexts must beat the carried-over single-cell table (ρ 0.63) and the
LP-informed tree. Held-out organs must reach skill above 0 (the PoC network was at −1.37). H3 sets the emulation
thresholds.

### 6.5 WP5. Mid-training on genetics, dose and treatment (months 15–24)

**Perturbations.**

| Family | Implementation | Why |
|---|---|---|
| Single-gene loss | Bounds through the GPR DAG (AND = minimum, OR = maximum), gated by expression of the gene in that organ at that age | Gene logic and tissue context |
| Double loss | Pairs that share metabolites, isozymes or pathways, plus random pairs | Synthetic lethality and buffering |
| Partial activity | Residual activity r ∈ [0, 1], including the BIOPKU genotype values | Dose–response, which steady-state LPs do not provide (L12) |
| Organ-restricted defects | Loss in one organ only (for example hepatic PAH against whole-body PAH) | Inter-organ compensation |
| Treatment on top of a defect | NTBC = HPD inhibition on top of FAH loss; nitrogen scavengers (benzoate to hippurate, phenylbutyrate to phenylacetylglutamine) as added drug reactions; pegvaliase as an added Phe ammonia-lyase; sapropterin as a rise in r for responsive genotypes; diet changes (Phe restriction, Tyr supplement, protein restriction, carnitine) | Treatment as a second perturbation, learned with the same machinery |

**Labels.**
- QP rerouting fields (unique; loop-checked after the cleanup LP).
- Capacity ratios: knockout over healthy capacity of each marker exchange.
- Essentiality ratios, and feasibility switches: diet-dependent essentiality, such as Tyr becoming essential when PAH
  is lost (4.4).
- Never the magnitudes that the 75 % rule fixes (L3). Where the PKU protocol is used, the forcing row is declared, and
  its labels are kept apart from those of the unforced QP.

**Tests (H4).**
- Essentiality against the LP on held-out genes.
- Synthetic AND/OR logic tests.
- Monotone field size in r.
- Correct directions for every scripted treatment. For example, NTBC on FAH loss must raise tyrosine and close the
  route to fumarylacetoacetate and succinylacetone.

The interpolation baseline from 4.4 (0.997 between neighbouring doses) must be matched where neighbours exist. Its
real test is at doses and genes without neighbours.

### 6.6 WP6. Post-training for inherited metabolic diseases (months 18–30)

**Capabilities.**
- **C1. Signatures:** biomarker directions and magnitude classes by age, sex and genotype.
- **C2. The inverse problem:** a biomarker profile → a ranked list of genes.
- **C3. Treatment response:** diet, Tyr supplementation, BH4 or sepiapterin, NTBC, nitrogen scavengers, carnitine.
- **C4. Trajectories:** the temporal module of 6.8.
- **C5. Explanations the solver confirms:** the reactions and organs through which a defect reaches a marker.

**Data.** A curated IEM table records, for each disorder:
- genes and enzymes, and the reactions affected;
- biomarkers, with fluid, direction and, where published, magnitude;
- age of onset;
- treatments, with their expected direction of effect.

Sources:
- the 57 IEMs and 252 biofluid biomarkers of the whole-body benchmark ([Thiele et al., 2020](https://doi.org/10.15252/msb.20198982));
- the ICIMD nosology (1,450 disorders) ([Ferreira et al., 2021](https://doi.org/10.1002/jimd.12348));
- IEMbase (2,049 disorders) ([Lee et al., 2018](https://doi.org/10.1038/gim.2017.108); [IEMbase, 2026](https://www.iembase.org));
- Orphanet;
- HPO;
- primary literature.

OMIM text is not ingested, because its licence forbids derivatives. GeneReviews is read by curators but not
redistributed (section 9).

Every row carries its source and the date it was first published. This allows two kinds of split:
- by pathway family (strict exams);
- by date: disorders and biomarkers first described after 5 June 2025, the release date of the embedding model.

**Methods, mapped from frontier post-training.**

| Frontier method | What it does there | DevMet-FM counterpart |
|---|---|---|
| Supervised fine-tuning ([Ouyang et al., 2022](https://doi.org/10.52202/068431-2011)) | Imitates curated demonstrations | Supervised heads for C1–C3 on the curated table |
| RLHF with a reward model and PPO ([Ouyang et al., 2022](https://doi.org/10.52202/068431-2011)) | Learns a reward from preferences and optimises against it, with a KL penalty to the reference policy | A Bradley–Terry model of clinical preferences, such as "this profile is closer to the patients' than that one" |
| DPO and IPO ([Rafailov et al., 2023](https://doi.org/10.52202/075280-2338); [Azar et al., 2024](https://arxiv.org/abs/2310.12036)) | Optimise preferences directly, against a frozen reference model | DPO on the model's predictive density, with the frozen mid-trained emulator as the reference: **physics as the reference model**. The post-trained model may move towards clinical evidence only at a cost measured against what the solver-trained model predicts. Pairs derived from the solver are deterministic, and DPO then ignores its KL term, so they use IPO |
| RL with verifiable rewards, GRPO ([Shao et al., 2024](https://arxiv.org/abs/2402.03300); [Guo et al., 2025](https://doi.org/10.1038/s41586-025-09422-z); [Lambert et al., 2025](https://openreview.net/forum?id=i1uGbfHHpH)) | Rewards from an automatic checker; group-relative advantages | The exact LP/QP as checker for C2 answers, C5 explanations and treatment plans. Best-of-n with solver checks comes first; GRPO only if best-of-n saturates. Partial verifiers get gamed, so the reward checks every constraint (feasibility, growth, every clinical range), not only the target marker |
| Rejection sampling | Keeps verified samples for further training | Solver-verified explanations and gene rankings become training data |
| Constitutional rules ([Bai et al., 2022](https://arxiv.org/abs/2212.08073)) | Rules in place of human labels | Hard physics: a projection onto S v = 0 ([Bruner & Singh, 2026](https://doi.org/10.4230/LIPIcs.WABI.2026.26)), bounds, the potential head |
| WiSE-FT and merging ([Wortsman et al., 2022b](https://doi.org/10.1109/CVPR52688.2022.00780)) | Interpolate weights to keep the robustness of the base | Interpolation between mid- and post-trained weights, chosen on validation. It keeps the early gains that drifted away in the PoC (4.3, item 1) |
| LoRA ([Hu et al., 2022](https://openreview.net/forum?id=nZeVKeeFYf9)) | Low-rank adapters | One adapter per disease family, on a shared backbone |
| Distillation ([Hinton et al., 2015](https://arxiv.org/abs/1503.02531)) | A small student learns the teacher's soft targets | Triage models for screening. The LP's soft targets are its FVA ranges, reduced costs and duals |
| Diffusion post-training: guidance, DDPO, DRaFT, Diffusion-DPO ([Ho & Salimans, 2022](https://openreview.net/forum?id=qw8AKxfYbI); [Black et al., 2024](https://arxiv.org/abs/2305.13301); [Clark et al., 2024](https://openreview.net/forum?id=1vmSEVL19f); [Wallace et al., 2024](https://doi.org/10.1109/CVPR52733.2024.00786)) | Guide or fine-tune a generative model towards a reward | Used only for the optional generative trajectory head (6.8) |

**The solver verifies fidelity to the model, not to patients.** Two scorecards are kept apart throughout:
- **LP fidelity:** agreement with the exact model;
- **clinical concordance:** agreement with patients and the literature.

A model can be perfect on the first and wrong on the second, as the PKU magnitudes show (L3).

**Uncertainty.** Split-conformal intervals (90 %) on every output; the PoC achieved 89 % and 92 % coverage on Test B.
The model abstains when the query lies outside the pathways seen in training. This is measured by embedding distance
to the training families, and calibrated on the strict exams.

**Exams, by disease family.** Each family has three forms:
- **strict:** the family was never seen and its text is redacted;
- **standard:** pathway neighbours were seen;
- **post-cutoff:** disorders and biomarkers first published after 5 June 2025.

| Family | Genes | What must come out |
|---|---|---|
| Hyperphenylalaninaemias | PAH, GCH1, PTS, SPR, QDPR, PCBD1, DNAJC12 | Phe up, Tyr down; the pterin pattern that separates the BH4 disorders (4.2); response to BH4 and sepiapterin |
| Tyrosinaemias and alkaptonuria | FAH, TAT, HPD, HGD | Succinylacetone in type 1. NTBC on FAH loss raises Tyr and closes the route to succinylacetone |
| Urea-cycle disorders | NAGS, CPS1, OTC, ASS1, ASL, ARG1 | Ammonia and glutamine up; citrulline and arginine patterns; orotic acid in OTC deficiency; scavenger response |
| MSUD and organic acidurias | BCKDHA, BCKDHB, DBT, MMUT, PCCA, PCCB, IVD, MCCC1 | Branched-chain amino acids; propionyl, isovaleryl and methylmalonyl derivatives; carnitine response |
| Fatty-acid oxidation disorders | ACADM, ACADVL, HADHA, CPT1A, CPT2 | Acylcarnitine chain-length pattern; failure under fasting |

The static benchmark of ([Thiele et al., 2020](https://doi.org/10.15252/msb.20198982)) comes first: 57 IEMs and 252 biomarkers, on which Harvetta scores 85.3 %. It
must be matched before trajectories are attempted. The clinical baseline for C2 is IEMbase's diagnostic module, which
put the right disorder first in 62 % of 190 test cases and in the top 5 in 86 % ([Lee et al., 2018](https://doi.org/10.1038/gim.2017.108)).

**Gates.** G3 (month 24): Test B above 0.417 with the CI clear of it; Test C > 0; strict PKU exam passed by ≥ 2 of 3
seeds. If G3 fails, the programme pivots: the exact LP plus trees plus triage is the product, since triage already
keeps 94 % at half the LP budget. G4 (month 30): the model beats the PageRank, text-only and local-LLM baselines on
the harder exams (magnitudes, BH4 differentials, treatment response, post-cutoff) with calibrated coverage.

### 6.7 WP7. Text embeddings on every node (months 3–18)

**Entity documents.** One templated document per entity, about 30,000 in all:
- 4,102 chemicals, 12,748 reaction types and 2,870 genes;
- GO terms, subsystems, organs and compartments;
- in post-training only: diseases, phenotypes, diets and drugs.

A template collects:
- names and synonyms; the formula and the ChEBI class;
- for reactions: EC number, Rhea equation and subsystem;
- for genes: GO terms and the UniProt function text.

Every field carries its source and licence tag. Fields from HMDB (non-commercial), KEGG (proprietary) and OMIM are
excluded from anything redistributed (section 9).

**Model.** Qwen3-Embedding-8B ([Zhang et al., 2025](https://doi.org/10.48550/arXiv.2506.05176); [Qwen, 2025a](https://huggingface.co/Qwen/Qwen3-Embedding-8B)), run locally, with no hosted API:
- Apache-2.0; 4,096 dimensions; Matryoshka truncation to any width from 32; 32k-token context;
- an instruction only on queries.

In bf16 the 8B model needs about 15.1 GB, which does not fit the 12 GB card. Two routes:
- the official 8-bit GGUF build (8.05 GB) on the GPU ([Qwen, 2025b](https://huggingface.co/Qwen/Qwen3-Embedding-8B-GGUF));
- bf16 on the CPU, which suits a one-off pass over 30,000 short documents.

The 0.6B (1,024 dimensions) and 4B (2,560) models, and a biomedical encoder, are compared as ablations. Embeddings are
truncated to 256–1,024 dimensions. No training-data cutoff is published for the Qwen3 family ([Yang et al., 2025](https://arxiv.org/abs/2505.09388)). The
date-based exam therefore uses the model's release date as its cutoff.

**Uses.**
1. **Input features** for every entity. This is how unseen metabolites, genes and diseases get a representation.
2. **Graph ↔ text alignment** during pre-training, in two forms:
   - InfoNCE between graph and text embeddings;
   - regression of a masked node's text embedding from its graph context. This forces the backbone to encode
     semantics, not identity.
3. **Text-defined tokens** for diseases, diets and treatments, so that one never seen in training can still be
   queried. This is the zero-shot mechanism behind TxGNN's gains on held-out disease areas ([Huang et al., 2024](https://doi.org/10.1038/s41591-024-03233-x)) and
   SHEPHERD's few-shot diagnosis ([Alsentzer et al., 2025](https://doi.org/10.1038/s41746-025-01749-1)).
4. **Retrieval-backed explanations**, with every retrieved passage cited.

**Leakage controls.** The literature now measures how text leaks labels:
- GO-derived gene summaries quote 29 % of benchmark GO terms word for word, and removing them lowers AUROC by 0.078
  ([Wu et al., 2026](https://arxiv.org/abs/2611.11118));
- gene symbols alone recover more than 64 % of pathways ([Cai et al., 2025](https://doi.org/10.64898/2025.12.19.695582));
- simple text baselines beat text-space graph foundation models zero-shot ([Chen et al., 2024b](https://proceedings.neurips.cc/paper_files/paper/2024/hash/0e0b39c69663e9c073739adf547ed778-Abstract-Datasets_and_Benchmarks_Track.html); [Li et al., 2024](https://neurips.cc/virtual/2024/poster/97881)).

Redaction is therefore necessary but not enough. The controls are:
- disease names, biomarker statements and "deficiency" phrasing are filtered from every document that an exam can
  reach. Names are anonymised in the strict exams ([Sakai et al., 2024](https://doi.org/10.18653/v1/2024.naacl-long.447));
- a text-only leak probe must score at chance on exam diseases ([Li et al., 2024](https://neurips.cc/virtual/2024/poster/97881));
- four arms: graph only, text only, graph + text, graph + shuffled text (H6);
- a zero-shot baseline from an open-weights LLM run locally;
- content from Human2's LLM-assisted curation is flagged ([Luo et al., 2026](https://doi.org/10.1073/pnas.2516511123)), so that circularity can be audited;
- every text is hashed before training, so it is provable which text each run saw;
- leakage types are recorded with the taxonomy of ([Kapoor & Narayanan, 2023](https://doi.org/10.1016/j.patter.2023.100804)). Inverse-edge leakage in the knowledge graph is
  checked ([Dettmers et al., 2018](https://doi.org/10.1609/aaai.v32i1.11573)).

### 6.8 WP8. Time across all phases (months 1–36)

**Age is a condition everywhere.**
- Every phase sees log post-conceptional age as a continuous input, with sine and cosine features, as Delphi-2M
  encodes age ([Shmatko et al., 2025](https://doi.org/10.1038/s41586-025-09529-3)).
- Exact models exist at the anchors. At sampled intermediate ages the model must agree with freshly solved exact
  models (an interpolation-consistency loss), and that agreement is scored.

**The temporal module** is an autoregressive decoder over time-stamped tokens. It is trained last but designed now.
- **Tokens:**
  - intake (Phe, Tyr, natural protein, energy);
  - treatment events (start, dose, stop);
  - illness episodes;
  - measurements (blood Phe, Tyr, succinylacetone and others);
  - growth.
- **Heads:**
  - next event and its value;
  - waiting time to the next event: an exponential head as in Delphi-2M, or a piecewise-exponential one as in MOTOR,
    where time-to-event pre-training beat plain autoregression ([Steinberg et al., 2024](https://arxiv.org/abs/2301.03150));
  - "no event" padding, so that silence is informative ([Shmatko et al., 2025](https://doi.org/10.1038/s41586-025-09529-3)).
- **State:** a latent summary of the whole-body graph at the current age. It is updated each step by one call to the
  mid-trained emulator, as dynamic FBA calls an LP each step ([Mahadevan et al., 2002](https://doi.org/10.1016/S0006-3495(02)73903-9)).
- **The observation process is modelled as data.** In PKU, sampling is scheduled weekly in year 1, fortnightly to age
  12 and monthly after that ([van Wegberg et al., 2017](https://doi.org/10.1186/s13023-017-0685-2)), and real sampling falls below half the recommended frequency by
  age 15 ([Walter et al., 2002](https://doi.org/10.1016/S0140-6736(02)09334-0)). Sampling times enter as a point process ([Rubanova et al., 2019](https://arxiv.org/abs/1907.03907)). A controlled-differential-equation
  variant ([Kidger et al., 2020](https://arxiv.org/abs/2005.08926)) is the ablation.

**A mechanistic core with learned residuals** ([Rackauckas et al., 2020](https://arxiv.org/abs/2001.04385)) (preprint).
- The core is Kaufman's whole-body Phe model ([Kaufman, 1999](https://doi.org/10.1073/pnas.96.6.3160)):
  - dPhe/dt = −v_PAH − v_TRANS + v_NPD;
  - PAH: K_m 0.51 mM, V_max 0.9 µmol/ml/h, scaled by residual activity r;
  - transamination: V_max 0.063 µmol/ml/h, K_m 1.37 mM;
  - distribution volume 500 ml/kg.
- It is extended with dietary absorption and renal loss ([Charbonneau et al., 2021](https://doi.org/10.1038/s42003-021-02183-1)).
- The PoC's single pool washed out 3–4× too fast. The zero-order protein-degradation term v_NPD is therefore replaced
  by exchange with a **slow body-protein pool** B: v_NPD = k_deg·B − k_syn(t)·c, where c is the blood concentration
  and k_syn grows with protein accretion.
- The whole-body model supplies what the ODE cannot:
  - the age-dependent PAH capacity, scaled by organ mass;
  - the growth demand for protein;
  - the exchange capacities of the other markers.

**Unit tests the core must pass before any learning:**
- Kaufman's table: steady state 0.057 mM and clearance half-life 65 min at full activity; 0.314 mM and 3,240 min at
  none;
- Charbonneau's diet dose–response: cutting dietary Phe by 20/30/50 % lowers blood Phe by 21/30/45 %;
- the approach to a new steady state in about 5 days. No diet or dose change is scored before day 5.

**Simulated patients** (the training corpus of the module).
- **Genotype → r.** From BIOPKU; in-vitro activity puts only 57 % of variants in the right class (4.1), so r is drawn
  with noise.
- **A latent BH4-responsiveness trait.** On sapropterin, 44 % of patients reach a ≥ 30 % fall in Phe, against 9 % on
  placebo ([Levy et al., 2007](https://doi.org/10.1016/S0140-6736(07)61234-3)). On sepiapterin, 73 % are responsive ([Muntau et al., 2024](https://doi.org/10.1016/S0140-6736(24)01556-3)).
- **Diet by age.** Tolerance rises from 267 mg/day at 6 months to 377 at 5 years and about 709 at the pubertal growth
  spurt ([Pinto et al., 2023](https://doi.org/10.3390/nu15163506)).
- **Adherence that decays with age.** The share of patients with Phe below the upper target falls from 88 % at
  0–4 years to 33 % in adults over 30 ([Jurecki et al., 2017](https://doi.org/10.1016/j.ymgme.2017.01.001)).
- **Catabolic illness and growth.** Growth follows the WHO tables.
- **Drug onsets as published.** Sapropterin acts within a week. Pegvaliase takes a median 4.4, 8.0 and 11.6 months to
  reach ≤ 600, ≤ 360 and ≤ 120 µmol/L ([Harding et al., 2024](https://doi.org/10.1016/j.ymgmr.2024.101084)).
- **Tyrosinaemia type 1:** NTBC started at a sampled age.
- **Measurement dropout, noise and distractor events,** as in the simulator behind SHEPHERD ([Alsentzer et al., 2023](https://doi.org/10.1038/s41467-023-41980-6)).
- **A realism check.** A classifier there told simulated from real patients with 94.9 % accuracy. A discriminator
  between simulated trajectories and real-data summaries is therefore an exam of its own. Its target is near chance.

**Training.**
1. Teacher forcing, with input noise sized from the one-step error ([Sanchez-Gonzalez et al., 2020](https://arxiv.org/abs/2002.09405)).
2. Whole-rollout fine-tuning with growing horizons, as GraphCast fine-tunes on its own rollouts to stop errors from
   compounding ([Lam et al., 2023](https://doi.org/10.1126/science.adi2336)). Following Aurora, this stage uses LoRA, the pushforward trick and a replay
   buffer refreshed with new simulated patients ([Bodnar et al., 2025](https://doi.org/10.1038/s41586-025-09005-y)).
3. Optionally, a GenCast-style diffusion head gives ensembles of trajectories, scored by CRPS ([Price et al., 2025](https://doi.org/10.1038/s41586-024-08252-9)).

**Exams** (Delphi-2M's design ([Shmatko et al., 2025](https://doi.org/10.1038/s41586-025-09529-3))).
- Calibration by age; decay of accuracy with horizon; transfer without retraining; the synthetic-only penalty.
  Delphi-2M trained on synthetic data alone lost about three points of AUC.
- In-silico trial exams: rollouts from each trial's baseline cohort must reproduce its effect size and response
  fraction:
  - sapropterin: −236 against +3 µmol/L at 6 weeks ([Levy et al., 2007](https://doi.org/10.1016/S0140-6736(07)61234-3));
  - pegvaliase: −51 % at 12 months and −69 % at 24 ([Thomas et al., 2018](https://doi.org/10.1016/j.ymgme.2018.03.006));
  - sepiapterin: −63 % against +1 % ([Muntau et al., 2024](https://doi.org/10.1016/S0140-6736(24)01556-3)).
- Tyrosinaemia type 1 as a transfer exam. Outcomes depend on the age at which NTBC starts:
  - liver transplantation in 71 % of never-treated, 26 % of late-treated and none of the early-treated
    patients ([Larochelle et al., 2012](https://doi.org/10.1016/j.ymgme.2012.05.022));
  - liver cancer in < 1 % when NTBC starts before age 1, against 35 % after age 7 ([Chinsky et al., 2017](https://doi.org/10.1038/gim.2017.101)).

**Outcomes beyond metabolism are an explicitly empirical layer.** Each 100 µmol/L of Phe during the critical period
costs 1.3–3.1 IQ points ([Waisbren et al., 2007](https://doi.org/10.1016/j.ymgme.2007.05.006)). Such links are fitted from published dose–response and labelled as
associations. The whole-body model does not produce them.

**Data ladder and gate.**
1. Simulated patients.
2. Published aggregates as distribution-level targets:
   - target ranges by age ([van Wegberg et al., 2017](https://doi.org/10.1186/s13023-017-0685-2); [Vockley et al., 2014](https://doi.org/10.1038/gim.2013.157));
   - tolerance ([Pinto et al., 2023](https://doi.org/10.3390/nu15163506));
   - control by age ([Jurecki et al., 2017](https://doi.org/10.1016/j.ymgme.2017.01.001); [Ahring et al., 2011](https://doi.org/10.1038/ejcn.2010.258));
   - the trials above;
   - tyrosinaemia outcomes.
3. Real cohorts under data-use agreements:
   - the Chilean PKU cohort (newborn screening since 1992; n = 271; median Phe 522 µmol/L and full-scale IQ 88.6 over
     age 18) ([Leal-Witt et al., 2021](https://doi.org/10.1590/2326-4594-jiems-2021-0003));
   - the E-IMD registry (over 1,100 patients) ([Kölker et al., 2015](https://doi.org/10.1007/8904_2015_408); [E-IMD, 2026](https://www.e-imd.org/e-imd-registry)) and the U-IMD registry (3,861 registered)
     ([Opladen et al., 2021](https://doi.org/10.1186/s13023-021-01726-3); [MetabERN, 2026](https://metab.ern-net.eu/uimd-2/)).
     Both are governed by consortium agreements and ethics approval, so contact starts in year 1.

Learning real natural history Delphi-style is gated on rung 3. Until then real data calibrate and validate; they do
not train.

**Stretch goal.** A maternal–fetal unit for maternal PKU, with placental transfer, built on the DevelopWBM fetal
models.

### 6.9 WP9. Evaluation (months 6–36)

**Lockbox.**
- The pre-registration (Appendix C) fixes hypotheses, splits, metrics and analysis before each phase's first
  training run.
- Lockbox sets are hashed and opened once.

**Splits.**

| Split | Holds out | Tests |
|---|---|---|
| Test B | Random defect groups | Interpolation |
| Test C | Whole subsystems | Extrapolation across pathways |
| Organ / age | Organs, age bins | Context transfer (L7) |
| Reconstruction | A whole reconstruction (for example Harvey-lineage against Human-GEM) | Transfer across "documents" |
| Strict / standard / post-cutoff exams | Disease families, text, dates | IEM understanding without leakage |
| Patients | Simulated patients and horizons | Trajectories (H7) |

**Baseline ladder.** Every phase must beat the rungs that apply to it (L8):
1. the exact LP/QP (the reference, not a competitor);
2. the single-cell exact table carried over to the whole body (ρ 0.63);
3. the LP-informed tree (0.417);
4. a random forest and boosting, trained on train only;
5. PageRank rules (14 of 14 PKU signs);
6. text-only nearest neighbours; a local LLM;
7. no change, and the training mean.

**Metrics.**
- Residual skill on the gene-specific residual (L4); rank correlation; responder AUROC; sign accuracy.
- Interval IoU for FVA; polygon IoU for phase planes; field cosine.
- Interval coverage; CRPS.
- Every result has paired-bootstrap CIs over defects and ≥ 3 seeds. The hypothesis family is corrected by Holm's
  method.

**Interpretability.**
- The PoC's tooling: gradient attributions against the LP's control points (AUROC 0.93–0.95), with personalised
  PageRank (0.80) as the bar to clear.
- Solver-verified explanations (C5).

### 6.10 WP10. Infrastructure and reproducibility (months 1–36)

- **One pipeline.** A Snakemake DAG from raw sources to certificates, labels, models and reports. Environments are
  locked with uv; every input and output is hashed. It builds on the existing `src/pku_wbm` (LP container, solver
  sessions, protocol, QP) and `poc/pku_poc` (graph, models, training, interpretation) packages, with tests.
- **Cards.** A model card for each released backbone and adapter. A dataset card for HDMG and for every label corpus,
  with licences per field.
- **Compute.**
  - The RTX 3060 (12 GB) for prototypes and organ-scale training.
  - Rented 80 GB GPUs for whole-body training.
  - A CPU pool for labels: HiGHS and Clarabel, plus Gurobi under an academic licence. Gurobi is also needed for ftINIT
    and the cycle MILPs.
  - Locally, about six concurrent whole-body solves fit in memory (7–9 GB each).
- **Release.** Code under a permissive licence, HDMG and label corpora with their source licences, weights with model
  cards. Clinical data never leave the partner's environment; federated evaluation if needed.

## 7. Work plan

Thirty-six months from a nominal start in January 2027. Work packages overlap: each phase starts on the previous
phase's first checkpoint and is gated on its final one.

```mermaid
gantt
    title DevMet-FM work plan (nominal start January 2027)
    dateFormat YYYY-MM-DD
    axisFormat %Y-%m
    section Substrate
    WP1 HDMG, developmental series, certificate :wp1, 2027-01-01, 2027-09-30
    G0 certificate gate                          :milestone, g0, 2027-06-30, 0d
    WP10 pipeline and cards (ongoing)            :wp10, 2027-01-01, 2029-12-31
    section Pre-training
    WP7 entity documents and embeddings          :wp7, 2027-03-01, 2028-06-30
    WP2 corpus and objectives                    :wp2, 2027-06-01, 2028-03-31
    WP3 order experiment and scaling             :wp3, 2027-09-01, 2028-03-31
    G1 pre-training gate                         :milestone, g1, 2027-12-31, 0d
    section Mid-training
    WP4 label factory and polytope geometry      :wp4, 2027-09-01, 2029-09-30
    G2 emulation gate                            :milestone, g2, 2028-06-30, 0d
    WP5 genetics, dose and treatment             :wp5, 2028-03-01, 2028-12-31
    section Post-training
    WP6 IEM alignment and exams                  :wp6, 2028-06-01, 2029-06-30
    G3 IEM gate                                  :milestone, g3, 2028-12-31, 0d
    G4 harder-exam gate                          :milestone, g4, 2029-06-30, 0d
    section Time
    WP8 age conditioning (all phases)            :wp8a, 2027-01-01, 2029-12-31
    WP8 simulator and temporal module            :wp8b, 2028-06-01, 2029-10-31
    G5 trajectory gate                           :milestone, g5, 2029-10-31, 0d
    section Evaluation
    WP9 pre-registration, lockbox, exams         :wp9, 2027-06-01, 2029-12-31
```

**Gates.** Each gate is decided on the lockbox, against the pre-registered criteria of Appendix C.

| Gate | Month | Pass | If it fails |
|---|---|---|---|
| G0 | 6 | V1–V9 pass on the infant day models and the adult WBMs. No energy-generating cycle. Internal cycles removed or declared. Tasks and physiological anchors met. PKU table within 0.5 % of the last certified build. Median whole-body LP ≤ 60 s after compression | Label at organ level; whole bodies only for checking |
| G1 | 12 | Probes beat the untrained network; data efficiency improves ≥ 2× (H1, H2) | Freeze pre-training as it stands and continue from mid-training |
| G2 | 18 | Held-out whole-body contexts beat the carried-over single-cell table (ρ 0.63) and the LP-informed tree. Held-out organs reach skill > 0 (was −1.37). H3 thresholds | Restrict the emulator to the contexts where it passes; widen the label budget there |
| G3 | 24 | Test B above 0.417 with its CI clear of it; Test C > 0; the strict PKU exam passed by ≥ 2 of 3 seeds | Pivot to the exact LP + trees + triage as the product (triage already keeps 94 % at half the LP budget) |
| G4 | 30 | Beats PageRank, text-only and local-LLM baselines on the harder exams (magnitudes, BH4 differentials, treatment response, post-cutoff), with calibrated coverage (H5, H6) | Publish the negative result with the exams as a benchmark |
| G5 | 34 | H7: calibrated trajectories on held-out simulated patients; published aggregate curves inside the intervals; external validation if cohort access exists | Release the mechanistic simulator and the emulator without the learned temporal module |

**Milestones and deliverables.**

| Month | Deliverable |
|---|---|
| 6 | HDMG v1 and the certificate report (D1.1); the discrepancy register (D1.2) |
| 9 | Developmental series on Human-GEM, fetus to adolescent (D1.3); the label factory (D4.1) |
| 12 | Pre-trained backbones and the probe and data-efficiency report (D3.1); entity documents and embeddings with the leakage audit (D7.1) |
| 18 | Polytope label corpus and emulator (D4.2); scaling curves (D3.2) |
| 24 | Perturbation corpus and genetics-aware emulator (D5.1); IEM exams v1 (D6.1) |
| 30 | IEM-aligned model with disease-family adapters (D6.2); the exam benchmark (D9.1) |
| 34 | Temporal module, simulated-patient corpus and calibration report (D8.1) |
| 36 | Final release: models, cards, corpora, pipeline (D10.1); the results report (D9.2) |

## 8. Risks and mitigations

| Risk | Likelihood | Impact | Mitigation | Early signal |
|---|---|---|---|---|
| The network memorises: one reconstruction family is a small corpus | High | High | Inductive splits (organ, age, subsystem, reconstruction); scaling curves in unique incidences; kill rules at G1–G3 | Test C ≤ 0, or held-out organs ≤ 0, as in the PoC |
| The model world differs from patients | High | High | LP fidelity and clinical concordance kept as separate scores; clinical claims only from the clinical scorecard; no use in care | Gaps between the two scorecards on the PKU exam |
| Whole-body labels are too expensive | Medium | High | Compression and scaling (G0 target ≤ 60 s); cheap organ-scale labels checked on fewer whole-body LPs; certified shortcuts (31 % free); active learning; a Gurobi licence | Median LP time after WP1 |
| Numerical failures pass as results | Medium | High | Certificate V7: residual checks, κ(B), a second solver above κ = 1e10; loop clean-up and re-check of every vector | Disagreement between solvers; cycles after clean-up |
| Errors in namespaces and reconstructions | Medium | Medium | Versioned builds with hashes; the discrepancy register; staged integration with a growth test per change | A failed task or PKU regression after a merge |
| Leakage through text, curation or baselines | Medium | High | The WP7 controls: redaction, leak probe, shuffled text, post-cutoff exams; baselines trained on train only | The text-only probe above chance on exam diseases |
| Labels that are not unique, or set by the protocol | Medium | High | Only V8 labels; residual scoring; dose–response and fields in place of protocol magnitudes | Large spread across solver paths for one label |
| The temporal simulator is biased | High | Medium | Two compartments; unit tests against Kaufman and Charbonneau; real data used to calibrate and validate, not to train; the realism discriminator | The discriminator far above chance |
| Optimisation collapses or drifts | Medium | Medium | Warm-up and cosine schedules, EMA, collapse guards, replay, WiSE-FT, checkpoint soups | Output variance across nodes falls; validation skill peaks early, as in the PoC |
| Access to cohort data is delayed | High | Medium | Contact registries and partners in year 1; federated evaluation; the gate allows success without them | No data-use agreement by month 24 |
| Compute or licences are unavailable | Low | Medium | HiGHS and Clarabel are open; organ-scale training fits the local GPU; cloud GPUs only for whole-body runs | — |

## 9. Ethics, data governance and licences

**No patient data in years 1–2.** Training data are:
- reconstructions;
- solver outputs;
- public annotations and published aggregates;
- simulated patients.

Real patient data enter only in WP8's third rung, under the following conditions:
- a data-use agreement and local ethics approval;
- pseudonymised data that stay in the partner's environment;
- federated evaluation if the agreement requires it.

Registries such as E-IMD and U-IMD require a consortium agreement and local ethics approval before whole-dataset use
([Kölker et al., 2015](https://doi.org/10.1007/8904_2015_408); [Opladen et al., 2021](https://doi.org/10.1186/s13023-021-01726-3)). The project contacts them in year 1.

**Intended use.** DevMet-FM is a research model. Model cards state that it is not a medical device and must not inform
individual care. Outputs carry calibrated intervals and abstain outside their support. The clinical scorecard is
reported separately from model fidelity, so that agreement with the solver is never mistaken for agreement with
patients.

**Local models only.** Text embeddings and every language-model baseline run on local hardware from open weights. No
hosted model processes project data.

**Licences.** These are the project's readings of the source licences; none mentions embeddings explicitly.

| Tier | Sources | Use |
|---|---|---|
| Redistributable | Human-GEM; GO and GO annotations, UniProt, ChEBI, Rhea, Orphadata, MONDO (CC BY 4.0); Reactome (CC0); UBERON (CC BY 3.0); CC0 or CC BY articles from the PMC open-access subset | In released graphs, documents and embeddings, with attribution and release dates |
| Conditional | HMDB (CC BY-NC 4.0); HPO (custom licence: no alteration, show the version); PubChem (varies by depositor); PubMed abstracts; MetaNetX fields derived from KEGG, HMDB or MetaCyc | Internal use; released only where the licence allows, field by field |
| Not embedded for release | KEGG (proprietary); OMIM (no derivatives or redistribution); GeneReviews (non-commercial, no modifications) | Read by curators as references only |

Software and models:
- Qwen3-Embedding is Apache-2.0 ([Qwen, 2025a](https://huggingface.co/Qwen/Qwen3-Embedding-8B)). DevelopWBM's code is MIT, and its Zenodo data are CC BY 4.0
  ([Luo & Li, 2025a](https://github.com/LiLabTsinghua/DevelopWBM); [Luo & Li, 2025b](https://doi.org/10.5281/zenodo.15117362)).
- Gurobi runs under an academic licence. HiGHS and Clarabel are open source.
- Every field of every entity document carries its licence tag, so the release can be filtered by tier.

## 10. Resources and the label budget

**The label budget is set by measured costs.** All costs below were measured on this project's machine: 20 threads,
123 GB RAM, one RTX 3060.

| Unit | Measured cost | Source |
|---|---|---|
| Human-GEM-scale LP, warm-started inside FVA | 0.13–0.57 s per LP per process (25,496 LPs in 328–1,456 s on 10 processes); more than 0.6 s at the cap-free optimum, whose FVA was stopped after 25 min | 4.5 |
| Human-GEM min-norm QP (Clarabel) | 4.3 s | 4.5 |
| Whole-body LP (infant day model, 169,595 × 85,681) | 207 s mean when solved; 19 of 45 hit the 300 s limit | 4.4 |
| Whole-body min-norm QP | 156 s median | 4.4 |
| Graph network, whole-body forward pass for one defect (every marker, both arms) | 0.19 s, 1.08 GB | 4.4 |

**Planned labels** (planning estimates; whole-body costs before and after the G0 target of 60 s):

| Label family | Count | Unit cost | CPU-hours |
|---|---|---|---|
| Organ-scale optimal values, support functions and FVA (WP4) | 2 × 10⁶ LPs | 0.5 s | ≈ 280 |
| Organ-scale perturbation fields (WP5) | 2 × 10⁵ QPs | 5 s | ≈ 280 |
| Whole-body checks of the cheap labels (WP4–5) | 2 × 10⁴ LPs | 207 s → 60 s | 1,150 → 330 |
| Whole-body min-norm fields (WP5) | 5 × 10³ QPs | 156 s | ≈ 220 |
| Active-learning whole-body queries (WP4–6) | 2 × 10⁴ LPs | 207 s → 60 s | 1,150 → 330 |
| **Total** | | | **≈ 3,100 → 1,450** |

At about six concurrent whole-body solves (7–9 GB each), the whole-body part takes 15–20 days of this machine before
compression and about a week after. The organ-scale part takes a few days. **The labels are affordable; an exact
screen of every gene × marker × organ × age is not.** That is why whole-body labels are spent on checking and active
learning, not on exhaustive tables.

**The temporal module is possible only with the emulator.** Suppose 10⁴ simulated patients are followed for 18 years,
with the metabolic state refreshed weekly. That is 9.4 × 10⁶ state updates:
- with the exact whole-body LP, about 61 CPU-years;
- with the emulator, about 500 GPU-hours unbatched, and far less batched.

**Training compute** (planning estimates).

| Phase | Runs | GPU-hours (80 GB class) |
|---|---|---|
| Pre-training: 3 arms × 3 model sizes × 4 corpus sizes × 3 seeds, at organ scale | 108 | ≈ 550 (much of it on the local GPU) |
| Mid-training at whole-body scale: arms, seeds, ablations | ≈ 10 | ≈ 1,100 |
| Post-training: SFT, preference steps, verifier loops, adapters | ≈ 20 | ≈ 300 |
| Temporal module and simulator calls | ≈ 10 | ≈ 500 |
| Text embeddings (≈ 30,000 documents, three model sizes) | 3 | < 10 |
| **Total** | | **≈ 2,500** |

**People** (36 months).

| Role | Effort |
|---|---|
| Principal investigator | 20 % |
| Postdoctoral researcher, constraint-based modelling (WP1, WP4–5, label factory) | 36 months |
| Machine-learning researcher or doctoral student (WP2–3, WP6–8) | 36 months |
| Research software engineer (WP10, pipeline, release) | 12 months |
| Curator for the IEM table and the entity documents (WP6–7) | 12 months |
| Clinical metabolic partner (exams, clinical scorecard, cohort access) | 10 % |

**Other resources:**
- a Gurobi academic licence, needed for ftINIT and the cycle MILPs;
- rented 80 GB GPUs for the whole-body runs;
- storage for versioned corpora (an estimated 1–5 TB);
- open-access publication fees.

## 11. Expected outcomes and open science

**Resources for the field.**
- **HDMG v1 with its certificate.** The first certified developmental whole-body series on Human-GEM from fetus to
  adolescent, with gene logic, organs and text on every node. The certificate is a reusable check-list that upstream
  checks do not cover (loops, uniqueness, conditioning).
- **Exact label corpora**, versioned and hashed: optimal values, support functions, phase planes, min-norm fields
  under perturbation and treatment.
- **An IEM benchmark** with strict, standard and post-cutoff exams by disease family, text redaction and a baseline
  ladder. It is useful whether or not DevMet-FM passes it.

**Models.**
- DevMet-FM backbones at three sizes.
- Disease-family adapters.
- A triage model for screening.
- The temporal module with its mechanistic core.

Each comes with a model card stating its scorecards and limits.

**Scientific answers.**
- Do the training phases of frontier models transfer to a domain with an exact solver? Which phases earn their place?
- Does the requested pre-training order help?
- Does text add knowledge without leaking labels?
- Can a model trained on simulated patients forecast published PKU and tyrosinaemia outcomes?

Negative answers are reported as such, with the exams and baselines that produced them. The PoC's own negative
verdict is reported in this proposal for the same reason.

**Open science.**
- Pre-registration before each phase.
- Code under a permissive licence.
- Data released by licence tier (section 9).
- Weights with model cards.
- Every figure regenerated from the pipeline.

## 12. References

Every entry was checked against a primary record (DOI, Crossref, PubMed, arXiv, OpenReview or the publisher). The status at the end of each entry says how far: **VERIFIED** (record confirmed and the cited content read), **ABSTRACT-ONLY** (record confirmed, content from the abstract), **PREPRINT** (not peer reviewed), **UNVERIFIED** (not confirmed; not used for any number).

- **Agren et al., 2014.** Agren R, Mardinoglu A, Asplund A, Kampf C, Uhlen M, Nielsen J (2014). Identification of anticancer drugs for hepatocellular carcinoma through personalized genome-scale metabolic modeling. Mol Syst Biol 10:721. doi:10.1002/msb.145122 (PMC4017677). **VERIFIED**
- **Ahring et al., 2011.** Ahring et al. (2011). Blood phenylalanine control in phenylketonuria: a survey of 10 European centres. Eur J Clin Nutr 65(2):275–278. <https://doi.org/10.1038/ejcn.2010.258>. **ABSTRACT-ONLY**
- **Akhondzadeh et al., 2023.** Akhondzadeh MS, Lingam V, Bojchevski A (2023). Probing Graph Representations. Proc. AISTATS 2023, PMLR 206:11630–11649. <https://proceedings.mlr.press/v206/akhondzadeh23a.html>. **VERIFIED** [abstract]
- **Alon & Yahav, 2021.** Alon U, Yahav E (2021). On the Bottleneck of Graph Neural Networks and its Practical Implications. ICLR 2021. <https://arxiv.org/abs/2006.05205>. **VERIFIED** [abstract]
- **Alsentzer et al., 2023.** Alsentzer E, Finlayson SG, Li MM, Kobren SN, Kohane IS (2023). Simulation of undiagnosed patients with novel genetic conditions. Nat Commun 14. <https://doi.org/10.1038/s41467-023-41980-6>. **VERIFIED** [full text]
- **Alsentzer et al., 2025.** Alsentzer E, Li MM, Kobren SN, Noori A, Undiagnosed Diseases Network, Kohane IS, Zitnik M (2025). Few shot learning for phenotype-driven diagnosis of patients with rare genetic diseases. npj Digit Med 8. <https://doi.org/10.1038/s41746-025-01749-1> (earlier preprint medRxiv 10.1101/2022.12.07.22283238). **VERIFIED** [full text]
- **Applegate et al., 2021.** Applegate D, Díaz M, Hinder O, Lu H, Lubin M, O'Donoghue B, Schudy W (2021). Practical large-scale linear programming using primal-dual hybrid gradient. Advances in Neural Information Processing Systems 34 (NeurIPS 2021), pages not recorded. <https://proceedings.neurips.cc/paper/2021/hash/a8fbbd3b11424ce032ba813493d95ad7-Abstract.html>; arXiv:2106.04756. **ABSTRACT-ONLY**
- **Azar et al., 2024.** Azar MG, Rowland M, Piot B, et al. (2024). A General Theoretical Paradigm to Understand Learning from Human Preferences. AISTATS 2024, PMLR 238:4447–4455. <https://arxiv.org/abs/2310.12036>. **VERIFIED**
- **Bai et al., 2022.** Bai Y, Kadavath S, Kundu S, et al. (2022). Constitutional AI: Harmlessness from AI Feedback. arXiv:2212.08073. <https://arxiv.org/abs/2212.08073>. **PREPRINT** (no peer-reviewed version found)
- **Batatia et al., 2025.** Batatia I, et al. (88 authors; senior author Csányi G) (2025). A foundation model for atomistic materials chemistry. J Chem Phys 163(18):184110. <https://doi.org/10.1063/5.0297006> (arXiv 2401.00096). **VERIFIED** [full text; full author list not transcribed]
- **Beber et al., 2022.** Beber ME, Gollub MG, Mozaffari D, Shebek KM, Flamholz AI, Milo R, Noor E (2022). eQuilibrator 3.0: a database solution for thermodynamic constant estimation. Nucleic Acids Res 50(D1):D603-D609. doi:10.1093/nar/gkab1106 (preprint read: arXiv:2103.00621). **VERIFIED**
- **Bechler-Speicher et al., 2026.** Bechler-Speicher M, Gottlieb Y, Isakov A, Abensur D, Tavory A, Haimovich D, Guy I, Weinsberg U (2026). Billion-Scale Graph Foundation Models. arXiv 2602.04768. <https://arxiv.org/abs/2602.04768>. **PREPRINT** (no peer-reviewed version found) [full text]
- **Biderman et al., 2024.** Biderman D, Portes J, Gonzalez Ortiz JJ, et al. (2024). LoRA Learns Less and Forgets Less. Transactions on Machine Learning Research (TMLR), 2024. <https://openreview.net/forum?id=aloEru2qCG>. **VERIFIED**
- **Black et al., 2024.** Black K, Janner M, Du Y, et al. (2024). Training Diffusion Models with Reinforcement Learning. ICLR 2024. <https://arxiv.org/abs/2305.13301>. **VERIFIED** (ICLR 2024 proceedings page)
- **Blin, 2024.** Blin N (2024). Accelerate Large Linear Programming Problems with NVIDIA cuOpt (8 Oct 2024). NVIDIA Technical Blog. <https://developer.nvidia.com/blog/accelerate-large-linear-programming-problems-with-nvidia-cuopt>. **VERIFIED**
- **Bodnar et al., 2025.** Bodnar C, Bruinsma WP, Lucic A, et al. (2025). A foundation model for the Earth system. Nature 641:1180–1187. <https://doi.org/10.1038/s41586-025-09005-y>. **VERIFIED**
- **Bowden et al., 2026.** Bowden J, Legon L, Surae S (2026). Canopy: A Heterograph Foundation Model for Metabolic Engineering. ICML 2026 GenBio Workshop (spotlight); arXiv 2607.06224. <https://arxiv.org/abs/2607.06224> (OpenReview https://openreview.net/forum?id=H8bvgKoT7j). **PREPRINT** (workshop paper, not ICML main track; no archival peer-reviewed version found) [full text]
- **Bruner & Singh, 2026.** Bruner A, Singh M (2026). FBApro: A Fast, Simple Linear Transformation for Diverse Metabolic Modeling Tasks. 26th International Conference on Algorithms for Bioinformatics (WABI 2026), LIPIcs 390:26:1-26:22. doi:10.4230/LIPIcs.WABI.2026.26 (preprint: arXiv:2601.14577 v1-v3). **VERIFIED**
- **Burgard et al., 2004.** Burgard AP, Nikolaev EV, Schilling CH, Maranas CD (2004). Flux coupling analysis of genome-scale metabolic network reconstructions. Genome Res 14(2):301-312. doi:10.1101/gr.1926504. **ABSTRACT-ONLY**
- **Cai et al., 2025.** Cai Y, Gan D, Zhang H, Li J (2025). Understanding the LLM-based gene embeddings. bioRxiv. <https://doi.org/10.64898/2025.12.19.695582>. **PREPRINT**; ABSTRACT-ONLY
- **Can et al., 2026.** Can B, Celik S, Cakmak A (2026). mFLIP: metabolic flux interval prediction. BMC Bioinformatics 27:180. <https://doi.org/10.1186/s12859-026-06500-5>. **VERIFIED** [full text]
- **Charbonneau et al., 2021.** Charbonneau et al. (2021). Development of a mechanistic model to predict synthetic biotic activity in healthy volunteers and patients with phenylketonuria. Commun Biol 4:898. <https://doi.org/10.1038/s42003-021-02183-1>. **VERIFIED**
- **Chen & Zou, 2025.** Chen Y, Zou J (2025). Simple and effective embedding model for single-cell biology built from ChatGPT. Nat Biomed Eng 9(4):483-493 (online 6 Dec 2024). <https://doi.org/10.1038/s41551-024-01284-6>. **VERIFIED** (Crossref)
- **Chen et al., 2018.** Chen RTQ, Rubanova Y, Bettencourt J, Duvenaud D (2018). Neural Ordinary Differential Equations. Advances in Neural Information Processing Systems 31 (NeurIPS 2018). <https://arxiv.org/abs/1806.07366>. **VERIFIED** (NeurIPS proceedings page + arXiv record)
- **Chen et al., 2023a.** Chen Z, Liu J, Wang X, Lu J, Yin W (2023). On Representing Linear Programs by Graph Neural Networks. ICLR 2023. <https://arxiv.org/abs/2209.12288>. **VERIFIED** (graph-learning programme notes)
- **Chen et al., 2023b.** Chen Z, Liu J, Wang X, et al. (2023). On Representing Mixed-Integer Linear Programs by Graph Neural Networks. ICLR 2023. <https://arxiv.org/abs/2210.10759>. **VERIFIED** (graph-learning programme notes)
- **Chen et al., 2024a.** Chen Z, Mao H, Li H, et al. (2024). Exploring the Potential of Large Language Models (LLMs) in Learning on Graphs. ACM SIGKDD Explorations Newsletter 25(2):42-61. <https://doi.org/10.1145/3655103.3655110>. **VERIFIED** (Crossref and arXiv)
- **Chen et al., 2024b.** Chen Z, Mao H, Liu J, et al. (2024). Text-space Graph Foundation Models: Comprehensive Benchmarks and New Insights. Advances in Neural Information Processing Systems 37, Datasets and Benchmarks Track. <https://proceedings.neurips.cc/paper_files/paper/2024/hash/0e0b39c69663e9c073739adf547ed778-Abstract-Datasets_and_Benchmarks_Track.html>. **VERIFIED**
- **Chen et al., 2024c.** Chen Z, Chen X, Liu J, Wang X, Yin W (2024). Expressive Power of Graph Neural Networks for (Mixed-Integer) Quadratic Programs. arXiv:2406.05938. <https://arxiv.org/abs/2406.05938>. **PREPRINT**
- **Chinsky et al., 2017.** Chinsky JM, Singh R, Ficicioglu C, van Karnebeek CDM, et al. (2017). Diagnosis and treatment of tyrosinemia type I: a US and Canadian consensus group review and recommendations. Genet Med 19(12):1380–1395. <https://doi.org/10.1038/gim.2017.101>. **VERIFIED** (full text, PMC5729346)
- **Clark et al., 2020.** Clark K, Luong M-T, Le QV, Manning CD (2020). ELECTRA: Pre-training Text Encoders as Discriminators Rather Than Generators. ICLR 2020. <https://openreview.net/forum?id=r1xMH1BtvB>. **VERIFIED**
- **Clark et al., 2024.** Clark K, Vicol P, Swersky K, Fleet DJ (2024). Directly Fine-Tuning Diffusion Models on Differentiable Rewards. ICLR 2024 (poster). <https://openreview.net/forum?id=1vmSEVL19f>. **VERIFIED**
- **COBRA Toolbox developers, n.d..** COBRA Toolbox developers (n.d.). Numerical properties of a whole body metabolic model (tutorial). COBRA Toolbox documentation. <https://opencobra.github.io/cobratoolbox/stable/tutorials/analysis/numCharact/tutorial_numCharactWBM.html>. **VERIFIED**
- **Davis, 2011.** Davis TA (2011). Algorithm 915, SuiteSparseQR: multifrontal multithreaded rank-revealing sparse QR factorization. ACM Trans Math Softw 38(1):1-22. doi:10.1145/2049662.2049670. **ABSTRACT-ONLY**
- **Desouki et al., 2015.** Desouki AA, Jarre F, Gelius-Dietrich G, Lercher MJ (2015). CycleFreeFlux: efficient removal of thermodynamically infeasible loops from flux distributions. Bioinformatics 31(13):2159-2165. doi:10.1093/bioinformatics/btv096. **VERIFIED**
- **Dettmers et al., 2018.** Dettmers T, Minervini P, Stenetorp P, Riedel S (2018). Convolutional 2D Knowledge Graph Embeddings. Proc. AAAI Conference on Artificial Intelligence 32(1). <https://doi.org/10.1609/aaai.v32i1.11573>. **VERIFIED** (Crossref and arXiv)
- **Devlin et al., 2019.** Devlin J, Chang M-W, Lee K, Toutanova K (2019). BERT: Pre-training of Deep Bidirectional Transformers for Language Understanding. Proceedings of NAACL-HLT 2019:4171–4186. <https://doi.org/10.18653/v1/N19-1423>. **VERIFIED**
- **Dwivedi et al., 2022.** Dwivedi VP, Luu AT, Laurent T, Bengio Y, Bresson X (2022). Graph Neural Networks with Learnable Structural and Positional Representations. ICLR 2022. <https://arxiv.org/abs/2110.07875>. **VERIFIED** [full text]
- **E-IMD, 2026.** E-IMD (2026). E-IMD registry: European patient registry. Website. <https://www.e-imd.org/e-imd-registry>. **VERIFIED** (visited 7 Dec 2026)
- **Edwards et al., 2002.** Edwards JS, Ramakrishna R, Palsson BO (2002). Characterizing the metabolic phenotype: a phenotype phase plane analysis. Biotechnol Bioeng 77(1):27-36. doi:10.1002/bit.10047. **ABSTRACT-ONLY**
- **Fan et al., 2025.** Fan W, Hao Y, Hou X, Ding C, Huang D, Zheng W, Dai Z (2025). Unraveling principles of thermodynamics for genome-scale metabolic networks using graph neural networks. Cell Syst 16(10):101393. <https://doi.org/10.1016/j.cels.2025.101393>. **VERIFIED** [abstract]
- **FAO/WHO/UNU, 2004.** FAO/WHO/UNU (2004). Human energy requirements: report of a Joint FAO/WHO/UNU Expert Consultation (Rome, 17-24 October 2001). FAO Food and Nutrition Technical Report Series 1. Rome: FAO. <https://www.fao.org/4/y5686e/y5686e00.htm>. **VERIFIED**
- **Ferreira et al., 2021.** Ferreira CR, Rahman S, Keller M, Zschocke J; ICIMD Advisory Group (2021). An international classification of inherited metabolic disorders (ICIMD). J Inherit Metab Dis 44(1):164–177. <https://doi.org/10.1002/jimd.12348>. **VERIFIED** (full text, PMC9021760; PMID 33340416)
- **Fritzemeier et al., 2017.** Fritzemeier CJ, Hartleb D, Szappanos B, Papp B, Lercher MJ (2017). Erroneous energy-generating cycles in published genome scale metabolic networks: identification and removal. PLoS Comput Biol 13(4):e1005494. doi:10.1371/journal.pcbi.1005494. **VERIFIED**
- **Galkin et al., 2024.** Galkin M, Yuan X, Mostafa H, Tang J, Zhu Z (2024). Towards Foundation Models for Knowledge Graph Reasoning. ICLR 2024. <https://arxiv.org/abs/2310.04562>. **VERIFIED** [full text]
- **Gao et al., 2023.** Gao L, Schulman J, Hilton J (2023). Scaling Laws for Reward Model Overoptimization. ICML 2023, PMLR 202:10835–10866. <https://arxiv.org/abs/2210.10760>. **VERIFIED**
- **Gevorgyan et al., 2008.** Gevorgyan A, Poolman MG, Fell DA (2008). Detection of stoichiometric inconsistencies in biomolecular models. Bioinformatics 24(19):2245-2251. doi:10.1093/bioinformatics/btn425. **ABSTRACT-ONLY**
- **Giguère & Berthier, 2017.** Giguère Y, Berthier MT (2017). Newborn Screening for Hereditary Tyrosinemia Type I in Québec: Update. In: Hereditary Tyrosinemia. Adv Exp Med Biol 959:139–146. <https://doi.org/10.1007/978-3-319-55780-9_13>. **ABSTRACT-ONLY** (PMID 28755192)
- **Gill et al., 1987.** Gill PE, Murray W, Saunders MA, Wright MH (1987). Maintaining LU factors of a general sparse matrix. Linear Algebra Appl 88-89:239-270. doi:10.1016/0024-3795(87)90112-1. **VERIFIED** (bibliographic record; content via [LUSOL-web])
- **Gleixner et al., 2016.** Gleixner AM, Steffy DE, Wolter K (2016). Iterative refinement for linear programming. INFORMS J Comput 28(3):449-464. doi:10.1287/ijoc.2016.0692. **ABSTRACT-ONLY**
- **Grattafiori et al., 2024.** Grattafiori A, Dubey A, Jauhri A, et al. (2024). The Llama 3 Herd of Models. arXiv:2407.21783. <https://arxiv.org/abs/2407.21783>. **PREPRINT** (no peer-reviewed version found)
- **Guo et al., 2025.** Guo D, Yang D, Zhang H, et al. (2025). DeepSeek-R1 incentivizes reasoning in LLMs through reinforcement learning. Nature 645:633–638. <https://doi.org/10.1038/s41586-025-09422-z>. **VERIFIED** (PMID 40962978)
- **Gustafsson et al., 2023.** Gustafsson J, Anton M, Roshanzamir F, et al. (2023). Generation and analysis of context-specific genome-scale metabolic models derived from single-cell RNA-Seq data. Proc Natl Acad Sci USA 120(6):e2217868120. doi:10.1073/pnas.2217868120. **VERIFIED**
- **Haraldsdóttir et al., 2017.** Haraldsdóttir HS, Cousins B, Thiele I, Fleming RMT, Vempala S (2017). CHRR: coordinate hit-and-run with rounding for uniform sampling of constraint-based models. Bioinformatics 33(11):1741-1743. doi:10.1093/bioinformatics/btx052. **ABSTRACT-ONLY**
- **Harding et al., 2024.** Harding et al. (2024). Pegvaliase for the treatment of phenylketonuria: Final results of a long-term phase 3 clinical trial program. Mol Genet Metab Rep 39:101084. <https://doi.org/10.1016/j.ymgmr.2024.101084>. **VERIFIED**
- **He et al., 2024.** He X, Bresson X, Laurent T, Perold A, LeCun Y, Hooi B (2024). Harnessing Explanations: LLM-to-LM Interpreter for Enhanced Text-Attributed Graph Representation Learning. ICLR 2024. <https://iclr.cc/virtual/2024/poster/18640> ; arXiv:2305.19523. **VERIFIED**
- **Heinken et al., 2023.** Heinken A, Hertel J, Acharya G, et al. (2023). Genome-scale metabolic reconstruction of 7,302 human microorganisms for personalized medicine. Nat Biotechnol 41(9):1320–1331. <https://doi.org/10.1038/s41587-022-01628-0>. **VERIFIED** (Crossref)
- **Herde et al., 2024.** Herde M, Raonić B, Rohner T, et al. (2024). Poseidon: Efficient Foundation Models for PDEs. Advances in Neural Information Processing Systems 37:72525–72624. <https://doi.org/10.52202/079017-2311>. **VERIFIED**
- **Hinton et al., 2015.** Hinton G, Vinyals O, Dean J (2015). Distilling the Knowledge in a Neural Network. arXiv:1503.02531 (NIPS 2014 Deep Learning Workshop). <https://arxiv.org/abs/1503.02531>. **PREPRINT** (workshop paper; no archival peer-reviewed version found)
- **Ho & Salimans, 2022.** Ho J, Salimans T (2022). Classifier-Free Diffusion Guidance. arXiv:2207.12598 (NeurIPS 2021 Workshop on Deep Generative Models and Downstream Applications). <https://openreview.net/forum?id=qw8AKxfYbI>. **PREPRINT** (non-archival workshop paper; no archival version found)
- **Ho et al., 2020.** Ho J, Jain A, Abbeel P (2020). Denoising Diffusion Probabilistic Models. Advances in Neural Information Processing Systems 33:6840–6851. <https://arxiv.org/abs/2006.11239>. **VERIFIED**
- **Hoffmann et al., 2022.** Hoffmann J, Borgeaud S, Mensch A, et al. (2022). Training Compute-Optimal Large Language Models. Advances in Neural Information Processing Systems 35:30016–30030. <https://doi.org/10.52202/068431-2176>. **VERIFIED**
- **Hou et al., 2022.** Hou Z, Liu X, Cen Y, Dong Y, Yang H, Wang C, Tang J (2022). GraphMAE: Self-Supervised Masked Graph Autoencoders. Proc. KDD 2022, 594–604. <https://doi.org/10.1145/3534678.3539321>. **VERIFIED** [full text]
- **Hou et al., 2023.** Hou Z, He Y, Cen Y, Liu X, Dong Y, Kharlamov E, Tang J (2023). GraphMAE2: A Decoding-Enhanced Masked Self-Supervised Graph Learner. Proc. WWW 2023, 737–746. <https://doi.org/10.1145/3543507.3583379>. **VERIFIED** [abstract]
- **Hu et al., 2020a.** Hu Z, Dong Y, Wang K, Chang K-W, Sun Y (2020). GPT-GNN: Generative Pre-Training of Graph Neural Networks. Proc. KDD 2020, 1857–1867. <https://doi.org/10.1145/3394486.3403237>. **VERIFIED** [abstract]
- **Hu et al., 2020b.** Hu Z, Dong Y, Wang K, Sun Y (2020). Heterogeneous Graph Transformer. Proc. WWW 2020, 2704–2710. <https://doi.org/10.1145/3366423.3380027> (arXiv 2003.01332). **VERIFIED** [abstract]
- **Hu et al., 2020c.** Hu W, Liu B, Gomes J, Zitnik M, Liang P, Pande V, Leskovec J (2020). Strategies for Pre-training Graph Neural Networks. ICLR 2020. <https://arxiv.org/abs/1905.12265>. **VERIFIED** [full text]
- **Hu et al., 2022.** Hu EJ, Shen Y, Wallis P, et al. (2022). LoRA: Low-Rank Adaptation of Large Language Models. ICLR 2022 (poster). <https://openreview.net/forum?id=nZeVKeeFYf9>. **VERIFIED**
- **Huang et al., 2024.** Huang K, Chandak P, Wang Q, Havaldar S, Vaid A, Leskovec J, Nadkarni GN, Glicksberg BS, Gehlenborg N, Zitnik M (2024). A foundation model for clinician-centered drug repurposing. Nat Med 30(12):3601–3613. <https://doi.org/10.1038/s41591-024-03233-x>. **VERIFIED** [full text]
- **Ibrahim et al., 2024.** Ibrahim A, Thérien B, Gupta K, et al. (2024). Simple and Scalable Strategies to Continually Pre-train Large Language Models. Transactions on Machine Learning Research (TMLR), 2024. <https://openreview.net/forum?id=DimPeeCxKO>. **VERIFIED**
- **ICRP, 2002.** ICRP; Valentin J (ed.) (2002). Basic anatomical and physiological data for use in radiological protection: reference values. ICRP Publication 89. Ann ICRP 32(3-4):1-277. doi:10.1016/S0146-6453(03)00002-2; <https://www.icrp.org/publication.asp?id=ICRP+Publication+89>. **VERIFIED**
- **IEMbase, 2026.** IEMbase (2026). IEMbase home page ("Total number of disorders: 2049"). Website. <https://www.iembase.org>. **VERIFIED** (visited December 2026)
- **Istrate et al., 2024.** Istrate A-M, Li D, Karaletsos T (2024). scGenePT: Is language all you need for modeling single-cell perturbations? bioRxiv. <https://doi.org/10.1101/2024.10.23.619972>. **PREPRINT** (no peer-reviewed version listed)
- **Jin et al., 2023.** Jin Q, Kim W, Chen Q, et al. (2023). MedCPT: Contrastive Pre-trained Transformers with large-scale PubMed search logs for zero-shot biomedical information retrieval. Bioinformatics 39(11):btad651. <https://doi.org/10.1093/bioinformatics/btad651>. **VERIFIED**
- **Jurecki et al., 2017.** Jurecki et al. (2017). Adherence to clinic recommendations among patients with phenylketonuria in the United States. Mol Genet Metab 120(3):190–197. <https://doi.org/10.1016/j.ymgme.2017.01.001>. **ABSTRACT-ONLY**
- **Kaplan et al., 2020.** Kaplan J, McCandlish S, Henighan T, et al. (2020). Scaling Laws for Neural Language Models. arXiv:2001.08361. <https://arxiv.org/abs/2001.08361>. **PREPRINT** (no peer-reviewed version found)
- **Kapoor & Narayanan, 2023.** Kapoor S, Narayanan A (2023). Leakage and the reproducibility crisis in machine-learning-based science. Patterns 4(9):100804. <https://doi.org/10.1016/j.patter.2023.100804>. **VERIFIED**
- **Kaufman, 1999.** Kaufman S (1999). A model of human phenylalanine metabolism in normal subjects and in phenylketonuric patients. Proc Natl Acad Sci USA 96(6):3160–3164. <https://doi.org/10.1073/pnas.96.6.3160>. **VERIFIED** (full text; erratum 96(20):11687 and 2019 correction not reviewed)
- **Kendall et al., 2018.** Kendall A, Gal Y, Cipolla R (2018). Multi-task Learning Using Uncertainty to Weigh Losses for Scene Geometry and Semantics. CVPR 2018:7482–7491. <https://doi.org/10.1109/CVPR.2018.00781>. **VERIFIED** (Crossref)
- **Kidger et al., 2020.** Kidger et al. (2020). Neural Controlled Differential Equations for Irregular Time Series. Advances in Neural Information Processing Systems 33 (NeurIPS 2020). <https://arxiv.org/abs/2005.08926>. **VERIFIED** (NeurIPS proceedings page + arXiv record)
- **Kim et al., 2016.** Kim MK, Lane A, Kelley JJ, Lun DS (2016). E-Flux2 and SPOT: validated methods for inferring intracellular metabolic flux distributions from transcriptomic data. PLoS One 11(6):e0157101. doi:10.1371/journal.pone.0157101. **VERIFIED**
- **Kochkov et al., 2024.** Kochkov D, Yuval J, Langmore I, et al. (2024). Neural general circulation models for weather and climate. Nature 632:1060–1066. <https://doi.org/10.1038/s41586-024-07744-y>. **VERIFIED**
- **Kraljevic et al., 2024.** Kraljevic et al. (2024). Foresight—a generative pretrained transformer for modelling of patient timelines using electronic health records: a retrospective modelling study. Lancet Digit Health 6(4):e281–e290. <https://doi.org/10.1016/S2589-7500(24)00025-6>. **ABSTRACT-ONLY** (PMID 38519155)
- **Kuzawa et al., 2014.** Kuzawa CW, Chugani HT, Grossman LI, et al. (2014). Metabolic costs and evolutionary implications of human brain development. Proc Natl Acad Sci USA 111(36):13010-13015. doi:10.1073/pnas.1323099111. **VERIFIED**
- **Kölker et al., 2015.** Kölker et al. (2015). Networking Across Borders for Individuals with Organic Acidurias and Urea Cycle Disorders: The E-IMD Consortium. JIMD Rep 22:29–38. <https://doi.org/10.1007/8904_2015_408>. **VERIFIED**
- **Lam et al., 2023.** Lam R, Sanchez-Gonzalez A, Willson M, et al. (2023). Learning skillful medium-range global weather forecasting. Science 382(6677):1416–1421. <https://doi.org/10.1126/science.adi2336>. **VERIFIED** (metadata and abstract via PubMed 37962497; Science site returned 403; training details read in arXiv:2212.12794v2)
- **Lambert et al., 2025.** Lambert N, Morrison J, Pyatkin V, et al. (2025). Tülu 3: Pushing Frontiers in Open Language Model Post-Training. COLM 2025. <https://openreview.net/forum?id=i1uGbfHHpH>. **VERIFIED** (arXiv:2411.15124)
- **Larochelle et al., 2012.** Larochelle J, Alvarez F, Bussières JF, et al. (2012). Effect of nitisinone (NTBC) treatment on the clinical course of hepatorenal tyrosinemia in Québec. Mol Genet Metab 107(1-2):49–54. <https://doi.org/10.1016/j.ymgme.2012.05.022>. **ABSTRACT-ONLY** (PMID 22885033; full text with HCC counts not accessible)
- **Leal-Witt et al., 2021.** Leal-Witt et al. (2021). Update on Dietary Compliance, Nutritional Status, and Neuropsychological Functioning in the Chilean Phenylketonuria cohort. J Inborn Errors Metab Screen 9:e20210003. <https://doi.org/10.1590/2326-4594-jiems-2021-0003>. **VERIFIED** (full text read on an Academia.edu copy; Crossref metadata match; SciELO page timed out)
- **Lee et al., 2018.** Lee et al. (2018). Knowledge base and mini-expert platform for the diagnosis of inborn errors of metabolism. Genet Med 20(1):151–158. <https://doi.org/10.1038/gim.2017.108>. **VERIFIED**
- **Levy et al., 2007.** Levy et al. (2007). Efficacy of sapropterin dihydrochloride (tetrahydrobiopterin, 6R-BH4) for reduction of phenylalanine concentration in patients with phenylketonuria: a phase III randomised placebo-controlled study. Lancet 370(9586):504–510. <https://doi.org/10.1016/S0140-6736(07)61234-3>. **ABSTRACT-ONLY**
- **Li et al., 2020.** Li Y, Rao S, Solares JRA, et al. (2020). BEHRT: Transformer for Electronic Health Records. Sci Rep 10:7155. <https://doi.org/10.1038/s41598-020-62922-y>. **VERIFIED**
- **Li et al., 2023.** Li J, Wu R, Sun W, Chen L, Tian S, Zhu L, Meng C, Zheng Z, Wang W (2023). What's Behind the Mask: Understanding Masked Graph Modeling for Graph Autoencoders. Proc. KDD 2023, 1268–1279. <https://doi.org/10.1145/3580305.3599546>. **VERIFIED** [full text]
- **Li et al., 2024.** Li Y, Wang P, Zhu X, et al. (2024). GLBench: A Comprehensive Benchmark for Graph with Large Language Models. NeurIPS 2024 Datasets and Benchmarks Track. <https://neurips.cc/virtual/2024/poster/97881> ; arXiv:2407.07457. **VERIFIED**
- **Li et al., 2026.** Li Y, Gao D, Zheng Y, Zeng J (2026). Toward in Silico Strain Evaluation: A Multimodal Surrogate for Fermentation Dynamics with Metabolic Graph Pretraining. NeurIPS 2026 (poster). <https://neurips.cc/virtual/2026/loc/atlanta/poster/150995>. **ABSTRACT-ONLY** (no paper or preprint found; track not stated)
- **Lieven et al., 2020.** Lieven C, Beber ME, Olivier BG, et al. (2020). MEMOTE for standardized genome-scale metabolic model testing. Nat Biotechnol 38(3):272-276. doi:10.1038/s41587-020-0446-y. **VERIFIED** (Crossref record; full text not read; test behaviour taken from [memote-code])
- **Lim et al., 2023.** Lim D, Robinson J, Zhao L, Smidt T, Sra S, Maron H, Jegelka S (2023). Sign and Basis Invariant Networks for Spectral Graph Representation Learning. ICLR 2023. <https://arxiv.org/abs/2202.13013>. **VERIFIED** [abstract]
- **Lin et al., 2023.** Lin Z, Akin H, Rao R, et al. (2023). Evolutionary-scale prediction of atomic-level protein structure with a language model. Science 379(6637):1123-1130. <https://doi.org/10.1126/science.ade2574>. **VERIFIED** (Crossref and Europe PMC; publisher page returned 403)
- **Lindstedt et al., 1992.** Lindstedt et al. (1992). Treatment of hereditary tyrosinaemia type I by inhibition of 4-hydroxyphenylpyruvate dioxygenase. Lancet 340(8823):813–817. <https://doi.org/10.1016/0140-6736(92)92685-9>. **ABSTRACT-ONLY**
- **Lipman et al., 2023.** Lipman Y, Chen RTQ, Ben-Hamu H, et al. (2023). Flow Matching for Generative Modeling. ICLR 2023 (notable top 25%). <https://openreview.net/forum?id=PqvMRDCJT9t>. **VERIFIED**
- **Liu et al., 2021.** Liu F, Shareghi E, Meng Z, Basaldella M, Collier N (2021). Self-Alignment Pretraining for Biomedical Entity Representations. Proc. NAACL-HLT 2021:4228-4238. <https://doi.org/10.18653/v1/2021.naacl-main.334>. **VERIFIED**
- **Liu et al., 2023.** Liu S, Nie W, Wang C, et al. (2023). Multi-modal molecule structure-text model for text-based retrieval and editing. Nat Mach Intell 5(12):1447-1457. <https://doi.org/10.1038/s42256-023-00759-6>. **VERIFIED** (Crossref and arXiv)
- **Liu et al., 2024.** Liu H, Feng J, Kong L, Liang N, Tao D, Chen Y, Zhang M (2024). One for All: Towards Training One Graph Model for All Classification Tasks. ICLR 2024. <https://arxiv.org/abs/2310.00149>. **VERIFIED** [full text]
- **Liu et al., 2025.** Liu J, Mao H, Chen Z, Zhao T, Shah N, Tang J (2025). Towards Neural Scaling Laws on Graphs. Proc. Third Learning on Graphs Conference (LoG 2024), PMLR 269:44:1–44:22. <https://proceedings.mlr.press/v269/liu25c.html> (arXiv 2402.02054). **VERIFIED** [full text]
- **Liu et al., 2026.** Liu E, Neubig G, Xiong C (2026). Midtraining Bridges Pretraining and Posttraining Distributions. ICML 2026 (spotlight). <https://openreview.net/forum?id=5PfEQzE9bf>. **VERIFIED** (arXiv:2510.14865)
- **Lu & Yang, 2025.** Lu H, Yang J (2025). cuPDLP.jl: a GPU implementation of restarted primal-dual hybrid gradient for linear programming in Julia. Oper Res 73(6):3440-3452. doi:10.1287/opre.2024.1069 (preprint read: arXiv:2311.12180). **VERIFIED**
- **Luo & Li, 2025a.** Luo J, Li F (2025). DevelopWBM (code, organ-specific GEMs and whole-body models for "Reconstruction of human metabolic models with large language models"). GitHub repository, MIT license. <https://github.com/LiLabTsinghua/DevelopWBM>. **VERIFIED**
- **Luo & Li, 2025b.** Luo J, Li F (2025). Supplementary data and scripts for "Reconstruction of human metabolic models with large language models" (v1, 31 Mar 2025). Zenodo. doi:10.5281/zenodo.15117362. **VERIFIED**
- **Luo et al., 2026.** Luo J, Wang H, Moyer D, Guo Z, Robinson JL, Gustafsson J, Anton M, Chen Y, Kerkhoven EJ, Nielsen J, Li F (2026). Reconstruction of human metabolic models with large language models. Proc Natl Acad Sci USA 123(15):e2516511123. doi:10.1073/pnas.2516511123 (PMID 41950094). **VERIFIED**
- **Ma et al., 2017.** Ma D, Yang L, Fleming RMT, Thiele I, Palsson BO, Saunders MA (2017). Reliable and efficient solution of genome-scale models of Metabolism and macromolecular Expression. Sci Rep 7:40863. doi:10.1038/srep40863. **VERIFIED**
- **Machado et al., 2016.** Machado D, Herrgård MJ, Rocha I (2016). Stoichiometric representation of gene-protein-reaction associations leverages constraint-based analysis from reaction to gene-level phenotype prediction. PLoS Comput Biol 12(10):e1005140. doi:10.1371/journal.pcbi.1005140. **VERIFIED**
- **Mahadevan & Schilling, 2003.** Mahadevan R, Schilling CH (2003). The effects of alternate optimal solutions in constraint-based genome-scale metabolic models. Metab Eng 5(4):264-276. doi:10.1016/j.ymben.2003.09.002. **ABSTRACT-ONLY**
- **Mahadevan et al., 2002.** Mahadevan R, Edwards JS, Doyle FJ 3rd (2002). Dynamic flux balance analysis of diauxic growth in Escherichia coli. Biophys J 83(3):1331–1340. <https://doi.org/10.1016/S0006-3495(02)73903-9>. **VERIFIED** (PMID 12202358; PMC1302231)
- **McCabe et al., 2024.** McCabe M, Régaldo-Saint Blancard B, Parker LH, et al. (2024). Multiple Physics Pretraining for Spatiotemporal Surrogate Models. Advances in Neural Information Processing Systems 37:119301–119335. <https://doi.org/10.52202/079017-3791>. **VERIFIED**
- **Merchant et al., 2023.** Merchant A, Batzner S, Schoenholz SS, Aykol M, Cheon G, Cubuk ED (2023). Scaling deep learning for materials discovery. Nature 624:80–85. <https://doi.org/10.1038/s41586-023-06735-9>. **VERIFIED** [full text]
- **MetabERN, 2026.** MetabERN (2026). Unified Registry for Inherited Metabolic Disorders (U-IMD). Website. <https://metab.ern-net.eu/uimd-2/>. **VERIFIED** (visited 7 Dec 2026)
- **Mo et al., 2025.** Mo K, Shi Y, Weng W, et al. (2025). Mid-Training of Large Language Models: A Survey. arXiv:2510.06826. <https://arxiv.org/abs/2510.06826>. **PREPRINT** (arXiv comment: submitted to the IEEE; no published version found)
- **Muennighoff et al., 2023.** Muennighoff N, Rush AM, Barak B, et al. (2023). Scaling Data-Constrained Language Models. Advances in Neural Information Processing Systems 36:50358–50376. <https://doi.org/10.52202/075280-2191>. **VERIFIED**
- **Muntau et al., 2024.** Muntau et al. (2024). Effects of oral sepiapterin on blood Phe concentration in a broad range of patients with phenylketonuria (APHENITY): results of an international, phase 3, randomised, double-blind, placebo-controlled trial. Lancet 404(10460):1333–1345. <https://doi.org/10.1016/S0140-6736(24)01556-3>. **ABSTRACT-ONLY** (thelancet.com refused access; PubMed abstract + Crossref)
- **Müller & Bockmayr, 2013.** Müller AC, Bockmayr A (2013). Fast thermodynamically constrained flux variability analysis. Bioinformatics 29(7):903-909. doi:10.1093/bioinformatics/btt059. **ABSTRACT-ONLY**
- **Neumann et al., 2024.** Neumann M, Gin J, Rhodes B, Bennett S, Li Z, Choubisa H, Hussey A, Godwin J (2024). Orb: A Fast, Scalable Neural Network Potential. arXiv 2410.22570. <https://arxiv.org/abs/2410.22570>. **PREPRINT** (no peer-reviewed version found) [full text]
- **Nguengang Wakap et al., 2020.** Nguengang Wakap et al. (2020). Estimating cumulative point prevalence of rare diseases: analysis of the Orphanet database. Eur J Hum Genet 28(2):165–173. <https://doi.org/10.1038/s41431-019-0508-0>. **VERIFIED**
- **Nguyen et al., 2023.** Nguyen T, Brandstetter J, Kapoor A, et al. (2023). ClimaX: A foundation model for weather and climate. ICML 2023, PMLR 202:25904–25938. <https://arxiv.org/abs/2301.10343>. **VERIFIED**
- **Noor et al., 2013.** Noor E, Haraldsdóttir HS, Milo R, Fleming RMT (2013). Consistent estimation of Gibbs energy using component contributions. PLoS Comput Biol 9(7):e1003098. doi:10.1371/journal.pcbi.1003098. **VERIFIED**
- **Opladen et al., 2021.** Opladen et al. (2021). U-IMD: the first Unified European registry for inherited metabolic diseases. Orphanet J Rare Dis 16:95. <https://doi.org/10.1186/s13023-021-01726-3>. **VERIFIED**
- **Ouyang et al., 2022.** Ouyang L, Wu J, Jiang X, et al. (2022). Training language models to follow instructions with human feedback. Advances in Neural Information Processing Systems 35:27730–27744. <https://doi.org/10.52202/068431-2011>. **VERIFIED**
- **Pang et al., 2024.** Pang C, Jiang X, Pavinkurve NP, et al. (2024). CEHR-GPT: Generating Electronic Health Records with Chronological Patient Timelines. arXiv:2402.04400 (v2). <https://arxiv.org/abs/2402.04400>. **PREPRINT** (no peer-reviewed version found)
- **Pavan Kumar & Bhatt, 2025.** Pavan Kumar S, Bhatt NP (2025). ThermOptCobra: Thermodynamically optimal construction and analysis of metabolic networks for reliable phenotype predictions. iScience 28(8):113005. doi:10.1016/j.isci.2025.113005 (PMC12329557). **VERIFIED**
- **Pfaff et al., 2021.** Pfaff T, Fortunato M, Sanchez-Gonzalez A, Battaglia PW (2021). Learning Mesh-Based Simulation with Graph Networks. ICLR 2021 (Spotlight). <https://openreview.net/forum?id=roNqYL0_XP>. **VERIFIED**
- **Phongwattana & Chan, 2026.** Phongwattana T, Chan JH (2026). Benchmark validity in graph neural network scoring of metabolic reaction activity on Recon3D: detecting label leakage, memorized noise and input-invariant models. bioRxiv. <https://doi.org/10.64898/2026.09.02.748315>. **PREPRINT** (no peer-reviewed version found) [abstract]
- **Pinto et al., 2023.** Pinto A, Ilgaz F, Evans S, et al. (2023). Phenylalanine Tolerance over Time in Phenylketonuria: A Systematic Review and Meta-Analysis. Nutrients 15(16):3506. <https://doi.org/10.3390/nu15163506>. **ABSTRACT-ONLY** (PMID 37630696)
- **Pontzer et al., 2021.** Pontzer H, Yamada Y, Sagayama H, et al. (2021). Daily energy expenditure through the human life course. Science 373(6556):808-812. doi:10.1126/science.abe5017. **VERIFIED**
- **Price et al., 2025.** Price I, Sanchez-Gonzalez A, Alet F, et al. (2025). Probabilistic weather forecasting with machine learning. Nature 637:84–90. <https://doi.org/10.1038/s41586-024-08252-9>. **VERIFIED** (published online 4 December 2024; PMID 39633054)
- **Qwen, 2025a.** Qwen (2025). Qwen3-Embedding-8B / -4B / -0.6B model cards and config.json. <https://huggingface.co/Qwen/Qwen3-Embedding-8B>. **VERIFIED**
- **Qwen, 2025b.** Qwen (2025). Qwen3-Embedding-8B-GGUF. <https://huggingface.co/Qwen/Qwen3-Embedding-8B-GGUF>. **VERIFIED**
- **Rackauckas et al., 2020.** Rackauckas C, Ma Y, Martensen J, et al. (2020). Universal Differential Equations for Scientific Machine Learning. arXiv:2001.04385 (v4, 2 Nov 2021). <https://arxiv.org/abs/2001.04385>. **PREPRINT** (no journal version found)
- **Rafailov et al., 2023.** Rafailov R, Sharma A, Mitchell E, et al. (2023). Direct Preference Optimization: Your Language Model is Secretly a Reward Model. Advances in Neural Information Processing Systems 36:53728–53741. <https://doi.org/10.52202/075280-2338>. **VERIFIED**
- **Rampášek et al., 2022.** Rampášek L, Galkin M, Dwivedi VP, Luu AT, Wolf G, Beaini D (2022). Recipe for a General, Powerful, Scalable Graph Transformer. NeurIPS 2022. <https://arxiv.org/abs/2205.12454>. **VERIFIED** [full text]
- **Remy et al., 2024.** Remy F, Demuynck K, Demeester T (2024). BioLORD-2023: semantic textual representations fusing large language models and clinical knowledge graph insights. J Am Med Inform Assoc 31(9):1844-1855. <https://doi.org/10.1093/jamia/ocae029>. **VERIFIED**
- **Renc et al., 2024.** Renc et al. (2024). Zero shot health trajectory prediction using transformer. npj Digit Med 7:256. <https://doi.org/10.1038/s41746-024-01235-0>. **VERIFIED**
- **Richelle et al., 2019.** Richelle A, Chiang AWT, Kuo CC, Lewis NE (2019). Increasing consensus of context-specific metabolic models by integrating data-inferred cell functions. PLoS Comput Biol 15(4):e1006867. doi:10.1371/journal.pcbi.1006867. **VERIFIED**
- **Robinson et al., 2020.** Robinson JL, Kocabaş P, Wang H, et al. (2020). An atlas of human metabolism. Sci Signal 13(624):eaaz1482. doi:10.1126/scisignal.aaz1482. **VERIFIED**
- **Ross et al., 2022.** Ross J, Belgodere B, Chenthamarakshan V, Padhi I, Mroueh Y, Das P (2022). Large-scale chemical language representations capture molecular structure and properties. Nat Mach Intell 4(12):1256-1264. <https://doi.org/10.1038/s42256-022-00580-7>. **VERIFIED** (Crossref and arXiv; publisher page redirected to login)
- **Rubanova et al., 2019.** Rubanova Y, Chen RTQ, Duvenaud D (2019). Latent ODEs for Irregularly-Sampled Time Series (arXiv title). Advances in Neural Information Processing Systems 32 (NeurIPS 2019). <https://arxiv.org/abs/1907.03907>. **VERIFIED** (NeurIPS proceedings page + arXiv record)
- **Sakai et al., 2024.** Sakai Y, Kamigaito H, Hayashi K, Watanabe T (2024). Does Pre-trained Language Model Actually Infer Unseen Links in Knowledge Graph Completion? Proc. NAACL 2024 (Vol. 1):8091-8106. <https://doi.org/10.18653/v1/2024.naacl-long.447>. **VERIFIED**
- **Sanchez-Gonzalez et al., 2020.** Sanchez-Gonzalez A, Godwin J, Pfaff T, et al. (2020). Learning to Simulate Complex Physics with Graph Networks. ICML 2020, PMLR 119:8459–8468. <https://arxiv.org/abs/2002.09405>. **VERIFIED**
- **Schellenberger et al., 2011.** Schellenberger J, Lewis NE, Palsson BØ (2011). Elimination of thermodynamically infeasible loops in steady-state metabolic models. Biophys J 100(3):544-553. doi:10.1016/j.bpj.2010.12.3707. **ABSTRACT-ONLY**
- **Segrè et al., 2002.** Segrè D, Vitkup D, Church GM (2002). Analysis of optimality in natural and perturbed metabolic networks. Proc Natl Acad Sci USA 99(23):15112-15117. doi:10.1073/pnas.232349399. **ABSTRACT-ONLY**
- **Shao et al., 2024.** Shao Z, Wang P, Zhu Q, et al. (2024). DeepSeekMath: Pushing the Limits of Mathematical Reasoning in Open Language Models. arXiv:2402.03300. <https://arxiv.org/abs/2402.03300>. **PREPRINT** (no peer-reviewed version found)
- **Shlomi et al., 2005.** Shlomi T, Berkman O, Ruppin E (2005). Regulatory on/off minimization of metabolic flux changes after genetic perturbations. Proc Natl Acad Sci USA 102(21):7695-7700. doi:10.1073/pnas.0406346102. **ABSTRACT-ONLY**
- **Shmatko et al., 2025.** Shmatko A, Jung AW, Gaurav K, Brunak S, Mortensen LH, et al. (2025). Learning the natural history of human disease with generative transformers. Nature 647(8088):248–256. <https://doi.org/10.1038/s41586-025-09529-3>. **VERIFIED** (full text; Author Correction 12 Nov 2025 not reviewed)
- **Shumailov et al., 2024.** Shumailov I, Shumaylov Z, Zhao Y, et al. (2024). AI models collapse when trained on recursively generated data. Nature 631:755–759. <https://doi.org/10.1038/s41586-024-07566-y>. **VERIFIED**
- **Skalse et al., 2022.** Skalse J, Howe NHR, Krasheninnikov D, Krueger D (2022). Defining and Characterizing Reward Hacking. Advances in Neural Information Processing Systems 35:9460–9471. <https://doi.org/10.52202/068431-0687>. **VERIFIED**
- **Smallbone & Simeonidis, 2009.** Smallbone K, Simeonidis E (2009). Flux balance analysis: a geometric perspective. J Theor Biol 258(2):311-315. doi:10.1016/j.jtbi.2009.01.027. **VERIFIED**
- **Song et al., 2021.** Song Y, Sohl-Dickstein J, Kingma DP, et al. (2021). Score-Based Generative Modeling through Stochastic Differential Equations. ICLR 2021 (Oral). <https://openreview.net/forum?id=PxTIG12RRHS>. **VERIFIED**
- **Stanford CRFM, 2025.** Stanford CRFM (2025). Foundation Model Transparency Index, December 2025: Alibaba company report. <https://crfm.stanford.edu/fmti/December-2025/company-reports/Alibaba_FinalReport_FMTI2025.html>. **VERIFIED**
- **Steinberg et al., 2024.** Steinberg E, Fries J, Xu Y, Shah N (2024). MOTOR: A Time-To-Event Foundation Model For Structured Medical Records. International Conference on Learning Representations (ICLR 2024). <https://arxiv.org/abs/2301.03150>. **VERIFIED** (ICLR 2024 proceedings page + arXiv v4)
- **Sun et al., 2013.** Sun Y, Fleming RMT, Thiele I, Saunders MA (2013). Robust flux balance analysis of multiscale biochemical reaction networks. BMC Bioinformatics 14:240. doi:10.1186/1471-2105-14-240. **VERIFIED**
- **Sun et al., 2022.** Sun R, Dai H, Yu AW (2022). Does GNN Pretraining Help Molecular Representation? NeurIPS 2022. <https://neurips.cc/virtual/2022/poster/53060> (arXiv 2207.06010). **VERIFIED** [abstract]
- **Sypetkowski et al., 2024.** Sypetkowski M, Wenkel F, Poursafaei F, Dickson N, Suri K, Fradkin P, Beaini D (2024). On the Scalability of GNNs for Molecular Graphs. NeurIPS 2024. <https://neurips.cc/virtual/2024/poster/93869> (arXiv 2404.11568). **VERIFIED** [full text]
- **SysBioChalmers Human-GEM contributors, 2026a.** SysBioChalmers Human-GEM contributors (2026). Human-GEM release v2.1.0 (release notes, "05 Oct"; year inferred from the erratum). GitHub. <https://github.com/SysBioChalmers/Human-GEM/releases/tag/v2.1.0>. **VERIFIED**
- **SysBioChalmers Human-GEM contributors, 2026b.** SysBioChalmers Human-GEM contributors (2026). Human-GEM release v2.1.1 (release notes, "07 Oct"; README counts). GitHub. <https://github.com/SysBioChalmers/Human-GEM/releases/tag/v2.1.1>. **VERIFIED**
- **Tan et al., 2023.** Tan Q, Liu N, Huang X, Choi S-H, Li L, Chen R, Hu X (2023). S2GAE: Self-Supervised Graph Autoencoders are Generalizable Learners with Graph Masking. Proc. WSDM 2023, 787–795. <https://doi.org/10.1145/3539597.3570404>. **VERIFIED** [abstract and results excerpt]
- **Team OLMo et al., 2025.** Team OLMo, Walsh P, Soldaini L, et al. (2025). 2 OLMo 2 Furious. COLM 2025 ("COLM's Version"). <https://openreview.net/forum?id=2ezugTT9kU>. **VERIFIED** (arXiv:2501.00656; facts quoted from arXiv v3)
- **Teinert et al., 2026.** Teinert et al. (2026). Diagnostic delay in inherited metabolic diseases: Insights from the U-IMD registry. Genet Med 28(5):102554. <https://doi.org/10.1016/j.gim.2026.102554>. **ABSTRACT-ONLY**
- **Thakoor et al., 2022.** Thakoor S, Tallec C, Azar MG, Azabou M, Dyer EL, Munos R, Veličković P, Valko M (2022). Large-Scale Representation Learning on Graphs via Bootstrapping. ICLR 2022. <https://arxiv.org/abs/2102.06514>. **VERIFIED** [abstract]
- **Thiele et al., 2020.** Thiele et al. (2020). Personalized whole-body models integrate metabolism, physiology, and the gut microbiome. Mol Syst Biol 16(5):e8982. <https://doi.org/10.15252/msb.20198982>. **VERIFIED** (full text, EMBO Press)
- **Thomas et al., 2018.** Thomas et al. (2018). Pegvaliase for the treatment of phenylketonuria: Results of a long-term phase 3 clinical trial program (PRISM). Mol Genet Metab 124(1):27–38. <https://doi.org/10.1016/j.ymgme.2018.03.006>. **ABSTRACT-ONLY**
- **Topping et al., 2022.** Topping J, Di Giovanni F, Chamberlain BP, Dong X, Bronstein MM (2022). Understanding over-squashing and bottlenecks on graphs via curvature. ICLR 2022. <https://arxiv.org/abs/2111.14522>. **VERIFIED** [abstract]
- **Tu et al., 2025.** Tu C, Zhang X, Weng R, et al. (2025). A Survey on LLM Mid-Training. arXiv:2510.23081. <https://arxiv.org/abs/2510.23081>. **PREPRINT** (a claimed EMNLP 2025 version could not be confirmed)
- **van Wegberg et al., 2017.** van Wegberg et al. (2017). The complete European guidelines on phenylketonuria: diagnosis and treatment. Orphanet J Rare Dis 12:162. <https://doi.org/10.1186/s13023-017-0685-2>. **VERIFIED** (full text, Europe PMC; PMID 29025426; PMC5639803)
- **Veličković et al., 2019.** Veličković P, Fedus W, Hamilton WL, Liò P, Bengio Y, Hjelm RD (2019). Deep Graph Infomax. ICLR 2019. <https://arxiv.org/abs/1809.10341>. **VERIFIED** [abstract]
- **Vlassis et al., 2014.** Vlassis N, Pacheco MP, Sauter T (2014). Fast reconstruction of compact context-specific metabolic network models. PLoS Comput Biol 10(1):e1003424. doi:10.1371/journal.pcbi.1003424. **VERIFIED**
- **Vockley et al., 2014.** Vockley et al. (2014). Phenylalanine hydroxylase deficiency: diagnosis and management guideline. Genet Med 16(2):188–200. <https://doi.org/10.1038/gim.2013.157>. **ABSTRACT-ONLY** (erratum Genet Med 16(4):356)
- **Waisbren et al., 2007.** Waisbren et al. (2007). Phenylalanine blood levels and clinical outcomes in phenylketonuria: A systematic literature review and meta-analysis. Mol Genet Metab 92(1-2):63–70. <https://doi.org/10.1016/j.ymgme.2007.05.006>. **ABSTRACT-ONLY**
- **Wallace et al., 2024.** Wallace B, Dang M, Rafailov R, et al. (2024). Diffusion Model Alignment Using Direct Preference Optimization. CVPR 2024:8228–8238. <https://doi.org/10.1109/CVPR52733.2024.00786>. **VERIFIED**
- **Walter et al., 2002.** Walter et al. (2002). How practical are recommendations for dietary control in phenylketonuria? Lancet 360(9326):55–57. <https://doi.org/10.1016/S0140-6736(02)09334-0>. **ABSTRACT-ONLY**
- **Wang et al., 2021.** Wang H, Robinson JL, Kocabas P, et al. (2021). Genome-scale metabolic network reconstruction of model animals as a platform for translational research. PNAS 118(30):e2102344118. <https://doi.org/10.1073/pnas.2102344118>. **VERIFIED** (Crossref)
- **Wang et al., 2023.** Wang H, Kaddour J, Liu S, Tang J, Lasenby J, Liu Q (2023). Evaluating Self-Supervised Learning for Molecular Graph Embeddings. NeurIPS 2023 Datasets and Benchmarks Track. <https://proceedings.neurips.cc/paper_files/paper/2023/hash/d6dc15cc2442a40904e704d624d1fbe8-Abstract.html>. **VERIFIED** [abstract]
- **Wang et al., 2024.** Wang Z, Wang Z, Srinivasan B, Ioannidis VN, Rangwala H, Anubhai R (2024). BioBridge: Bridging Biomedical Foundation Models via Knowledge Graphs. ICLR 2024. <https://proceedings.iclr.cc/paper_files/paper/2024/hash/4a5a9f5c15632e9f52c9c1ba4134f13c-Abstract-Conference.html>. **VERIFIED**
- **Wood et al., 2025.** Wood BM, Dzamba M, Fu X, Gao M, Shuaibi M, Barroso-Luque L, Abdelmaqsoud K, Gharakhanyan V, Kitchin J, Levine DS, Michel K, Sriram A, Cohen TS, Das A, Sahoo S, Rizvi A, Ulissi Z, Zitnick CL (2025). UMA: A Family of Universal Models for Atoms. NeurIPS 2025. <https://doi.org/10.52202/085713-4310> (arXiv 2506.23971). **VERIFIED** [full text]
- **Wortsman et al., 2022a.** Wortsman M, Ilharco G, Gadre SY, et al. (2022). Model soups: averaging weights of multiple fine-tuned models improves accuracy without increasing inference time. ICML 2022, PMLR 162:23965–23998. <https://arxiv.org/abs/2203.05482>. **VERIFIED**
- **Wortsman et al., 2022b.** Wortsman M, Ilharco G, Kim JW, et al. (2022). Robust fine-tuning of zero-shot models. CVPR 2022:7959–7971. <https://doi.org/10.1109/CVPR52688.2022.00780>. **VERIFIED** (IEEE/Crossref give pages 7949–7961)
- **Wu et al., 2026.** Wu J, Wang H, Chen J, Wang H (2026). When gene summaries reveal the answers: Gene Ontology circularity in gene embedding benchmarks. arXiv:2611.11118. <https://arxiv.org/abs/2611.11118>. **PREPRINT**
- **Yang et al., 2025.** Yang A, et al. (2025). Qwen3 Technical Report. arXiv:2505.09388. <https://arxiv.org/abs/2505.09388>. **PREPRINT**
- **You et al., 2020.** You Y, Chen T, Sui Y, Chen T, Wang Z, Shen Y (2020). Graph Contrastive Learning with Augmentations. NeurIPS 2020. <https://arxiv.org/abs/2010.13902>. **VERIFIED** [abstract]
- **Zare et al., 2026.** Zare F, Hulshof T, Thiele I, Fleming RMT (2026). gpuGEM: GPU-based linear optimisation of genome-scale metabolic models. arXiv:2610.24106 (v1 16 Oct 2026; v2 29 Oct 2026). <https://arxiv.org/abs/2610.24106>. **PREPRINT**
- **Zaunseder et al., 2024.** Zaunseder E, Mütze U, Okun JG, et al. (2024). Personalized metabolic whole-body models for newborns and infants predict growth and biomarkers of inherited metabolic diseases. Cell Metab 36(8):1882–1897.e7. <https://doi.org/10.1016/j.cmet.2024.05.006>. **VERIFIED** (Crossref)
- **Zhang et al., 2025.** Zhang Y, Li M, Long D, et al. (2025). Qwen3 Embedding: Advancing Text Embedding and Reranking Through Foundation Models. arXiv:2506.05176 (v1 5 Jun 2025; v3 11 Jun 2025). <https://doi.org/10.48550/arXiv.2506.05176>. **PREPRINT** (no peer-reviewed version found)
- **Zhou et al., 2023.** Zhou G, Gao Z, Ding Q, et al. (2023). Uni-Mol: A Universal 3D Molecular Representation Learning Framework. ICLR 2023. <https://iclr.cc/virtual/2023/poster/11617>. **VERIFIED**

## Appendix A. Concept map

| Frontier-model concept | DevMet-FM counterpart | Where |
|---|---|---|
| Token, vocabulary | Entities: metabolite, reaction type, gene, AND complex, OR set, GO term, subsystem, organ, compartment; in post-training also disease, phenotype, diet, drug | 6.1.1 |
| Token instance | Entity × compartment × organ × age, inside one LP | 6.1.1 |
| Tokenizer embedding | Text embedding ⊕ chemistry or protein descriptor ⊕ learned identity | 6.2, 6.7 |
| Corpus | LP instances (network × organ content × age × diet × perturbation), plus other reconstructions as "documents": Recon3D-lineage infant WBMs, Human2 fetal and adult WBMs, context-specific organ models, other species, microbes | 6.3 |
| Corpus size | Unique incidences (non-zeros of S) | 6.3 |
| Context length | Graph size, valid only with boundary exchanges fixed to a reference (LP optima are global) | 3 |
| Masked language modelling | Masked incidences, reactions and subgraphs | 6.3 |
| Replaced-token detection (ELECTRA) | Replaced-incidence detection | 6.3 |
| Curriculum | Topology → thermodynamics → chemistry (coarse to fine), against the causal order and a mixed curriculum | 6.3 |
| Synthetic data from a teacher | The exact LP/QP solver: labels are exact, so there is no model collapse, but whole-body labels are costly | 6.4 |
| Mid-training, annealing | Solver-label mid-training with pre-training losses replayed and a final anneal on certified whole-body labels | 6.4 |
| Data mixture weights | Label-family weights valued by micro-anneals | 6.4 |
| Supervised fine-tuning | Supervised IEM heads on the curated table | 6.6 |
| Reward model, RLHF | A Bradley–Terry model of clinical preferences, used only where no solver can score | 6.6 |
| DPO / IPO and the reference model | Preference optimisation against the frozen mid-trained emulator: physics as the reference model | 6.6 |
| Verifier, RLVR, GRPO | The solver in the loop; checks fidelity to the model, not to patients | 6.6 |
| Constitution | Hard physics: S v = 0, bounds, the potential head | 6.6 |
| Distillation, soft targets | Triage models trained on FVA ranges, reduced costs and duals | 6.6 |
| WiSE-FT, merging, soups | Interpolation of mid- and post-trained weights; averaged anneals | 6.4, 6.6 |
| LoRA | Adapters per disease family; roll-out fine-tuning | 6.6, 6.8 |
| Alignment tax | Loss of LP fidelity after post-training, reported on the fidelity scorecard | 6.6, 6.9 |
| Autoregression | Developmental and clinical time | 6.8 |
| Diffusion, classifier-free guidance | Optional generative head for trajectory ensembles (GenCast-like) | 6.8 |
| Benchmark contamination | Text leakage, curation by language models, post-cutoff exams | 6.7 |

## Appendix B. WP1 certificate checklist

Each item is a tested module run after every build. Tolerances are fixed here; the measurement pass (4.5) is the
baseline.

| ID | Check | Tolerance or criterion |
|---|---|---|
| V1.1 | Element balance of every internal reaction, R/X as pseudo-elements | Exact (integer arithmetic on formulas); failures registered |
| V1.2 | Charge balance | Exact; failures registered |
| V1.3 | Stoichiometric consistency (max Σz, Sᵀm = 0, 0 ≤ z ≤ m) on the core, pseudo-reactions set aside | Every core species massable |
| V1.4 | Duplicate and proportional columns | None after merging |
| V2.1 | FASTCC per organ and on the whole body | No blocked reaction in training models; removals listed |
| V3.1 | Human-GEM Essential, Full and VerifyModel task lists | 100 % of applicable tasks per organ |
| V3.2 | Tasks that must fail (for example net glucose from even-chain fatty acids) | Every one fails |
| V4.1 | Energy expenditure by age; organ energy shares; brain glucose share by age | Within pre-set tolerances against ([Pontzer et al., 2021](https://doi.org/10.1126/science.abe5017); [FAO/WHO/UNU, 2004](https://www.fao.org/4/y5686e/y5686e00.htm); [Kuzawa et al., 2014](https://doi.org/10.1073/pnas.1323099111)) |
| V4.2 | Respiratory quotient; hepatic glucose output; urea against protein intake | Within pre-set physiological ranges |
| V4.3 | Inter-organ cooperation: citrulline → arginine (gut → kidney); Cori cycle | Present at non-zero flux in the reference state |
| V5.1 | IEM biomarker recovery on the 57-IEM benchmark ([Thiele et al., 2020](https://doi.org/10.15252/msb.20198982)) | Not below the Recon3D-lineage WBMs |
| V5.2 | PKU nine-marker table | Within 0.5 % of the last certified build |
| V6.1 | Energy-generating cycles: ATP, CTP, GTP, UTP, ITP, NADH, NADPH, FADH₂, FMNH₂, ubiquinol, acetyl-CoA, glutamate, proton gradients | max dissipation ≤ 1e-9 with uptakes closed |
| V6.2 | Internal-cycle reactions (closed-boundary FVA) and cycle enumeration per organ | All declared at entity level |
| V6.3 | Direction conflicts with eQuilibrator (ΔrG'° > 2σ, σ < 20 kJ/mol) | All registered |
| V6.4 | Cycle check of every reported vector after the clean-up LP | Zero sign-consistent cycles at support 1e-9 |
| V7.1 | Coefficient and bound ranges before and after scaling | Reported; ±1e6 → ±∞ |
| V7.2 | Dependent rows removed; moiety nodes kept | Rank re-checked by SVD and pivoted QR |
| V7.3 | Compression map v = T w | Equivalence on the objective panel: 1e-9 relative on optima, 1e-7 on FVA |
| V7.4 | κ₁(B) at each training optimum (LU + 1-norm estimate) | Above 1e10 → second solver or SoPlex/DQQ |
| V7.5 | Scaled primal and dual residuals | ≤ 1e-9, else second solver |
| V8.1 | Label schema | Only optimal values, support functions, FVA, min-norm points and fields, non-degenerate duals |
| V9.1 | SBML round trip; MEMOTE report | Lossless; report published |

## Appendix C. Pre-registration template

Filed before the first training run of each phase, and frozen with a hash.

1. **Hypothesis** (H1–H8) and the exact pass condition (section 5).
2. **Data:** corpus version and hash; label families and counts; the split definition and the lockbox hash.
3. **Models:** architecture, sizes and seeds (≥ 3); the compute budget, matched across arms.
4. **Baselines:** the rungs of the ladder that apply (6.9), trained on train only.
5. **Metrics:**
   - the primary metric and its estimator (for example residual skill on the gene-specific residual);
   - secondary metrics;
   - the scorecard (LP fidelity or clinical concordance).
6. **Analysis:**
   - paired bootstrap over defects and seeds (10,000 resamples);
   - 95 % CIs;
   - Holm correction within the hypothesis family;
   - the rule for a pass: CI clear of the threshold.
7. **Kill rule:** what is dropped or pivoted if the gate fails (section 7).
8. **Deviations:** every departure from this plan is logged, with its reason, before the lockbox is opened.

## Appendix D. Data sources, versions and licences

| Source | Version | Licence | Use |
|---|---|---|---|
| Human-GEM | v2.1.1 (7 Oct 2026) | CC BY 4.0 | Core reconstruction |
| DevelopWBM (fetal and adult Human2 WBMs) | repository and Zenodo 15117362 | MIT (code); CC BY 4.0 (Zenodo data) | Age anchors; comparators |
| Infant day models ([Zaunseder et al., 2024](https://doi.org/10.1016/j.cmet.2024.05.006)) | Dataverse v1.0 (female and male) | CC BY-NC 4.0 | Infant anchors; pass-1 ground truth |
| Infant WBM paper code | pinned commit | none stated; research use only | Reference implementation, not redistributed |
| Harvey/Harvetta | 1.03d | as distributed | Recon3D-lineage documents |
| COBRA Toolbox files | pinned | GPL-3.0 | Reference functions |
| Moghimi 2026 PKU and microbiome models | Dataverse v1.0 | CC0 1.0 | Comparators |
| AGORA2 / APOLLO pan-species | Dataverse, latest | CC0 1.0 | Microbial documents |
| APOLLO infant gut communities | Dataverse, latest | CC BY-NC-SA 4.0 | Microbiome context |
| dGTEx | v1, open-access tier | GTEx open-access terms (cite) | Developmental expression |
| GTEx | v10 | GTEx open-access terms (cite) | Adult expression |
| Cardoso-Moreira et al. 2019 | ArrayExpress | EMBL-EBI terms (open) | Developmental expression |
| BrainSpan | Allen Institute | Allen terms of use (cite) | Brain development |
| Human Protein Atlas | v26 | CC BY 4.0 | Tissue expression |
| WHO growth standards | weight-for-age | WHO terms (cite) | Growth |
| BIOPKU | current | copyrighted; local parsing only | Genotype → residual activity |
| GO annotations (goa_human.gaf) | 21 May 2026 (GO release 27 Apr 2026) | CC BY 4.0 | Gene nodes and text |
| UniProt, ChEBI, Rhea | current releases | CC BY 4.0 | Entity documents |
| Reactome | current | CC0 | Entity documents |
| Orphadata, MONDO | current | CC BY 4.0 | Disease nodes |
| UBERON | current | CC BY 3.0 | Organ nodes |
| HPO | current | custom (no alteration; show version) | Phenotype nodes |
| HMDB | current | CC BY-NC 4.0 | Internal only |
| Qwen3-Embedding 0.6B / 4B / 8B | June 2025 | Apache-2.0 | Text embeddings |
| equilibrator-api with its compound cache | installed version | open source | ΔrG'° estimates |

## Appendix E. Notation

| Symbol | Meaning |
|---|---|
| S ∈ ℝ^(m×n) | Stoichiometric matrix: m metabolite instances, n reaction instances |
| v ∈ ℝⁿ | Flux vector; l ≤ v ≤ u its bounds |
| P = {v : S v = 0, l ≤ v ≤ u} | Flux polytope of one context |
| max cᵀv over P | FBA; its optimal value is unique, its maximiser generally not |
| h_P(c) = max {cᵀv : v ∈ P} | Support function; FVA is h_P(±e_j) |
| v* = argmin ½‖W v‖² over P ∩ {fixed objective} | Min-norm point (W a documented diagonal weighting; W = I in the PoC); unique |
| Δ = v*(perturbed) − v*(reference) | Deviation field |
| B | Optimal basis of the simplex method; κ₁(B) its 1-norm condition number |
| null(S), null(Sᵀ) | Steady-state directions (cycles when restricted to internal reactions) and conservation relations (moieties) |
| u with S u = 0, internal support | Internal cycle; sign-consistent with v if sign(u_j) = sign(v_j) on its support |
| μ, ΔrG = Sᵀμ | Predicted chemical potentials and reaction energies; uᵀΔrG = 0 on every cycle |
| r ∈ [0, 1] | Residual enzyme activity |
| D_r, D_c | Row and column scaling: S̃ = D_r S D_c, v = D_c ṽ |
| v = T w | Compression map from the compressed to the original reactions |
