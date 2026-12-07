# Graph learning on human metabolic networks: results of the enzyme-defect → marker-shift programme, examined on PKU

**Run** `programme_2026-12-06` (6 December 2026) · **code** branch `feat/infant-wbm-humangem` · **plan**
`~/.claude/plans/temporal-humming-glacier.md` · **background** `Graph learning for PKU metabolic models.md`

Every number below was read from the run's outputs (`poc/pku_poc/report_tables.py`, `RUN/report_tables.md`). Test
metrics were computed once, after `FROZEN.json`. Deviations from the plan are in section 8 and `RUN/DEVIATIONS.md`.
This is a model of a model: the networks learn what an exact linear program (LP) on a reconstruction of human metabolism
says, not what happens in patients.

## Summary

- **The exact LP atlas is the solid result.** 531 enzyme defects × 120 markers × 2 arms = 127,440 exact optima. QA
  found 0 failures, with a worst relative error of 1.6e-12. From stoichiometry alone, the atlas reproduces the clinical
  differential diagnosis of the hyperphenylalaninaemias:
  - **PAH (PKU):** phenylketone overflow, with Phe, phenylpyruvate and phenyllactate up (+0.77) and tyrosine down
    (−0.54).
  - **GCH1:** every pterin is lost.
  - **PTS / SPR:** dihydroneopterin accumulates (+0.75).
  - **QDPR:** BH2 accumulates.
  - **PCBD1:** qBH2 accumulates, not BH2.
- **Pre-registered verdict: "the network does not beat cheap predictors: use the exact table plus trees".**
  - C0 (calibration) and C6 (triage) pass.
  - H1 (beat cheap predictors), H2 (wiring matters), H3 (strict PKU exam), H4 (curriculum), H5 (explanations) and
    T1 (Human-GEM transfer) fail.
- **What the networks do learn.**
  - The best regime, StoichNet pre-trained on three networks and mid-trained on random LP perturbations, explains
    25 % of the gene-specific residual on unseen defects (Test B residual skill 0.248).
  - From scratch, the same network explains 3.5 %. That is a large effect, but its confidence interval just touches 0
    (H4: [−0.011, 0.380]).
  - The best regime still trails a random forest on hand-made topology features (0.33–0.34).
  - It fails on whole held-out subsystems (Test C −0.10, where the forest scores +0.07 to +0.09).
  - It never reproduces the PKU signature: 0 of 3 seeds pass the strict exam, and PAH's own signature ranks 77–138 of
    531.
- **Wiring, transfer and explanations.**
  - On validation the networks clearly depend on the real wiring: rewired graphs score 0.01 against 0.10–0.17 on the
    real graph. On Test B the from-scratch network is too weak (0.035) for the wiring controls to separate (H2).
  - Fine-tuning from the single-cell network transfers to Human-GEM only with 100 Human-GEM defects (0.167 against
    −0.021 from scratch on its test set), not at the pre-registered k = 30.
  - The networks' explanations recover the LP's few true control points (median AUROC 0.93–0.95), but not
    significantly better than personalised PageRank (0.80).
- **The best predictor is LP information itself.** A tree given the wild-type flux scores 0.417 on Test B and 0.324 on
  Test C. Biotechnologically:
  - Use the exact LP, or LP-informed models, for marker-panel design now.
  - A graph-network emulator is a credible research direction, with pre- plus mid-training as the lever and
    whole-body scale as the payoff, but not yet a tool.

## 1. The question

Can a graph network that reads the wiring of a metabolic network learn how an enzyme defect shifts the secretion of
metabolic markers, well enough to do the following?

1. Beat cheap predictors on unseen defects.
2. Depend on the real wiring.
3. Predict PKU's signature without ever seeing a phenylalanine or BH4 defect.
4. Give explanations that the LP confirms.

Around that question, the programme tested how to train such a network:
- self-supervised pre-training on three networks;
- mid-training on random LP perturbations;
- hyper-parameter searches and fine-tuning;
- post-training with the solver as a verifier;
- mechanistic interpretability.

## 2. What was built

### 2.1 Exact labels (CPU lane, HiGHS, 12 processes)

| Set | Content | LPs | Notes |
|---|---|---|---|
| Pilot (gate G1) | growth 73.3213, z_PAH 45.488, z_GCH1 226.041, PKU, QDPR and GCH1 signatures | 796 | all 9 checks passed |
| Defect atlas, single cell (L1) | 531 defects × 120 markers × 2 arms = 127,440 values | 89,576 | 45,904 values certified without an LP |
| Solver QA (gate G2) | 1,274 cold re-solves, 100 interior-point, 60 GLPK, 200 certificates solved explicitly | — | worst relative error 1.6e-12; 0 failures |
| In-run checks | nutrients × 10 → every value × 10 | — | maximum deviation 1.1e-13: the labels depend on no arbitrary cap |
| Mid-training perturbations (L2) | 3,000 connected reaction sets (745 forced), 24 markers each | 79,999 | 5 with an infeasible value, dropped |
| Human-GEM atlas (L3) | 200 of 600 eligible defects × 50 markers × 2 arms | 14,529 | exam genes present: PAH, GCH1, PTS |
| Explanation truth (L4) | 30 (defect, marker) pairs × 400 candidate closures × 2 arms | 21,897 | median 1 exact responder per pair; 6 pairs with none |
| Probe targets (L6) | flux range and knockout growth of every reaction | ≈31,800 | 1,071 blocked reactions |
| Verifier-in-the-loop (L5) | 2 strategies × 2 rounds × 500 perturbations × 8 markers | 18,200 | post-training (section 4.6) |
| **Total** | | **256,007 LPs** | plus 45,904 certified values |

**Protocol.**
- **Medium.** Cap-free: every bound is 0 or ±∞, nutrient uptake is ≤ 1, and O₂, H₂O, H⁺, Pi, SO₄²⁻, Na⁺ and K⁺ are
  free.
- **Arms.** Growth is held at ≥ 50 % of its maximum. In the healthy arm, the gene's reactions carry ≥ 75 % of their
  maximal flux; in the defect arm they are closed.
- **Marker value.** Maximal secretion, normalised by the wild type, so h and d lie in [−1, 1]. The shift is s = d − h.
- **What is scored.** A single generic "drain" profile explains 90 % of the shift signal, because forcing any enzyme
  drains expensive products. Every metric therefore scores the gene-specific residual E = s − α·c.

### 2.2 Splits and the lockbox

| Set | Defects (after collapsing identical labels) |
|---|---|
| Training | 246 |
| Validation | 35 |
| Test B (random held-out groups) | 63 |
| Test C (whole held-out subsystems: lysine metabolism, heme synthesis, nucleotide interconversion, O-glycan metabolism) | 34 |
| Strict exam (every defect touching phenylalanine or tetrahydrobiopterin metabolism) | 12 |

- **Audit.** It passed: no reaction or identical label is shared across sets, and no exam defect enters any fitted
  statistic.
- **Distance from training.** PAH's closest training defect has a residual cosine of 0.14.
- **Dissimilar subset.** Of the held-out test defects, 26 have no training defect above cosine 0.9; they form the
  "dissimilar" subset.

### 2.3 Networks and training

| Stage | Data | Result |
|---|---|---|
| Self-supervised pre-training, 30 min | single cell (16k nodes), Human-GEM (21k), infant whole body (146k) | held-out incidence AUROC 0.984 / 0.984 / 0.980; compartment accuracy 0.97–0.98; substrate/product accuracy 0.98; reversibility AUROC 0.99 |
| Mid-training, 25 min | 3,000 LP perturbations | perturbation validation MSE 0.0037 (kept checkpoint); the first attempt collapsed and was redone (section 8) |
| D1 search from scratch, 3-min trials, 6 families | atlas training set | below |
| D2 fine-tuning search, 2-min trials | pre- + mid-trained backbone | best validation skill 0.136 (lr 3.8e-4, warm-up 200, λ_E 10, no layer-wise decay) |
| Regimes, controls, labeling | 1,600 steps × 8 defects (≈ 52 epochs) each, 10.5 GPU-min per run | sections 3–4 |

D1, best compute-matched 3-minute trial per family (validation residual skill):

| Family | Skill | Trials | Notes |
|---|---|---|---|
| DeepSets (no graph) | 0.156 | 1 | fast steps: 26,000 in 3 min |
| StoichNet (signed bipartite message passing) | 0.056 | 16 (4 complete) | best: 4 layers × 32 |
| GINE | 0.047 | 2 | |
| Hypergraph convolution | 0.023 | 2 | |
| Linear-attention graph transformer | 0.023 | 2 | |
| GATv2 | 0.009 | 1 | |

Learning the residual is sample-limited for every network. At equal wall-clock time, the cheapest network takes the
most steps and wins the search. At full length (≈ 52 epochs), StoichNet reaches 0.10–0.17 on validation.

**Compute:** 21 full runs and 34 search trials, 5.2 GPU-hours on one RTX 3060, and networks of up to 1.17 M parameters.

## 3. Verdict against the pre-registered criteria

| Criterion | Result | Evidence (Test B unless stated; 95 % bootstrap CI over defects) |
|---|---|---|
| C0 calibration | pass | oracle skill 1.000 and AP 1.000; training mean 0.000 |
| H1 network beats cheap predictors | **fail** | best regime − best comparator (the random forest in 84 % of resamples): skill [−0.237, 0.046], AP [−0.199, −0.067]; Test C skill [−0.291, −0.097]; dissimilar subset [−0.266, −0.052] |
| H1 sensitivity, trees fit on training only | not above | skill [−0.249, 0.026]; AP [−0.188, −0.058] |
| H2 the wiring matters | **fail** | scratch 0.035 vs rewired 0.011 / −0.008 and shuffled −0.001: skill [−0.025, 0.062]; every seed beats each control: no |
| H3 strict PKU exam | **fail** | 0 of 3 seeds pass; PAH's top-5 true markers in the predicted top 10: 0; own-signature rank 77–138 of 531 |
| H4 pre + mid beats scratch | **fail (narrowly)** | 0.248 vs 0.035; skill [−0.011, 0.380] |
| H5 explanations confirmed by the solver | **fail** | truth-row AUROC 0.960 (passes), but Spearman over responders −0.31 (needs 0.5); best method (occlusion, 0.946) not above PageRank (0.803): [−0.189, 0.278]; top-30 Jaccard across seeds 0.43 (needs 0.5) |
| T1 Human-GEM transfer at k = 30 | **fail** | transfer −0.039 vs scratch −0.000: [−0.113, 0.004] |
| C6 triage | pass | at a 50 % LP budget the network keeps 94.4 % of the defect-arm responses (oracle ceiling 100 %); random forest 78.7 %, subsystem mean 94.1 % |

**Verdict (pre-registered rule):** the network does not beat cheap predictors; use the exact table plus trees.

## 4. Results

### 4.1 Every predictor on the test sets

| Predictor | Test B skill | Test B AP | Test C skill | Dissimilar | Validation |
|---|---|---|---|---|---|
| StoichNet from scratch (3 seeds) | 0.035 | 0.484 | −0.106 | −0.077 | 0.114 |
| **StoichNet pre- + mid-trained (3 seeds)** | **0.248** | 0.505 | −0.104 | −0.064 | 0.140 |
| StoichNet pre-trained only (1 seed) | 0.213 | 0.610 | −0.116 | −0.058 | 0.128 |
| StoichNet + distance labeling (exploratory) | 0.086 | 0.526 | −0.107 | −0.061 | 0.145 |
| Standard-exam run (pathway neighbours seen) | 0.288 | 0.538 | −0.073 | −0.040 | 0.182 |
| Control: rewired graph, 2 seeds | 0.011, −0.008 | 0.395, 0.487 | −0.003, −0.041 | — | 0.009, 0.014 |
| Control: shuffled labels | −0.001 | 0.358 | 0.001 | 0.000 | 0.002 |
| Control: 2022-style graph (undirected, unweighted) | −0.014 | 0.473 | −0.204 | −0.098 | 0.123 |
| Subsystem mean | 0.211 | 0.515 | −0.029 | −0.004 | −0.034 |
| Ridge (train + val / train only) | −0.217 / −0.188 | 0.099 / 0.097 | −0.154 / −0.159 | — | — |
| Gradient boosting (train + val / train only) | 0.140 / 0.173 | 0.560 / 0.489 | 0.054 / 0.066 | — | — |
| **Random forest (train + val / train only)** | **0.328 / 0.342** | 0.636 / 0.626 | 0.074 / 0.090 | 0.071 / 0.077 | (0.783 in-sample) / 0.239 |
| LP-informed tree (wild-type flux; informative) | 0.417 | 0.673 | 0.324 | 0.465 | — |
| Training mean, no effect | 0.000 | 0.135 | 0.000 | 0.000 | 0.000 |

Residual skill is 1 − Σ(Ê − E)² / ΣE² on the gene-specific residual: 1 is exact, 0 is the training mean. AP is the
average precision for |E| ≥ 0.05, with a base rate of 0.135.

### 4.2 Inductive bias and search (X1, X6)
- At equal compute, the no-graph DeepSets won the search: 0.156 vs 0.056 for the best graph family. It takes 12–40× more
  optimisation steps in the same time.
- The family finals at full length were cut to meet the deadline, so the inductive-bias question is answered only at
  search scale (Figure 4a–c).

### 4.3 Wiring (X8, H2)
- **On validation the wiring clearly matters.** Two degree-preserving rewired graphs score 0.009 and 0.014, against
  0.10–0.13 on the real graph with identical settings; shuffled labels score 0.002.
- **On Test B the from-scratch network itself barely generalises (0.035)**, so the difference from the controls is not
  significant and H2 fails.
- **Signs and coefficients add nothing measurable.** The undirected, unweighted 2022-style graph matches the signed,
  weighted one on validation (0.123) and is no worse on Test B (C3: [−0.018, 0.183]).
- **Read:** what carries the information is which reactions connect to which, not the stoichiometric detail.

### 4.4 Curriculum (X3, X4, H4)
- **Pre-training is the strongest lever measured.** On Test B:
  - pre-trained only: 0.213;
  - pre- + mid-trained: 0.248;
  - from scratch: 0.035.
- **The curriculum changes what the network computes.** CKA between the pre- + mid-trained network and its scratch twin
  is 0.18, while two seeds of the same regime score 0.89.
- **The curriculum's advantage is front-loaded.** The pre- + mid-trained learning curves peak after 4,000–8,000 samples,
  then drift down as fine-tuning continues; the from-scratch curves rise steadily (Figure 3e).
- **H4's lower bound is −0.011.** Given that front-loading, more data or training that preserves early gains would
  likely settle it.
- **Mid-training alone was not run** (fast path). The zero-shot readout after mid-training was −0.10 at the kept
  checkpoint, with retrieval AP 0.57 against a base rate of 0.13. LP physics on random perturbations ranks the responses
  but does not by itself predict the defect residual without fine-tuning.

### 4.5 What prior knowledge helps (X13, exploratory)
- **Distance labeling.** Adding each reaction's hop distance to the defect raised the from-scratch network from 0.027 to
  0.086 on Test B (same seed; CI vs scratch [−0.025, 0.128]). It stays far below the trees
  ([−0.433, −0.059] against the best tree).
- **Tree feature check.** The forest's own validation skill drops from 0.239 to 0.079 without its distance features.
  Distance to the defect is the dominant cheap signal, and handing it to the network only partly closes the gap.
- **The wild-type flux is the strongest signal of all.** The LP-informed tree scores 0.417 on Test B and 0.324 on
  Test C.
- **The other ablations were not run** (thermodynamics, gene-rule structure, subsystem labels).

### 4.6 Post-training (X9)

| Method | Result |
|---|---|
| Consistency | a label-free monotonicity penalty cut physically inconsistent predictions (a prediction that rises when one more reaction is closed) from 2.74 % to 2.10 %, at unchanged validation skill (0.155) |
| Verifier-in-the-loop | 4,000 exact solver values raised validation skill from 0.116 to 0.162 (active) or 0.147 (random). The next 4,000 lowered it (0.114 and 0.126). There is no consistent advantage for active acquisition at this scale |
| Conformal intervals | the 90 % intervals cover 89 % (h) and 92 % (d) of Test B |
| Triage (C6) | the network ranks which defect LPs to solve as well as the subsystem mean (94 % recall at half the LP budget) and better than the trees (79 %) |
| Distillation | a sparse linear surrogate on the topology features reproduces the network's residual predictions with R² 0.015 (6 non-zero features). What the network computes is not a linear function of those features |

### 4.7 Transfer to Human-GEM (X10, T1)

| Human-GEM defects for fine-tuning | 0 (zero-shot) | 10 | 30 | 100 |
|---|---|---|---|---|
| Fine-tuned from the single-cell network | −0.018 | −0.093 | −0.039 | **0.167** |
| Trained from scratch | — | −0.214 | −0.000 | −0.021 |

Human-GEM test set (60 defects), residual skill:
- Transfer helps clearly at k = 100 and is better at k = 10, but not at the pre-registered k = 30, so T1 fails.
- What the single-cell network learned does carry across reconstructions with different identifiers, compartments and
  gene rules once ~100 target defects are available.

## 5. The PKU exam (X7, H3)

| Predictor | Passed | PAH's true top-5 markers in the predicted top 10 | PAH's own-signature rank (of 531) | Phe family correct (of 6) |
|---|---|---|---|---|
| Pre- + mid-trained, seeds 0 / 1 / 2 | no / no / no | 0 / 0 / 0 | 138 / 77 / 101 | 1 / 4 / 0 |
| Standard-exam run (pathway neighbours seen) | no | 3 | 139 | 5 |
| Random forest | no | 1 | 48 | 2 |
| Gradient boosting / ridge | no | 0 / 0 | 91 / 236 | 0 / 0 |

- **The strict exam.** No network or tree predicts PKU's signature without having seen a Phe or BH4 defect.
  - The predicted shifts for the Phe family are small and positive (≤ 0.1, against 0.77 exact); tyrosine is not
    predicted to fall.
  - The tuned logit lens shows the PAH Phe-family readout never exceeding 0.11 at any layer.
- **When pathway neighbours are seen** (the standard exam), the network recovers 5 of 6 Phe-family directions and 3 of
  PAH's top-5 markers (Figure 5c). It still misses tyrosine's fall.
- **Read:** the networks interpolate within explored pathways; they do not yet extrapolate to a pathway they have never
  seen. That is the decisive negative for "predict PKU from first principles".

## 6. Opening the model (X12, X14)

- **Activation patching (Figure 6d) gives a clean mechanistic picture.** Restoring healthy-arm activations removes the
  network's predicted PKU shift:
  - at the defect's own reactions in layers 1–3;
  - at Phe/Tyr metabolites in layers 7–10;
  - at Phe/Tyr/pterin reactions in layers 10–12.

  The defect signal travels through the network along the biochemistry, from the enzyme to its substrates and products
  to the marker module. The patching effect is small (≤ 11 % of a predicted shift that is itself small).
- **Explanations against the LP (Figure 6b).**
  - The exact closure screen shows the PKU-type shifts are robust: only 0–6 of 400 nearby closures move a shift by
    ≥ 0.02. Those few reactions are the LP's control points.
  - The network's gradient-based attributions recover them: median AUROC 0.93 (gradient × input, saliency, integrated
    gradients) and 0.95 (occlusion). The untrained network scores 0.75, random 0.45 and degree 0.23.
  - Personalised PageRank from the defect scores 0.80. The network's edge over this topology reference is not
    significant, the ranks within responders do not follow the exact effect sizes (Spearman −0.31), and seeds agree on
    only 43 % of their top-30 reactions.
  - The counterfactual mask failed (0.003).
  - The self-explaining gate model closed every gate (open fraction 0.000; gate AUROC 0.28) and fell back on its
    global paths. The L0 weight needs tuning before it can explain.
- **Probes (Figure 6e).** Linear probes do not find LP quantities beyond what the input features carry:
  - flux-range R² ≤ 0.37 trained vs 0.42 untrained;
  - knockout-growth R² < 0;
  - blocked reactions AUROC 0.95 vs 0.92 untrained.
- **Representations.**
  - The sparse autoencoder dictionary is fully used (512 live features; reconstruction R² 0.999), with features
    enriched for single metabolic classes (Figure 6g).
  - The embedding atlas places 16,437 nodes by learned representation (Figure 6f).

## 7. Figures

All under `infant_wbm/poc/figures/`, which is not committed (images are git-ignored):
- six main figures, each assembled (PDF, TIFF);
- 33 individual panels (PDF, SVG, 600-dpi TIFF, PNG) in `panels/`;
- ten Extended Data figures in `extended_data/`;
- a JSON provenance sidecar for every file, with input hashes.

| Figure | Content |
|---|---|
| 1 | Scale: the 146,098-node infant whole-body network on an organ wheel (30 organs), the liver Phe/Tyr/BH4 module around PAH, the three stoichiometric matrices, PAH as a signed bipartite LP graph, the scale of the study |
| 2 | The exact atlas: 531 × 120 heatmap, the generic drain, the defect-similarity graph, the PKU signature, the BH4 look-alike discriminators |
| 3 | Training: architecture, the curriculum timeline, pre-training readouts on three networks, regimes, learning curves of every regime run |
| 4 | Inductive bias (search), the search landscape, capacity vs skill, prior knowledge (distance labeling), wiring controls |
| 5 | The strict and standard PKU exams, held-out signatures (UMAP), Human-GEM transfer curves, triage and conformal coverage, the verifier loop |
| 6 | Exact closure effects vs model attribution, the explainer benchmark, logit lens, activation patching, probes, the embedding atlas, the sparse-autoencoder dictionary |
| ED1–ED10 | Solver QA; scale invariance and medium; splits and leakage; per-marker skill; search trials; baselines (refit vs train-only); post-training; pre-training per objective; the Human-GEM atlas and its PKU signature; compute |

## 8. What went wrong, and what changed during the run

Every change is logged with its time in `RUN/DEVIATIONS.md`. In order of consequence:

1. **Fine-tuning ran 1,600 steps (≈ 52 epochs), not 800.** Learning the residual is sample-limited for every network.
   The no-graph DeepSets is at skill ≈ 0.01 after 700 steps, 0.03–0.09 after 3,000 and 0.156 after 26,000. At the
   planned length every network could only have returned a null result.
2. **Residual weighting and learning-rate ranges were widened before the search (λ_E {1, 3, 10}).** The generic drain is
   ≈ 90 % of the signal variance, so at the planned λ_E ≤ 2 the residual was ≈ 10 % of the loss.
3. **A condition token was added to every graph family before the search.** Without a pooled summary of the perturbed
   reactions broadcast to all nodes, markers far from the defect never received the perturbation (GATv2 scored
   0.0005).
4. **Mid-training ran twice.**
   - At a constant learning rate of 1e-3 the network collapsed to constant outputs after 12 minutes, and the code saved
     that state. D2 had started from it and was stopped.
   - The rerun used a warm-up and cosine schedule (peak 5e-4), kept the best checkpoint and carried a collapse guard.
     It needed no rollback.
5. **A collapse guard protects every fine-tuning run.** If the validation MSE doubles, the best state is restored and
   the learning rate halved. It fired once, in the pre-trained-only run.
6. **Exploratory addition: the distance-labeling run.** It was not in the plan and has no criterion. It tests whether
   the networks' deficit against the trees is the defect-to-marker distance information the trees are given.
7. **Train-only trees as sensitivity comparators.** The pre-registered tree baselines are refit on training plus
   validation defects. That makes them in-sample on validation and gives them ~14 % more training data than the
   networks. H1 uses them as pre-registered; the same trees fit on training defects only are reported next to them.
8. **Lockbox disclosure.** A CPU smoke run was kept in a separate folder but linked to the real atlas and baseline
   predictions. It computed the comparators' Test B scores, which were seen before the networks were frozen: RF 0.328,
   HGB 0.140, subsystem mean 0.211, ridge −0.217, LP-informed tree 0.417. No network test score was computed before
   `FROZEN.json`, and every network choice after that moment followed the pre-registered automatic rule on validation.
9. **Time-driven cuts (fast path), to finish by 23:00:**
   - Family finals (X1) were skipped. Figure 4a uses the best D1 trial per family, and there is no GATv2 model for the
     attention comparison.
   - The budget rule skipped fine-tuning strategies (X5), feature ablations (X13), the mid-only regime (X4),
     whole-body zero-shot (X11) and data-scaling curves (X2).
10. **Bugs fixed before their stages ran:**
    - post-training re-initialised a trained model's output biases;
    - distillation used an argument removed in scikit-learn 1.9;
    - evaluation mixed Human-GEM predictions into the single-cell scoring;
    - HiGHS's per-process scheduler broke mixed thread counts (tests only);
    - int32 graph indices failed on CPU.
11. **Splits, changed before any training:**
    - identical-label grouping now uses leader clustering at 1e-6 (union-find had chained 78 saturated defects into the
      validation set);
    - the look-alike quarantine is computed on the residual (the raw shift had quarantined 123 defects through the
      shared drain);
    - the first mid-training label run was regenerated after that change.

## 9. Limits

- **A model of a model.** Every label is an LP optimum on a reduced single-cell Recon3 network under one medium. The
  markers are maximal secretion capacities, not concentrations. Nothing here is a statement about patients.
- **Small data.** After collapsing identical labels there are 246 training defects and 35 for validation.
  - Each run keeps its best of ~26 validation evaluations, and the regime is chosen on 35 defects; both inflate the
    validation numbers.
  - The test sets (63 + 34 defects) are the honest measure, and their confidence intervals are wide.
- **Short training.** Each network trained for about 52 epochs (≈ 10 GPU-minutes).
  - The from-scratch learning curves were still rising at the end.
  - The pre- + mid-trained curves peaked early and drifted down, so their advantage depends on checkpoint selection.
- **Sparse explanation truth.** Closing one more reaction rarely moves an exact shift by ≥ 0.02. Most of the 30 pairs
  have 0–1 responders among their 400 candidate closures, and 6 have none. AUROC on so few positives is noisy.
- **One run.** There are three seeds for the main regimes and one seed each for the controls, the exploratory labeling
  run and the standard exam.

## 10. Relevance and what to do next

**Scientifically.**
- The PKU and BH4 disruptions are written into the wiring of the network:
  - the exact LP recovers their clinical differentials from stoichiometry alone;
  - the networks' validation skill collapses on rewired graphs;
  - patching shows the network routing the defect signal along the biochemistry.
- At ~250 training defects, though, the dominant information is LP-specific: the wild-type flux and the
  defect-to-marker distance. Topology-reading networks do not learn it better than trees, and they do not extrapolate
  to an unseen pathway such as PKU's.

**Biotechnologically.**
- **Use the exact LP now.** The LP pipeline (cap-free protocol, two-arm defects, certificates) can design and rank
  marker panels, including second-tier differentials between BH4 disorders. Its closure screen identifies the few
  control points of each signature.
- **The graph-network emulator is a credible research direction.** Pre- plus mid-training is the lever (0.035 → 0.248
  on Test B), transfer across reconstructions appears at ~100 target defects, and its triage already halves the LPs
  needed at 94 % recall. Its payoff would be at whole-body scale, where each LP takes minutes.

**Next steps, in order of expected value:**
1. 10–100× more training signal from cheap LP labels: double knockouts, partial activities (for example the
   BIOPKU residual activities, which are also clinically meaningful), and whole-body perturbations.
2. LP-informed inputs to the network (wild-type flux, FVA ranges), since the LP-informed tree shows they carry most of
   the signal.
3. Fine-tuning that keeps the curriculum's early gain: a larger validation set for early stopping, a lower rate, or
   joint training with perturbation labels.
4. The skipped experiments: family finals at full length, whole-body zero-shot, data-scaling curves, and the
   self-explaining model with a tuned L0 weight.

## 11. Reproducing

```
# CPU lane (exact labels) and the GPU lane, from infant_wbm/ and infant_wbm/poc/
cd infant_wbm/poc && ./run_cpu_lane.sh RUN && ./run_gpu_lane.sh RUN 360
uv run --no-sync python run_programme.py RUN baselines
uv run --no-sync python run_programme.py RUN freeze && uv run --no-sync python run_programme.py RUN evaluate
uv run --no-sync python run_programme.py RUN figures && uv run --no-sync python -m pku_poc.report_tables RUN
```

Run directory: `$PKU_WBM_DATA/poc/programme_2026-12-06/`. It contains the labels, splits, checkpoints, Optuna
studies, predictions, `FROZEN.json`, `gpu/evaluate/results.json`, `DEVIATIONS.md` and `report_tables.md`.
