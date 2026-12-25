# Sampling Human-GEM: a fasting adult liver, healthy and with PKU

*Draft with 2 finished runs; the full campaign has 82. Every number that depends on a run is written by `scripts/report_human_gem_sampling.py` from the saved results; edit the text in `scripts/report_human_gem_sampling.md`, not here. Instance `v0`.*

## In short

- **What was done.** We drew steady-state fluxes, uniformly, from the genome-scale human network Human-GEM 2.2.0, set up as the liver of an adult after a night of fasting: healthy, with mild PKU and with classic PKU.
- **What comes out.** Each run gives 10,240 draws of about 5,000 fluxes in about 59 s of computing with three threads. Every run must pass the same list of checks, or it is not saved as valid.
- **What PKU changes, beyond what we put in.** Tyrosine breakdown falls to 47 % of the healthy flux and BH4 recycling with NADH to 16 %. Phenylpyruvate output is 17 times the healthy flux and phenyllactate output 9 times. These follow from the inputs: BH4 recycling follows PAH, and the two acids follow a transamination that we set 11 times higher.
- **What we put in.** The fluxes of PAH, of phenylalanine transamination and of tyrosine uptake are inputs in both conditions, and partly a judgement in PKU. Their difference between healthy and PKU is not a finding.
- **What is delivered.** All draws, with the network, genes, proteins and compounds, as one graph ready for PyTorch Geometric.

## 1. The question

A steady state of a metabolic network is a set of fluxes that leaves no metabolite piling up (S v = 0) and respects a lower and an upper bound on every flux. The states that do so form a convex body with thousands of dimensions. Flux balance analysis picks one corner of it. Sampling describes all of it: for every reaction, which fluxes are possible and how common they are, given only the bounds. The answer therefore depends on the bounds, and most of this report is about them.

## 2. The network

|  | Healthy average liver |
| --- | --- |
| Metabolites and totals × reactions | 8,353 × 12,683 |
| Corrected bounds | 108 |
| Reactions closed by genes | 421 |
| Reactions that cannot carry flux | 1,695 |
| Reactions that move | 4,989 |
| Dimension of the space of states | 2,758 |

**Corrections.** We change the bounds of 108 reactions of the release. Each row of `config/human_gem_corrections.csv` carries its reason and its source, and the equation is compared before the change is applied. With all exchanges closed, the release allows 7 of 9 conversions that should be impossible, such as NADH to NADPH for free or ATP from nothing; the corrected network allows 0. It keeps 57 of the 57 essential functions and 265 of the 265 functions of the full list of the authors. The full list needs free exchange of H⁺; without it 77 fail, only because protons do not balance.

| Kind | Reactions | Reason |
| --- | --- | --- |
| authors | 61 | Removed by the authors on their development branch after 2.2.0 |
| test | 30 | Closes an impossible conversion or a false route, found with a test |
| energy | 13 | Direction fixed by the reaction energies that the model publishes |
| judgement | 4 | Judgement, with its reason in the table |

**Added.** Three reactions that the release lacks (glycogen phosphorylase, VLDL triglyceride made from fatty acids and glycerol 3-phosphate, and VLDL triglyceride from the fat stored in the liver) and four totals that measurements report as one number: amino-acid uptake, ketone output, gluconeogenesis, and the ATP spent above 45 % of ATP synthase.

**Genes.** A reaction is closed when its gene rule is false without the genes that liver expresses below 1 nTPM (Human Protein Atlas). ATP synthase and cytochrome oxidase stay open, because their rules ask for isoforms of other tissues.

## 3. The bounds of the fasting liver

The liver weighs 1,500 g, 27 % of it dry, in a person of 70 kg. Fluxes are per gram of dry liver and hour (gDW/h). The table lists the fluxes that are held near a published value. We find the feasible state nearest to all the published means at once, then let each flux move within ±0.1 of its published standard deviation around it. "Moved" says how far, in standard deviations, the nearest feasible value lies from the published mean.

| Flux | Condition | Published mean ± SD, µmol/gDW/h (uptake negative) | Moved, SD | Kind |
| --- | --- | --- | --- | --- |
| O2 (MAR09048) | both | -296 ± 44 | 0 | measured |
| glucose (MAR09034) | both | 108 ± 12 | 0 | measured |
| gluconeogenesis, total (LIV_GNG) | both | 63.7 ± 5.9 | 0 | measured |
| L-lactate (MAR09135) | both | -59.1 ± 7.3 | 0 | measured |
| alanine (MAR09061) | both | -18.7 ± 1.0 | 0 | measured |
| glycerol (MAR09085) | both | -11.9 ± 4.4 | 0 | measured |
| NEFA blood pool (MAR09033) | both | -16.1 ± 8.9 | 0 | measured |
| ketone bodies, total (LIV_KB) | both | 37.0 ± 7.4 | 0 | measured |
| (R)-3-hydroxybutanoate (MAR09134) | both | 18.5 ± 4.4 | 0 | measured |
| urea (MAR09438) | both | 41.8 ± 3.3 | 0 | measured |
| amino acids, total (LIV_AA) | both | 34.2 ± 6.5 | 0 | measured |
| albumin (MAR09730) | both | 0.0149 ± 0.0030 | 0 | measured |
| fibrinogen (MAR04117) | both | 0.000549 ± 0.000069 | 0 | measured |
| transferrin (MAR04140) | both | 0.000672 ± 0.000065 | 0 | measured |
| apoA-I (MAR04110) | both | 0.00286 ± 0.00059 | 0 | measured |
| antitrypsin (MAR04104) | both | 0.00237 ± 0.00049 | 0 | measured |
| VLDL (MAR09049) | both | 0.000770 ± 0.00050 | -1.26 | measured |
| citrate synthase (MAR04145) | both | 95.6 ± 8.9 | 0 | measured |
| pyruvate carboxylase (MAR04143) | both | 133 ± 24 | 0 | measured |
| PAH (MAR08539) | healthy | 0.444 ± 0.10 | 0 | measured |
| PAH (MAR08539) | PKU | 0.0691 ± 0.035 | 0 | measured |
| phenylalanine (MAR09043) | healthy | -1.41 ± 0.18 | +0.75 | measured |
| tyrosine (MAR09064) | healthy | -2.12 ± 0.19 | 0 | measured |
| tyrosine (MAR09064) | PKU | -1.36 ± 0.12 | 0 | judgement |
| phenylalanine transamination (MAR06725) | healthy | 0.112 ± 0.056 | 0 | judgement |
| phenylalanine transamination (MAR06725) | PKU | 1.27 ± 0.64 | 0 | judgement |

Every other exchange has a ceiling. Where nobody has measured one, it is 25 % of the hepatic blood flow times the plasma concentration. Exchanges without a ceiling of their own are closed, and so is growth. The sources of all 119 rows are in `config/liver_fasting_bounds.csv`; for most articles we read only the abstract.

**PKU.** Classic PKU differs from healthy in four places: the flux of PAH, the transamination of phenylalanine, the uptake of tyrosine, and the uptake of phenylalanine, which is held near its measured mean only in the healthy liver and has a wide range in PKU.

**Virtual people.** Twenty people, `p00` to `p19`, each healthy and with classic PKU. The measured fluxes of each person are drawn from the published means and standard deviations (normal, cut at ±2), with the same draw for both conditions. They are draws from published spreads, not patients. 

## 4. The sampler

1. **Preparation.** Two linear programs find the fluxes that are always zero. Proportional fluxes are merged. The dimension of the body, and that the zero fluxes are truly zero, are proved in exact rational arithmetic in every run.
2. **Walk.** Coordinate hit-and-run: pick one free flux, compute how far it can move before some bound stops it, and jump to a uniform point of that stretch. Written in dense coordinates, each move would touch thousands of fluxes. We use 12 sparse bases, chosen in a short pilot so that the dependent fluxes have the most room, then frozen; a move touches only a few fluxes. The law that the walk converges to is uniform in net flux.
3. **Chains.** 64 chains. Half start at the centre of the body and half next to vertices, and both halves must agree.
4. **Loops.** 1,851 reactions of the healthy liver can turn in closed circles without any net conversion, which thermodynamics forbids and the uniform law would fill with flux up to the bounds. In every draw their fluxes are replaced by the smallest ones that carry the same net conversion. The uniform draws from before this step are kept too.

**Credit.** The idea of choosing by slack in a pilot run, freezing, and mixing several bases comes from network tomography: [Hazelton 2015](https://arxiv.org/abs/1501.02514) and [Hazelton, McVeagh and van Brunt 2021](https://doi.org/10.1093/biomet/asaa083). The exchange rule for the bases is that of [Schork and Gondzio 2020](https://doi.org/10.1007/s12532-020-00181-8). Coordinate hit-and-run for metabolic networks is due to [Haraldsdóttir and others 2017](https://doi.org/10.1093/bioinformatics/btx052), who round the body first. We found no earlier use of frozen sparse bases on a metabolic network. The literature is in `research_notes/Sampling Human-GEM/`.

## 5. Can the draws be trusted?

| Check | Limit | healthy | classic PKU |
| --- | --- | --- | --- |
| Largest R̂ of any sampled flux | < 1.01 | 1.0052 | 1.0032 |
| Effective draws of the slowest flux | ≥ 400 | 7,875 | 8,097 |
| Largest R̂ of 13 sums over all free fluxes | < 1.01 | 1.0013 | 1.0023 |
| Effective draws of those sums | ≥ 400 | 9,959 | 10,026 |
| Largest R̂ after removing loops | < 1.01 | 1.0033 | 1.0030 |
| Effective draws after removing loops | ≥ 400 | 8,787 | 8,847 |
| Centre starts against vertex starts, RMS of z | < 1.25 | 1.016 | 1.000 |
| The same, largest z | < 6 | 3.73 | 4.05 |
| Place of the draw in its stretch, mean | 0.5 ± 0.003 | 0.5000 | 0.4999 |
| The same, spread | 1 ± 0.015 | 0.9934 | 0.9980 |
| Largest error of the balance S v = 0 | ≤ 1e-6 | 1e-09 | 1e-09 |
| Bounds crossed by more than the tolerance | 0 | 0 | 0 |
| Fluxes that never moved | 0 | 0 | 0 |

Over the 2 finished runs, the largest R̂ is 1.0052 and the slowest flux has 7,875 effective draws; none of them needed more steps than planned. R̂ compares the chains with each other; at 1.00 they cannot be told apart. The effective draws say how many independent draws the correlated ones are worth. These checks can expose a bad sample; they cannot prove a good one. What is proved is that the target law is uniform and which dimension it has.

**A defect that the usual checks did not see.** The first version of the sampler took its directions in the same order in every sweep. Every single flux passed, but a test with known moments gave a wrong answer: the slack that one move leaves is taken by the next flux of the list, so sums over many fluxes mixed far more slowly than any flux alone (R̂ up to 1.015). Now every sweep has its own random order, and 13 such sums are checked in every run. All results here come from the corrected version.

## 6. Healthy against PKU

### The average person

Medians, with the range from the 5th to the 95th percentile, in µmol per gram of dry liver and hour.

| Flux | Healthy | Classic PKU | PKU / healthy | Kind |
| --- | --- | --- | --- | --- |
| Phe → Tyr (PAH) (MAR08539) | 0.447 (0.440–0.454) | 0.0687 (0.0660–0.0722) | 0.15 | input |
| Phe → phenylpyruvate (transamination) (MAR06725) | 0.114 (0.108–0.118) | 1.21 (1.21–1.24) | 11 | input |
| Phe uptake (MAR09043) | 1.26 (1.26–1.27) | 1.98 (1.98–2.01) | 1.6 | input when healthy, result in PKU |
| Tyr uptake (MAR09064) | 2.11 (2.10–2.13) | 1.36 (1.35–1.37) | 0.64 | input |
| Tyr breakdown (HPD) (MAR06772) | 2.10 (2.06–2.14) | 0.994 (0.956–1.02) | 0.47 | **result** |
| BH4 recycling, NADH (QDPR) (MAR03925) | 0.226 (0.0230–0.427) | 0.0350 (0.00341–0.0653) | 0.16 | **result** |
| BH4 recycling, NADPH (QDPR) (MAR04523) | 0.220 (0.0197–0.424) | 0.0338 (0.00353–0.0653) | 0.15 | **result** |
| Phenylpyruvate output (MAR11438) | 0.0446 (0.00453–0.0955) | 0.772 (0.114–1.16) | 17 | **result** |
| Phenyllactate output (MAR10440) | 0.0472 (0.00510–0.0971) | 0.417 (0.0342–1.07) | 8.8 | **result** |
| O₂ uptake (MAR09048) | 301 (301–301) | 301 (301–301) | 1.00 | input |
| Glucose output (MAR09034) | 108 (107–109) | 108 (107–109) | 1.00 | input |
| ATP synthase (MAR06916) | 1,200 (1,200–1,210) | 1,210 (1,210–1,220) | 1.0 | **result** |

Read the last column first. An input shows what we assumed. A result follows from the inputs, the network and the other bounds.

### Between people

*Not run yet.*

## 7. Tests against measurements

**HepG2 cells.** The measured growth and 23 measured exchanges of HepG2 cells force PAH to carry between 5.2 and 5.8 µmol/gDW/h, although the model is told nothing about PAH. The ceiling on oxygen uptake (0.5 mmol/gDW/h) is assumed.

**One flux left out.** *Not run yet.*

The fluxes left out are not fully blind. Ranges of related fluxes stay: glucose is tied by gluconeogenesis and by the glycogen used, and 3-hydroxybutanoate by the ketone total. The ceilings of oxygen (8.8 mM in blood) and of fatty acids (600 µM) are textbook values without an article behind them.

**Inborn errors.** Without the enzyme, a faithful fasting liver must lose a function that was measured in people. The model does in 10 of 17 errors: PCK1+PCK2, FBP1, CPS1, OTC, ASS1, ASL, SLC25A15, HMGCL, ETFDH, APOB. It does not in 7: PCK1, PC, HMGCS2, CPT1A, CPT2, SLC25A20, G6PC1.

## 8. How much depends on our choices?

*Not run yet.*

## 9. The graph

The folder `humangem-liver-pku-graph-v0` holds the whole release, the instance and all draws as plain safetensors and Parquet files, plus a view for PyTorch Geometric. 15 of its 18 checks pass, 3 wait for parts that are not built yet. Everything is joined by identifier, never by position.

| Check | Result | Measured |
| --- | --- | --- |
| Human-GEM is rebuilt without differences | pass | 5750510 items compared, differences: 0 |
| PAH: gene, protein, liver and reaction agree | pass | 5 of 5 |
| S v = 0, bounds, summaries and order of the runs | pass | 2 runs, largest /S v/ 4e-07, beyond a bound 7.9e-09, mean 5e-08, share 2.4e-08 |
| an unknown number is NaN and has a mask | pass | 0 attributes wrong |
| atoms and charge of every whole structure = formula and charge of the model | part not built | compounds not built |
| atoms, mass and carbons follow the formula | pass | 0 differences |
| checksums | pass | 157 files, 0 wrong, 0 not listed |
| edges in range, none repeated | pass | all |
| every structure is the molecule of its compound, stereochemistry included | part not built | compounds not built |
| gene rules = enzyme and gene edges | pass | 7512 rules, 0 wrong |
| healthy and PKU differ in PAH, and no person is on two sides of the split | pass | train 2 |
| one table row per node, identifiers unique | pass | compartment 9, compound 4096, constraint 4, enzyme 2913, gene 2859, metabolite 8349, protein 2852, reaction 12683, subsystem 146 |
| reaction energies = sum of the energies of the compounds | pass | 2357 reactions, largest difference 0.0019 kJ/mol |
| residues of the model = sequence of the protein | part not built | proteins not built |
| the PyTorch Geometric view opens safely and equals the arrays | pass | 162 attributes, 0 wrong |
| the changes of the bounds lead from the release to every case | pass | 7646 changes, 2 runs rebuilt, 0 differences, 0 without reason |
| the schema covers every attribute, and nothing from the fluxes is an input | pass | 406 attributes, 0 not matched, 0 leaks |
| the uniform draws also balance | pass | largest /S v/ over the turnover 5.8e-08; runs under a cap, without them: 0 |

## 10. Limits

- **The bounds are not all measurements of the liver alone.** The oxygen figure includes the gut, and many ceilings are the 25 % rule of section 3.
- **VLDL.** In the average person the published secretion of VLDL cannot be reached; the nearest feasible value lies 1.3 standard deviations below the mean. The missing part is the cholesterol and phospholipid of the particle: with ten times the cholesterol uptake the gap almost closes, but we have no source for the cholesterol that returns to the liver in lipoproteins.
- **Stored fat.** Part of the VLDL fat comes from the fat already stored in the liver (`LIV_VSTORE`). That store is not a compound of the network, so this one reaction does not balance carbon.
- **Uniform is an assumption.** It says that nothing beyond the bounds is known. A cell need not visit its possible states equally often.
- **Net transport only.** When a metabolite can cross a membrane through several carriers, the data cannot say which one carries it.
- **After the removal of loops** the replaced fluxes are no longer a uniform sample; they are a function of the others.
- **The virtual people are not patients.** Differences between them come from published standard deviations. We give the size and the direction of the effects and no p-values, because with simulated draws any difference becomes significant.
- **Phenylalanine in PKU.** The transamination and its spread in PKU are half of a published figure, by judgement. Phenylpyruvate and phenyllactate scale with it.

## 11. Repeat it

```bash
cd infant_wbm
.venv/bin/python scripts/fetch_inputs.py --only human_gem_2_2_0
.venv/bin/python -m pku_wbm.liver.build v0
.venv/bin/python scripts/run_flux_sampling.py --instance v0 --runs avg_healthy_s1 avg_pku_s1 --threads 3
poc/.venv/bin/python scripts/build_results_graph.py --part bundle --instance v0
.venv/bin/python scripts/report_human_gem_sampling.py --version v0
```

The same seed gives the same file, bit for bit, with any number of threads. The large files stay on the machine that made them; this repository holds the code, our own tables, the summaries and the notes.

## 12. Sources

Human-GEM 2.2.0 (SysBioChalmers, CC BY 4.0). HepG2 rates: SysBioChalmers/LiverCellMetabolismSimulation (MIT). Expression: Human Protein Atlas (CC BY 4.0). The source of every bound and every correction is in the two tables of `config/`.
