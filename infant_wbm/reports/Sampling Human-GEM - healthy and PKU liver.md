# Sampling Human-GEM: a fasting adult liver, healthy and with PKU

*83 finished runs. Every number that depends on a run is written by `scripts/report_human_gem_sampling.py` from the saved results; edit the text in `scripts/report_human_gem_sampling.md`, not here. Instance `v2`.*

## In short

- **What was done.** We drew steady-state fluxes, uniformly, from the genome-scale human network Human-GEM 2.2.0, set up as the liver of an adult after a night of fasting: healthy and with classic PKU, in an average person and in 20 virtual people. Mild PKU was sampled too, but we found no measured means for it, only ranges.
- **What comes out.** Each run gives 10,240 draws of about 4,800 fluxes in about 116 s with three threads, with three or four runs at a time on one desktop computer. Every run must pass the same list of checks, or it is not saved as valid.
- **What we put in for PKU.** Less PAH (15 % of the healthy flux), more transamination of phenylalanine (11 times), less tyrosine uptake (64 %), and higher ceilings for phenylacetate. Everything else is the same in both. The value of PAH is our choice inside a published range, and the other two are our judgement.
- **What follows from it.** BH4 recycling falls as much as PAH. Tyrosine breakdown falls to 45 %, more because of the tyrosine uptake than because of PAH. Phenylpyruvate and phenyllactate together rise 11 times, as the transamination does. The balances force all three, so they are consequences of the inputs and not discoveries.
- **What does not follow.** Beyond those routes we found no change that holds for every person (section 6).
- **What it cannot do.** It does not predict fluxes that nobody measured. Leaving out one measurement at a time, the sample came within two standard deviations of the published value in 8 of 23 cases, three of them tied to each other by one balance. Read a flux that no measurement ties as what the bounds allow, not as what a liver does. The absolute size of the small fluxes, 80 % of all, depends on the width of the windows that we chose (section 8).
- **What is delivered.** The draws of the 59 main runs, with the network, genes, proteins and compounds, as one graph ready for PyTorch Geometric.

## 1. The question

A steady state of a metabolic network is a set of fluxes that leaves no metabolite piling up (S v = 0) and respects a lower and an upper bound on every flux. The states that do so form a convex body with thousands of dimensions. Flux balance analysis picks one corner of it. Sampling describes all of it: for every reaction, which fluxes are possible and how common they are, given only the bounds. The answer therefore depends on the bounds, and most of this report is about them.

## 2. The network

|  | Healthy average liver |
| --- | --- |
| Metabolites and totals × reactions | 8,354 × 12,685 |
| Reactions with corrected bounds | 192 |
| Closed by a bound: exchanges, corrections, and 421 by genes | 2,157 |
| Held at zero by the balances | 4,529 |
| Can only turn in loops, zero after their removal | 1,207 |
| Reactions that move | 4,792 |
| Dimension of the space of states | 2,722 |

**Corrections.** We change the bounds of 192 reactions of the release. Each row of `config/human_gem_corrections.csv` carries its reason and its source, and the equation is compared before the change is applied. With all exchanges closed, the release allows 7 of 9 conversions that should be impossible, such as NADH to NADPH for free or ATP from nothing; the corrected network allows 0. It keeps 57 of the 57 essential functions and 265 of the 265 functions of the full list of the authors. The full list needs free exchange of H⁺; without it 77 fail, only because protons do not balance.

| Kind | Reactions | Reason |
| --- | --- | --- |
| authors | 61 | Removed by the authors on their development branch after 2.2.0 |
| test | 113 | Closes an impossible conversion or a false route, found with a test |
| energy | 14 | Direction fixed by the energy of the reaction: 13 with the energies that the model publishes, and MAR08987 with our own estimate |
| judgement | 4 | Judgement, with its reason in the table |

**Added.** Three reactions that the release lacks (glycogen phosphorylase, VLDL triglyceride made from fatty acids and glycerol 3-phosphate, and VLDL triglyceride from the fat stored in the liver) and five totals that measurements report as one number or that tie fluxes together: amino-acid uptake, ketone output, gluconeogenesis, the triglyceride of VLDL that does not come from the store, and the ATP spent above 45 % of ATP synthase.

**Genes.** A reaction is closed when its gene rule is false without the genes that liver expresses below 1 nTPM (Human Protein Atlas). ATP synthase and cytochrome oxidase stay open, because their rules ask for isoforms of other tissues.

## 3. The bounds of the fasting liver

The liver weighs 1,500 g, 27 % of it dry, in a person of 70 kg. Fluxes are per gram of dry liver and hour (gDW/h). The table lists the fluxes that are held near a published value. We find the feasible state nearest to all the published means at once, for all the conditions of a person together, so that a flux that healthy and PKU share gets one value. Then we let each flux move within ±0.1 of its published standard deviation around it. "Moved" says how far, in standard deviations, the nearest feasible value lies from the published mean.

| Flux | Condition | Published mean ± SD, µmol/gDW/h (uptake negative) | Moved, SD | Kind |
| --- | --- | --- | --- | --- |
| O2 (MAR09048) | both | -296 ± 44 | -0.03 | measured |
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
| VLDL (MAR09049) | both | 0.000770 ± 0.00050 | -0.90 | measured |
| citrate synthase (MAR04145) | both | 95.6 ± 8.9 | 0 | measured |
| pyruvate carboxylase (MAR04143) | both | 133 ± 24 | 0 | measured |
| PAH (MAR08539) | healthy | 0.444 ± 0.10 | 0 | measured |
| PAH (MAR08539) | PKU | 0.0691 ± 0.035 | 0 | judgement |
| phenylalanine (MAR09043) | healthy | -1.41 ± 0.18 | +0.49 | measured |
| tyrosine (MAR09064) | healthy | -2.12 ± 0.19 | 0 | measured |
| tyrosine (MAR09064) | PKU | -1.36 ± 0.12 | 0 | judgement |
| phenylalanine transamination (MAR06725) | healthy | 0.112 ± 0.056 | 0 | judgement |
| phenylalanine transamination (MAR06725) | PKU | 1.27 ± 0.64 | 0 | judgement |

Every other exchange has a ceiling. Where nobody has measured one, it is 25 % of the hepatic blood flow times the plasma concentration. Exchanges without a ceiling of their own are closed, and so is growth. The sources of all 127 rows are in `config/liver_fasting_bounds.csv`; for most articles we read only the abstract.

**PKU.** The bounds of healthy and classic PKU differ in 6 reactions, in the average person and in the 20 virtual ones: the flux of PAH; the transamination of phenylalanine; tyrosine uptake; phenylalanine uptake, held near its measured mean only in the healthy liver, with a wide range in PKU; the ceiling of phenylacetate uptake; the ceiling of phenylacetylglutamine output. The two ceilings follow the concentration of phenylacetate in plasma. Every other bound is the same number in both conditions, so any other difference between them comes from these.

**PAH in PKU is our reading of a range.** One study gives 0.13 to 0.95 µmol/kg/h for the whole body in classic PKU ([PMID 9637722](https://pubmed.ncbi.nlm.nih.gov/9637722/)). We keep 0.95 as the upper end, take 37 % of 0.13, the share of the liver, as the lower one, and hold the flux near 0.4 ± 0.2, our choice inside that range. With 37 % on both ends the middle would be 0.2, so this PKU liver may carry about twice the PAH of that study. Another study gives 4.8 ± 2.2 for the whole body ([PMID 2365821](https://pubmed.ncbi.nlm.nih.gov/2365821/)); 37 % of it is the variant of section 8. No variant covers the lower side.

**Virtual people.** Twenty people, `p00` to `p19`, each healthy and with classic PKU. The measured fluxes of each person are drawn from the published means and standard deviations (normal, cut at ±2 and at the range of the table), with the same draw for both conditions. They are draws from published spreads, not patients. Independent draws do not always fit together. In 32 of the 40 combinations at least one flux had to move by more than half a standard deviation from its draw: VLDL in 18, and phenylalanine uptake in 14 of the 20 healthy ones. The largest move is 3.6 standard deviations (phenylalanine, p02, healthy).

## 4. The sampler

1. **Preparation.** Two linear programs find the fluxes that are always zero. Proportional fluxes are merged. The dimension of the body, and that the zero fluxes are truly zero, are proved in exact rational arithmetic in every run.
2. **Walk.** Coordinate hit-and-run: pick one free flux, compute how far it can move before some bound stops it, and jump to a uniform point of that stretch. Written in dense coordinates, each move would touch thousands of fluxes. We use 12 sparse bases, chosen in a short pilot so that the dependent fluxes have the most room, then frozen; a move touches only a few fluxes. The law that the walk converges to is uniform in net flux.
3. **Chains.** 64 chains. Half start at the centre of the body and half next to vertices, and both halves must agree.
4. **Loops.** 1,815 reactions of the healthy liver can turn in closed circles without any net conversion, which thermodynamics forbids and the uniform law would fill with flux up to the bounds. In every draw their fluxes are replaced by the smallest ones that carry the same net conversion. The uniform draws from before this step are kept too.

**Credit.** The idea of choosing by slack in a pilot run, freezing, and mixing several bases comes from network tomography: [Hazelton 2015](https://arxiv.org/abs/1501.02514) and [Hazelton, McVeagh and van Brunt 2021](https://doi.org/10.1093/biomet/asaa083). The exchange rule for the bases is that of [Schork and Gondzio 2020](https://doi.org/10.1007/s12532-020-00181-8). Coordinate hit-and-run for metabolic networks is due to [Haraldsdóttir and others 2017](https://doi.org/10.1093/bioinformatics/btx052), who round the body first. We found no earlier use of frozen sparse bases on a metabolic network. The literature is in `research_notes/Sampling Human-GEM/`.

## 5. Can the draws be trusted?

| Check | Limit | healthy | mild | classic PKU |
| --- | --- | --- | --- | --- |
| Largest R̂ of any sampled flux | < 1.01 | 1.0035 | 1.0039 | 1.0033 |
| Effective draws of the slowest flux | ≥ 400 | 7,578 | 8,511 | 8,263 |
| Largest R̂ of 13 sums over all free fluxes | < 1.01 | 1.0015 | 1.0010 | 1.0016 |
| Effective draws of those sums | ≥ 400 | 10,051 | 9,987 | 9,914 |
| Largest R̂ after removing loops | < 1.01 | 1.0029 | 1.0030 | 1.0026 |
| Effective draws after removing loops | ≥ 400 | 9,144 | 9,454 | 9,436 |
| Centre starts against vertex starts, RMS of z | < 1.25 | 1.025 | 1.036 | 1.038 |
| The same, largest z | < 6 | 3.85 | 4.37 | 3.82 |
| Place of the draw in its stretch, mean | 0.5 ± 0.003 | 0.5002 | 0.4999 | 0.4997 |
| The same, spread | 1 ± 0.015 | 1.0017 | 1.0006 | 0.9946 |
| Largest error of the balance S v = 0 | ≤ 1e-6 | 9e-10 | 1e-09 | 2e-09 |
| Bounds crossed by more than the tolerance | 0 | 0 | 0 | 0 |
| Fluxes that never moved | 0 | 0 | 0 | 0 |

Over the 83 finished runs, the largest R̂ is 1.0056 and the slowest flux has 6,345 effective draws; none of them needed more steps than planned. R̂ compares the chains with each other; at 1.00 they cannot be told apart. The effective draws say how many independent draws the correlated ones are worth. These checks can expose a bad sample; they cannot prove a good one. What is proved is that the target law is uniform and which dimension it has.

**A defect that the usual checks did not see.** The first version of the sampler took its directions in the same order in every sweep. Every single flux passed, but a test with known moments gave a wrong answer: the slack that one move leaves is taken by the next flux of the list, so sums over many fluxes mixed far more slowly than any flux alone (R̂ up to 1.015). Now every sweep has its own random order, and 13 such sums are checked in every run. All results here come from the corrected version.

**Three seeds.** The 9 pairs of runs of the same person and condition with different seeds differ as independent samples should: RMS of the standardised differences between 0.94 and 1.06 (1 is expected).

![Convergence of every run](../docs/figures/human_gem_sampling_convergence.png)

*Convergence of all runs. Each dot is one run; the dashed lines are the limits a run must respect.*

## 6. Healthy against PKU

### The average person

Medians, with the range from the 5th to the 95th percentile, in µmol per gram of dry liver and hour.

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

Read the last column first. Mild PKU has wide ranges instead of measured means, and uniform draws gather at one end of them, so its column shows what those ranges give and not a prediction for a patient.

**The routes of phenylalanine and tyrosine restate the inputs.** The balances leave them no choice. Every turn of PAH oxidises one BH4, so BH4 recycling equals PAH in every draw (largest difference 3e-08). Phenylalanine uptake is PAH plus the transamination plus 0.737 for protein. The two acids carry away almost all that the transamination makes (0.107 of 0.115 in the healthy liver). Tyrosine breakdown falls by 1.13: 0.751 (66 %) because less tyrosine enters, and 0.383 (34 %) because PAH makes less. The lower tyrosine uptake in PKU is our judgement: the healthy uptake times the ratio of tyrosine in plasma. With the healthy uptake instead, tyrosine breakdown in PKU stays at 82 % of the healthy flux instead of 45 %.

In classic PKU the output of phenylpyruvate alone goes from 0.0174 to 0.843 (5th to 95th percentile), that of phenyllactate from 0.356 to 1.19, and BH4 recycling with NADH alone from 0.00359 to 0.0650. The bounds fix the sums and leave the shares open, so the tables give sums.

**Does the change reach further?** We count a flux as changed when its mean differs by 10 % or more and by more than five standard errors. In the average person, 40 reactions whose bounds are the same in both conditions change so with each of the three seeds; between two seeds of one condition, 2 to 4 do. 22 of the 40 carry phenylalanine, tyrosine, their acids or BH4. The other 18 are carriers and side routes. Of these, 5 change in one direction in at least half of the people: transport of alanine (cytosol to extracellular) and proline (extracellular to cytosol) (MAR05481, less in 13); transport of histidine (cytosol to extracellular) (MAR05070, more in 12); transport of acetone (mitochondria to cytosol) (MAR02222, more in 10); acetoacetate carboxy-lyase (acetone-forming) (MAR04464, more in 10); cytochrome P450 (acetone) (MAR08498, more in 10). They are hints at most, because the bounds leave the choice of carrier and of side route open. Within a single person more fluxes change, 359 on average, but mostly in directions that vary from person to person. In all 20 people, 17 reactions change in the same direction, and every one of them is on the routes of phenylalanine, tyrosine and BH4.

**A fault that the review of this report found.** In an earlier round (instance `v1`) we searched the nearest feasible state separately for each condition. Windows that healthy and PKU should share, such as those of VLDL and oxygen, moved apart, and the comparison mixed PKU with that shift: 110 reactions changed in the average person instead of 40, and 1,434 per virtual person instead of 359. All results here come from the corrected instance.

### Between people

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

![Phenylalanine and tyrosine fluxes of 20 virtual people](../docs/figures/human_gem_sampling_phe_block.png)

*Mean flux of each virtual person, healthy and with classic PKU, joined by a line. Above each panel, where the difference comes from.*

![Reactions that change most between healthy and PKU](../docs/figures/human_gem_sampling_effects.png)

*The changes of 10 % or more that have the same direction in everybody, apart from the fluxes whose bounds differ. One reaction stands for each group of coupled reactions. They all follow from the inputs.*

## 7. Tests against measurements

**HepG2 cells.** The measured growth and 23 measured exchanges of HepG2 cells force PAH to work, although the model is told nothing about PAH: with every rate free within two standard deviations of its measured value, PAH must carry between 3.5 and 8.2 µmol/gDW/h, and never zero. The two HepG2 runs use windows of 0.04 standard deviations around the nearest feasible rates, which narrow it to 5.2 to 5.7; that precision is ours and not of the data. In the PKU cell (`hepg2_pku`) PAH may carry 3 % of the middle of that range at most. The ceiling on oxygen uptake (0.5 mmol/gDW/h) is assumed.

**One flux left out.** For each of the 23 fluxes that we hold near a published value we removed its window and its measured range, kept only its physical ceiling, and sampled again. The sampled median lies within two published standard deviations of the measured mean in 8 of 23, and the measured mean lies between the 5th and the 95th percentile in 2. PAH is among the close ones: 0.544 against a measured 0.444 ± 0.10 µmol/gDW/h. But that is not independent evidence: phenylalanine uptake equals PAH plus the transamination plus protein synthesis, so the other two stay fixed and give back the third; all three are among the close ones, and the transamination is our judgement and not a measurement. Others are far off: urea falls to 1 % of its measured flux, and glycerol uptake rises to 8 times.

**So the sampler does not predict what nobody measured.** The measured values are possible in the model, because the main runs hold them. But the uniform law puts a flux where the body of states has most room, not where a liver keeps it. The narrow ranges show how the draws concentrate in thousands of dimensions; they are neither the range of what is possible nor an error bar. A flux is as good as the measurements that tie it: tyrosine breakdown is tied by the balance of two inputs, while a flux far from every input shows only what the bounds allow.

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

![Measured fluxes against sampling without them](../docs/figures/human_gem_sampling_left_out.png)

*Each measured flux next to what the network and the other bounds allow when that measurement is left out.*

The fluxes left out are not fully blind. Ranges of related fluxes stay: glucose is tied by gluconeogenesis and by the glycogen used, and 3-hydroxybutanoate by the ketone total. The ceilings of oxygen (8.8 mM in blood) and of fatty acids (600 µM) are textbook values without an article behind them.

**Inborn errors.** Without the enzyme, a faithful fasting liver must lose a function that was measured in people. The model does in 12 of 17 errors: PCK1+PCK2, PC, FBP1, CPS1, OTC, ASS1, ASL, SLC25A15, HMGCS2, HMGCL, ETFDH, APOB. It does not in 5: PCK1, CPT1A, CPT2, SLC25A20, G6PC1. Two of them (PC and HMGCS2) were won by closing detours that the first count exposed, so they are a repair and not a prediction.

## 8. How much depends on our choices?

Each variant changes one choice and is compared with the matching average run. The columns give the mean flux in µmol/gDW/h, and the share of reactions whose mean differs by more than 10 %. Two seeds of the same case differ that much in 1 % of the reactions, all of them noise.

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
| The other published PAH flux in PKU | 1 % | 1.17 | 0.303 | 0.292 | 0.909 | 1.20 |
| Tyrosine uptake in PKU as in the healthy liver | 2 % | 1.69 | 0.0684 | 0.287 | 0.915 | 1.20 |
| Human-GEM 2.1.1, healthy | 93 % | 2.07 | 0.451 | 0.0456 | 0.0481 | 0.0937 |
| Before the second pass of curation (v0), healthy | 91 % | 2.10 | 0.447 | 0.0468 | 0.0485 | 0.0953 |
| Before the second pass of curation (v0), PKU | 91 % | 0.992 | 0.0689 | 0.721 | 0.468 | 1.19 |

**The size of the small fluxes is our choice.** Each cell of the next table gives the median ratio to the base run and, in brackets, the share of reactions that differ by more than 10 %. Fluxes are grouped by their mean in the base run; the groups leave out means under 0.001 µmol/gDW/h and fluxes that turn round.

| Variant | Under 0.1 µmol/gDW/h (3,470) | 0.1 to 1 (398) | Over 1 (445) |
| --- | --- | --- | --- |
| Cap on the total flux (250 mmol/gDW/h) instead of removing loops, healthy | × 1.00 (6 %) | × 1.00 (14 %) | × 1.00 (25 %) |
| Cap on the total flux (250 mmol/gDW/h) instead of removing loops, PKU | × 1.00 (5 %) | × 1.00 (15 %) | × 1.00 (26 %) |
| No reaction closed by genes, healthy | × 0.88 (80 %) | × 0.98 (53 %) | × 1.00 (17 %) |
| No reaction closed by genes, PKU | × 0.88 (78 %) | × 0.98 (51 %) | × 1.00 (17 %) |
| Window of ±0.5 SD instead of ±0.1, healthy | × 4.38 (99 %) | × 1.96 (88 %) | × 0.95 (58 %) |
| Window of ±0.5 SD instead of ±0.1, PKU | × 4.34 (99 %) | × 1.82 (87 %) | × 0.95 (64 %) |
| The other published PAH flux in PKU | × 0.97 (1 %) | × 0.98 (2 %) | × 1.00 (0 %) |
| Tyrosine uptake in PKU as in the healthy liver | × 0.93 (2 %) | × 0.97 (4 %) | × 1.00 (2 %) |
| Human-GEM 2.1.1, healthy | × 2.27 (99 %) | × 1.51 (77 %) | × 1.06 (64 %) |
| Before the second pass of curation (v0), healthy | × 1.72 (98 %) | × 1.16 (86 %) | × 1.00 (41 %) |
| Before the second pass of curation (v0), PKU | × 1.69 (98 %) | × 1.15 (88 %) | × 1.00 (45 %) |

When the windows around the measurements are five times wider, the small fluxes all grow by about the same factor, 4.4. They are 80 % of the reactions, and they share what the measurements leave free, so the width of the window sets how much there is to share. Compare small fluxes with each other, or between conditions with the same window, and do not read their absolute size. The large fluxes keep theirs better: their median barely moves, although many of them differ by more than 10 %. Tyrosine breakdown and BH4 recycling stay within a few per cent, as the table before shows. The two acids do not: with the wide window even their sum in PKU changes by −22 %, because the draws may then use less transamination.

**The PAH flux in PKU is uncertain.** Two articles disagree about what is left of PAH in classic PKU. With the one we use, PAH and BH4 recycling keep 15 % of the healthy flux and tyrosine breakdown 45 %; with the other, 67 % and 57 %. Half of our value, the middle of the first range if the whole of it is reduced to the share of the liver, needs no run: by the balances BH4 recycling would halve too, and tyrosine breakdown would lose another 0.034 µmol/gDW/h.

**The split between phenylpyruvate and phenyllactate is not robust.** One reaction (MAR09936) turns phenylpyruvate into phenyllactate with cytosolic NADH, so the split follows the supply of NADH, which the bounds barely fix. It turned round between our own two instances (last rows of the first table). We looked for the cause by taking the changes back one at a time in the average PKU liver (mean output in µmol/gDW/h; short runs of 2,560 draws with R̂ up to 1.016, enough for a mean but outside the limits of the campaign). It is not the corrections but the fat store: without it the liver must make the triglyceride of VLDL anew, and the glycerol 3-phosphate for that takes cytosolic NADH too. Use the sum.

| Taken back to v0 | Phenylpyruvate | Phenyllactate | Sum |
| --- | --- | --- | --- |
| nothing | 0.29 | 0.91 | 1.20 |
| the corrections of the second pass | 0.36 | 0.84 | 1.20 |
| the VLDL output | 0.38 | 0.82 | 1.20 |
| the VLDL output and the fat store | 0.78 | 0.42 | 1.19 |
| everything | 0.71 | 0.48 | 1.19 |

## 9. The graph

The folder `humangem-liver-pku-graph-v2` holds the whole release, the instance and the draws of the runs of sections 5, 6 and 8 as plain safetensors and Parquet files, plus a view for PyTorch Geometric. 18 of its 18 checks pass. Everything is joined by identifier, never by position.

| Node type | Nodes |
| --- | --- |
| metabolite | 8,349 |
| compound | 4,096 |
| gene | 2,859 |
| protein | 2,852 |
| enzyme | 2,913 |
| compartment | 9 |
| subsystem | 146 |
| reaction | 12,685 |
| constraint | 5 |

It carries 59 runs and takes 25 GB.

| Check | Result | Measured |
| --- | --- | --- |
| Human-GEM is rebuilt without differences | pass | 5750510 items compared, differences: 0 |
| PAH: gene, protein, liver and reaction agree | pass | 6 of 6 |
| S v = 0, bounds, summaries and order of the runs | pass | 59 runs, largest abs(S v) 1.9e-06, beyond a bound 1.1e-08, mean 0, share 2.4e-08; 0 states of a reaction that its draws deny; abs(S v) above 1e-06, judged against 1e-07 of the turnover of the metabolite: budget_healthy_s1 (1.9e-06, 2.3e-08 of the turnover), budget_pku_s1 (1.9e-06, 2.4e-08 of the turnover) |
| an unknown number is NaN and has a mask | pass | 0 attributes wrong |
| atoms and charge of every whole structure = formula and charge of the model | pass | 2948 structures, 0 wrong |
| atoms, mass and carbons follow the formula | pass | 0 differences |
| checksums | pass | 216 files, 0 wrong, 0 not listed |
| edges in range, none repeated | pass | all |
| every structure is the molecule of its compound, stereochemistry included | pass | 3353 rebuilt from atoms and coordinates, 0 wrong; 0 differ from Human-GEM |
| gene rules = enzyme and gene edges | pass | 7512 rules, 0 wrong |
| healthy and PKU differ in PAH, and no person is on two sides of the split | pass | train 45, val 6, test 6, none 2 |
| one table row per node, identifiers unique | pass | compartment 9, compound 4096, constraint 5, enzyme 2913, gene 2859, metabolite 8349, protein 2852, reaction 12685, subsystem 146 |
| reaction energies = sum of the energies of the compounds | pass | 2357 reactions, largest difference 0.0019 kJ/mol |
| residues of the model = sequence of the protein | pass | 2807 models, 0 wrong; 0.980 of the steps between C-alphas near 3.8 A |
| the PyTorch Geometric view opens safely and equals the arrays | pass | 218 attributes, 0 wrong |
| the changes of the bounds lead from the release to every case | pass | 11757 changes, 9 runs rebuilt, 0 differences, 0 without reason |
| the schema covers every attribute, and nothing from the fluxes is an input | pass | 506 attributes, 0 not matched, 0 leaks |
| the uniform draws also balance | pass | largest abs(S v) over the turnover 5.9e-08; runs under a cap, without them: 2 |

**The full specification** defines every array, equation, algorithm, source and assumption in one file: [Human-GEM liver graph](Human-GEM%20liver%20graph%20-%20full%20specification.md).

**The data dictionary** gives the role (input, condition of the run, target, information), unit, meaning, source, licence and coverage of every array: [Data dictionary of the results graph](Sampling%20Human-GEM%20-%20data%20dictionary%20of%20the%20graph.md). An unknown number is NaN on disk, with a mask beside it, and never zero.

```python
from load_bundle import ResultsGraph, run_view          # in the folder of the graph
g = ResultsGraph(".")
data = g.hetero(reverse=True)                           # PyTorch Geometric HeteroData
run = g.run("p00_pku_s1")                               # run[i] is draw i: one flux per reaction
one = run_view(data, run, draws=range(32))              # the graph with 32 draws and the bounds of that run
names = g.inputs("reaction", run="p00_pku_s1")          # what a model may see: with run=, also the bounds of that run
```

The bounds of a run (`lb_run`, `ub_run`) are all that tells one run from another before sampling. They carry the inputs of section 3, so they tell healthy from PKU by themselves.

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

**A small graph network adds little to the algebra.** We hid part of the fluxes of people it had not seen and asked for them back. The mean squared error, in units of the variance in training, is below. Answering the mean of training gives 0.77 to 0.80.

| Hidden | Least change that restores the balance | Network | Network, then balance | Network, edges shuffled | Edges shuffled, then balance |
| --- | --- | --- | --- | --- | --- |
| 50 % | 0.122 | 0.215 | 0.120 | 0.599 | 0.119 |
| 90 % | 0.492 | 0.523 | 0.444 | 0.601 | 0.413 |

The values are means of 3 seeds, after a minute of training each. Alone, the network does worse than one step of linear algebra. Followed by that step, its error is 0.99 times that of the step alone with 50 % hidden, and 0.90 times with 90 % hidden (lower in 3 of 3 seeds). The true edges help the network when it works alone. After that step they add nothing: with shuffled edges the error is lower in 6 of 6 comparisons, and 0.84 times that of the step alone with 90 % hidden. A model that learns from this graph should be compared with that step, and with shuffled edges, not only with the mean.

## 10. Limits

- **The model is one organ of an adult after a night of fasting.** It says nothing about infants, about the brain, or about a fed state.
- **The bounds are not all measurements of the liver alone.** The oxygen figure includes the gut, and many ceilings are the 25 % rule of section 3.
- **VLDL.** In the average person the secretion of VLDL lies 0.9 standard deviations below the published mean (0.00077 µmol/gDW/h). With the other measured fluxes within 0.1 standard deviations of their means, at most 0.00045 is possible; within 0.5, 0.00090. So the published value is possible. It is low here because the search for the nearest state puts the misfit on the least certain flux.
- **Stored fat.** The fat of VLDL may come from the fat already stored in the liver (`LIV_VSTORE`). That store is not a compound of the network, so this one reaction does not balance carbon. In the average person it supplies 100 % of the fat of VLDL, because the measured uptake of fatty acids leaves little for new triglyceride once ketones and oxygen are met.
- **Uniform is an assumption.** It says that nothing beyond the bounds is known. A cell need not visit its possible states equally often.
- **The capped runs keep their loops.** In the two runs with a cap on the total flux, no loop is removed, so fluxes inside loops are large. Their balance error, stored with 32 bits, reaches 2e-06 mmol/gDW/h; the check of the graph accepts it because it is under 1e-7 of the flux through the metabolite.
- **Net transport only.** When a metabolite can cross a membrane through several carriers, the data cannot say which one carries it.
- **After the removal of loops** the replaced fluxes are no longer a uniform sample; they are a function of the others.
- **The virtual people are not patients.** Differences between them come from published standard deviations. We give the size and the direction of the effects and no p-values, because with simulated draws any difference becomes significant.
- **Phenylalanine in PKU.** The transamination and its spread are half of a published capacity, by judgement. The sum of phenylpyruvate and phenyllactate is that number again.

## 11. Repeat it

```bash
cd infant_wbm
.venv/bin/python scripts/fetch_inputs.py --only human_gem_2_2_0
.venv/bin/python -m pku_wbm.liver.build v2
.venv/bin/python scripts/run_flux_sampling.py --instance v2 --runs avg_healthy_s1 avg_pku_s1 --threads 3
poc/.venv/bin/python scripts/build_results_graph.py --part bundle --instance v2
.venv/bin/python scripts/report_human_gem_sampling.py --version v2
```

The same seed gives the same file, bit for bit, with any number of threads. The large files stay on the machine that made them; this repository holds the code, our own tables, the summaries and the notes.

## 12. Sources

Human-GEM 2.2.0 (SysBioChalmers, CC BY 4.0). HepG2 rates: SysBioChalmers/LiverCellMetabolismSimulation (MIT). Expression: Human Protein Atlas (CC BY 4.0). The source of every bound and every correction is in the two tables of `config/`.
