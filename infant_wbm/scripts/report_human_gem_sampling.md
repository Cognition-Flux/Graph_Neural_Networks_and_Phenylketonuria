# Sampling Human-GEM: a fasting adult liver, healthy and with PKU

*{{ status() }} Every number that depends on a run is written by `scripts/report_human_gem_sampling.py` from the saved results; edit the text in `scripts/report_human_gem_sampling.md`, not here. Instance `{{ V }}`.*

## In short

- **What was done.** We drew steady-state fluxes, uniformly, from the genome-scale human network Human-GEM 2.2.0, set up as the liver of an adult after a night of fasting: healthy, with mild PKU and with classic PKU.
- **What comes out.** Each run gives {{ draws() }} draws of about {{ moving() }} fluxes in {{ seconds() }} of computing with three threads. Every run must pass the same list of checks, or it is not saved as valid.
- **What PKU changes, beyond what we put in.** Tyrosine breakdown falls to {{ percent('MAR06772') }} of the healthy flux and BH4 recycling with NADH to {{ percent('MAR03925') }}. Phenylpyruvate and phenyllactate output together are {{ times_ketoacids() }} times the healthy flux. These follow from the inputs: BH4 recycling follows PAH, and the two acids follow a transamination that we set {{ times('MAR06725') }} times higher. How the two acids share that flux is not a finding (section 8).
- **What we put in.** The fluxes of PAH, of phenylalanine transamination and of tyrosine uptake are inputs in both conditions, and partly a judgement in PKU. Their difference between healthy and PKU is not a finding.
- **What is delivered.** All draws, with the network, genes, proteins and compounds, as one graph ready for PyTorch Geometric.

## 1. The question

A steady state of a metabolic network is a set of fluxes that leaves no metabolite piling up (S v = 0) and respects a lower and an upper bound on every flux. The states that do so form a convex body with thousands of dimensions. Flux balance analysis picks one corner of it. Sampling describes all of it: for every reaction, which fluxes are possible and how common they are, given only the bounds. The answer therefore depends on the bounds, and most of this report is about them.

## 2. The network

{{ network_table() }}

**Corrections.** {{ corrections_text() }} Each row of `config/human_gem_corrections.csv` carries its reason and its source, and the equation is compared before the change is applied. {{ acceptance_text() }}

{{ corrections_table() }}

**Added.** Three reactions that the release lacks (glycogen phosphorylase, VLDL triglyceride made from fatty acids and glycerol 3-phosphate, and VLDL triglyceride from the fat stored in the liver) and four totals that measurements report as one number: amino-acid uptake, ketone output, gluconeogenesis, and the ATP spent above 45 % of ATP synthase.

**Genes.** A reaction is closed when its gene rule is false without the genes that liver expresses below 1 nTPM (Human Protein Atlas). ATP synthase and cytochrome oxidase stay open, because their rules ask for isoforms of other tissues.

## 3. The bounds of the fasting liver

The liver weighs 1,500 g, 27 % of it dry, in a person of 70 kg. Fluxes are per gram of dry liver and hour (gDW/h). The table lists the fluxes that are held near a published value. We find the feasible state nearest to all the published means at once, then let each flux move within ±0.1 of its published standard deviation around it. "Moved" says how far, in standard deviations, the nearest feasible value lies from the published mean.

{{ inputs_table() }}

Every other exchange has a ceiling. Where nobody has measured one, it is 25 % of the hepatic blood flow times the plasma concentration. Exchanges without a ceiling of their own are closed, and so is growth. The sources of all {{ bounds_rows() }} rows are in `config/liver_fasting_bounds.csv`; for most articles we read only the abstract.

**PKU.** Classic PKU differs from healthy in four places: the flux of PAH, the transamination of phenylalanine, the uptake of tyrosine, and the uptake of phenylalanine, which is held near its measured mean only in the healthy liver and has a wide range in PKU.

**Virtual people.** Twenty people, `p00` to `p19`, each healthy and with classic PKU. The measured fluxes of each person are drawn from the published means and standard deviations (normal, cut at ±2), with the same draw for both conditions. They are draws from published spreads, not patients. {{ moved_people_text() }}

## 4. The sampler

1. **Preparation.** Two linear programs find the fluxes that are always zero. Proportional fluxes are merged. The dimension of the body, and that the zero fluxes are truly zero, are proved in exact rational arithmetic in every run.
2. **Walk.** Coordinate hit-and-run: pick one free flux, compute how far it can move before some bound stops it, and jump to a uniform point of that stretch. Written in dense coordinates, each move would touch thousands of fluxes. We use 12 sparse bases, chosen in a short pilot so that the dependent fluxes have the most room, then frozen; a move touches only a few fluxes. The law that the walk converges to is uniform in net flux.
3. **Chains.** 64 chains. Half start at the centre of the body and half next to vertices, and both halves must agree.
4. **Loops.** {{ loops_text() }} In every draw their fluxes are replaced by the smallest ones that carry the same net conversion. The uniform draws from before this step are kept too.

**Credit.** The idea of choosing by slack in a pilot run, freezing, and mixing several bases comes from network tomography: [Hazelton 2015](https://arxiv.org/abs/1501.02514) and [Hazelton, McVeagh and van Brunt 2021](https://doi.org/10.1093/biomet/asaa083). The exchange rule for the bases is that of [Schork and Gondzio 2020](https://doi.org/10.1007/s12532-020-00181-8). Coordinate hit-and-run for metabolic networks is due to [Haraldsdóttir and others 2017](https://doi.org/10.1093/bioinformatics/btx052), who round the body first. We found no earlier use of frozen sparse bases on a metabolic network. The literature is in `research_notes/Sampling Human-GEM/`.

## 5. Can the draws be trusted?

{{ checks_table() }}

{{ convergence_text() }} R̂ compares the chains with each other; at 1.00 they cannot be told apart. The effective draws say how many independent draws the correlated ones are worth. These checks can expose a bad sample; they cannot prove a good one. What is proved is that the target law is uniform and which dimension it has.

**A defect that the usual checks did not see.** The first version of the sampler took its directions in the same order in every sweep. Every single flux passed, but a test with known moments gave a wrong answer: the slack that one move leaves is taken by the next flux of the list, so sums over many fluxes mixed far more slowly than any flux alone (R̂ up to 1.015). Now every sweep has its own random order, and 13 such sums are checked in every run. All results here come from the corrected version.

{{ replicates_text() }}

## 6. Healthy against PKU

### The average person

Medians, with the range from the 5th to the 95th percentile, in µmol per gram of dry liver and hour.

{{ phe_table() }}

Read the last column first. An input shows what we assumed. A result follows from the inputs, the network and the other bounds.

### Between people

{{ people_text() }}

{{ people_table() }}

## 7. Tests against measurements

**HepG2 cells.** The measured growth and 23 measured exchanges of HepG2 cells force PAH to carry between {{ hepg2_range() }} µmol/gDW/h, although the model is told nothing about PAH. The ceiling on oxygen uptake (0.5 mmol/gDW/h) is assumed.

**One flux left out.** {{ prediction_text() }}

{{ prediction_table() }}

The fluxes left out are not fully blind. Ranges of related fluxes stay: glucose is tied by gluconeogenesis and by the glycogen used, and 3-hydroxybutanoate by the ketone total. The ceilings of oxygen (8.8 mM in blood) and of fatty acids (600 µM) are textbook values without an article behind them.

**Inborn errors.** {{ inborn_text() }}

## 8. How much depends on our choices?

{{ sensitivity_text() }}

{{ sensitivity_table() }}

**The split between phenylpyruvate and phenyllactate is not robust.** One reaction (MAR09936) turns phenylpyruvate into phenyllactate with cytosolic NADH, so the split follows the supply of NADH, which the bounds barely fix. It turned round between our own two instances (last rows of the table). We looked for the cause by taking the changes back one at a time in the average PKU liver (mean output in µmol/gDW/h). It is not the corrections but the fat store: without it the liver must make the triglyceride of VLDL anew, and the glycerol 3-phosphate for that takes cytosolic NADH too. Use the sum.

{{ split_table() }}

## 9. The graph

{{ graph_text() }}

{{ graph_table() }}

{{ learning_text() }}

## 10. Limits

- **The bounds are not all measurements of the liver alone.** The oxygen figure includes the gut, and many ceilings are the 25 % rule of section 3.
- **VLDL.** In the average person the published secretion of VLDL cannot be reached; the nearest feasible value lies {{ moved('MAR09049') }} standard deviations below the mean. The missing part is the cholesterol and phospholipid of the particle: with ten times the cholesterol uptake the gap almost closes, but we have no source for the cholesterol that returns to the liver in lipoproteins.
- **Stored fat.** Part of the VLDL fat comes from the fat already stored in the liver (`LIV_VSTORE`). That store is not a compound of the network, so this one reaction does not balance carbon. It supplies {{ store_share() }} of the VLDL fat in the average person, because the measured uptake of fatty acids leaves little for new triglyceride once ketones and oxygen are met.
- **Uniform is an assumption.** It says that nothing beyond the bounds is known. A cell need not visit its possible states equally often.
- **Net transport only.** When a metabolite can cross a membrane through several carriers, the data cannot say which one carries it.
- **After the removal of loops** the replaced fluxes are no longer a uniform sample; they are a function of the others.
- **The virtual people are not patients.** Differences between them come from published standard deviations. We give the size and the direction of the effects and no p-values, because with simulated draws any difference becomes significant.
- **Phenylalanine in PKU.** The transamination and its spread in PKU are half of a published figure, by judgement. The sum of phenylpyruvate and phenyllactate scales with it.

## 11. Repeat it

```bash
cd infant_wbm
.venv/bin/python scripts/fetch_inputs.py --only human_gem_2_2_0
.venv/bin/python -m pku_wbm.liver.build {{ V }}
.venv/bin/python scripts/run_flux_sampling.py --instance {{ V }} --runs avg_healthy_s1 avg_pku_s1 --threads 3
poc/.venv/bin/python scripts/build_results_graph.py --part bundle --instance {{ V }}
.venv/bin/python scripts/report_human_gem_sampling.py --version {{ V }}
```

The same seed gives the same file, bit for bit, with any number of threads. The large files stay on the machine that made them; this repository holds the code, our own tables, the summaries and the notes.

## 12. Sources

Human-GEM 2.2.0 (SysBioChalmers, CC BY 4.0). HepG2 rates: SysBioChalmers/LiverCellMetabolismSimulation (MIT). Expression: Human Protein Atlas (CC BY 4.0). The source of every bound and every correction is in the two tables of `config/`.
