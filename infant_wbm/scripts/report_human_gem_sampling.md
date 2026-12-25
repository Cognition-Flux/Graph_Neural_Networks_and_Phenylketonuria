# Sampling Human-GEM: a fasting adult liver, healthy and with PKU

*{{ status() }} Every number that depends on a run is written by `scripts/report_human_gem_sampling.py` from the saved results; edit the text in `scripts/report_human_gem_sampling.md`, not here. Instance `{{ V }}`.*

## In short

- **What was done.** We drew steady-state fluxes, uniformly, from the genome-scale human network Human-GEM 2.2.0, set up as the liver of an adult after a night of fasting: healthy and with classic PKU, in an average person and in 20 virtual people. Mild PKU was sampled too, but we found no measured means for it, only ranges.
- **What comes out.** Each run gives {{ draws() }} draws of about {{ moving() }} fluxes in {{ seconds() }} with three threads, with three or four runs at a time on one desktop computer. Every run must pass the same list of checks, or it is not saved as valid.
- **What we put in for PKU.** Less PAH ({{ percent('Phe → Tyr') }} of the healthy flux), more transamination of phenylalanine ({{ times('Phe → phenylpyruvate') }} times), less tyrosine uptake ({{ percent('Tyr uptake') }}), and higher ceilings for phenylacetate. Everything else is the same in both. The value of PAH is our choice inside a published range, and the other two are our judgement.
- **What follows from it.** BH4 recycling falls as much as PAH. Tyrosine breakdown falls to {{ percent('Tyr breakdown') }}, more because of the tyrosine uptake than because of PAH. Phenylpyruvate and phenyllactate together rise {{ times('Phenylpyruvate +') }} times, as the transamination does. The balances force all three, so they are consequences of the inputs and not discoveries.
- **What does not follow.** Beyond those routes we found no change that holds for every person (section 6).
- **What it cannot do.** It does not predict fluxes that nobody measured. Leaving out one measurement at a time, the sample came within two standard deviations of the published value in {{ left_out_close() }} cases, three of them tied to each other by one balance. Read a flux that no measurement ties as what the bounds allow, not as what a liver does. The absolute size of the small fluxes, {{ small_share() }} of all, depends on the width of the windows that we chose (section 8).
- **What is delivered.** The draws of the {{ graph_runs() }} main runs, with the network, genes, proteins and compounds, as one graph ready for PyTorch Geometric.

## 1. The question

A steady state of a metabolic network is a set of fluxes that leaves no metabolite piling up (S v = 0) and respects a lower and an upper bound on every flux. The states that do so form a convex body with thousands of dimensions. Flux balance analysis picks one corner of it. Sampling describes all of it: for every reaction, which fluxes are possible and how common they are, given only the bounds. The answer therefore depends on the bounds, and most of this report is about them.

## 2. The network

{{ network_table() }}

**Corrections.** {{ corrections_text() }} Each row of `config/human_gem_corrections.csv` carries its reason and its source, and the equation is compared before the change is applied. {{ acceptance_text() }}

{{ corrections_table() }}

**Added.** Three reactions that the release lacks (glycogen phosphorylase, VLDL triglyceride made from fatty acids and glycerol 3-phosphate, and VLDL triglyceride from the fat stored in the liver) and five totals that measurements report as one number or that tie fluxes together: amino-acid uptake, ketone output, gluconeogenesis, the triglyceride of VLDL that does not come from the store, and the ATP spent above 45 % of ATP synthase.

**Genes.** A reaction is closed when its gene rule is false without the genes that liver expresses below 1 nTPM (Human Protein Atlas). ATP synthase and cytochrome oxidase stay open, because their rules ask for isoforms of other tissues.

## 3. The bounds of the fasting liver

The liver weighs 1,500 g, 27 % of it dry, in a person of 70 kg. Fluxes are per gram of dry liver and hour (gDW/h). The table lists the fluxes that are held near a published value. We find the feasible state nearest to all the published means at once, for all the conditions of a person together, so that a flux that healthy and PKU share gets one value. Then we let each flux move within ±0.1 of its published standard deviation around it. "Moved" says how far, in standard deviations, the nearest feasible value lies from the published mean.

{{ inputs_table() }}

Every other exchange has a ceiling. Where nobody has measured one, it is 25 % of the hepatic blood flow times the plasma concentration. Exchanges without a ceiling of their own are closed, and so is growth. The sources of all {{ bounds_rows() }} rows are in `config/liver_fasting_bounds.csv`; for most articles we read only the abstract.

{{ differences_text() }}

**PAH in PKU is our reading of a range.** One study gives 0.13 to 0.95 µmol/kg/h for the whole body in classic PKU ([PMID 9637722](https://pubmed.ncbi.nlm.nih.gov/9637722/)). We keep 0.95 as the upper end, take 37 % of 0.13, the share of the liver, as the lower one, and hold the flux near 0.4 ± 0.2, our choice inside that range. With 37 % on both ends the middle would be 0.2, so this PKU liver may carry about twice the PAH of that study. Another study gives 4.8 ± 2.2 for the whole body ([PMID 2365821](https://pubmed.ncbi.nlm.nih.gov/2365821/)); 37 % of it is the variant of section 8. No variant covers the lower side.

**Virtual people.** Twenty people, `p00` to `p19`, each healthy and with classic PKU. The measured fluxes of each person are drawn from the published means and standard deviations (normal, cut at ±2 and at the range of the table), with the same draw for both conditions. They are draws from published spreads, not patients. {{ moved_people_text() }}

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

{{ figure('convergence', 'Convergence of every run', 'Convergence of all runs. Each dot is one run; the dashed lines are the limits a run must respect.') }}

## 6. Healthy against PKU

### The average person

Medians, with the range from the 5th to the 95th percentile, in µmol per gram of dry liver and hour.

{{ phe_table() }}

Read the last column first. Mild PKU has wide ranges instead of measured means, and uniform draws gather at one end of them, so its column shows what those ranges give and not a prediction for a patient.

{{ causes_text() }}

{{ splits_text() }}

{{ reach_text() }}

### Between people

{{ people_text() }}

{{ people_table() }}

{{ figure('phe_block', 'Phenylalanine and tyrosine fluxes of 20 virtual people', 'Mean flux of each virtual person, healthy and with classic PKU, joined by a line. Above each panel, where the difference comes from.') }}

{{ figure('effects', 'Reactions that change most between healthy and PKU', 'The changes of 10 % or more that have the same direction in everybody, apart from the fluxes whose bounds differ. One reaction stands for each group of coupled reactions. They all follow from the inputs.') }}

## 7. Tests against measurements

**HepG2 cells.** {{ hepg2_text() }} The ceiling on oxygen uptake (0.5 mmol/gDW/h) is assumed.

**One flux left out.** {{ prediction_text() }}

{{ prediction_table() }}

{{ figure('left_out', 'Measured fluxes against sampling without them', 'Each measured flux next to what the network and the other bounds allow when that measurement is left out.') }}

The fluxes left out are not fully blind. Ranges of related fluxes stay: glucose is tied by gluconeogenesis and by the glycogen used, and 3-hydroxybutanoate by the ketone total. The ceilings of oxygen (8.8 mM in blood) and of fatty acids (600 µM) are textbook values without an article behind them.

**Inborn errors.** {{ inborn_text() }}

## 8. How much depends on our choices?

{{ sensitivity_text() }}

{{ sensitivity_table() }}

**The size of the small fluxes is our choice.** Each cell of the next table gives the median ratio to the base run and, in brackets, the share of reactions that differ by more than 10 %. Fluxes are grouped by their mean in the base run; the groups leave out means under 0.001 µmol/gDW/h and fluxes that turn round.

{{ size_table() }}

When the windows around the measurements are five times wider, the small fluxes all grow by about the same factor, {{ wide_factor() }}. They are {{ small_share() }} of the reactions, and they share what the measurements leave free, so the width of the window sets how much there is to share. Compare small fluxes with each other, or between conditions with the same window, and do not read their absolute size. The large fluxes keep theirs better: their median barely moves, although many of them differ by more than 10 %. Tyrosine breakdown and BH4 recycling stay within a few per cent, as the table before shows. The two acids do not: with the wide window even their sum in PKU changes by {{ acids_wide() }}, because the draws may then use less transamination.

{{ altpku_text() }}

**The split between phenylpyruvate and phenyllactate is not robust.** One reaction (MAR09936) turns phenylpyruvate into phenyllactate with cytosolic NADH, so the split follows the supply of NADH, which the bounds barely fix. It turned round between our own two instances (last rows of the first table). We looked for the cause by taking the changes back one at a time in the average PKU liver (mean output in µmol/gDW/h; {{ split_note() }}). It is not the corrections but the fat store: without it the liver must make the triglyceride of VLDL anew, and the glycerol 3-phosphate for that takes cytosolic NADH too. Use the sum.

{{ split_table() }}

## 9. The graph

{{ graph_text() }}

{{ graph_nodes() }}

{{ graph_table() }}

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

{{ learning_text() }}

## 10. Limits

- **The model is one organ of an adult after a night of fasting.** It says nothing about infants, about the brain, or about a fed state.
- **The bounds are not all measurements of the liver alone.** The oxygen figure includes the gut, and many ceilings are the 25 % rule of section 3.
- **VLDL.** {{ vldl_text() }}
- **Stored fat.** The fat of VLDL may come from the fat already stored in the liver (`LIV_VSTORE`). That store is not a compound of the network, so this one reaction does not balance carbon. In the average person it supplies {{ store_share() }} of the fat of VLDL, because the measured uptake of fatty acids leaves little for new triglyceride once ketones and oxygen are met.
- **Uniform is an assumption.** It says that nothing beyond the bounds is known. A cell need not visit its possible states equally often.
- **The capped runs keep their loops.** In the two runs with a cap on the total flux, no loop is removed, so fluxes inside loops are large. Their balance error, stored with 32 bits, reaches {{ capped_balance() }} mmol/gDW/h; the check of the graph accepts it because it is under 1e-7 of the flux through the metabolite.
- **Net transport only.** When a metabolite can cross a membrane through several carriers, the data cannot say which one carries it.
- **After the removal of loops** the replaced fluxes are no longer a uniform sample; they are a function of the others.
- **The virtual people are not patients.** Differences between them come from published standard deviations. We give the size and the direction of the effects and no p-values, because with simulated draws any difference becomes significant.
- **Phenylalanine in PKU.** The transamination and its spread are half of a published capacity, by judgement. The sum of phenylpyruvate and phenyllactate is that number again.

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
