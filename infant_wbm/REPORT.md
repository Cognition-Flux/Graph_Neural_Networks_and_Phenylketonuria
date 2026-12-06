# PKU in infant whole-body models: first-pass results

**Status: first pass.** The aim of this pass is an end-to-end result that is reasonable and credible. Full rigour
is the second pass (`docs/roadmap.md`). Every number below was computed by the code in this folder with HiGHS and
SciPy; nothing was run in MATLAB. Section 7 lists what is weak, and section 8 what was left out on purpose.

Source study: Zaunseder et al., *Cell Metab* 36:1882 (2024), infant whole-body models (infant-WBMs) for days 1–180.

## 1. Summary

1. **The Python port reproduces the authors' PKU results on their own network.** The rebuilt day models equal the
   published ones to 3e-16. Of 59 stored values recomputed here, 58 agree within 2.3e-4 relative (♀ day 1, ♂ day 1,
   7 diet arms). The exception is a stored value that cannot be an optimum of the authors' own LP (3.2).
2. **The headline numbers are set by the protocol, not by biology.** Phe +300 % follows from the rule that the
   healthy model carries 75 % of the maximal PAH flux; the Tyr change follows from two bounds (3.5).
3. **New: days 90 and 180 with each day's own model.** The direction holds (Phe up, Tyr down) and the size shrinks
   with age: Phe +299 %, +296 %, +226 %; Tyr −91 %, −83 %, −73 % on days 1, 90 and 180 (3.4).
4. **The result survives the move to Human-GEM terms.** Model v0 gives the same table within 0.51 %, also for seven
   phenylketone and Tyr-side markers, with PAH kept only in liver, kidney and gallbladder (4.3).
5. **Clinical layer: tolerance and blood Phe by genotype and age.** Classic PKU tolerates 70, 42 and 31 mg Phe/kg/day
   at 1, 3 and 6 months in the model. Five of seven held-out checks pass; both wash-out checks fail (5.1).
6. **Residual activity is linear in the whole-body protocol:** +213 %, +265 % and +299 % for r = 0.289, 0.116 and
   0. The steep clinical dependence on r appears only in the clinical layer (6.1).
7. **Not obtained in this pass:** Tyr in the knockout for the male model and for the two
   microbiome-study models, the male days table, 7 male markers, and Human-GEM v0 without PAH gating. In each case
   an LP ran into its time limit.
8. **HiGHS is the limit.** Several LPs did not finish in 40–60 minutes (section 7). The Gurobi licence is the
   next enabling step, also for the planned Human-GEM build.

## 2. What was run

| Part | Network | Cases | Solver |
|---|---|---|---|
| Faithful port of the authors' PKU protocol | the authors' Recon3D/Harvey infant models, rebuilt by `build/day_model.py` | day 1 ♀ (Phe, Tyr) and ♂ (30 newborn-screening markers); 7 diet arms ♀; days 1/90/180 ♀ | HiGHS 1.16.1 |
| Human-GEM model v0 | the same models re-expressed in Human-GEM v2.1.1 terms | day 1 ♀: Phe, Tyr and 7 further PKU markers; a direction check | HiGHS |
| Lite upgrades | the authors' network | residual PAH activity (day 1 ♀); the microbiome study's setup on 2 of its models | HiGHS |
| Clinical layer | a whole-body Phe/Tyr model in time, not coupled to the whole-body models yet | healthy, mild and classic PKU, 13 genotypes, days 0–180, 300 Monte Carlo draws | SciPy |

The protocol, in one paragraph. The gene knockout closes every reaction whose rule needs PAH. For each blood
metabolite a demand reaction is added and its flux maximised twice: in the knockout model, and in a "healthy" model
that is forced to carry at least 75 % of the largest possible summed PAH flux z. The reported change is
(knockout − healthy) / healthy. Before that, the diet's Phe lower bound is set to −10 mmol/day and, on day 1, the
Tyr lower bound to −1.5 mmol/day.

## 3. The paper's protocol on the authors' network

### 3.1 The rebuilt models are the authors' models

| Check | Result |
|---|---|
| Day models rebuilt by the port against the 180 published female day models | same stoichiometry and coupling; every bound within 2.8e-16 relative |
| The authors' 360 stored flux vectors (180 days × 2 sexes) in the rebuilt models | all feasible: bounds ≤ 3.0e-6, \|Sv\| ≤ 1.5e-6, coupling rows ≤ 8.2e-7 (scaled) |
| Largest daily growth factor, day 1 | ♀ 1.007563 (authors 1.0076); ♂ 1.009211 after the diet overrides |

### 3.2 Day 1

Maximal blood demand fluxes in mmol/day, healthy → PKU.

| Case | Marker | Authors' stored | Port | Change in the port |
|---|---|---|---|---|
| ♀ day 1, 2 markers | Phe | 2.234 → 8.2444 | 2.2340 → 8.9148 | +299.1 % |
| ♀ day 1, 2 markers | Tyr | 9.7316 → 0.84526 | 9.7317 → 0.84527 | −91.3 % |
| ♂ day 1, 30 markers | Phe | 1.9866 → 7.9465 | 1.9866 → 7.9465 | +300.0 % |
| ♂ day 1, 30 markers | Tyr | 8.1828 → 0.23655 | 8.1828 → not solved | (authors: −97.1 %) |

The male table has 30 markers:
- 19 were solved in both states and agree with the authors' stored values within 1e-6 relative;
- 3 have the healthy value only (Tyr, homocitrulline, D-ornithine), which agrees within 1.6e-4;
- octenoylcarnitine is absent from the model, in the authors' table too;
- 7 were not solved in this pass: isovalerylcarnitine ran into the 60-minute limit in both states, and
  glutarylcarnitine, methionine, proline, threonine, tryptophan and valine were stopped before they finished.

Two male knockout LPs did not finish with HiGHS: PKU Tyr (dual simplex 50 minutes, primal simplex 25 minutes) and
the knockout's max v_Whole (dual simplex 60 minutes, interior point 50 minutes); see register D9. The male model's
whole-body lower bound of 1 leaves little slack once Tyr comes from the diet alone.

One stored value does not match: the authors' female PKU Phe of 8.2444. It cannot be an optimum of their own LP,
because adding marker demands can only raise a maximum, and their 1-marker diet runs give 8.9146 and their 29-marker
run 8.936 at the same intake. The port's 8.9148 lies between those two, as it must (register B13).

![Day-1 markers](docs/figures/port_markers_day1.png)

### 3.3 Diet arms (female, day 1)

The code multiplies the diet's Phe lower bound of −10 mmol/day, or the Tyr bound of −1.5, by (1 + p)
(discrepancy register B5). Values are maximal blood demand fluxes in mmol/day, healthy → PKU.

| Arm | Allowed intake (mmol/day) | Authors' stored | Port |
|---|---|---|---|
| Phe −25 % | 7.5 | 1.609 → 6.4146 | 1.609 → 6.4148 |
| Phe −50 % | 5 | 0.984 → 3.9147 | 0.984 → 3.9148 |
| Phe −60 % | 4 | 0.734 → 2.9148 | 0.734 → 2.9148 |
| Phe −75 % | 2.5 | 0.35378 → 1.4147 | 0.3537 → 1.4148 |
| Tyr +10 % | 1.65 | 9.8816 → 0.99527 | 9.8817 → 0.99527 |
| Tyr +20 % | 1.8 | 10.0317 → 1.1453 | 10.0317 → 1.1453 |
| Tyr +25 % | 1.875 | 10.1067 → 1.2203 | 10.1067 → 1.2203 |

All 14 values agree within 2.3e-4 relative.

![Diet arms](docs/figures/port_diet_arms.png)

The arms are straight lines, which is the protocol again. PKU Phe = 8.9148 − 10·|p|: every mmol removed from the
allowed intake is a mmol less in the blood demand. A Tyr supplement of 1.5·p mmol/day raises healthy and PKU Tyr by
exactly that amount. The paper's reading that a Phe cut of about 60 % brings PKU close to the healthy value follows
from the 75 % rule and the −10 bound: 8.9148 − 10·|p| meets the healthy 2.234 at |p| = 0.67.

### 3.4 Days 1, 90 and 180

Each timepoint uses the model built for that day. The authors' driver builds the models of days 1, 2 and 3 instead
(register B2), and the paper's Table 2 shows only arrows for days 90 and 180, so the numbers below are new. Female
infant, maximal blood demand fluxes in mmol/day.

| Day | z (max Σ PAH) | Phe: healthy → PKU | Change | Tyr: healthy → PKU | Change | Knockout max v_Whole |
|---|---|---|---|---|---|---|
| 1 | 8.9360 | 2.2340 → 8.9148 | +299 % | 9.7317 → 0.84527 | −91 % | 1.00756 |
| 90 | 8.2517 | 2.0216 → 8.0137 | +296 % | 8.7469 → 1.4641 | −83 % | 1.04547 |
| 180 | 8.1304 | 1.9613 → 6.3947 | +226 % | 6.3142 → 1.7347 | −73 % | not solved (40-minute limit) |

![Days 1, 90 and 180](docs/figures/port_days.png)

- **The direction holds at every age** (Phe up, Tyr down), as the paper's arrows say.
- **The size shrinks with age.** On day 180 the knockout releases 1.74 mmol/day less Phe than z, so the rise is
  +226 %, not the +300 % of the 75 % rule. The Tyr fall shrinks too; part of that is the driver, which sets the
  diet Tyr bound to −1.5 only on timepoint 1. Why the day-180 knockout holds Phe back was not analysed.
- **Growth on day 90.** The knockout's largest growth factor is 1.045, against 1.0044 under the paper's diet. Under
  the paper's diet the day-90 model is limited by its Phe window (2.4–3.6 mmol/day); the protocol's bound of
  −10 mmol/day lifts that limit.
- **Not solved.** The setup's growth LP for days 90 and 180 did not finish and was skipped; its bound changes no
  optimum (register D8). The male days table was not run, because the male knockout LPs do not finish (3.2).

### 3.5 How to read these numbers

Two properties of the protocol set most of the day-1 values, and neither is biology.

- **Phe +300 % is fixed by the 75 % rule.** If all of the Phe supply S can pass through PAH, the healthy model keeps
  (1 − 0.75)·S for the blood demand and the knockout keeps S, so knockout / healthy = 4. The port shows it to 7
  digits: healthy Phe = z − lb(D), with lb(D) the 75 % bound. Day 180 is the first case where the knockout cannot
  release all of S (3.4).
- **The Tyr change is set by two bounds.** Healthy Tyr ≈ z + T0 and knockout Tyr = T0, where T0 comes from the diet
  Tyr lower bound (−1.5) and the lower bound on the whole-body reaction (0.5 for girls, 1 for boys). That is why the
  sexes differ (−91 % for girls; the authors' −97 % for boys).

The Phe economy of the models is not physiological either (discrepancy register A13). The diet forces 2.4–3.6 mmol
Phe per day on every day (124–186 mg/kg/day on day 1), while day-1 milk holds 0.34 mmol; the female day-1 model is
infeasible below 3.01 mmol/day. So this protocol tests the implementation; clinical statements come from section 5.

## 4. Human-GEM model v0

### 4.1 What v0 is

v0 keeps the authors' whole-body structure (organs, biofluids, exchange and transport reactions, coupling, bounds)
and re-expresses the organ content in Human-GEM v2.1.1 terms (`build/translate.py`):

- metabolites take Human-GEM IDs, and rows that Human-GEM treats as one metabolite are merged;
- gene rules are converted from Entrez to Ensembl;
- where the two networks differ only in protons, the reaction takes Human-GEM's stoichiometry;
- PAH is kept only in organs where the Human Protein Atlas shows expression (nTPM ≥ 10).

This is not the build that was planned (organ content rebuilt from infant expression with ftINIT). That build needs
the Gurobi licence and is the first item of pass 2. v0 answers a narrower question: does the result survive the
change of namespace, the merged metabolites and the removal of PAH from organs that do not express it?

### 4.2 Translation statistics (female, day 1)

| Item | Count |
|---|---|
| Metabolite rows | 60,436 → 60,331 (105 merged groups) |
| Rows with a Human-GEM metabolite ID | 58,080 (2,151 of 2,392 distinct metabolites mapped) |
| Organ reactions | 55,554 |
| … identical to their Human-GEM counterpart | 47,216 (85 %) |
| … differing only in protons (Human-GEM version taken) | 495 |
| … differing otherwise (kept as they are) | 3,256 |
| … without a Human-GEM counterpart (kept) | 4,587 |
| Whole-body layer reactions (kept) | 30,108 |
| Genes | 1,930 Ensembl IDs; 22 Entrez IDs not converted |
| Direction differences | 5,487 reversible here but irreversible in Human-GEM; 2,038 the other way; 294 opposite |

Taking Human-GEM's stoichiometry for all 1,196 reactions where it could replace the authors' version makes the day
model infeasible, so v0 takes only the proton fixes. Finding which replacements break growth is pass-2 work.

PAH after gating (nTPM: liver 1,317, kidney 464, gallbladder 75): kept in liver, kidney and gallbladder (4
reactions); closed in brain, adipocytes, retina, thyroid gland, stomach and ovary (6 reactions).

### 4.3 PKU markers on both networks (female, day 1)

Maximal blood demand fluxes in mmol/day, healthy → PKU. Both networks have z = 8.9360 and the same largest growth
factor, 1.007563.

| Marker | Port (authors' network) | Human-GEM v0, PAH only where expressed | Change in v0 |
|---|---|---|---|
| Phenylalanine | 2.2340 → 8.9148 | 2.2340 → 8.9360 | +300 % |
| Phenylpyruvate | 2.2340 → 8.9154 | 2.2340 → 8.9360 | +300 % |
| Phenyllactate | 2.2340 → 8.9152 | 2.2340 → 8.9360 | +300 % |
| Phenylacetate | 2.2340 → 8.9153 | 2.2340 → 8.9360 | +300 % |
| 2-Hydroxyphenylacetate | 2.2340 → 8.9130 | 2.2340 → 8.9360 | +300 % |
| Phenylacetylglutamine | 2.2340 → 8.9129 | 2.2340 → 8.9360 | +300 % |
| Tyrosine | 9.7317 → 0.84527 | 9.7813 → 0.84538 | −91 % |
| 4-Hydroxyphenyllactate | 9.7326 → 0.84527 | 9.7813 → 0.84537 | −91 % |
| 4-Hydroxyphenylacetate | 3.4902 → 1.9141 | 3.4902 → 1.9184 | −45 % |

![PKU markers on both networks](docs/figures/humangem_markers.png)

- **The result survives the translation.** No value differs by more than 0.51 % between the two networks (largest:
  healthy Tyr, 9.7813 against 9.7317).
- **The direction is the clinical one:** Phe and the phenylketones rise, Tyr and its products fall.
- **The phenylketones add no information in this metric.** Each has the same maximal demand as Phe, because nothing
  limits the conversion of Phe into them. The same holds for 4-hydroxyphenyllactate and Tyr.
- **In v0 the PKU value of Phe equals z;** in the port 0.02 mmol/day stays behind. Which change removes that gap
  (merged metabolites, proton fixes or PAH gating) is not traced. The run that would tell,
  v0 with PAH in all ten original organs, did not finish: its first LP (max Σ PAH) ran into the 60-minute limit,
  while the gated model solves the same LP in about a minute. Why the ungated model is so much harder is open.

Direction check. Taking Human-GEM's irreversibility for the reactions of the Phe, Tyr and BH4 routes closes one
direction of 22 reactions (`--directions humangem-phe`). The model grows as before (1.007563) and the table is
unchanged: Phe 2.2340 → 8.9360, Tyr 9.7813 → 0.84537.

## 5. Clinical layer

The whole-body protocol cannot say what a child's blood Phe is or how much Phe the child tolerates. This layer can,
at first-pass quality. It is one well-mixed pool of Phe and one of Tyr per kg body weight
(`analysis/dynamics.py`): intake from breast milk, loss to protein accretion (from weight gain and body composition,
not from the whole-body models' recycled growth), PAH with substrate activation scaled by the residual activity r,
transamination, urine. Genotype enters as r (`analysis/genotype.py`, from the BIOPKU tables).

### 5.1 Fit and held-out checks

Four parameters were fitted to the normal Phe and Tyr ranges and to the untreated rise in classic PKU: PAH capacity
14,842 µmol/kg/day, Tyr clearance 7.15 L/kg/day, transamination capacity 448 µmol/kg/day, distribution volume
0.70 L/kg. Seven quantities were never used in the fit:

| Held-out check | Model | Target | Result |
|---|---|---|---|
| Classic-PKU Phe tolerance, mean of days 1–90 | 58.4 mg/kg/day | 55 | pass |
| Classic-PKU Phe tolerance at 12 months | 26.1 mg/kg/day | 27 | pass |
| Classic-PKU Phe tolerance at 6 months | 234 mg/day | about 200 | pass |
| PAH-null blood Phe after a 72-h load of 180 mg/kg/day | 2,896 µmol/L | 1,818–6,060 | pass |
| Time inside 120–360 µmol/L under dose titration, classic | 0.84 of days | ≥ 0.8 (our own bar) | pass |
| Wash-out on Phe-free feeds, classic | 1.7 days | 7 ± 2 | **fail** |
| Wash-out on Phe-free feeds, mild | 0.2 days | 4 ± 2 | **fail** |

The model clears Phe 3–4 times too fast once intake stops. A single pool has no slow tissue or protein-turnover
store that keeps feeding Phe into blood; that needs a second compartment.

### 5.2 Blood Phe and Tyr in the first six months

![Blood Phe and Tyr](docs/figures/clinical_blood_phe_tyr.png)

Healthy Phe peaks near 105 µmol/L in the first week (read from the curve) and is 69 µmol/L from day 90. Untreated
classic PKU reaches 1,321 µmol/L on day 7 and settles near 940 µmol/L; mild PKU (r = 0.116) settles near
220 µmol/L. With dose titration, classic PKU stays inside 120–360 µmol/L on 84 % of days. The dip of the untreated
curve to 433 µmol/L on day 30 is probably a model artefact (milk intake per kg falls while the accretion term is
still high); we know of no clinical counterpart.

### 5.3 Phe tolerance by residual activity and age

![Phe tolerance](docs/figures/clinical_phe_tolerance.png)

Phe intake that holds blood Phe at 360 µmol/L, female infant, mg/kg/day (5th–95th percentile of 300 Monte Carlo
draws in brackets):

| Phenotype | 1 month | 3 months | 6 months |
|---|---|---|---|
| Classic (r = 0) | 69.8 (59–93) | 41.9 (33–64) | 31.0 (22–52) |
| Mild (r = 0.116) | 122 | 94 | 83 |
| Mild hyperphenylalaninaemia (r = 0.289) | 200 | 172 | 161 |
| Phe in full breast milk, for comparison | 74.2 | 61.7 | 51.9 |

Male values differ by less than 5 mg/kg/day.

### 5.4 Genotypes

![Tolerance by genotype](docs/figures/clinical_genotype_tolerance.png)

Two routes from genotype to r were compared on 79 BIOPKU variants with a known phenotype class. Taking the in-vitro
activity of the two alleles as it is puts 57 % of them in the right class (classic 63 %, mild 29 %, MHP 63 %); the
best single rescaling reaches 63 %. The published genotype–phenotype value (GPV) is the better input. Even with it
the layer is too lenient near the classic end: genotypes with GPV 1.5–2.1, classic PKU in the clinic, come out at or
above the Phe of full breast milk at 3 months, which would mean no diet.

## 6. Lite upgrades on the whole-body models

### 6.1 Residual PAH activity in the protocol (female, day 1)

The protocol has two states, healthy and knockout. A patient with residual activity r was modelled as a model forced
to carry at least 0.75·r of the largest PAH flux (`run_iem.py --min-frac`), with r taken from the clinical layer.

| State | Forced PAH flux (mmol/day) | Max blood Phe demand (mmol/day) | Change against healthy |
|---|---|---|---|
| Healthy (r = 1) | 6.702 | 2.2340 | — |
| Mild hyperphenylalaninaemia (r = 0.289) | 1.938 | 6.9966 | +213 % |
| Mild PKU (r = 0.116) | 0.778 | 8.1447 | +265 % |
| Classic PKU (r = 0, knockout) | 0 | 8.9148 | +299 % |

The values follow (1 − 0.75·r) / 0.25 within 0.3 %: the metric is linear in r and has no kinetics, so it cannot
show the steep rise of blood Phe at low residual activity that section 5 shows. Max Tyr demand is 9.7317 for every
r > 0, because the Tyr maximum uses the full PAH flux whatever the forced minimum is.

### 6.2 Direction check against Human-GEM

See 4.3: closing one direction of the 22 Phe, Tyr and BH4 reactions that Human-GEM has as irreversible changes
neither growth nor the table.

### 6.3 Gut microbiome: a first look

The follow-up study (Moghimi et al., *Microbiome* 14:263, 2026) joins the day-2 infant models with gut-community
models. Its setup (v_Whole fixed at 1, Phe bound −10, Tyr bound −1.5, one marker per analysis) was run on two of its
published female models: the germ-free day-2 model, and the host–community model of sample ERR525691
(134,444 × 164,997, with 220,353 coupling rows).

| Model | z (max Σ PAH) | Phe: healthy → PKU | Tyr: healthy → PKU |
|---|---|---|---|
| Germ-free | 7.8720 | 1.9680 → 7.8720 | 8.0625 → not solved (40-minute limit) |
| With the gut community | 7.8720 | 1.9680 → 7.8720 | 8.0625 → not solved (solver stopped without a status) |

- The protocol runs on a model of this size: six of its eight LPs solved in 93–127 s each, the healthy Tyr LP in
  9 minutes.
- For this sample the community changes neither z, Phe, nor healthy Tyr.
- Tyr in the knockout, the quantity the microbiome study is about, was not obtained on either model. With v_Whole
  held at 1 and Tyr coming from the diet alone, these are the same hard LPs as in the male model (3.2).

One sample of 90 and no knockout Tyr: this shows the layer is within reach, and says nothing about the microbiome.

### 6.4 Not done in this pass

- PAH capacity from kcat × protein abundance, as an independent check of the fitted 14,842 µmol/kg/day.
- Thermodynamics beyond the direction comparison with Human-GEM (no ΔG estimates were computed).

## 7. Limitations

- **The whole-body numbers are method outputs.** Section 3.5: the 75 % rule, the diet bounds and the whole-body
  lower bound set them. They show that the port and v0 work; they are not predictions of blood levels.
- **v0 is a translation, not a new reconstruction.** Organ content is still the authors'. 3,256 reactions that
  differ from Human-GEM and 4,587 without a counterpart are kept unchanged.
- **Clinical constants are not all checked.** Of the 64 constants in `config/clinical_constants.csv`, 25 were checked
  against their source, 32 were entered from memory and are marked "verify in pass 2", and 7 are model choices.
  The held-out targets (tolerance, wash-out, loading test) are among the checked ones; the normal Phe and Tyr
  ranges used in the fit are not.
- **Clinical layer.** Wash-out is 3–4 times too fast; the genotype route is lenient near the classic end; BH4
  response, formula feeding and a brain compartment are not modelled; the layer is not yet coupled to the
  whole-body models.
- **Solver.** Everything ran on HiGHS. Its growth optimum is reliable to about 2e-6 relative (register D7). These
  LPs did not finish (register D8, D9, D11): knockout Tyr and knockout max v_Whole in the male model, knockout Tyr
  in both microbiome-study models, the growth LPs of days 90 and 180, max Σ PAH in v0 without gating. No second
  solver has cross-checked the values that did solve.
- **Coverage.** One sex and one day for most analyses.

## 8. Left for pass 2

The list is in `docs/roadmap.md`. The main items:

- the LPs that HiGHS did not finish, with Gurobi: the male Tyr value and days table, knockout Tyr with a gut
  community, v0 without gating;
- why the day-180 knockout releases less Phe than z (3.4);
- the planned Human-GEM build: infant organ models from expression data with ftINIT (needs Gurobi), then the
  physiological parameter set (milk-level Phe, growth that is not recycled);
- the remaining port checks: ♀ 29-marker table, the authors' stored models, the bug-compatible Table 2, the
  min-norm QP fluxes, growth on all 360 days;
- two-way coupling of the clinical layer to the whole-body models, and a second Phe compartment;
- flux variability, sampling, thermodynamic and enzyme constraints;
- the full microbiome layer (90 samples).

## 9. Reproducing

    uv run python scripts/fetch_inputs.py                 # inputs, checked against pinned checksums
    uv run python scripts/run_iem.py pku2 --sex female    # one of the whole-body runs; see the README for the rest
    uv run python scripts/parse_biopku.py && uv run python scripts/run_clinical.py
    uv run python scripts/make_figures.py

Run logs and JSON results are in `$PKU_WBM_DATA/results/p1/iem/` and `$PKU_WBM_DATA/results/clinical/`.
`docs/discrepancy_register.md` records where the paper, the authors' code and their stored results disagree.
