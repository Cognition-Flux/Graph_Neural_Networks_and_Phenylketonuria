# Lane: liver

Tasks L1 to L9 of section 8 in [README.md](../README.md), in the order of the list. Writes only in: `src/pku_wbm/liver/`, `config/human_gem_corrections.csv`, `config/liver_fasting_bounds.csv`, `tests/test_liver_instance.py`, this file

## Brief

- Read `../README.md` whole first; sections 2, 8, 9, 10, 13 and 14 rule your work. Write only in the paths above.
- Shared contract: `src/pku_wbm/campaign_io.py` (instances, runs, safe writing). Do not change it; if it does not fit, write
  the reason under "Open problems" and go on with a local work-around.
- To develop against: instance `proto` (cases `avg_healthy`, `avg_pku`) and its runs `avg_healthy_s1`, `avg_pku_s1`, made with
  the prototype. Read them with `campaign_io.load_case("proto", "avg_pku")` and `campaign_io.read_run(run_dir("proto", ...))`.
- Tested code to port: `prototypes/human_gem/` (its README says what is where). Port it as clean, typed, documented package
  code; do not import the prototypes from `src/`. Findings behind it: `research_notes/Sampling Human-GEM/`.
- Python directly: `.venv/bin/python` or `poc/.venv/bin/python`. Both environments already have the new dependencies; do not
  install anything. If something is missing, write it under "Open problems".
- At most 3 compute threads in all: set OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and NUMBA_NUM_THREADS to 3 and pass threads=3.
- Keep every command near a minute; mark longer tests `slow` and those that need `raw_dir()` or an instance `data`.
- Git: only `bash infant_wbm/scripts/checkpoint.sh "infant_wbm: ..." path...`, run from the repository root, after each task.
  End the message with a blank line and `Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>`. Never use git add, stash,
  checkout, reset or rebase. The repository is public: no home paths, no personal data, no third-party data.
- Do not start agents, Herdr windows or other services, and do not run `scripts/fetch_inputs.py`. End your processes by number.
- Tick the tasks here as you finish them, with the numbers you measured, and keep the four sections up to date: someone without
  your conversation must be able to go on.
- Decide by the plan and write the decision down; do not wait for an answer. When every task is ticked, stop.
- Never change `v0` once it is written: `write_instance` refuses it. Corrections of L7 and L8 go to `v1` only, so keep what `v0`
  needs reproducible (for example a column `since` in the corrections table).
- Cases of `v1`: `avg_{healthy,mild,pku}`; `p00_healthy` to `p19_pku`; `hepg2_healthy`, `hepg2_pku` (network `hepg2`; the 3 % of PAH
  needs a number: fix it in the builder from the healthy cell and write down how); `budget_healthy`, `budget_pku` (same bounds as the
  average person; the cap is a parameter of the run); `nogenes_*`; `wide_*` (window 0.5); `altpku_pku` (section 11);
  `gem211_healthy` (network `liver211`); `loo_<reaction>` for the 23 measured fluxes of the healthy average person.
- `inputs.parquet` lists each measured flux of each case, and the graph marks them `is_input`; the coupled reactions are not listed.
- Human-GEM 2.2.0 is in `raw_dir()/"Human-GEM-2.2.0"`, 2.1.1 in `raw_dir()/"Human-GEM"`, the HepG2 tables in
  `raw_dir()/"HepG2_exchange"`. The package must not read the network.
- Until the sampler lane has S1, use `prep` and `sample3` of the prototypes from a scratch script to check feasibility and dimension.

## Done

- [x] L1 the two tables. `config/human_gem_corrections.csv`: 120 rows; 108 apply to Human-GEM 2.2.0 (61 authors, 30 test, 13 energy,
      4 judgement) and 117 to 2.1.1. `config/liver_fasting_bounds.csv`: 110 rows, each in the unit of its source; converted, they
      give the prototype's bounds with a relative difference of 2e-15 at most.
- [x] L2 `model.py`: 8,353 x 12,683, matrix and bounds identical to the prototype (0 differences). Impossible conversions: 7 of 9 as
      distributed, 0 of 9 corrected.
- [x] L3 `bounds.py`, `build.py`, `linalg.py`. **Instance `v0` is on disk** (`avg_healthy`, `avg_mild`, `avg_pku`): dimension 2,758,
      421 closed by genes, 1,695 blocked in the three; bounds within 4e-12 mmol/gDW/h of the prototype; common room 0.200, 0.192
      and 0.179. Built in 3 s.
- [x] L4 `acceptance.py`: 57 of 57 and 265 of 265 functions (188 of 265 without free H+), 10 of 17 inborn errors.
- [x] L5 `hepg2.py`: the measured growth and 23 exchanges force PAH to carry 5.162 to 5.750 umol/gDW/h; the closest feasible rates miss
      by 0.39 half-widths at most and 21 of 24 are met exactly. Dimension 3,844; common room 0.160 healthy, 0.167 PKU. 7 s per cell.
- [x] L6 `tests/test_liver_instance.py`: 30 tests green (16 without data in 2 s, 13 with data in 23 s, 1 slow in 12 s).
- [x] L7 second curation pass (12 minutes of 45): 84 rows and one bound with `since=v1`. 12 of 17 inborn errors now lose a measured
      function (PC and HMGCS2 are new), with 0 of 9 impossible conversions, 57 of 57 and 265 of 265 functions, and a healthy liver
      that loses nothing. Average person at v1: dimension 2,721, 1,780 blocked, room 0.184 healthy, 0.175 mild, 0.162 PKU.
- [x] L8 liver fat store: with VLDL held at its measured mean (0.054 mmol TAG/min), every other measured flux of the healthy liver stays
      within 1 sd (O2 0.94, NEFA 0.83); without the store NEFA had to move 3.8 sd and O2 1.6. The nearest set of values, a compromise
      over all 23 fluxes, puts VLDL at -0.86, -0.88 and -0.90 sd (it was -1.27, -1.28 and -1.29).
- [x] L9 instance `v1` on disk (18 MB, built in 75 s, commit 520578a, instance SHA-256 `042c4015...aab15e4`): 76 cases, all feasible, for the 82
      runs of `config/human_gem_campaign.yaml`. 40 tests green. The sampler's own `prepare` takes the 11 hardest bodies and finds the
      same dimensions.
- [x] L10 (asked after the review of the report) instance `v2` on disk: 77 cases, SHA-256 `0bc12d7e...dfae650`, built in 51 s. Healthy and PKU of
      one person differ only in PAH, transamination, uptake of Tyr, Phe and phenylacetate, and release of phenylacetylglutamine. In `v1` each
      condition looked for its own nearest values and the windows of O2, VLDL, NEFA and others moved apart. `v0` and `v1` rebuild with
      difference 0. 50 tests green.

### Control numbers of v2

| Cases | Number | Dimension | Blocked | Closed by genes | Room |
|---|---|---|---|---|---|
| `avg_healthy`, `avg_mild`, `avg_pku` | 3 | 2,722 | 1,780 | 421 | 0.162, 0.171, 0.163 |
| `p00_healthy` to `p19_healthy` | 20 | 2,722 | 1,780 | 421 | 0.052 (p04) to 0.329 |
| `p00_pku` to `p19_pku` | 20 | 2,722 | 1,780 | 421 | 0.052 (p11) to 0.329 |
| `hepg2_healthy`, `hepg2_pku` | 2 | 3,798 | 1,251 | 0 | 0.129, 0.136 |
| `budget_healthy`, `budget_pku` | 2 | 2,722 | 1,780 | 421 | 0.162, 0.163 |
| `nogenes_healthy`, `nogenes_pku` | 2 | 2,966 | 1,767 | 0 | 0.154, 0.155 |
| `wide_healthy`, `wide_pku` | 2 | 2,722 | 1,780 | 421 | 0.337, 0.341 |
| `altpku_pku`, `tyrpku_pku` | 2 | 2,722 | 1,780 | 421 | 0.158, 0.148 |
| `gem211_healthy` | 1 | 2,754 | 1,858 | 425 | 0.162 |
| `loo_*` | 23 | 2,722 | 1,780 | 421 | 0.067 to 0.386 |

### Virtual people of v2 whose draw did not fit

Fluxes moved by more than 0.5 sd from the drawn value, in sd (+ means more uptake, more release or more flux than drawn). The shared fluxes
have the same value in both conditions. No flux that belongs to PKU alone moved that far. 32 of the 40 cases have at least one.

| Person | Shared by healthy and PKU | Healthy only |
|---|---|---|
| p00 | NEFA +0.9 | Phe -0.5 |
| p01 | NEFA +0.5, O2 +0.6, VLDL -1.6 | Phe +2.4 |
| p02 | - | Phe -3.6 |
| p03 | amino acids +1.0, VLDL -1.5 | Phe -0.8 |
| p04 | amino acids +0.9, O2 +1.2, glycerol +0.5 | Phe -2.7 |
| p05 | - | PAH +0.5, Phe -3.4 |
| p06 | - | Phe -1.3 |
| p07 | gluconeogenesis -0.7, VLDL -1.3 | Phe -2.1 |
| p08 | gluconeogenesis -0.6, NEFA +3.0 | Phe -2.1 |
| p09 | gluconeogenesis -1.1, VLDL -1.0 | Phe -1.4 |
| p10 | O2 +1.3, VLDL -1.1 | - |
| p11 | amino acids +0.5, VLDL -0.5 | - |
| p12 | VLDL -1.8 | - |
| p13 | amino acids +0.6 | Phe -2.8 |
| p14 | - | Phe -1.2 |
| p15 | glucose +0.8 | - |
| p16 | - | - |
| p17 | amino acids +1.0, O2 +0.8, VLDL -2.2 | Phe +0.6 |
| p18 | O2 +0.8, VLDL -1.6 | Phe +1.0 |
| p19 | - | - |

In the average person VLDL is at -0.90 sd and O2 at -0.03 sd in every condition; Phe of the healthy one is at -0.49 sd.

### Three facts for the report

- **HepG2.** PAH is forced to 5.16-5.75 umol/gDW/h with windows of +-0.04 sd around the nearest feasible rates. With every measured rate free
  within +-2 sd of its measured value: 3.50-8.23 (+-1 sd: 4.59-6.64; the published 95 % intervals: 3.62-8.15). It never reaches zero, also not
  at +-3 sd (2.41-9.82), but the narrow range is the choice of the windows, not the precision of the data.
- **VLDL.** The published mean is 0.00077 umol/gDW/h. The most that the healthy average liver can secrete with the other shared
  measurements within +-0.1, 0.25, 0.5 and 1 sd of their means is 0.00046, 0.00063, 0.00090 and 0.00142 (PKU the same within 2 %). The mean is
  reached as soon as the others may move 0.38 sd. "Cannot be reached" is false: it cannot be reached inside the windows of 0.1 sd.
- **Ten times the cholesterol uptake.** It depends on what may move. When the nearest values are searched again, VLDL goes from -0.86 to
  -0.20 sd (0.00034 to 0.00067), with NEFA 0.31 and O2 0.17 sd higher; without the fat store of L8 it does nothing (-1.26). Inside the
  frozen windows of `avg_healthy` the most goes only from 0.00046 to 0.00053 (`v1`) or 0.00051 (`v2`), and the gap stays.

### Control numbers of v1

| Cases | Number | Dimension | Blocked | Closed by genes | Room |
|---|---|---|---|---|---|
| `avg_healthy`, `avg_mild`, `avg_pku` | 3 | 2,722 | 1,780 | 421 | 0.156, 0.168, 0.164 |
| `p00_healthy` to `p19_healthy` | 20 | 2,722 | 1,780 | 421 | 0.051 (p11) to 0.329 |
| `p00_pku` to `p19_pku` | 20 | 2,722 | 1,780 | 421 | 0.053 (p19) to 0.329 |
| `hepg2_healthy`, `hepg2_pku` | 2 | 3,798 | 1,251 | 0 | 0.129, 0.136 |
| `budget_healthy`, `budget_pku` | 2 | 2,722 | 1,780 | 421 | 0.156, 0.164 |
| `nogenes_healthy`, `nogenes_pku` | 2 | 2,966 | 1,767 | 0 | 0.148, 0.155 |
| `wide_healthy`, `wide_pku` | 2 | 2,722 | 1,780 | 421 | 0.337, 0.341 |
| `altpku_pku` | 1 | 2,722 | 1,780 | 421 | 0.161 |
| `gem211_healthy` | 1 | 2,754 | 1,858 | 425 | 0.086 |
| `loo_*` | 23 | 2,722 | 1,780 | 421 | 0.067 to 0.386 |

Networks: `liver22` 8,354 x 12,685 (192 corrected bounds), `hepg2` 8,349 x 12,677 (192), `liver211` 8,379 x 12,756 (200).

HepG2 at v1: the measured rates force PAH to carry 5.162 to 5.750 umol/gDW/h, as at v0; the PKU cell may carry 0.1637 at most.

### Virtual people of v1 whose draw did not fit

Fluxes moved by more than 0.5 sd from the drawn value, in sd (+ means more uptake, more release or more flux than drawn). 32 of 40 cases
have at least one. VLDL moved in 20 of 40 (27 in the prototype) and phenylalanine in 13 of the 20 healthy ones (16 in the prototype).
In PKU phenylalanine has no measurement, so it is not drawn.

| Person | Healthy | PKU |
|---|---|---|
| p00 | NEFA +0.9 | NEFA +0.6, VLDL -0.5 |
| p01 | O2 +0.6, VLDL -1.6, Phe +2.4 | O2 +0.6, NEFA +0.5, VLDL -1.6 |
| p02 | Phe -3.6 | - |
| p03 | amino acids +1.0, VLDL -1.5, Phe -0.8 | amino acids +1.0, VLDL -1.6 |
| p04 | O2 +1.2, glycerol +0.5, amino acids +0.9, Phe -2.7 | O2 +1.2, glycerol +0.5, amino acids +0.8 |
| p05 | PAH +0.5, Phe -3.4 | - |
| p06 | Phe -1.3 | - |
| p07 | gluconeogenesis -0.7, VLDL -1.2, Phe -2.1 | gluconeogenesis -0.7, VLDL -1.3 |
| p08 | gluconeogenesis -0.6, NEFA +2.9, Phe -2.1 | NEFA +1.9, VLDL -1.4 |
| p09 | gluconeogenesis -1.3, VLDL -0.9, Phe -1.3 | gluconeogenesis -0.8, VLDL -1.2 |
| p10 | O2 +1.3, VLDL -1.1 | O2 +1.0, VLDL -1.4 |
| p11 | amino acids +0.5, VLDL -0.5 | amino acids +0.9 |
| p12 | VLDL -1.8 | VLDL -1.9 |
| p13 | amino acids +0.6, Phe -2.8 | amino acids +0.6 |
| p14 | Phe -1.2 | - |
| p15 | glucose +0.8 | glucose +0.8, VLDL -0.5 |
| p16 | - | - |
| p17 | O2 +0.8, amino acids +1.0, VLDL -2.2, Phe +0.6 | O2 +0.8, amino acids +1.0, VLDL -2.2 |
| p18 | O2 +0.8, VLDL -1.6, Phe +1.0 | O2 +0.8, VLDL -1.6 |
| p19 | - | - |

In the average person only VLDL moves that far (-0.86 healthy, -0.88 mild, -0.90 PKU).

## Next step

None: the lane is finished. The campaign samples `v2`. No instance may be written again: a change needs a new stage.

How to run: `python -m pku_wbm.liver.build v0 --dry-run` rebuilds in memory; `python -m pku_wbm.liver.acceptance
conversions|functions|inborn --stage v0|v1|v2` runs the checks (2 s, 30 s and 5 s with 3 processes).

## Decisions

- The corrections table has a column `versions`: the same table corrects 2.2.0 and the 2.1.1 control. 12 rows are only for 2.1.1 (reactions
  that 2.2.0 already fixed, turned round or rewrote). A row whose equation is not the one of the model stops the build.
- Both tables have a column `since`; `stage="v0"` ignores later rows, so `v0` can always be rebuilt. New rows of L7 and L8 say `v1`.
- The bounds table keeps numbers in the unit of the source, and `bounds.UNITS` converts. A row of a condition wins over `all`.
- `altpku` is a condition of its own in `bounds.CONDITIONS`: the rows of `pku` plus those marked `altpku`.
- The dimension and the blocked fluxes come from one elimination modulo a prime (0.3 s), not from least squares plus two ranks.
- `cases.parquet` has an extra column `room`: the largest relative slack that all nonzero bounds can keep at once. The build stops
  below 1e-5, where the sampler would refuse the body.
- `reactions.parquet` has an extra column `gene_rule`, `rows.parquet` has `name` and `compartment`, `corrections.parquet` has `kind`. The
  rows of the totals are named like their reaction (`LIV_AA`, ...).
- `inputs.parquet` holds in `value` the nearest feasible value itself. In `proto` it is the middle of the clipped window.
- The status of the transamination (all conditions) and of the tyrosine uptake in PKU is `judgement`: no direct measurement in PKU.

- HepG2: network `hepg2` is the corrected Human-GEM without the additions of the liver (8,349 x 12,677). "3 % of PAH" is 3 % of the middle
  of the range that the measured rates force in the healthy cell, (5.162 + 5.750) / 2 = 5.456, so at most 0.1637 umol/gDW/h. It needs no
  sampled run. In PKU the cell may take up tyrosine as fast as phenylalanine; those two exchanges are then not listed as inputs.
- Processes are started with `spawn` (`liver/parallel.py`): HiGHS and Numba leave threads, and a fork could hang.
- L7, what was closed: 19 transports of acyl-CoA through the inner membrane, 2 transports that skip SLC25A20, 59 long-chain carnitine
  acyltransferases of the endoplasmic reticulum, the peroxisomal HMG-CoA lyase, a galactosylceramidase that gave glucose, the hydrolysis
  of dolichyl phosphate glucose, and the entry of PPi into the matrix (MAR08987, 0.08 mmol/gDW/h uphill; its exit stays open).
- L7, omega-oxidation: MAR06285 may carry 14 % of the NEFA uptake at most (judgement, in the bounds table). It is what makes PC needed.
- L7, errors that still lose nothing, and why they stay: PCK1 (PCK2 does the step), G6PC1 (glucose from the branches of glycogen, by AGL),
  CPT1A, CPT2 and SLC25A20 (peroxisomes shorten the chains and the rest of the NEFA leaves as VLDL). With peroxisomal oxidation closed,
  the last three lose the NEFA uptake at v1; at v0 only CPT2 did. How much peroxisomes can carry is not measured here.
- Inborn errors: losing CPT1A also closes CPT1B and CPT1C (muscle and brain), and losing SLC25A20 closes every step from cytosol to
  matrix whose rule names it: the other genes of those rules are carriers of the plasma membrane. At v0 the count stays at 10.
- L7, energy: with charges, -150 mV and 1 uM to 10 mM, the samples of `proto` ran 17 transports into or out of the matrix uphill. Besides
  PPi and the acyl-CoAs, those left open are folates (SLC25A32 exists), nucleotides (SLC25A33, SLC25A36), putrescine and a lipid
  pool, all under 0.011 mmol/gDW/h. MAR04665 (8e-5), MAR04095 and MAR03971 stay: a real side reaction, a hydrolysis and an exchange
  without net charge.
- L8: `LIV_VSTORE` (v1 only) makes VLDL fat from stored fat for one ATP -> AMP + PPi, one fatty acid split off and put back (at least 70 %
  of VLDL fat comes through lipolysis of stored fat, PMID 1599431). The store is not a compound of the model, so the reaction does not
  balance carbon. The total `LIV_VNET` >= 0 keeps it below the fat that leaves in VLDL: it cannot be fuel.
- L8, share of the store: people take 77.2 +- 14.0 % of fasting VLDL fat from plasma NEFA (PMID 16449340). A cap of 51 % on the store (2 sd)
  leaves the mean VLDL 2.3 sd of NEFA away, so the only cap is the VLDL itself. The sources come from different people and do not agree.
- L9, `loo_*`: the flux loses its mean, its window and its measured range and is not listed in `inputs`. An uptake keeps a ceiling, all that
  the blood brings (1.5 L/min x plasma concentration, rows `ceiling` of the bounds table); every other flux keeps only its direction and
  1,000 mmol/gDW/h, because nothing physical limits it but the balances. Ranges of related fluxes stay: glucose is still tied by the
  gluconeogenesis and the glycogen, and 3-hydroxybutanoate by the ketone total. Read those predictions with that in mind.
- L9, ceilings of O2 (8.8 mM in blood) and NEFA (600 uM): textbook values, without a paper. Both lie far over the measured ranges.
- L9, `altpku_pku` has condition `pku` and `rows: altpku` in its options: PAH 1.8 +- 0.8, at most 3.4 umol/kg/h.
- L9, `budget_*` has the bounds of the average person; its cap is a parameter of the run. `hepg2_*` stores the forced PAH range in options.
- L10, one search per person (`bounds.centres`, `build.groups`): the least sum of |z| over the conditions, where a flux whose row says `all` takes
  one value everywhere and counts once; PAH, transamination, Tyr and Phe are free in each condition. The average person searches over
  healthy, mild, PKU, `altpku` and `tyrpku`; `budget_*` and `wide_*` use those values; `nogenes_*` has its own search. The column `centres` of
  `cases.parquet` names the group. Every group had a solution and nothing was loosened.
- L10, `gem211_healthy` takes the values of the average person, so that only the release changes. Searched alone, as in `v1`, its VLDL was at
  -0.42 sd against -0.90. `loo_*` stay alone: the shared values were found with the flux that is left out.
- L10, some `loo_*` windows differ a little from `v1` with the same sum of |z|: several sets of values are equally near.
- L10, `tyrpku_pku`: PKU with the tyrosine uptake of healthy people, 14.3 +- 1.3 umol/min. The smaller uptake of the other PKU cases is a judgement.
- L10, phenylpyruvate, phenyllactate and 2-hydroxyphenylacetate have the PKU ceiling in every condition. Each can reach the upper end of
  the transamination window and no more, so the balance limits them and the ceiling does not.
- L10, PAH in PKU is now `judgement`, same numbers. The source gives a range, 0.13-0.95 umol/kg/h in the whole body. Only our lower end is x 0.37;
  the upper end is the whole-body value, and 0.4 +- 0.2 is our choice inside it. The whole range x 0.37 is 0.05-0.35, middle 0.20: about
  half of what `avg_pku` carries, and no case tests that side.

## Open problems

- VLDL stays 0.9 sd under its mean in the average person because the sum of |z| puts the whole misfit on the least certain flux, not because
  the mean is out of reach (see "Three facts for the report"). Human-GEM fixes 10,385 TAG per particle, so 0.054 mmol TAG/min asks for about
  4 g of apoB-100 a day. More cholesterol from lipoproteins would help, and we have no source for how much returns to the liver.
- PAH in PKU below 0.2 umol/kg/h, the liver share of the range that we cite, has no case of its own.
