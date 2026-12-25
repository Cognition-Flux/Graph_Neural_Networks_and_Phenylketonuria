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
- [ ] L9 instance `v1` on disk, with every case of `config/human_gem_campaign.yaml`

## Next step

The first task that is not ticked.

How to run: `python -m pku_wbm.liver.build v0 --dry-run` rebuilds in memory; `python -m pku_wbm.liver.acceptance
conversions|functions|inborn --stage v0|v1` runs the checks (2 s, 30 s and 5 s with 3 processes).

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

## Open problems

- VLDL stays 0.9 sd under its mean in the average person. The rest of the gap is the cholesterol and phospholipid of the particle: with 10
  times the cholesterol uptake of the table the gap falls to 0.2 sd. Human-GEM fixes 10,385 TAG per particle, so 0.054 mmol TAG/min asks for
  about 4 g of apoB-100 a day. A source for the cholesterol that returns to the liver in lipoproteins would settle it.
