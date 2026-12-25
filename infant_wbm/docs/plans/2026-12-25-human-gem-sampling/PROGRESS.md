# Progress

State of the plan in [README.md](README.md). A session that starts here reads this file and `lanes/*.md`, then goes on with
the first task that is not done.

## Now

Phase 6: phases 0 to 5 are done. An independent reviewer reads the report and the graph; the comparison of the graph network is being
repeated with a fair control. Then the last corrections and the closing of the work spaces. Phase 0 was done by the executing session,
from the records of the planning session, which ended before it wrote anything to the repository.

## Tasks

| Phase | Task | State |
|---|---|---|
| 0 | 0.1 plan, progress, lanes | done |
| 0 | 0.2 rescued code in `prototypes/human_gem/` | done: `demo.py` healthy and pku give the control numbers of section 14; `checks.py` gives 9 of 9, 57 and 265, 10 of 17 |
| 0 | 0.3 findings and data dictionary in `research_notes/Sampling Human-GEM/` | done |
| 0 | 0.4 records outside git | done, see below |
| 0 | 0.5 `scripts/checkpoint.sh` | done: 4 accepted and 6 refused calls in a throwaway clone |
| 0 | 0.6 commit and push | done |
| 1 | 1.2 dependencies | done: both environments import them; 82 and 19 older tests pass |
| 1 | 1.3 sources | done: `human_gem_2_2_0`, `hepg2_exchange`; the 15 annotation files are on disk |
| 1 | 1.5 contract, stubs, campaign file, example runs | done: `src/pku_wbm/campaign_io.py`, instance `proto` |
| 1 | 1.1 worker, 1.4 campaign | done: 9 tests; a worker killed with `kill -9` repeats only its unit, with the same SHA-256 |
| 1 | 1.6 lanes | done: the three lanes have finished |
| 2 | S1 to S8, L1 to L9, G1 to G9 | done: 62 sampler tests, 40 liver tests, 47 graph tests |
| 3 | 3.1 two runs on `v0` | done, and repeated with the corrected sampler: the twelve medians of section 14 within 3.5 %; every check passes |
| 3 | 3.2 graph with the two runs | done: 14 checks pass, 0 fail, 4 wait for compounds, proteins and energies; largest S v 4.2e-7 |
| 3 | 3.3 first draft of the report | done: written by `scripts/report_human_gem_sampling.py` from the saved results |
| 4 | 4.1 campaign, 82 runs on `v1` | done with the final sampler (S8): 82 of 82 pass every check, 152 units agree with their SHA-256. In a first round 79 passed and 3 failed `loops_solved` |
| 4 | 4.2 prediction, one flux left out | done: 8 of 23 within two standard deviations, 2 of 23 inside the 5 to 95 % range. The sampler does not predict fluxes that nobody measured |
| 4 | 4.3 contrast between people | done: 18 reactions in 11 groups change by 10 % or more in the same direction in all 20, all on the routes of Phe, Tyr and BH4 |
| 5 | 5.1 graph with 58 runs | done: 23 GB, 18 of 18 checks pass, no part missing; 47 tests pass |
| 5 | 5.2 classifier and network | classifier done with 20 people: without fluxes explained by the inputs, 59 % for unseen people. Network: the first comparison had one seed with shuffled edges and other hidden fluxes; repeated with three seeds and the same hidden fluxes |
| 5 | 5.3 dictionary, licences, Croissant | done: opened with safetensors, mlcroissant (0 errors) and PyTorch Geometric, without our package |
| 6 | 6.1 figures and report | done; `report_human_gem_sampling.py --check` compares it with the saved results |
| 6 | 6.2 independent review | running |
| 6 | 6.3 README, roadmap, progress | done; to look at again after the review |
| 6 | 6.4 close the work spaces | to do |

## Records outside git

`~/data/pku_infant_wbm/provenance/2026-12-25-human-gem-planning-session.tar.zst`, 34,086,404 bytes, SHA-256
`e94aaf0786c0b95f182f2a0fbf6f9ade1826529d042f057e62f76a5994dc4750`.

## Decisions and deviations

- 2026-12-25: `graph_bundle.py` is the text that passed `check()`, not the retyped copy that annex D mentions.
- 2026-12-25: `lab.py` needed its kernel text and a fix for a Numba import deadlock to run from files; see
  `prototypes/human_gem/README.md`.
- 2026-12-25: the reviews of the plan itself are only in the records outside git; their corrections are in the plan.

- 2026-12-25: `campaign_io.py` holds the file contract between the lanes as code (the plan had it only as text).
- 2026-12-25: added S7 (`budget.py`): section 9.5 asks for two runs under a cap on the total flux and no task ported that sampler.
- 2026-12-25: `fetch_inputs.py` asks for uncompressed answers: with compressed ones it took a finished file for a cut one.

- 2026-12-25: `write_run` puts its notes in the header as one text: with several keys safetensors changed the SHA-256 in every process (found by the graph lane).

- 2026-12-25: phase 4 waits. The sampler lane found that sums over many fluxes mixed far more slowly than single fluxes (R-hat up to 1.015 against 1.006), because every sweep took the directions in the same order. Now the order is random in every sweep and a new check, `collective`, watches such sums. The two runs of phase 3 are repeated with the new code.

- 2026-12-25: run `p10_pku_s1` failed the check `loops_solved`, the limit of the loop removal that the sampler lane had found on iJO1366. The fix changes the signed code, so all 82 runs are repeated with it.
- 2026-12-25: with `python -m`, the campaign took a failed check for an error and tried it again. Fixed, with a test.

- 2026-12-25: the size of the small fluxes (80 % of the reactions, under 1e-4 mmol/gDW/h) follows the width of the windows: 4.7 times larger with ±0.5 instead of ±0.1 standard deviations. It is in the report and in the card of the graph.

## Runs

| Group | done | running | failed | stale | to do |
|---|---|---|---|---|---|
| average | 9 | 0 | 0 | 0 | 0 |
| people | 12 | 4 | 0 | 0 | 24 |
| hepg2 | 0 | 0 | 0 | 0 | 2 |
| sensitivity | 0 | 0 | 0 | 0 | 9 |
| prediction | 0 | 0 | 0 | 0 | 23 |
