# Progress

State of the plan in [README.md](README.md). A session that starts here reads this file and `lanes/*.md`, then goes on with
the first task that is not done.

## Now

Phase 1, task 1.1. Phase 0 was done by the executing session: the planning session ended before it wrote anything to the
repository.

## Tasks

| Phase | Task | State |
|---|---|---|
| 0 | 0.1 plan, progress, lanes | done |
| 0 | 0.2 rescued code in `prototypes/human_gem/` | done: `demo.py` healthy and pku give the control numbers of section 14; `checks.py` gives 9 of 9, 57 and 265, 10 of 17 |
| 0 | 0.3 findings and data dictionary in `research_notes/Sampling Human-GEM/` | done |
| 0 | 0.4 records outside git | done, see below |
| 0 | 0.5 `scripts/checkpoint.sh` | done: 4 accepted and 6 refused calls in a throwaway clone |
| 0 | 0.6 commit and push | done |
| 1 | 1.1 to 1.6 | to do |
| 2 | S1 to S6, L1 to L9, G1 to G9 | to do, see `lanes/` |
| 3 | 3.1 to 3.3 | to do |
| 4 | 4.1 to 4.3 | to do |
| 5 | 5.1 to 5.3 | to do |
| 6 | 6.1 to 6.4 | to do |

## Records outside git

`~/data/pku_infant_wbm/provenance/2026-12-25-human-gem-planning-session.tar.zst`, 34,086,404 bytes, SHA-256
`e94aaf0786c0b95f182f2a0fbf6f9ade1826529d042f057e62f76a5994dc4750`.

## Decisions and deviations

- 2026-12-25: `graph_bundle.py` is the text that passed `check()`, not the retyped copy that annex D mentions.
- 2026-12-25: `lab.py` needed its kernel text and a fix for a Numba import deadlock to run from files; see
  `prototypes/human_gem/README.md`.
- 2026-12-25: the reviews of the plan itself are only in the records outside git; their corrections are in the plan.

## Runs

None yet.
