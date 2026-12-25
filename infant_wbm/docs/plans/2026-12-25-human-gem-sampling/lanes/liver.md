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

- [ ] L1 the two tables
- [ ] L2 `model.py`
- [ ] L3 `bounds.py`, `build.py`; instance `v0` on disk with cases `avg_healthy`, `avg_mild`, `avg_pku`. **Phase 3 waits for L1 to L3:
      do them first and fast**
- [ ] L4 `acceptance.py`
- [ ] L5 `hepg2.py`
- [ ] L6 `tests/test_liver_instance.py`, on `v0`
- [ ] L7 second curation pass, 45 minutes at most
- [ ] L8 liver fat store as a second source of VLDL
- [ ] L9 instance `v1` on disk, with every case of `config/human_gem_campaign.yaml`

## Next step

The first task that is not ticked.

## Decisions

None yet.

## Open problems

None yet.
