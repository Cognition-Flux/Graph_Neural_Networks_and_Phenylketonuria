# Lane: graph

Tasks G1 to G9 of section 8 in [README.md](../README.md), in the order of the list. Writes only in: `src/pku_wbm/graph/`, `scripts/build_results_graph.py`, `tests/test_results_graph.py`, this file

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
- The supervisor has downloaded the sources with a fixed address: see the end of `config/sources.yaml` for the folders under
  `raw_dir()`, and `raw_dir()/"Human-GEM-2.2.0"`. Read them from disk; only `download.py` uses the network, into
  `raw_dir()/<source>/`, with a generic user agent and pauses, and it never repeats a finished block. If a source refuses, record it
  as absent; do not work around the refusal.
- `run_unit` of `compounds.py` and `proteins.py` handles one block of 100 (positions in the sorted identifiers) and must be
  deterministic. Do not run all blocks yourself: test two, then tell the supervisor in "Next step" that the campaign can run them.
- `scripts/build_results_graph.py --part P --instance V` builds one part; `--part check` runs `check()`. The graph must also be
  buildable from `proto` with two runs.
- Use the `safetensors` library where the prototype wrote the format by hand.
- Runs come from `campaign_io.run_dir(version, run_id)`; use only those with `DONE.json`.

## Done

- [x] G2 `core.py`, `formula.py` (2026-12-25). 0 differences: 278,632 YAML lines (compared without quotes), the three annotation
      tables byte for byte, nine more tables cell by cell, 7,512 rules (6,029 minimal gene sets, 3,804,092 states). Builds in 2.7 s,
      checks in 0.6 s. Also the 4,316 rows of the metabolic tasks and the 7,912 of the curation history
- [ ] G7 `bundle.py`, `runs.py`, `schema.py`, `card.py`: **ready for phase 3** with the parts that are missing listed as absent
      (table `part`). `proto` with its 2 runs: built and checked in 15 s, 14 checks pass, 4 wait for G3 to G5; largest |S v| 4e-7.
      11 planted errors found; 5 more are written and wait for G3 to G5 (among them the two isomers). To close it: those 5
- [ ] G8 `pyg.py`: **ready for phase 3**. A heterogeneous network trains, 3 layers carry the proteins to the reactions and 2 do not,
      `NeighborLoader` works with `pyg-lib`, 128,000 draws per second with `gather` and 21,000 graphs per second one by one. To
      close it: the 3D network, which waits for G3
- [ ] G1 `download.py` and the downloads by identifier
- [ ] G3 `compounds.py`
- [ ] G4 `proteins.py`
- [ ] G5 `thermo.py`
- [ ] G6 `describe.py`
- [ ] G9 `tests/test_results_graph.py`

## How to build it

```bash
poc/.venv/bin/python scripts/build_results_graph.py --part bundle --instance proto     # or v0, v1; ends with the checks
poc/.venv/bin/python scripts/build_results_graph.py --part check --instance proto
poc/.venv/bin/python -m pytest tests/test_results_graph.py
```

The graph goes to `results_dir()/human_gem_sampling/<instance>/graph/humangem-liver-pku-graph-<instance>/`, the report of the checks
to `check.json` beside it. Every finished run of the instance enters, except the cases `loo_*` and those whose network is not
Human-GEM 2.2.0 (listed in the table `excluded_run`). Rebuilding keeps the files of draws whose run did not change.

## Next step

G1.

## Decisions

- `stoich` is the signed entry of S from the start (`core.py`), not only in the bundle: with unsigned coefficients S v = 0 fails.
- In Human-GEM, `Y` is the signal peptide of the GPI anchors, not yttrium: it is a group, like R and X, and has no mass.
- The comparison of the rules uses the parser of Python for the reference, not `eval`.
- Four modules more than the plan lists: `runs.py` (instance and runs), `schema.py` (data dictionary: role, unit, source, licence),
  `card.py` (README, licences, Croissant). `load_bundle.py` of the bundle is a copy of `pyg.py`, which imports nothing of the project
  and reads without PyTorch.
- `is_input` marks the reactions of `inputs.parquet`; `is_input_run` says in which run. The coupled reactions are not marked.
- Every attribute that depends on the runs (summaries, bounds of the run, `status_run`, `is_active`, `in_loop`, `is_input`) has the
  role `target`; `ResultsGraph.inputs(type)` never lists them, and a check fails if one is marked as input.
- `bound_change` explains every bound for the corrections and for the average person; the other cases carry only the arrays
  `lb_run`, `ub_run` and `status_run`. With 58 runs the table would repeat the same 3,800 rows 50 times.
- All the files of draws of a bundle have the same columns, `active_rows` (reactions that move in some draw of some run). The
  uniform draws keep the reactions of each run, `uniform_rows`.
- HepG2 has the split `none`: it is not a person. Its four totals are the sums of its fluxes, in float64.
- Two reactions have a reference line with nothing in it; `schema.json` keeps their names so that the YAML file can be rebuilt.
- Metadata of the safetensors files go in one key, as JSON: with several keys the library writes them in random order.

## Open problems

None yet.
