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
- [x] G7 `bundle.py`, `runs.py`, `schema.py`, `card.py` (2026-12-25): **ready for phase 3**. A part that is not built is left out and
      listed as absent in the table `part`. `proto` with its 2 runs, with energies and texts: built and checked in 25 s, 0
      differences with the release over 5,750,510 items, largest |S v| 4e-7. The 16 planted errors are found (the 10 of the plan, two
      isomers and two stereoisomers among them)
- [x] G8 `pyg.py` (2026-12-25): **ready for phase 3**. A heterogeneous network trains, 3 layers carry the proteins to the reactions and
      2 do not, SchNet trains on the compounds and does not change with a rotation, `NeighborLoader` works with `pyg-lib`, 128,000
      draws per second with `gather` and 21,000 graphs per second one by one
- [x] G1 `download.py` (2026-12-25): UniProt 2026_04 (2,851 of 2,852; Q3LFD5 was deleted), Rhea (2,993), Reactome (191 of 203), MetaNetX
      and AlphaFold v6 (2,811 of 2,852), no block refused. The 41 proteins without a model: 25 are longer than 2,700 residues, 13 have
      selenocysteine, Q3LFD5, and A0A087WZU1 and A0A6Q8PGB0, for which no reason is known. UniProt links six of the 41 to AlphaFold DB
      (O43451, P49895, Q14571, Q14643, Q5T4S7, Q9P2P6), but it only has shorter isoforms of them
- [x] G3 `compounds.py` (2026-12-25): structures for 3,349 compounds before MetaNetX (37 filled from reactions, 425 zwitterions), as
      planned. Blocks 0 and 2000: 41 s with one process and 9 s with two, no wrong atoms, same bytes with 1 and 2 processes. **All 41 blocks are in `proto`**: 2,948 whole
      structures with the atoms and charge of the model, 3,353 with 3D that give back their molecule, 0 wrong
- [x] G4 `proteins.py` (2026-12-25): blocks 0 and 100 in 1.6 s each, same bytes twice, 195 models, none with another sequence. PAH also
      has its measured structures 6N1K and 6HYC
- [x] G5 `thermo.py` (2026-12-25): 1,574 compounds and 6,975 reactions, equal to the prototype within 1e-11; 7,884 reactions with a usable
      energy once the release fills the gaps. PAH stays unknown
- [x] G6 `describe.py` (2026-12-25): **6,298 reactions without a text of their own; 4,485 if the summary of a catalysing gene counts.**
      Both published numbers were right and counted different things. ChEBI for 2,692 compounds, MetaNetX for 3,848, 2,903 links
      between genes and diseases, now with the articles behind those of Orphadata
- [x] G9 `tests/test_results_graph.py` (2026-12-25): 47 tests pass with every part built, 16 planted errors found among them, and one test
      with a pretended run for each case of `v1`. `proto` with every part: built and checked in 22 s, the 18 checks ok, none absent
      (2,807 protein models with the sequence of their protein)

- [x] G10 Corrections of the independent review (2026-12-25), 53 tests (52 pass; the one on the cases of `v2` waits for that instance).
      `proto`: 18 checks ok. A small `v1` (16 runs, every variant, 64 draws) passes every check that its parts allow

## How to build it

```bash
poc/.venv/bin/python scripts/build_results_graph.py --part download                     # goes on where it stopped
poc/.venv/bin/python scripts/build_results_graph.py --part thermo                       # 11 s
poc/.venv/bin/python scripts/build_results_graph.py --part describe                     # 10 s
poc/.venv/bin/python scripts/build_results_graph.py --part bundle --instance proto     # or v0, v1; ends with the checks
poc/.venv/bin/python scripts/build_results_graph.py --part check --instance proto
poc/.venv/bin/python -m pytest tests/test_results_graph.py
```

The graph goes to `results_dir()/human_gem_sampling/<instance>/graph/humangem-liver-pku-graph-<instance>/`, the report of the checks
to `check.json` beside it. Every finished run of the instance enters, except the cases `loo_*` and those whose network is not
Human-GEM 2.2.0 (listed in the table `excluded_run`). Rebuilding keeps the files of draws whose run did not change.

## Next step

**This lane is finished.** For the supervisor, when the campaign of `v2` ends:

```bash
poc/.venv/bin/python scripts/build_results_graph.py --part bundle --instance v2      # the parts stay in v1/graph_parts
```

Every finished run enters except `loo_*` and `gem211_healthy_s1`, which the table `excluded_run` lists with the reason. Its first line says
how many of each: 59 and 24 are expected. Expect about 9 minutes to build, plus the
checks (not timed at that size), and 22 GB: both figures are extrapolated from five runs, all ok, built in a scratch folder. If a run
is repeated afterwards, the same command writes again only the files of draws that changed.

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
- HepG2 has the split `none` and the person `hepg2`: it is a cell line, although its cases in `v1` carry the person `avg`. Its totals
  are the sums of its fluxes, in float64.
- S v = 0 has a second limit (asked by the supervisor, 2026-12-25). A run passes if no |S v| is above 1e-6, or if every one above it is
  at most 1e-7 of the turnover of its metabolite. Rounding the fluxes to single precision can move a balance by 2^-24 = 6e-8 of the
  turnover, so the limit lets nothing else through: one flux wrong by 0.01 % is still found. The note names the runs that needed it
  and gives both numbers. In the runs of the campaign: `budget_healthy_s1` 2.0e-6 and `budget_pku_s1` 1.9e-6, both 2.3e-8 of the turnover.
- The mean of the draws is compared with `flux_mean` in single precision: with fluxes above 32 the rounding alone reaches 1.9e-6.
- The runs under a cap keep their loops and have no uniform draws. The table `run` gives `total_flux_cap` (empty for the others), the
  README says it, and the check of the uniform draws demands that they be missing in these runs and only in these.
- The check of the molecules lives in `compare.py`, because the text of `compounds.py` is part of the identity of its 41 finished blocks.
  In the first complete build it gave 9 false alarms. RDKit keeps the hydrogen of an imine whose position it sees (5 compounds), and
  beside an R group names a double bond by its hydrogen (4 plasmalogens, cis in the coordinates: angles of 0 to 2 degrees). Now the
  hydrogens go first and the configuration is read again. Controls: of 2,309 mirrored molecules it accepts 8, 7 equal to their image and
  L-homocystine, where Human-GEM gives one of two equivalent centres; of 1,038 with a double bond inverted, 2, which are the same molecule.
- The README of the graph quotes no accuracy of the classifier: it says that PAH gives the answer away, that leaving out the inputs is not
  enough, and points to the report. `tables/classifier.csv` supports both.
- Role `condition`, only for `lb_run` and `ub_run`: known before the sampling, different in every run. `g.inputs(type)` does not list them,
  `g.inputs(type, run=...)` does, and `run_view` and `DrawDataset` keep the column of the run. `features` refuses the table of all the runs,
  and puts them on a signed logarithm that is the same for every run: a z-score would lose differences of 1e-4 beside the limit of 1,000.
- `status_run` stays a `target`: its new label "open, but the balances and the directions hold it at zero" is read from the draws. In every
  run it is as frequent as the sampler counted (`always_zero`: 2,749 in the liver, 2,751 without the gene filter, 2,707 in HepG2), and a check
  demands it. Another new label, "not in the network of the run": the 8 added reactions were called usable in HepG2.
- `is_input` refers to the runs of the liver (23 reactions; with HepG2 they were 42). `is_input` and `is_input_run` have the role `info`: they
  are marks to filter by, neither inputs nor results.
- The README lists, from the bounds of the build itself, the reactions with other bounds in PKU than in health, so it will be right for
  `v2`. It does not call the fixed values measured: some are judgements of the study (column `status` of `measured_flux`), PAH in PKU among them
  from `v2` on.
- The reasons of the bounds come from the rows of `liver_fasting_bounds.csv` that the instance could see (column `since`); `proto` takes `v0`.
- Checked on the 52 cases of `v1` that enter the graph: the reactions closed by genes and those blocked by the balances are as many as
  the instance declares, and every changed bound has a reason. `gem211_healthy` stays out of the graph (other metabolites).
- Two reactions have a reference line with nothing in it; `schema.json` keeps their names so that the YAML file can be rebuilt.
- Metadata of the safetensors files go in one key, as JSON: with several keys the library writes them in random order.

- The parts `thermo` and `describe` run in `poc/.venv`. `thermo` reads by path the two data files of eQuilibrator that only `.venv` has;
  the matching needs RDKit, which only `poc/.venv` has. No code of eQuilibrator runs.
- 3D coordinates are bounded by attempts (40 per way of trying), not by seconds as in the prototype: with a limit in seconds the
  result would depend on how busy the machine is. Insulin has no 3D: it is a protein.
- A model of AlphaFold enters only if its residues are the sequence of UniProt 2026_04.
- The text of a reaction (`description`) is the first of: Reactome, ENZYME, note of the release, Rhea equation, enzyme name, summary of
  a catalysing gene (never those of OMIM, which are under copyright). `description_source` says which.
- MetaNetX fills an identifier only when the atoms other than hydrogen are the same.

## Open problems

- `compare_structures` in `compounds.py` is not used any more (see Decisions). Remove it when the blocks have to be made again anyway.
