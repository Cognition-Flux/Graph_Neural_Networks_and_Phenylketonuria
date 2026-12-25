# infant_wbm: PKU in infant whole-body metabolic models

This project regenerates and upgrades the PKU newborn/infant results of Zaunseder et al.,
*Cell Metab* 36:1882 (2024) (`../papers/mmc10.pdf`). It works on two networks:

1. **Recon3D/Harvey port.** A faithful Python replay of the authors' MATLAB/COBRA pipeline on their
   `babyBoy`/`babyGirl` models. It is the fidelity reference.
2. **Human-GEM v2.1.1 infant whole-body models.** Version 0 re-expresses the authors' models in Human-GEM terms
   (metabolite IDs, gene rules, stoichiometry where it differs) and keeps PAH only in the organs that express it.
   Organ content rebuilt from infant expression data with ftINIT is planned for the second pass.

A third line of work samples the possible fluxes of one organ instead of optimising the whole body:

3. **Human-GEM 2.2.0 as a fasting adult liver**, healthy and with PKU: 83 runs of uniform sampling, delivered as a graph
   for PyTorch Geometric. See [the report](reports/Sampling%20Human-GEM%20-%20healthy%20and%20PKU%20liver.md) and the
   section "Sampling Human-GEM" below.

The upgrades are: genotype → residual PAH activity with clinical outputs, blood-Phe dynamics, uncertainty, enzyme and
thermodynamic constraints, and the infant gut microbiome.

The work runs in two passes (`docs/roadmap.md`): first a credible end-to-end result, reported in `REPORT.md`, then
full rigour.

## Layout

| Path | Contents |
|---|---|
| `src/pku_wbm/io` | model loaders (COBRA/RAVEN `.mat` incl. coupling) and exporters |
| `src/pku_wbm/lp` | sparse LP/QP container with coupling (rows, substitution or lifting); Gurobi and HiGHS backends |
| `src/pku_wbm/build` | day-model builder (`day_model.py`), Human-GEM translation and expression gating (`translate.py`) |
| `src/pku_wbm/analysis` | growth, IEM/PKU and diet (`iem.py`), genotype → residual activity (`genotype.py`), blood Phe/Tyr in time (`dynamics.py`) |
| `src/pku_wbm/liver` | Human-GEM 2.2.0 corrected and bounded as a fasting adult liver, a HepG2 cell, and their acceptance tests |
| `src/pku_wbm/sampling` | uniform flux sampler (C++ kernel, sparse bases), removal of loops, checks of every run |
| `src/pku_wbm/graph` | results graph: network, compounds, proteins, energies, texts and all draws, joined by identifier |
| `src/pku_wbm/campaign.py`, `campaign_io.py` | runner for many long units that survives a kill, and the file contract |
| `src/pku_wbm/report` | figure style |
| `config/sources.yaml` | every external input, with URL, pinned version, checksum and licence |
| `scripts/` | command-line entry points (fetching inputs, PKU runs, clinical layer, figures, regressions) |
| `docs/roadmap.md` | the two passes: what is in the first result and what waits for the second |
| `docs/discrepancy_register.md` | where the paper, the authors' code and their stored results disagree, and what the port does |
| `REPORT.md`, `docs/figures/` | the first-pass results |
| `tests/` | unit tests on toy models, plus regression tests against the authors' files |

## Data

Inputs, models and results live outside git, in `$PKU_WBM_DATA` (default `~/data/pku_infant_wbm`), under `raw/`,
`interim/`, `models/` and `results/`.

`uv run python scripts/fetch_inputs.py` downloads every input listed in `config/sources.yaml`, checks it against the
pinned checksum and writes `raw/MANIFEST.tsv`, which records the SHA-256 of each file.

Several inputs carry their own licence terms:
- the authors' repository has no licence;
- the infant day models are CC BY-NC 4.0;
- APOLLO is CC BY-NC-SA 4.0;
- BIOPKU tables are copyrighted.

None of them are committed.

## The faithful port (P1)

The authors' MATLAB is ported line by line. MATLAB semantics that change results (rounding half away from zero,
`strmatch` prefix matching, `num2str` precision, duplicate IDs) live in `matlab_compat.py` and `build/matmodel.py`.

| Script | Checks against the authors' files |
|---|---|
| `scripts/regress_daymodels.py` | every published day model (Dataverse) rebuilt bound by bound |
| `scripts/regress_growth.py` | the stored daily flux vectors (feasibility) and growth factors (`--solve`) |
| `scripts/regress_qp.py` | the min-norm QP fluxes of `QPInfants` |
| `scripts/run_iem.py` | the PKU knockout tables: newborn-screening markers, Phe/Tyr, diet arms, days 1/90/180 |
| `scripts/phe_economy.py` | how much Phe the day models need compared with breast milk |

## Running the PKU analyses

    uv run python scripts/run_iem.py pku2 --sex female                      # Phe and Tyr, day 1, the authors' network
    uv run python scripts/run_iem.py nbs --sex male                         # the 30 newborn-screening markers
    uv run python scripts/run_iem.py diet --sex female                      # Phe restriction and Tyr supplement arms
    uv run python scripts/run_iem.py table2 --sex female --days 1,90,180    # each day's own model
    uv run python scripts/run_iem.py pku --sex female --network humangem    # Phe, Tyr and phenylketones, Human-GEM v0
    uv run python scripts/run_iem.py pku2 --sex female --min-frac 0.087     # residual PAH activity r: min-frac = 0.75·r
    uv run python scripts/run_iem.py micro --model-file MODEL.mat           # the microbiome study's setup on its models
    uv run python scripts/parse_biopku.py && uv run python scripts/run_clinical.py   # genotype and blood-Phe layer
    uv run python scripts/make_figures.py                                   # figures and tables for the report

Each whole-body LP takes one to a few minutes with HiGHS. `run_iem.py` solves every LP from scratch and runs the
biomarker LPs in parallel processes (`--workers`, default 12); results go to `$PKU_WBM_DATA/results/p1/iem/`.
Keep the number of solver processes on the machine at or below its core count: beyond that each LP slows down by
more than the parallelism gains. A run that was interrupted, or whose LPs ran into the time limit, is rebuilt from
its log without solving again (`--resume-log`, with `--only` to solve selected markers).

## Sampling Human-GEM

    .venv/bin/python scripts/fetch_inputs.py --only human_gem_2_2_0         # the release
    .venv/bin/python -m pku_wbm.liver.build v2                              # the frozen instance: matrix and bounds of 77 cases
    .venv/bin/python scripts/run_flux_sampling.py --instance v2 --runs avg_healthy_s1 avg_pku_s1 --threads 3
    bash scripts/worker.sh sampling 3                                       # all 83 runs; start it several times to go faster
    .venv/bin/python -m pku_wbm.campaign status                             # also: verify, retry, list
    .venv/bin/python scripts/analyse_human_gem_sampling.py all              # tables (the classifier needs poc/.venv)
    poc/.venv/bin/python scripts/build_results_graph.py --part bundle       # the graph
    .venv/bin/python scripts/report_human_gem_sampling.py                   # the report, with the numbers of the saved results
    .venv/bin/python scripts/specification_human_gem.py                     # the specification, with the same data (--check compares)

`reports/Human-GEM liver graph - full specification.md` defines the result completely in one file: every array, table, equation,
algorithm, source and assumption, and what a rebuilt graph must show. `reports/Sampling Human-GEM - healthy and PKU liver.md`
discusses the results.

A run takes one to three minutes with three threads and is saved as valid only if it passes every check. Instances, runs and the
graph live in `$PKU_WBM_DATA/results/human_gem_sampling/`. The plan, its progress and the table of runs are in
`docs/plans/2026-12-25-human-gem-sampling/`; the literature and the design notes, in `research_notes/Sampling Human-GEM/`;
the prototypes that the code comes from, in `prototypes/human_gem/`.

## Environment

Python 3.12, managed with `uv`:

    uv sync --all-extras --group dev
    uv run pytest

Solvers:
- **Gurobi**, the primary solver, needs a licence (`grbgetkey`). The ftINIT and TFA MILPs need it. Without one,
  gurobipy runs with its size-limited pip licence, which is enough for the toy tests but not for whole-body models.
- **HiGHS** is the fallback for LPs, and what the first pass ran on. Its interior-point method converges on the
  growth LP of a day model, but not on the PKU knockout LPs (the dual stalls), so those use dual simplex. Three
  things make the difference between minutes and hours (discrepancy register D4–D6): COBRA's ±1e6 "no bound"
  values are passed as infinite, every LP is solved cold so that presolve runs, and v_Whole is never fixed at a
  point. The PyPI build of highspy 1.16.1 has no HiPO (it lacks the BLAS/METIS extras), so HiGHS solves QPs only
  with its active-set solver.
- **Clarabel** and **PIQP**, open-source sparse interior-point solvers, are the QP fallback (`lp/qp.py`). COBRA's
  ±1e6 "no bound" values are dropped for these solves, and the solution is checked to stay inside them.

Samplers: hopsy 1.7.0 installs on Python 3.12. dingo-walk 0.1.6 ships only cp310 wheels, so it would need its own
environment if the hopsy route fails.

## Licence

GPL-3.0-or-later (see `LICENSE`). Parts of the code are ports of COBRA Toolbox functions (GPL-3.0).
