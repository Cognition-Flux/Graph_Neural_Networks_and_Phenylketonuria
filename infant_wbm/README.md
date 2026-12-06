# infant_wbm: PKU in infant whole-body metabolic models

This project regenerates and upgrades the PKU newborn/infant results of Zaunseder et al.,
*Cell Metab* 36:1882 (2024) (`../papers/mmc10.pdf`). It works on two networks:

1. **Recon3D/Harvey port.** A faithful Python replay of the authors' MATLAB/COBRA pipeline on their
   `babyBoy`/`babyGirl` models. It is the fidelity reference.
2. **Human-GEM v2.1.1 infant whole-body models.** New models built from infant expression data with ftINIT and
   assembled on the authors' whole-body topology.

The upgrades are: genotype → residual PAH activity with clinical outputs, blood-Phe dynamics, uncertainty, enzyme and
thermodynamic constraints, and the infant gut microbiome.

## Layout

| Path | Contents |
|---|---|
| `src/pku_wbm/io` | model loaders (COBRA/RAVEN `.mat` incl. coupling) and exporters |
| `src/pku_wbm/lp` | sparse LP/QP container with coupling (rows, substitution or lifting); Gurobi and HiGHS backends |
| `src/pku_wbm/idmap` | VMH ↔ Human-GEM (MAM/MAR) identifier mapping |
| `src/pku_wbm/build` | day-model builder, organ models, whole-body assembly |
| `src/pku_wbm/analysis` | growth, IEM/PKU, diet, genotype, dynamics, uncertainty, thermodynamics, enzyme, cohort, microbiome |
| `config/sources.yaml` | every external input, with URL, pinned version, checksum and licence |
| `scripts/` | command-line entry points (fetching inputs, benchmarks, P1 regressions) |
| `docs/discrepancy_register.md` | where the paper, the authors' code and their stored results disagree, and what the port does |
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
| `scripts/run_iem.py` | the PKU knockout tables: newborn-screening markers, Phe/Tyr, diet arms |
| `scripts/phe_economy.py` | how much Phe the day models need compared with breast milk |

## Environment

Python 3.12, managed with `uv`:

    uv sync --all-extras --group dev
    uv run pytest

Solvers:
- **Gurobi**, the primary solver, needs a licence (`grbgetkey`). The ftINIT and TFA MILPs need it. Without one,
  gurobipy runs with its size-limited pip licence, which is enough for the toy tests but not for whole-body models.
- **HiGHS** is the fallback for LPs (IPX + crossover, or dual simplex). Its interior-point method converges on the
  growth LP of a day model, but not on the PKU knockout LPs (the dual stalls), which HiGHS then solves by dual
  simplex. The PyPI build of highspy 1.16.1 has no HiPO (it lacks the BLAS/METIS extras), so HiGHS solves QPs only
  with its active-set solver.
- **Clarabel** and **PIQP**, open-source sparse interior-point solvers, are the QP fallback (`lp/qp.py`). COBRA's
  ±1e6 "no bound" values are dropped for these solves, and the solution is checked to stay inside them.

Samplers: hopsy 1.7.0 installs on Python 3.12. dingo-walk 0.1.6 ships only cp310 wheels, so it would need its own
environment if the hopsy route fails.

## Licence

GPL-3.0-or-later (see `LICENSE`). Parts of the code are ports of COBRA Toolbox functions (GPL-3.0).
