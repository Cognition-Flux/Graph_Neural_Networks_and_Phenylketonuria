## 23. How to rebuild it

### 23.1 Machine and software

| | Used here | Needed |
|---|---|---|
| Processor | Intel i7-12700KF, 20 threads | any x86-64 for the same bits; 12 threads used at most |
| Memory | 125 GB | about 10 GB per run at once, 30 GB for the graph |
| Graphics card | RTX 3060 | only for the flux completion network |
| Disk | {{ gb() }} of graph, 22 GB of runs, 18 MB of instance | about 50 GB, more with older versions |
| Compiler | g++ 15.2.0 | a C++17 compiler; without one, numba gives the same bits, two to three times slower |
| Environment `.venv` | Python 3.12.16, numpy 2.5.5, scipy 1.18.1, numba 0.68.1, pandas 2.3.3, highspy 1.16.1, safetensors 0.8.0 | the pinned versions of `pyproject.toml` |
| Environment `poc/.venv` | Python 3.12.16, RDKit 2026.09.3, PyTorch 2.12.1, PyTorch Geometric 2.8.1, scikit-learn 1.9.1 | for molecules, proteins, energies, the graph and learning |

### 23.2 Steps

```bash
.venv/bin/python scripts/fetch_inputs.py --only human_gem_2_2_0          # 1  the release and the other sources
.venv/bin/python -m pku_wbm.liver.build v2                                # 2  the instance: matrix and limits of 77 cases
bash scripts/worker.sh sampling 3                                         # 3  the 83 runs; start several, 12 threads at most
.venv/bin/python -m pku_wbm.campaign verify                               # 4  the hashes of all runs
.venv/bin/python scripts/analyse_human_gem_sampling.py all                # 5  tables; the classifier needs poc/.venv
poc/.venv/bin/python scripts/flux_completion_network.py --version v2      # 6  the network that fills in fluxes
for part in download compounds proteins thermo describe bundle; do        # 7  the graph and its checks
    poc/.venv/bin/python scripts/build_results_graph.py --part $part
done
.venv/bin/python scripts/report_human_gem_sampling.py                     # 8  the report
.venv/bin/python scripts/specification_human_gem.py                       # 9  this file
```

Steps 1 to 4 take most of the time: {{ len(done) }} runs of {{ seconds() }} each, three or four at once. Each step may be stopped and started again; finished pieces are kept.

### 23.3 What stays outside the repository

The graph, the runs, the instance and the downloaded sources stay outside git, because they are large or belong to others. The code, the tables of limits and corrections, the results as tables and this text are in the repository. The licences of the sources are in [section 3](#3-data-sources) and in the table `source`; some of them do not allow the data to be passed on, so a copy of the graph should not be published without looking at them.

### 23.4 What is the same on another machine

- With the same release, tables, code, compiler flags and kind of processor, a run gives the same bytes and the same SHA-256. The number of threads does not matter.
- With another compiler or library version, the draws can differ from the first step on. Then compare statistics, not bytes, with the tolerances of section 24.
- The network that fills in fluxes stops after 60 seconds of training, so its scores move a little from machine to machine.
