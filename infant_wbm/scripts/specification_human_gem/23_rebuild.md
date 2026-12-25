## 23. How to rebuild it

### 23.1 Machine and software

| | Used here | Needed |
|---|---|---|
| Processor | Intel i7-12700KF, 20 threads | any x86-64; the same bytes only on the same kind of processor; 12 threads used at most |
| Memory | 125 GB | about 10 GB per run at once, 30 GB for the graph |
| Graphics card | RTX 3060 | only for the flux completion network |
| Disk | {{ gb() }} of graph, 22 GB of runs, 18 MB of instance | about 50 GB, more with older versions |
| Compiler | g++ 15.2.0 | a C++20 compiler; without one, numba gives the same bits, two to three times slower |
| Environment `.venv` | Python 3.12.16, numpy 2.5.5, scipy 1.18.1, numba 0.68.1, pandas 2.3.3, highspy 1.16.1, safetensors 0.8.0 | the versions of `uv.lock` |
| Environment `poc/.venv` | Python 3.12.16, RDKit 2026.09.3, PyTorch 2.12.1, PyTorch Geometric 2.8.1, scikit-learn 1.9.1 | for molecules, proteins, energies, the graph and learning; the versions of `poc/uv.lock` |

### 23.2 Steps

```bash
# All commands start in the folder infant_wbm.

# 0  the two environments
uv sync --all-extras --group dev
(cd poc && uv sync)

# 1  the release and the other sources with a fixed address
.venv/bin/python scripts/fetch_inputs.py --only "human_gem_2_2_0,human_gem,hepg2_exchange,hpa_v26,\
uniprot_prott5,uniprot_rdf,chebi_flat_files,go_annotations,ncbi_gene_summary,orphadata,\
clingen_gene_validity,pah_experimental_structures"

# 2  the instance: matrix and limits of 77 cases
.venv/bin/python -m pku_wbm.liver.build v2

# 3  the 83 runs. Start several of these at once, with 12 threads at most in all
bash scripts/worker.sh sampling 3

# 4  the hashes of all runs
.venv/bin/python -m pku_wbm.campaign verify

# 5  the older instance v0, which 19.8 and one row of 20.5 compare with; then the tables
.venv/bin/python -m pku_wbm.liver.build v0
.venv/bin/python -m pku_wbm.campaign --instance v0 work --kind sampling --only avg_healthy_s1 avg_pku_s1
.venv/bin/python scripts/analyse_human_gem_sampling.py all

# 6  the network that fills in fluxes
poc/.venv/bin/python scripts/flux_completion_network.py

# 7  the graph and its checks
poc/.venv/bin/python scripts/build_results_graph.py --part download
bash scripts/worker.sh compounds 3
bash scripts/worker.sh proteins 3
poc/.venv/bin/python scripts/build_results_graph.py --part thermo
poc/.venv/bin/python scripts/build_results_graph.py --part describe
poc/.venv/bin/python scripts/build_results_graph.py --part bundle --instance v2

# 8  the figures, the report and this file
.venv/bin/python scripts/figures_human_gem_sampling.py
.venv/bin/python scripts/report_human_gem_sampling.py
.venv/bin/python scripts/specification_human_gem.py
```

Steps 1 to 4 take most of the time: {{ len(done) }} runs of {{ seconds() }} each, three or four at once. Each step may be stopped and started again; finished pieces are kept. Every step was run here to make the object, but not again from an empty disk in this order.

One paragraph of 20.2, on a fault of an earlier round, reads that round (instance `v1`, 83 more runs). Without it the paragraph is left out and nothing else changes.

### 23.3 What stays outside the repository

The graph, the runs, the instance and the downloaded sources stay outside git, because they are large or belong to others. The code, the tables of limits and corrections, the results as tables and this text are in the repository. The licences of the sources are in [section 3](#3-data-sources) and in the table `source`; some of them do not allow the data to be passed on, so a copy of the graph should not be published without looking at them.

### 23.4 What is the same on another machine

- With the same release, tables, code, compiler flags and kind of processor, a run gives the same bytes and the same SHA-256. The number of threads does not matter.
- With another compiler or library version, the draws can differ from the first step on. Then compare statistics, not bytes, with the tolerances of section 24.
- The network that fills in fluxes stops after 60 seconds of training, so its scores move a little from machine to machine.
