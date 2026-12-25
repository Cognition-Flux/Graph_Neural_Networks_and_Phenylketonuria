# Human-GEM sampling: rescued prototypes (2026-12-25)

Code of the planning session, kept as written. It is dense test code: use it to port and to compare. The package code in
`src/pku_wbm/sampling/`, `src/pku_wbm/liver/` and `src/pku_wbm/graph/` replaces it. Run from this folder with
`../../poc/.venv/bin/python`.

| File | What it holds |
|---|---|
| `lab.py` | Working library: loading, corrections, liver, virtual people, C++ kernel, loop removal. Starts in about 11 s |
| `lab_blocks.py` | Source blocks that `lab.py` runs in its own namespace |
| `prep_fixed.py` | Corrected preparation, exact proof and sampler: `prep`, `exact_clean`, `prove`, `sample3` |
| `prep_fixed_tests.py` | Its acceptance tests (`quick` skips the samplings of Human-GEM) and the billiard used as contrast |
| `demo.py` | One liver end to end: `demo.py healthy`, `demo.py pku 11`. About 1 minute with 3 threads |
| `checks.py` | Checks of the instance: `defects`, `tasks`, `inborn`, `people` |
| `hepg2.py` | HepG2 cell from its measured growth and exchanges |
| `billiard_cpu.py`, `billiard_gpu.py` | A second sampler, only for contrast |
| `graph_core.py`, `graph_compounds.py`, `graph_proteins.py`, `graph_thermo.py`, `graph_descriptions.py`, `graph_flux.py`, `graph_formats.py` | The parts of the results graph |
| `graph_bundle.py` | Joins the parts, writes, reads and checks the graph. This is the text that passed its own `check()` |
| `curation.py`, `liver_physiology.py`, `loops.py`, `liver_network.py` | Code of single agents, for reference; they expect the names of `lab.py` |

Three changes were needed to run it from files instead of from memory:

- `lab.py` read its kernel from the session's records; the text is now in `lab.py` and `lab_blocks.py`.
- Numba compiled in threads while the module was still being imported, and waited for the import lock for ever. One line
  at the top of `lab.py` and `prep_fixed.py` lifts that lock.
- `graph_bundle.py` is the tested text, not the retyped copy (which lacked `hyperedges`).

Traps: `lab.py` is one flat namespace, so never assign its short global names from outside. `conetight` and `sample2` are
superseded by `prep` and `sample3`.
