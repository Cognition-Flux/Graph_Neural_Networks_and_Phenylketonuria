# Prototypes (2026-12-05)

Exploration scripts from the planning session, kept as written. The package code in `src/pku_wbm/` supersedes them;
they stay here as the record of how the planning numbers were obtained.

| Script | What it measured |
|---|---|
| `check_model.py` | Load, mass balance, FBA, FASTCC and OptGP sampling of a genome-scale model with cobrapy |
| `map_infant_to_hgem.py` | How much of `babyBoy.mat` (Recon3D/VMH namespace) maps to Human-GEM v2.1.1 (91 % of distinct internal reactions; 30/30 NBS metabolites) |
| `human2_wbm_pku_highs.py` | PKU IEM protocol (WT ≥ 0.75·max PAH; KO PAH = 0) on the Human2 adult WBM with HiGHS: Phe +300 %, the method artefact |
| `ziplist.py` | List a remote zip's members via HTTP range requests (used on Zenodo 15117362) |

The day-model coupling benchmark (lifted vs unlifted, HiGHS) was run inline; it is re-implemented in
`scripts/bench_lp.py` on top of `pku_wbm.lp`.
