## 3. Data sources

### 3.1 What each source gives and under which terms

{{ sources() }}

The bundle repeats this table in `LICENSES.md` and in the table `source`. Every attribute names its source and licence in `schema.json`.

### 3.2 Files with a fixed address

`scripts/fetch_inputs.py` downloads them from the publishers and records size, SHA-256 and date.

{{ downloads() }}

### 3.3 The energy data

eQuilibrator is used through two data files of its packages. None of its code runs. `{{ "equilibrator-api" }}` is pinned to 0.8.1.

{{ energy_files() }}

### 3.4 Sources asked by identifier

UniProt, AlphaFold DB, Reactome, Rhea and MetaNetX were asked on 2026-12-25 for the identifiers that the release names.

**Algorithm (A:download). Ask a source.**

```text
input   identifiers, sorted; block size b (100; 20 for Reactome)
for each block of b identifiers:
    if the block and its record are on disk: skip it
    ask the source, with a generic agent name and compressed answers
    answer          -> write its entries as compact JSON, compressed; fsync; rename.
                       A protein model is saved whole, as the mmCIF file of AlphaFold DB
    404             -> the source has none: recorded as absent
    401, 403, 451   -> record the block as refused; do not try to get around it
    record beside it: address, date, SHA-256, number asked
                      UniProt, AlphaFold DB, Reactome: also the identifiers without answer
                      Rhea and MetaNetX: the missing ones show in the entries
```

Many identifiers in the release have been replaced since. Each was compared with the current list of its source, and the table `identifier_status` keeps the answer:

{{ identifiers() }}

### 3.5 Literature values

The limits of the liver come from {{ bounds_rows() }} rows in `config/liver_fasting_bounds.csv`. Each row has its value, unit, source and a status: *measured* when an article reports the number, *judgement* when we derived or chose it. [Appendix A](#appendix-a-the-table-of-limits) lists them all. For most articles we read the abstract and not the full text.
