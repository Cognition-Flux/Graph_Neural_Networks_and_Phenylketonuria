"""The texts of the bundle: README, licences and the Croissant description."""

from __future__ import annotations

import json
import mimetypes
from pathlib import Path
from typing import Any, Mapping

import numpy as np
import pandas as pd

from . import schema

CONDITIONS = {
    "healthy": "the adult liver after an overnight fast",
    "mild": "mild PKU: phenylalanine hydroxylase (PAH) between the classic form and the most that is left in the mild one",
    "pku": "classic PKU: PAH at 0.4 ± 0.2 µmol per kg of body and hour, a value that the study chose inside the published range"}
VARIANTS = {
    "main": "the liver as the study defines it: the average person (`avg`, several seeds) and the simulated people (`p00`, `p01`, ...)",
    "altpku": "PKU with the PAH flux of another study, 1.8 ± 0.8 µmol per kg of body and hour",
    "tyrpku": "PKU with the tyrosine uptake of the healthy liver",
    "nogenes": "without closing the reactions whose genes the liver does not express",
    "wide": "windows of ±0.5 standard deviations around the measured fluxes, instead of ±0.1",
    "budget": "draws under a cap on the total flux, instead of removing the loops",
    "hepg2": "the HepG2 cell line with its own measured growth and exchanges, not the liver; as PKU it keeps 3 % of PAH. It is not a "
             "person, so its split is `none`",
    "gem211": "the healthy average person on the earlier release, Human-GEM 2.1.1",
    "loo": "one measured flux left out, to predict it"}
"""One line for every variant of a run (the part of its case before the condition)."""
_KINDS = ("metabolite", "compound", "reaction", "gene", "protein", "enzyme", "constraint", "compartment", "subsystem")


def _table(rows: list[list[Any]], head: list[str]) -> str:
    cell = lambda x: str(x).replace("|", "\\|").replace("\n", " ")
    return "\n".join(["| " + " | ".join(head) + " |", "|" + "---|" * len(head), *("| " + " | ".join(map(cell, r)) + " |" for r in rows)])


def _apart(b: Any) -> pd.DataFrame:
    """The reactions with other bounds in PKU than in health, for the average person: known before any flux is drawn."""
    runs, reaction = b.tab["run"], b.tab["reaction"]
    average = runs[(runs["variant"] == "main") & (runs["person"] == "avg")]
    pair = [average.index[average["condition"] == c] for c in ("healthy", "pku")]
    if not all(map(len, pair)):
        return pd.DataFrame()
    lb, ub = (b.num[f"node/reaction/{k}_run"] for k in ("lb", "ub"))
    given = b.num["node/reaction/is_input_run"]
    h, p = pair[0][0], pair[1][0]
    at = np.flatnonzero((lb[:, h] != lb[:, p]) | (ub[:, h] != ub[:, p]))
    text = lambda i, j: f"{lb[i, j]:.3g} to {ub[i, j]:.3g}"
    return pd.DataFrame([dict(id=reaction["id"][i], name=reaction["name"][i], healthy=text(i, h), pku=text(i, p),
                              fixed={(1, 1): "both", (1, 0): "healthy", (0, 1): "pku"}.get((int(given[i, h]), int(given[i, p])), "none"))
                         for i in at])


def _variants(b: Any) -> str:
    runs, left = b.tab["run"], b.tab["excluded_run"]["run_id"].str.split("_").str[0].value_counts()
    line = lambda name, text, more="": f"- `{name}`: {text}{more}."
    unknown = "see the column `options` of the table `run`"
    ordered = lambda column, known: sorted(runs[column].unique(), key=lambda v: (list(known).index(v) if v in known else len(known), v))
    return "\n".join([line(c, CONDITIONS.get(c, unknown)) for c in ordered("condition", CONDITIONS)] + ["", "Variants:", ""]
                     + [line(v, VARIANTS.get(v, unknown)) for v in ordered("variant", VARIANTS)]
                     + [line(v, VARIANTS.get(v, unknown), f". Not in the graph: {k} in the table `excluded_run`") for v, k in left.items()])


def readme(b: Any, name: str, attributes: list[dict[str, Any]]) -> str:
    runs: pd.DataFrame = b.tab["run"]
    part = b.tab["part"]
    absent = part.loc[part["state"] != "present", "part"].tolist()
    count = lambda kind: int(b.num[f"num_nodes/{kind}"][0])
    edges = [k.split("/")[1:4] + [v.shape[1]] for k, v in b.num.items() if k.endswith("/edge_index")]
    groups = runs.groupby(["variant", "condition"], sort=False).agg(runs=("run_id", "size"), people=("person", "nunique"),
                                                                     draws=("draws", "sum")).reset_index()
    notes = [f"- **Not in this build:** {', '.join(absent)}. Their attributes are missing, not zero."] if absent else []
    capped = runs.loc[runs["total_flux_cap"].notna()]
    if len(capped):
        limits = ", ".join(f"{x:g}" for x in sorted(capped["total_flux_cap"].unique()))
        notes.append(f"- **The variant {', '.join(f'`{v}`' for v in capped['variant'].unique())} keeps its loops.** Its draws are uniform under a cap on the total "
                     f"flux ({limits} mmol/gDW/h, exchanges not counted), and `flux_uniform` is empty.")
    apart, people = _apart(b), runs[(runs["variant"] == "main") & (runs["person"] != "avg")]
    first = (people if len(people) else runs[runs["variant"] == "main"] if (runs["variant"] == "main").any() else runs)["run_id"].iloc[0]
    unmarked = int((apart["fixed"] == "none").sum()) if len(apart) else 0
    differ = "" if apart.empty else f"""
Before any flux is drawn, these {len(apart)} reactions have other bounds in PKU than in health (average person, mmol per gram of dry liver
and hour; uptake is negative). The last column says in which of the two the flux was fixed to a narrow window (`is_input_run`).
`is_input` does not mark the {unmarked} with "none": they are ranges and ceilings.

{_table(apart.values.tolist(), ["Reaction", "Name", "Healthy", "PKU", "Fixed in"])}
"""
    if {"MAR10439", "MAR09391"} <= set(apart.get("id", [])):
        differ += """
The ceilings of phenylacetate uptake and of phenylacetylglutamine output follow the concentrations in plasma, higher in PKU. If those two
fluxes differ, that is not a prediction either.
"""
    dictionary = [[a["name"], a["role"], a["dtype"], " x ".join(map(str, a["shape"])), a["unit"], a["meaning"], f"{100 * a['known']:.4g} %"]
                  for a in attributes if not a["name"].startswith("tables/")]
    return f"""# {name}

Human-GEM 2.2.0 as one heterogeneous graph, with the sampled steady-state fluxes of a fasting adult liver, healthy and with
phenylketonuria (PKU). Research data: the fluxes are model predictions, the people are simulated, and nothing here is medical advice.

## Open it

```python
from load_bundle import ResultsGraph, features, run_view      # needs numpy, pandas and safetensors; PyTorch only for the views
g = ResultsGraph(".")
data = g.hetero(reverse=True)                                 # PyTorch Geometric HeteroData
x = {{t: features(data, t, g.inputs(t)) for t in ("metabolite", "reaction", "gene", "protein")}}
run = g.run(g.runs.run_id[0])                                 # run[i] is draw i: one flux per reaction node
one = run_view(data, run, draws=range(32))                    # the graph with 32 draws on its reactions
```

`torch.load("pyg/hetero_data.pt", weights_only=True)` gives the same view as a dictionary for `HeteroData.from_dict`. Without
PyTorch, `safetensors.numpy.load_file("graph.safetensors")` gives every array; row i of `tables/<type>.parquet` is node i.

## Before you train on it

- **Telling healthy from PKU is trivial.** The flux of PAH is an input of the study. `is_input` marks the reactions fixed beforehand in the
  liver runs, each to a narrow window around one value, and `is_input_run` those of each run (HepG2 has others). The column `status` of
  the table `measured_flux` says which values were measured and which the study chose. Leaving the `is_input`
  reactions out is not enough: the balances carry the same information to many others. The report of the study measures it, with people that the
  classifier has not seen.
- **Draws are not people.** Split by person: the column `split` of the table `run` is fixed (`p00` to `p13` train, `p14` to `p16`
  validate, `p17` to `p19` test; the average person may only train).
- **The summaries of the fluxes are the answer.** `schema.json` gives each attribute a role: `g.inputs(type)` lists only the
  inputs, the same for every run, and never a `target`.
- **`status_run` separates what is open from what can move.** A reaction "open, but the balances and the directions hold it at zero" has
  bounds that allow a flux, and never carries one, not even in the uniform draws. It is a `target`: that label is read from the draws.
- **The absolute size of small fluxes is a choice of the study.** Fluxes under about 1e-4 mmol/gDW/h share what the measurements leave
  free, so they all grow with the width of the windows (±0.1 standard deviations). Compare them between runs of the same variant only.
- **Use at least 3 layers.** With 2, what is known about proteins does not reach the reactions.
- **Counts and masses span seven decades.** `features` takes their logarithm.
- **Unknown is NaN on disk,** with a mask beside it (True = known). In the PyTorch view it is 0 with the same mask.
- **The 3D structures are computed:** RDKit for the compounds, AlphaFold for the proteins, with its confidence per residue.
- **Reactions that can loop** (`in_loop`) carry the smallest equivalent flux. Their uniform draws are in `flux_uniform`.
{chr(10).join(notes)}

## Condition on a person

What tells a run from the others, before the sampling, are its bounds: `lb_run` and `ub_run`, with one column per run and the role
`condition`. Ask for them with the name of the run, and read them from `run_view`, which keeps only its column:

```python
run = g.run("{first}")
one = run_view(data, run, draws=range(32))
x = features(one, "reaction", g.inputs("reaction", run="{first}"))       # the inputs, then the bounds of this run
```

`DrawDataset` does the same for many runs. **These bounds tell healthy from PKU by themselves**, so a model that sees them can say nothing
about how well fluxes tell the two apart. Use them to predict fluxes for a person, and to compare such predictions.
{differ}
## Conditions and variants

{_variants(b)}

## What is inside

{_table([[k, f"{count(k):,}"] for k in _KINDS], ["Node type", "Nodes"])}

{_table([[*e[:3], f"{e[3]:,}"] for e in edges], ["From", "Relation", "To", "Edges"])}

{_table(groups.values.tolist(), ["Variant", "Condition", "Runs", "People", "Draws"])}

| File | Content |
|---|---|
| `graph.safetensors` | edges, numeric attributes and masks |
| `structures.safetensors` | atoms, bonds and residues with 3D coordinates |
| `detail.safetensors` | acid constants, protonation states, covariance of the energies, trees of the gene rules, references |
| `fluxes/run_<run_id>.safetensors` | every draw of a run: draws x active reactions, float32 |
| `tables/*.parquet` | names, texts, identifiers, diseases, functions, history, runs, bounds and measurements |
| `pyg/hetero_data.pt` | the view for PyTorch Geometric |
| `source/` | the files of Human-GEM 2.2.0 |
| `schema.json` | the data dictionary: role, unit, meaning, source, licence and coverage of every attribute |
| `checksums.sha256` | `sha256sum -c checksums.sha256` |

`S v = 0` can be read from the edges alone: `stoich` is the signed entry of the matrix, and edge flux = `stoich` x flux.

## Tensors

{_table(dictionary, ["Name", "Role", "Type", "Shape", "Unit", "Meaning", "Known"])}
"""


def licences(attributes: list[dict[str, Any]]) -> str:
    used = {a["source"] for a in attributes}
    rows = [[s.name, s.version, s.licence, s.url, s.credit] for s in schema.SOURCES.values() if f"{s.name} {s.version}" in used]
    return f"""# Licences

This compilation is offered under CC BY 4.0. Each part keeps the terms of its source, and `schema.json` names the source and the
licence of every attribute. Of KEGG, HMDB, BiGG and Recon3D only the identifiers are included, as Human-GEM distributes them.
Rows of `tables/gene.parquet` with `summary_public` = 0 hold texts that are not in the public domain: remove them before publishing.

{_table(rows, ["Source", "Version", "Licence", "Address", "Credit"])}
"""


_FORMAT = {".safetensors": "application/x-safetensors", ".parquet": "application/x-parquet", ".pt": "application/x-pytorch",
           ".md": "text/markdown", ".py": "text/x-python", ".json": "application/json"}


def croissant(b: Any, name: str, sums: Mapping[str, str], folder: Path) -> str:
    """Croissant metadata: one file object per file (the source folder apart), and one record set per Parquet table."""
    import mlcroissant as mlc

    kind = {"Int64": mlc.DataType.INTEGER, "int64": mlc.DataType.INTEGER, "bool": mlc.DataType.BOOL, "float64": mlc.DataType.FLOAT}
    files, records = [], []
    for path, digest in sums.items():
        if not path.startswith("source/"):
            suffix = Path(path).suffix
            files.append(mlc.FileObject(id=path, name=path, content_url=path, sha256=digest, content_size=f"{(folder / path).stat().st_size} B",
                                        encoding_formats=[_FORMAT.get(suffix) or mimetypes.guess_type(path)[0] or "application/octet-stream"]))
    for table, frame in sorted(b.tab.items()):
        path = f"tables/{table}.parquet"
        fields = [mlc.Field(id=f"{table}/{c}", name=c, description=schema.describe(f"{path}:{c}")["meaning"],
                            data_types=kind.get(str(frame[c].dtype), mlc.DataType.TEXT),
                            source=mlc.Source(file_object=path, extract=mlc.Extract(column=c))) for c in frame]
        if fields:
            records.append(mlc.RecordSet(id=table, name=table, fields=fields))
    data = mlc.Metadata(name=name, version="1.0.0", license=["https://creativecommons.org/licenses/by/4.0/"],
                        description="Human-GEM 2.2.0 as a heterogeneous graph with the sampled fluxes of a fasting liver, healthy and with "
                                    "phenylketonuria. Model predictions of simulated people, for research.",
                        cite_as="Human-GEM fasting-liver flux graph, healthy and phenylketonuria (2026)", distribution=files, record_sets=records)
    return json.dumps(data.to_json(), indent=1, ensure_ascii=False, default=str) + "\n"
