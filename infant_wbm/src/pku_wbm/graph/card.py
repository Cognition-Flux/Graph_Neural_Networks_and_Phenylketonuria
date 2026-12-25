"""The texts of the bundle: README, licences and the Croissant description."""

from __future__ import annotations

import json
import mimetypes
from pathlib import Path
from typing import Any, Mapping

import pandas as pd

from . import schema

_KINDS = ("metabolite", "compound", "reaction", "gene", "protein", "enzyme", "constraint", "compartment", "subsystem")


def _table(rows: list[list[Any]], head: list[str]) -> str:
    cell = lambda x: str(x).replace("|", "\\|").replace("\n", " ")
    return "\n".join(["| " + " | ".join(head) + " |", "|" + "---|" * len(head), *("| " + " | ".join(map(cell, r)) + " |" for r in rows)])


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

- **Telling healthy from PKU is trivial.** The flux of PAH is an input of the study. `is_input` marks every reaction fixed beforehand.
  Leaving those reactions out is not enough: the balances carry the same information to many others. The report of the study
  measures it, with people that the classifier has not seen.
- **Draws are not people.** Split by person: the column `split` of the table `run` is fixed (`p00` to `p13` train, `p14` to `p16`
  validate, `p17` to `p19` test; the average person may only train).
- **The summaries of the fluxes are the answer.** `schema.json` gives each attribute a role; `g.inputs(type)` lists only the inputs.
- **The absolute size of small fluxes is a choice of the study.** Fluxes under about 1e-4 mmol/gDW/h share what the measurements leave
  free, so they all grow with the width of the windows (±0.1 standard deviations). Compare them between runs of the same variant only.
- **Use at least 3 layers.** With 2, what is known about proteins does not reach the reactions.
- **Counts and masses span seven decades.** `features` takes their logarithm.
- **Unknown is NaN on disk,** with a mask beside it (True = known). In the PyTorch view it is 0 with the same mask.
- **The 3D structures are computed:** RDKit for the compounds, AlphaFold for the proteins, with its confidence per residue.
- **Reactions that can loop** (`in_loop`) carry the smallest equivalent flux. Their uniform draws are in `flux_uniform`.
{chr(10).join(notes)}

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
