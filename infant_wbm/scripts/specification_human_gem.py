"""Write the full specification of the Human-GEM liver graph as one Markdown file.

    .venv/bin/python scripts/specification_human_gem.py [--version v2] [--check] [--part 04]

The text is in scripts/specification_human_gem/*.md, one file per part, joined in order. Between double braces it calls the
functions of `Specification`, so that every table comes from the frozen instance, the runs, the graph or the configuration.
--check writes nothing and fails when the file on disk differs. --part prints one part, to read it while writing.
"""

from __future__ import annotations

import argparse
import ast
import functools
import json
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from report_human_gem_sampling import CURRENT, Numbers, num, table  # noqa: E402
from pku_wbm import campaign_io as io  # noqa: E402
from pku_wbm.graph import core, formula, runs as graph_runs, thermo  # noqa: E402
from pku_wbm.liver import bounds as liver_bounds, model as liver_model  # noqa: E402
from pku_wbm.paths import CONFIG_DIR, PROJECT_ROOT  # noqa: E402

PARTS = Path(__file__).with_suffix("")
TARGET = PROJECT_ROOT / "reports" / "Human-GEM liver graph - full specification.md"
LIMIT = 480_000  # bytes: GitHub stops showing a Markdown file as a page at 512 kB
CHECKS = [  # key in DONE.json, name, what must hold, how to print it
    ("dimension", "Dimension d of the polytope", "–", "d"), ("groups", "Groups of proportional fluxes", "–", "d"), ("reactions", "Fluxes stored per draw", "–", "d"),
    ("always_zero", "Open fluxes proven to be always zero", "–", "d"), ("loop_reactions", "Reactions that can loop", "–", "d"), ("loop_dimension", "Dimension of the loops", "–", "d"),
    ("ess_min", "Smallest effective sample size", "≥ 400", "d"), ("rhat_max", "Largest R̂", "< 1.01", "4f"),
    ("collective_ess_min", "Smallest effective size of the 13 sums", "≥ 400", "d"), ("collective_rhat_max", "Largest R̂ of the 13 sums", "< 1.01", "4f"),
    ("loops_ess_min", "Smallest effective size after loop removal", "≥ 400", "d"), ("loops_rhat_max", "Largest R̂ after loop removal", "< 1.01", "4f"),
    ("start_rms", "RMS z between the two kinds of start", "< 1.25", "3f"), ("start_max", "Largest z between them", "< 6", "2f"),
    ("chord.mean", "Mean place on the chord", "0.5 ± 0.003", "5f"), ("chord.spread", "Spread of that place, 1 if uniform", "1 ± 0.015", "4f"),
    ("chord.z_mean", "RMS z of the mean place", "< 1.3", "2f"), ("chord.z_spread", "RMS z of the spread", "< 1.3", "2f"),
    ("balance", "Largest \\|S v\\|, mmol/gDW/h", "≤ 1e-6", "e"), ("relative", "Largest \\|S v\\| over turnover", "< 1e-6", "e"), ("violation", "Largest step beyond a bound", "≤ 0", "e"),
    ("step_error", "Error of one step, scaled", "< 1e-6", "e"), ("wall_error", "Error of a wall, scaled", "< 1e-6", "e"),
    ("loops_balance", "Largest \\|S v\\| after loop removal", "≤ 1e-6", "e"), ("loops_moved", "Balance moved by loop removal", "≤ 1e-10", "e"),
    ("loops_violation", "Largest step beyond a bound after it", "≤ 0", "e"), ("stored_balance", "Largest \\|S v\\| of the stored float32", "measured only", "e"),
    ("exchange", "Largest entry of a basis after the pivots", "aim: 2; not judged", "3f"), ("debris", "Rounding cleaned from the basis, over the slack", "≤ 1e-6", "e"),
    ("near_vertices", "Chains started near a vertex", "≥ 16", "d"), ("room", "Room ζ of the case", "≥ 1e-5", "3f")]


def kb(n: int) -> str:
    return f"{n:,}"


def short(x: float, digits: int = 4) -> str:
    """Digits enough to tell numbers apart, with an exponent only where it is needed."""
    return "–" if x is None or not np.isfinite(x) else f"{x:.{digits}g}"


def plain(text: Any) -> str:
    """Text for a table cell: one line, no pipes, no Markdown emphasis from identifiers."""
    return "" if text is None or text != text else re.sub(r"\s+", " ", str(text)).replace("|", "/").strip()


def cells(head: list[str], rows: list[list[Any]]) -> str:
    """A table whose cells may hold escaped pipes."""
    return "\n".join("| " + " | ".join(str(c) for c in r) + " |" for r in [head, ["---"] * len(head), *rows])


class Specification(Numbers):
    def __init__(self, version: str):
        super().__init__(version)
        self.config = yaml.safe_load((CONFIG_DIR / "human_gem_campaign.yaml").read_text())
        self.bounds_csv = pd.read_csv(CONFIG_DIR / "liver_fasting_bounds.csv")
        self.corrections_csv = pd.read_csv(CONFIG_DIR / "human_gem_corrections.csv", dtype=str, keep_default_na=False)

    # ---- sources of the numbers
    @functools.cached_property
    def schema(self) -> dict[str, Any]:
        return json.loads((self.graph_folder() / "schema.json").read_text())

    @functools.lru_cache(maxsize=None)
    def rows_of(self, name: str) -> pd.DataFrame:
        return pd.read_parquet(self.graph_folder() / "tables" / f"{name}.parquet")

    @functools.lru_cache(maxsize=None)
    def tensors(self, name: str = "graph") -> dict[str, tuple[str, list[int]]]:
        from safetensors import safe_open

        with safe_open(self.graph_folder() / f"{name}.safetensors", framework="numpy") as f:
            return {k: (f.get_slice(k).get_dtype(), f.get_slice(k).get_shape()) for k in f.keys()}

    def tensor(self, key: str, name: str = "graph") -> np.ndarray:
        from safetensors import safe_open

        with safe_open(self.graph_folder() / f"{name}.safetensors", framework="numpy") as f:
            return f.get_tensor(key)

    def tests(self, key: str) -> np.ndarray:
        """A check in every run that has it: the runs with a cap keep their loops, so they lack the checks of the loops."""
        a, _, b = key.partition(".")
        return np.array([d["checks"][a][b] if b else d["checks"][a] for d in self.done.values() if a in d["checks"]], dtype=float)

    # ---- identity
    def instance(self) -> str:
        return io.instance_sha(self.V)

    def code(self) -> str:
        found = {d["code_sha"] for d in self.done.values()}
        assert len(found) == 1, "the runs were made with different code"
        return found.pop()

    def gb(self) -> str:
        return f"{sum(p.stat().st_size for p in self.graph_folder().rglob('*') if p.is_file()) / 1e9:.1f} GB"

    # ---- sizes
    def files_table(self) -> str:
        g = self.graph_folder()
        size = lambda pattern: (len(files := [p for p in g.glob(pattern) if p.is_file()]), sum(p.stat().st_size for p in files))
        what = [("graph.safetensors", "node attributes, edges, masks, bounds and flux summaries of every run"), ("structures.safetensors", "atoms and bonds of the compounds, residues of the proteins, measured PAH structures"),
                ("detail.safetensors", "gene-rule trees, microspecies, pKa, covariance factors, literature"), ("fluxes/*.safetensors", "the draws: one file per run"), ("tables/*.parquet", "identifiers, texts and records, one row per item"),
                ("pyg/hetero_data.pt", "the same graph as a PyTorch Geometric `HeteroData`"), ("schema.json", "name, type, shape, unit, meaning, role, source and licence of every attribute"), ("load_bundle.py", "opens the bundle without this repository"),
                ("croissant.json", "description for dataset tools (Croissant)"), ("README.md", "card and data dictionary"), ("LICENSES.md", "terms of every source"), ("checksums.sha256", "SHA-256 of every other file"), ("source/**/*", "the files of the Human-GEM release that the graph was read from")]
        rows = [[f"`{p}`", size(p)[0], kb(size(p)[1]), t] for p, t in what]
        return cells(["File", "Files", "Bytes", "Contents"], rows)

    def nodes_table(self) -> str:
        t, what = self.tensors(), {
            "metabolite": "a chemical species in one compartment", "compound": "a chemical species, in whatever compartment", "reaction": "a column of S: one flux", "gene": "a human gene of the release", "protein": "a UniProt entry",
            "enzyme": "a set of genes that act together", "constraint": "a balance that adds fluxes into a total", "compartment": "a place in the cell", "subsystem": "a pathway name of the release"}
        first = {k: str(self.rows_of(k)["id"].iloc[0]) for k in what}
        def width(k: str) -> int:
            return sum(1 for x in t if x.startswith(f"node/{k}/"))
        return cells(["Node type τ", "Nodes n_τ", "Tensors", "First identifier", "One node is"],
                     [[f"`{k}`", kb(int(self.tensor(f'num_nodes/{k}')[0])), width(k), f"`{first[k]}`", v] for k, v in what.items()])

    def edges_table(self) -> str:
        t, rows = self.tensors(), []
        for k in t:
            if k.startswith("edge/") and k.endswith("/edge_index"):
                _, a, r, b, _ = k.split("/")
                more = [x.split("/")[-1] for x in t if x.startswith(f"edge/{a}/{r}/{b}/") and not x.endswith("edge_index")]
                rows.append([f"(`{a}`, `{r}`, `{b}`)", kb(t[k][1][1]), ", ".join(f"`{m}`" for m in sorted(more)) or "–"])
        return cells(["Edge type (from, relation, to)", "Edges", "Attributes"], rows)

    def networks_table(self) -> str:
        rows = []
        for name in ("liver22", "hepg2", "liver211"):
            n = io.load_network(self.V, name)
            S, r, a = n.S, n.reactions, np.abs(n.S.data)
            per_column, per_row = np.diff(S.indptr), np.diff(S.tocsr().indptr)
            rows.append([f"`{name}`", f"{S.shape[0]:,} × {S.shape[1]:,}", f"{S.nnz:,}", f"{S.nnz / np.prod(S.shape):.2e}", f"{int((n.rows['kind'] == 'total').sum())}", f"{int(((r['lb'] < 0) & (r['ub'] > 0)).sum()):,}",
                         f"{int(r['exchange'].sum()):,}", f"{int(r['added'].sum())}", len(n.corrections), f"{int(np.median(per_column))} / {per_column.max()}", f"{int(np.median(per_row))} / {per_row.max():,}", f"{a.min():g} – {a.max():,.0f}",
                         int((self.cases["network"] == name).sum())])
        return cells(["Network", "S (m × n)", "Nonzeros", "Density", "Totals", "Two-way", "Exchanges", "Added", "Bounds corrected", "Nonzeros per column, median / most", "Per row, median / most", "\\|S\\|, least – most", "Cases"], rows)

    # ---- the liver
    def json_options(self, case: str) -> dict[str, Any]:
        return json.loads(self.cases.loc[case, "options"])

    def fixed_table(self) -> str:
        """The measured fluxes of the average person: published value, the same in our unit, and the windows."""
        i, t = self.inputs, self.bounds_csv
        get = lambda case: i[i["case"] == case].set_index("reaction")
        h, p, bh, bp = get("avg_healthy"), get("avg_pku"), io.load_case(self.V, "avg_healthy"), io.load_case(self.V, "avg_pku")
        at, rows = bh.network.index, []
        for r in h.index.union(p.index, sort=False):
            last = t[(t["reaction"] == r) & t["mean"].notna() & t["condition"].isin(["all", "healthy"])].iloc[-1]
            window = lambda c, table: f"[{short(c.lb[at[r]], 5)}, {short(c.ub[at[r]], 5)}]"
            same = np.isclose(bh.lb[at[r]], bp.lb[at[r]], rtol=1e-12) and np.isclose(bh.ub[at[r]], bp.ub[at[r]], rtol=1e-12)
            rows.append([f"`{r}`", plain(last["name"]), f"{last['mean']:g} ± {last['sd']:g} {last['unit']}", f"{short(h.loc[r, 'mean'])} ± {short(h.loc[r, 'sd'], 3)}", short(h.loc[r, "value"], 5), window(bh, h), "same" if same else window(bp, p)])
        return cells(["Reaction", "Name", "Published, healthy", "Mean ± sd, mmol/gDW/h", "Centre used", "Window, healthy", "Window, PKU"], rows)

    def differing_bounds(self) -> str:
        h, p = io.load_case(self.V, "avg_healthy"), io.load_case(self.V, "avg_pku")
        at = np.flatnonzero((h.lb != p.lb) | (h.ub != p.ub))
        names = self.rows_of("reaction").set_index("id")["equation"]
        w = lambda c, j: f"[{short(c.lb[j], 5)}, {short(c.ub[j], 5)}]"
        return cells(["Column j (from 0)", "Reaction", "Equation", "Healthy [l, u]", "Classic PKU [l, u]"], [[j, f"`{h.ids[j]}`", plain(names[h.ids[j]]), w(h, j), w(p, j)] for j in at])

    def status_table(self) -> str:
        """Reactions of the graph by what decides their flux, for the average person."""
        s, runs = self.tensor("node/reaction/status_run"), self.rows_of("run")["run_id"].tolist()
        cols = ["avg_healthy_s1", "avg_mild_s1", "avg_pku_s1", "nogenes_healthy_s1", "hepg2_healthy_s1", "gem211_healthy_s1"]
        cols = [c for c in cols if c in runs]
        return cells(["Code", "Meaning", *(f"`{c[:-3]}`" for c in cols)], [[k, m, *(kb(int((s[:, runs.index(c)] == k).sum())) for c in cols)] for k, m in enumerate(graph_runs.STATUS)])

    def runs_table(self) -> str:
        split = self.rows_of("run").set_index("run_id")["split"]
        rows = []
        for run, d in self.done.items():
            c, x = self.cases.loc[d["params"]["case"]], d["checks"]
            rows.append([f"`{run}`", d["group"], c["network"], c["condition"], split.get(run, "not in the graph"), f"{x['dimension']:,}", f"{x['reactions']:,}", f"{x['room']:.4f}", f"{x['ess_min']:,.0f}", f"{x['rhat_max']:.4f}", f"{x['balance']:.0e}", f"{d['seconds']:.0f}",
                         f"`{d['sha256']['fluxes.safetensors'][:12]}`"])
        return cells(["Run", "Group", "Network", "Condition", "Split", "d", "Fluxes stored", "Room", "ESS, least", "R̂, most", "Balance", "Seconds", "SHA-256 of the draws, first 12"], rows)

    def checks_all(self) -> str:
        rows = []
        for key, name, limit, form in CHECKS:
            x = self.tests(key)
            show = (lambda v: f"{v:,.0f}") if form == "d" else (lambda v: "0" if v == 0 else f"{v:.1e}") if form == "e" else (lambda v, form=form: f"{v:.{form}}")
            rows.append([f"`{key}`", name, limit, show(x.min()), show(float(np.median(x))), show(x.max())])
        return cells(["Key in `DONE.json`", "Quantity", "Limit", "Least", "Median", "Most"], rows)

    def bounds_appendix(self) -> str:
        t, f = self.bounds_csv, lambda x: "" if x != x else f"{x:g}"
        return cells(["Reaction", "Name", "Condition", "Direction", "Least", "Most", "Mean", "SD", "Unit", "Status", "Since", "Source"],
                     [[f"`{r.reaction}`", plain(r.name_), r.condition, r.positive, f(r.min_), f(r.max_), f(r.mean_), f(r.sd), r.unit + (f"; {r.molar_mass:g} g/mol" if r.molar_mass == r.molar_mass else ""), r.status, r.since, plain(r.source)]
                      for r in t.rename(columns={"name": "name_", "min": "min_", "max": "max_", "mean": "mean_"}).itertuples()])

    def corrections_appendix(self) -> str:
        """One row per reason, with every reaction it closes or makes one-way."""
        t = self.corrections_csv
        bound = lambda x: "keep" if x == "" else x
        rows = []
        for (kind, reason, lb, ub, versions, since), g in t.groupby(["kind", "reason", "lb", "ub", "versions", "since"], sort=False):
            rows.append([kind, len(g), bound(lb), bound(ub), versions.replace(" ", ", "), since, plain(reason), " ".join(f"`{x}`" for x in g["id"]), "; ".join(dict.fromkeys(plain(s) for s in g["source"]))])
        order = {"test": 0, "authors": 1, "energy": 2, "judgement": 3}
        return cells(["Kind", "Reactions", "New l", "New u", "Releases", "Since", "Reason", "Identifiers", "Source"], sorted(rows, key=lambda r: (order[r[0]], -r[1])))

    # ---- the graph
    def dictionary(self, *files: str) -> str:
        """The attributes of some files of the graph, as schema.json gives them. Neighbours that differ only in the name share a row."""
        names = sorted(self.rows_of("source")["name"], key=len, reverse=True)
        source = lambda s: next((n for n in names if s.startswith(n)), s)
        show = lambda k: "" if k is None else "all" if k == 1 else f"{100 * k:.1f} %"
        rows: list[list[Any]] = []
        for a in self.schema["attributes"]:
            if a["file"] in files:
                name = a["name"].split(".parquet:")[-1]
                row = [f"`{name}`", a["dtype"], "×".join(f"{x:,}" for x in a["shape"]), show(a["known"]), a["role"], plain(a["unit"]), plain(a["meaning"]), source(a["source"])]
                if rows and rows[-1][1:] == row[1:]:
                    rows[-1][0] += ", " + row[0]
                else:
                    rows.append(row)
        return cells(["Name", "Type", "Shape", "Known", "Role", "Unit", "Meaning", "Source"], rows)

    def table_columns(self) -> str:
        """The columns of every table: name (type, share known), grouped by meaning."""
        names = sorted(self.rows_of("source")["name"], key=len, reverse=True)
        source = lambda s: next((n for n in names if s.startswith(n)), s)
        out = []
        for f in sorted({a["file"] for a in self.schema["attributes"] if a["file"].startswith("tables/")}):
            groups: dict[tuple[str, ...], list[str]] = {}
            for a in self.schema["attributes"]:
                if a["file"] == f:
                    known = "" if a["known"] in (None, 1) else ", > 99 %" if a["known"] > 0.99 else f", {100 * a['known']:.0f} %" if a["known"] >= 0.01 else ", < 1 %"
                    groups.setdefault((a["role"], plain(a["unit"]), plain(a["meaning"]), source(a["source"])), []).append(f"`{a['name'].split('.parquet:')[-1]}` ({a['dtype']}{known})")
            name = f.removeprefix("tables/").removesuffix(".parquet")
            out.append(f"**`{name}`**, {len(self.rows_of(name)):,} rows\n\n" + cells(["Columns (type, share known when not all)", "Role", "Unit", "Meaning", "Source"], [[", ".join(v), k[0], k[1], k[2], k[3]] for k, v in groups.items()]))
        return "\n\n".join(out)

    def roles(self) -> str:
        x = pd.Series([a["role"] for a in self.schema["attributes"]]).value_counts()
        what = {"input": "the same in every run; may be given to a model", "condition": "known before the sampling and different in every run; may be given to a model that is told which run it looks at", "target": "computed from the draws: the answer, never an input", "info": "identifiers, texts, records and pointers"}
        return cells(["Role", "Attributes", "Meaning"], [[f"`{k}`", int(x[k]), what[k]] for k in what])

    def vocabulary(self) -> str:
        v, rows = self.rows_of("vocab"), []
        for a, g in v.groupby("attribute", sort=False):
            rows.append([f"`{a}`", len(g), "; ".join(f"{c} {plain(l)}" for c, l in zip(g["code"], g["label"]))])
        return cells(["Attribute", "Entries", "Code or column, and what it is"], rows)

    def graph_checks(self) -> str:
        found = json.loads((io.base_dir() / self.V / "graph" / "check.json").read_text())
        return cells(["#", "Check", "Passes", "What it found"], [[i + 1, plain(k), "yes" if v["ok"] else "NO", plain(v["note"])] for i, (k, v) in enumerate(found.items())])

    def graph_check_count(self) -> str:
        found = json.loads((io.base_dir() / self.V / "graph" / "check.json").read_text())
        return f"{sum(v['ok'] for v in found.values())} of {len(found)}"

    def sources(self) -> str:
        s = self.rows_of("source")
        return cells(["Source", "Version", "Licence", "Address", "Credit"], [[plain(x) for x in r] for r in s[["name", "version", "licence", "url", "credit"]].itertuples(index=False)])

    def downloads(self) -> str:
        """Files with a fixed address that the object was made from, with the SHA-256 recorded when they were downloaded."""
        from pku_wbm.paths import raw_dir

        used = ["human_gem_2_2_0", "human_gem", "hepg2_exchange", "hpa_v26", "uniprot_prott5", "uniprot_rdf", "chebi_flat_files", "go_annotations", "ncbi_gene_summary", "orphadata", "clingen_gene_validity", "pah_experimental_structures"]
        m = pd.read_csv(raw_dir() / "MANIFEST.tsv", sep="\t")
        unused = ("rna_immune_cell", "rna_tissue_hpa", "hepg2-0", "hepg2-22")
        rows = [[f"`{s}`", f"[{Path(r.relpath).name}]({r.url})", kb(r.bytes), f"`{r.sha256}`"] for s in used for r in m[m["source_id"] == s].itertuples() if not Path(r.relpath).name.startswith(unused)]
        return cells(["Entry of `config/sources.yaml`", "File", "Bytes", "SHA-256"], rows)

    def energy_files(self) -> str:
        """The two data files of the eQuilibrator packages, as installed."""
        rows = []
        for package, name in (("equilibrator_cache_data", "mini_compounds.sqlite"), ("component_contribution", "data/cc_params.npz")):
            path = thermo._package_file(package, name)
            rows.append([f"`{package}/{name}`", kb(Path(path).stat().st_size), f"`{io.sha256(path)}`"])
        return cells(["File", "Bytes", "SHA-256"], rows)

    def identifiers(self) -> str:
        t = self.rows_of("identifier_status").groupby(["namespace", "status"]).size().unstack(fill_value=0)
        return cells(["Namespace", *t.columns], [[k, *(kb(int(x)) for x in r)] for k, r in zip(t.index, t.to_numpy())])

    def bound_changes(self) -> str:
        t = self.rows_of("bound_change").groupby(["stage", "case"]).size().unstack(fill_value=0)
        order = ["corrections", "liver setting", "gene expression", "mass balance", "measurement"]
        return cells(["Stage", *(f"`{c}`" for c in t.columns)], [[k, *(kb(int(x)) for x in t.loc[k])] for k in order if k in t.index])

    def elements(self) -> str:
        return cells(["Column", *map(str, range(len(formula.ELEMENTS)))], [["Element", *formula.ELEMENTS], ["Atomic mass, Da", *(f"{formula.ATOMIC_MASS[e]:g}" if e in formula.ATOMIC_MASS else "–" for e in formula.ELEMENTS)]])

    def compartments(self) -> str:
        names = self.rows_of("compartment").set_index("id")["name"]
        count = self.rows_of("metabolite")["compartment"].value_counts()
        return cells(["Code", "Compartment", "Metabolites", "pH", "Ionic strength, M", "Electric potential, mV"], [[f"`{c}`", names[c], kb(int(count[c])), *(f"{x:g}" for x in thermo.CONDITIONS[c])] for c in core.COMPARTMENTS])

    def currency(self) -> str:
        return ", ".join(sorted(core.CURRENCY, key=str.lower))

    def chains(self, entry: str) -> str:
        """The chains of a measured structure with their number of residues."""
        x = self.rows_of("experimental_structure")
        return ", ".join(f"{r.chain} {r.residues}" for r in x[x["entry"] == entry].itertuples())

    def how_many(self, table_name: str, column: str, value: Any) -> str:
        """Rows of a table of the graph with this value in this column."""
        return kb(int((self.rows_of(table_name)[column] == value).sum()))

    def patterns(self, name: str) -> str:
        """A table of SMARTS of graph/compounds.py, read from its source because the module needs RDKit."""
        known: dict[str, Any] = {}
        for node in ast.parse((PROJECT_ROOT / "src" / "pku_wbm" / "graph" / "compounds.py").read_text()).body:
            if isinstance(node, ast.Assign) and (key := getattr(node.targets[0], "id", "")) in ("_ACYL", "ACIDS", "BASES", "JOIN", "BY_HAND"):
                known[key] = eval(compile(ast.Expression(node.value), "compounds.py", "eval"), {"_patterns": list, **known})
        x, code = known[name], lambda s: "`" + str(s).replace("|", "\\|") + "`"
        if name == "BY_HAND":
            return cells(["Compound", "SMILES", "Why"], [[f"`{k}`", code(s), why] for k, (s, why) in x.items()])
        if name == "JOIN":
            return cells(["Carrier", "Reaction SMARTS"], [[k, code(s)] for k, s in x.items()])
        return cells(["Order", "Group", "SMARTS, proton site first", "pKa, approximate"], [[i + 1, plain(a), code(s), f"{pka:g}"] for i, (a, s, pka) in enumerate(x)])

    def amino_acids(self) -> str:
        x = liver_model.AMINO_ACIDS
        return ", ".join(f"{plain(v)} (`{k}`)" if str(k).startswith("MAR") else f"{plain(k)} (`{v}`)" for k, v in (x.items() if isinstance(x, dict) else ((i, i) for i in x)))

    def units(self) -> str:
        """What one unit of the table of bounds is in mmol/gDW/h."""
        rows = []
        for name, value in liver_bounds.UNITS.items():
            factor = value if isinstance(value, (int, float)) else None
            rows.append([name, short(factor, 6) if factor is not None else str(value)])
        return cells(["Unit of the source", "Factor to mmol/gDW/h"], rows)

    # ---- results saved as tables
    def residues(self) -> str:
        """The codes of the amino acids in residue_aa."""
        from pku_wbm.graph.proteins import RESIDUES

        return ", ".join(f"{i} {r}" for i, r in enumerate(RESIDUES))

    def ranges_table(self) -> str:
        t = self.saved("ranges")
        return cells(["Least and greatest value by linear programs", "Windows, SD", "Least, µmol/gDW/h", "Greatest"],
                     [[plain(r.what), f"{r.window_sd:g}" if r.window_sd else "those of the run", short(1000 * r.low, 3), short(1000 * r.high, 3)] for r in t.itertuples()])

    def scores_table(self) -> str:
        """One row per flux with a mean, one column per person: (mean of the person - mean of the average person) / sd."""
        x = self.inputs
        base = x[x["case"] == "avg_healthy"].set_index("reaction")
        who = [f"p{k:02d}" for k in range(20)]
        score = {p: (x[x["case"] == f"{p}_healthy"].set_index("reaction")["mean"] - base["mean"]) / base["sd"] for p in who}
        return cells(["Flux", *who], [[f"`{r}`", *(f"{score[p][r] + 0:.2f}" for p in who)] for r in base.index])

    def expected_table(self) -> str:
        """What another build must give: numbers that must be equal, then means with five standard errors of the difference of two runs."""
        from report_human_gem_sampling import summary

        t = self.tensors()
        nodes = sum(int(self.tensor(k)[0]) for k in t if k.startswith("num_nodes/"))
        edges = sum(v[1][1] for k, v in t.items() if k.endswith("/edge_index"))
        c = lambda run: self.check(run)
        dims = ", ".join(f"{c(r)['dimension']:,} ({n})" for n, r in (("liver", "avg_healthy_s1"), ("without gene rules", "nogenes_healthy_s1"), ("HepG2", "hepg2_healthy_s1"), ("release 2.1.1", "gem211_healthy_s1")))
        loops = ", ".join(f"{c(r)['loop_reactions']:,} of dimension {c(r)['loop_dimension']:,} ({n})" for n, r in (("liver", "avg_healthy_s1"), ("without gene rules", "nogenes_healthy_s1"), ("HepG2", "hepg2_healthy_s1")))
        equal = [["SHA-256 of the instance", f"`{self.instance()}`"], ["Nodes, edges", f"{nodes:,}, {edges:,}"], ["Reactions open in the average liver", "5,999"], ["Dimension d", dims],
                 ["Reactions that can loop", loops], ["Reactions with some flux in some run of the graph", f"{t['node/reaction/is_active'][1][0] and int(self.tensor('node/reaction/is_active').sum()):,}"],
                 ["Runs that pass every check", f"{len(self.done)} of {len(self.done)}"], ["Checks of the graph that pass", self.graph_check_count()]]
        rows = []
        for r, name in (("MAR08539", "PAH"), ("MAR06725", "transamination of phenylalanine"), ("MAR09064", "tyrosine exchange"), ("MAR09043", "phenylalanine exchange"), ("MAR06772", "tyrosine breakdown (HPD)"),
                        ("MAR09048", "O₂ exchange"), ("MAR09034", "glucose exchange"), ("MAR09438", "urea exchange"), ("MAR06916", "ATP synthase"), ("MAR04145", "citrate synthase")):
            row = [f"`{r}`", name]
            for run in ("avg_healthy_s1", "avg_mild_s1", "avg_pku_s1"):
                s = summary(self.V, run).loc[r]
                row.append(f"{short(1000 * s['mean'], 4)} ± {short(5000 * s['sd'] * (2 / s['ess']) ** 0.5, 1)}")
            rows.append(row)
        return ("**Must be equal:**\n\n" + cells(["Quantity", "Value"], equal) + "\n\n**Mean fluxes of the average person,** in µmol/gDW/h, seed 1, with the tolerance for another run:\n\n"
                + cells(["Reaction", "Flux", "Healthy", "Mild PKU", "Classic PKU"], rows))

    def saved_table(self, name: str, columns: dict[str, str], digits: int = 3, most: int | None = None) -> str:
        t = self.saved(name)
        t = t[list(columns)] if most is None else t[list(columns)].head(most)
        show = lambda x: ("yes" if x else "no") if isinstance(x, (bool, np.bool_)) else short(x, digits) if isinstance(x, (float, np.floating)) else f"{x:,}" if isinstance(x, (int, np.integer)) else plain(x)
        return cells(list(columns.values()), [[show(x) for x in r] for r in t.itertuples(index=False)])


def numbered(text: str, strict: bool) -> str:
    """Give numbers, in order, to the labels (E:name), (A:name) and (H:name) of equations, algorithms and assumptions.

    A label is defined in the \\text{} of an equation, in a line that starts with **Algorithm, or in the first cell of a row."""
    defined = {"E": re.findall(r"\\text\{\(E:([\w-]+)\)\}", text), "A": re.findall(r"^\*\*Algorithm \(A:([\w-]+)\)", text, re.M),
               "H": re.findall(r"^\| \(H:([\w-]+)\) \|", text, re.M)}
    used = set(re.findall(r"\(([EAH]):([\w-]+)\)", text))
    if twice := {f"{k}:{x}" for k, v in defined.items() for x in v if v.count(x) > 1}:
        raise SystemExit(f"labels defined twice: {sorted(twice)}")
    if strict and (lost := sorted(f"{k}:{x}" for k, x in used if x not in defined[k])):
        raise SystemExit(f"labels without definition: {lost}")
    number = {(k, x): i for k, v in defined.items() for i, x in enumerate(v, 1)}
    return re.sub(r"\(([EAH]):([\w-]+)\)", lambda m: f"({m[1]}{number.get((m[1], m[2]), '?' + m[2])})", text)


def letters(text: str) -> str:
    """Script and blackboard letters of the equations as characters: GitHub writes MathML, and browsers ignore its styles of letters."""
    script = dict(zip("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "𝒜ℬ𝒞𝒟ℰℱ𝒢ℋℐ𝒥𝒦ℒℳ𝒩𝒪𝒫𝒬ℛ𝒮𝒯𝒰𝒱𝒲𝒳𝒴𝒵"))
    double = dict(R="ℝ", E="𝔼", Z="ℤ", N="ℕ")
    return re.sub(r"\\math(cal|bb)\s*(?:\{([A-Z])\}|([A-Z]))", lambda m: "{" + (script if m[1] == "cal" else double)[m[2] or m[3]] + "}", text)


def anchors(text: str) -> set[str]:
    """The addresses that GitHub gives to the headings."""
    heads = re.findall(r"^#+ (.+)$", re.sub(r"^```.*?^```", "", text, flags=re.M | re.S), re.M)
    return {re.sub(r"[^\w\- ]", "", h.lower()).replace(" ", "-") for h in heads}


def render(version: str, only: str | None = None) -> str:
    spec = Specification(version)
    names = dict(kb=kb, np=np) | {k: getattr(spec, k) for k in dir(spec) if not k.startswith("_")}
    files = sorted(p for p in PARTS.glob("*.md") if only is None or p.name.startswith(only))
    text = "\n\n".join(p.read_text().strip() for p in files) + "\n"

    def value(m: re.Match[str]) -> str:
        x = eval(m[1], dict(names))
        if not isinstance(x, (str, int, float, np.number)):  # a method without its parentheses would print its address
            raise SystemExit(f"{m[0]} gives {type(x).__name__}, not text or a number")
        return str(x)

    text = re.sub(r"\{\{ (.+?) \}\}", value, text)
    text = letters(numbered(re.sub(r"\n{3,}", "\n\n", text), strict=only is None))
    if only is None and (lost := sorted(set(re.findall(r"\]\(#([^)]+)\)", text)) - anchors(text))):
        raise SystemExit(f"links without heading: {lost}")
    return text


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", default=CURRENT)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--part")
    a = ap.parse_args()
    text = render(a.version, a.part)
    if a.part:
        print(text)
        return 0
    if (size := len(text.encode())) > LIMIT:
        raise SystemExit(f"{size:,} bytes: over the {LIMIT:,} that GitHub shows as a page")
    if a.check:
        same = TARGET.exists() and TARGET.read_text() == text
        print("the specification agrees with the saved results" if same else "the specification differs from the saved results")
        return int(not same)
    TARGET.write_text(text)
    print(f"{TARGET.relative_to(PROJECT_ROOT)}: {size:,} bytes, {text.count(chr(10)):,} lines")
    return 0


if __name__ == "__main__":
    sys.exit(main())
