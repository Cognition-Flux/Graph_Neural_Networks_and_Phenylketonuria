"""Parse the two BIOPKU tables with pdfplumber (no other reader touches the PDFs).

Inputs ($PKU_WBM_DATA/raw/BIOPKU, fetched by scripts/fetch_inputs.py; copyrighted, never committed):
  PAH_in_vitro_expression_data.pdf   variant, cDNA change, APV, % PAH activity in five expression systems
                                     (COS, E. coli, TNT-T7, HEK293, PRO system), % PAH protein
  APV.pdf                            variant, cDNA change, allelic phenotype value (Garbade et al. 2019)

Outputs ($PKU_WBM_DATA/interim, not in the repository):
  biopku_in_vitro.tsv   variant, cdna, apv, activity_cos, activity_other, activity_pct, n_values, raw cells
  biopku_apv.tsv        variant, cdna, apv

`activity_pct` is the residual activity used downstream: the mean of the COS-cell values (the system of
Himmelreich et al. 2018) when there are any, otherwise the mean over the other systems. A cell can hold several
measurements, one per line; "*" marks are dropped; "<1" counts as 0.5.

Usage: uv run python scripts/parse_biopku.py
"""

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

import pdfplumber

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pku_wbm.paths import interim_dir, raw_dir  # noqa: E402

VARIANT = re.compile(r"^(p\.|c\.|IVS)\S+")
SYSTEMS = ["cos", "ecoli", "tnt_t7", "hek293", "pro_system"]


def numbers(cell: str | None) -> list[float]:
    """Every measurement in a cell: one per line, '*' dropped, '<1' -> 0.5, ranges 'a-b' -> their mean."""
    out = []
    for part in re.split(r"[\n;]", cell or ""):
        part = part.replace("*", "").replace("%", "").strip()
        if not part:
            continue
        if m := re.fullmatch(r"<\s*(\d+(?:\.\d+)?)", part):
            out.append(float(m.group(1)) / 2)
        elif m := re.fullmatch(r"(\d+(?:\.\d+)?)\s*[-–]\s*(\d+(?:\.\d+)?)", part):
            out.append((float(m.group(1)) + float(m.group(2))) / 2)
        elif re.fullmatch(r"\d+(?:\.\d+)?", part):
            out.append(float(part))
    return out


def tables(pdf_path: Path):
    with pdfplumber.open(pdf_path) as pdf:
        for page in pdf.pages:
            for table in page.extract_tables():
                for row in table:
                    yield [(c or "").strip() for c in row]


def mean(v: list[float]) -> float | None:
    return sum(v) / len(v) if v else None


def parse_in_vitro(pdf_path: Path) -> list[dict]:
    rows = []
    for r in tables(pdf_path):
        if len(r) < 9 or not VARIANT.match(r[0]):
            continue
        per_system = {s: numbers(r[3 + i]) for i, s in enumerate(SYSTEMS)}
        cos = per_system["cos"]
        other = [x for s in SYSTEMS[1:] for x in per_system[s]]
        used = cos or other
        apv = numbers(r[2])
        rows.append(dict(variant=r[0].replace("\n", ""), cdna=r[1].replace("\n", ""), apv=apv[0] if apv else "",
                         activity_cos="" if not cos else round(mean(cos), 3),
                         activity_other="" if not other else round(mean(other), 3),
                         activity_pct="" if not used else round(mean(used), 3),
                         n_values=len(cos) + len(other),
                         **{f"raw_{s}": r[3 + i].replace("\n", "|") for i, s in enumerate(SYSTEMS)}))
    return rows


def parse_apv(pdf_path: Path) -> list[dict]:
    rows = []
    for r in tables(pdf_path):
        if len(r) < 3 or not VARIANT.match(r[0]):
            continue
        apv = numbers(r[2])
        if apv:
            rows.append(dict(variant=r[0].replace("\n", ""), cdna=r[1].replace("\n", ""), apv=apv[0]))
    return rows


def write(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    src = raw_dir() / "BIOPKU"
    vitro = parse_in_vitro(src / "PAH_in_vitro_expression_data.pdf")
    apv = parse_apv(src / "APV.pdf")
    write(interim_dir() / "biopku_in_vitro.tsv", vitro)
    write(interim_dir() / "biopku_apv.tsv", apv)
    with_act = [r for r in vitro if r["activity_pct"] != ""]
    print(f"in vitro: {len(vitro)} variants, {len(with_act)} with an activity "
          f"({sum(r['activity_cos'] != '' for r in vitro)} from COS cells)")
    print(f"APV: {len(apv)} variants; APV = 0: {sum(r['apv'] == 0 for r in apv)}, "
          f"0 < APV <= 2.7: {sum(0 < r['apv'] <= 2.7 for r in apv)}, "
          f"2.7 < APV <= 6.6: {sum(2.7 < r['apv'] <= 6.6 for r in apv)}, > 6.6: {sum(r['apv'] > 6.6 for r in apv)}")
    a = {r["variant"]: r["apv"] for r in apv}
    v = {r["variant"]: r["activity_pct"] for r in vitro}
    for name in ("p.R408W", "p.R261Q", "p.Y414C", "p.A403V", "p.I65T", "p.L48S", "p.R158Q", "p.E390G", "p.V388M",
                 "p.R252W", "p.P281L", "p.A300S", "p.R243*", "c.1066-11G>A", "c.1315+1G>A"):
        print(f"  {name:14s} APV {a.get(name, '-')!s:>5}  activity {v.get(name, '-')!s:>7} %")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
