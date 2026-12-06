"""PAH genotype → residual activity and expected phenotype (clinical layer, pass 1).

Two public resources, parsed by scripts/parse_biopku.py into $PKU_WBM_DATA/interim (copyrighted, not in the repo):

* in-vitro activity of single variants, % of wild type (BIOPKU table; Himmelreich et al. 2018);
* allelic phenotype values, APV 0-10 (Garbade et al. 2019). The genotypic phenotype value is the higher APV of the
  two alleles; GPV 0-2.7 classic PKU, 2.8-6.6 mild PKU, 6.7-10 mild hyperphenylalaninaemia (MHP).

Residual activity of a genotype: r = mean over the two alleles of a**gamma, a being the allele's in-vitro activity
as a fraction (capped at 1). gamma = 1 uses the in-vitro numbers as they are. They overstate what the enzyme does
in a patient (classic-PKU variants average 21 % in vitro), so scripts/run_clinical.py also calibrates one gamma > 1
against the APV classes. Variants that cannot make protein (nonsense, frameshift, splice site, start loss) count
as 0 when the in-vitro table lacks them.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

from ..paths import interim_dir

GPV_CLASSIC_MAX = 2.7
GPV_MILD_MAX = 6.6
PHE_CLASSIC = 1200.0  # µmol/L off diet: above, classic PKU
PHE_MILD = 600.0      # 600-1200 mild PKU
PHE_MHP = 120.0       # 120-600 mild hyperphenylalaninaemia; below, normal
CLASSES = ("classic", "mild", "MHP")
WILD_TYPE = "WT"

# Genotypes for the report: frequent alleles in Europe and Latin America, from null to mild (allele 1, allele 2).
PANEL = [
    ("p.R408W", "p.R408W"), ("IVS10-11G>A", "IVS10-11G>A"), ("p.R408W", "p.R261Q"), ("p.R261Q", "p.R261Q"),
    ("p.V388M", "IVS10-11G>A"), ("p.V388M", "p.V388M"), ("p.I65T", "p.R408W"), ("p.L48S", "p.R408W"),
    ("p.Y414C", "p.R408W"), ("p.Y414C", "p.Y414C"), ("p.E390G", "p.R408W"), ("p.A300S", "p.R408W"),
    ("p.A403V", "p.R408W"),
]

_NULL = re.compile(r"(\*|fs|^IVS|^c\..*[+-]\d+[ACGT]>|^p\.M1[A-Z]$|del|ins|dup)")


def classify_gpv(gpv: float) -> str:
    return "classic" if gpv <= GPV_CLASSIC_MAX else "mild" if gpv <= GPV_MILD_MAX else "MHP"


def classify_phe(phe: float) -> str:
    """Phenotype from blood Phe off diet (µmol/L)."""
    return "classic" if phe > PHE_CLASSIC else "mild" if phe > PHE_MILD else "MHP" if phe > PHE_MHP else "normal"


def is_null(variant: str) -> bool:
    """Nonsense, frameshift, splice-site, start-loss and indel variants (no functional protein expected)."""
    return bool(_NULL.search(variant))


def load_tables(folder: Path | None = None) -> tuple[dict[str, float], dict[str, float]]:
    """(activity as a fraction of wild type, APV) by variant name, from the parsed BIOPKU tables."""
    folder = folder or interim_dir()
    activity, apv = {}, {}
    with (folder / "biopku_in_vitro.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["activity_pct"] != "":
                activity[row["variant"]] = float(row["activity_pct"]) / 100.0
    with (folder / "biopku_apv.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            apv.setdefault(row["variant"], float(row["apv"]))
    return activity, apv


def allele_activity(variant: str, activity: dict[str, float]) -> float | None:
    """In-vitro activity of one allele as a fraction (wild type 1, null variants 0), None if unknown."""
    if variant == WILD_TYPE:
        return 1.0
    if variant in activity:
        return min(activity[variant], 1.0)
    return 0.0 if is_null(variant) else None


def residual_activity(a1: str, a2: str, activity: dict[str, float], gamma: float = 1.0) -> float | None:
    """r of a genotype: the mean of the two alleles' activity**gamma."""
    values = [allele_activity(a, activity) for a in (a1, a2)]
    if any(v is None for v in values):
        return None
    return sum(v ** gamma for v in values) / 2.0


def gpv(a1: str, a2: str, apv: dict[str, float]) -> float | None:
    """Genotypic phenotype value: the higher APV of the two alleles (wild type counts as 10)."""
    values = [10.0 if a == WILD_TYPE else apv.get(a) for a in (a1, a2)]
    return None if any(v is None for v in values) else max(values)


__all__ = ["PANEL", "CLASSES", "WILD_TYPE", "classify_gpv", "classify_phe", "is_null", "load_tables",
           "allele_activity", "residual_activity", "gpv", "GPV_CLASSIC_MAX", "GPV_MILD_MAX", "PHE_CLASSIC",
           "PHE_MILD", "PHE_MHP"]
