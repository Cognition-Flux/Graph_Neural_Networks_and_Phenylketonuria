"""The authors' input tables (infant-WBM-paper/inputs), read with MATLAB's semantics.

MATLAB details reproduced here:
* `xlsread` numeric output drops leading/trailing rows and columns that hold no number; its text output drops only
  rows and columns that are entirely empty. Indices into either are 1-based in the MATLAB code.
* `makeActivityModel` drops the day column, so `activityModel(age)` is the value of day age-1.
* `integrateNBSMetaboliteConcentrations` formats the bounds with `num2str` (5 significant digits for values < 10),
  and `physiologicalConstraintsHMDBbased` parses them back, so the bounds carry that rounding.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

from ..matlab_compat import num2str
from ..paths import raw_dir

TARGET_ROW = 2  # 'target weight' row of the OrganWeight sheet in xlsread numeric coordinates (1-based)


def paper_dir() -> Path:
    return raw_dir() / "infant-WBM-paper"


def inputs_dir() -> Path:
    return paper_dir() / "inputs"


INITIAL_WEIGHT = {"male": 3.3, "female": 3.2}
REF_WEIGHTS = {"female": "results/3_2_Results/female_growth_models/reference_data/baby_girl_weight.csv",
               "male": "results/3_2_Results/male_growth_models/reference_data/baby_boy_weight.csv"}


def infant_wbm_weight(sex: str, age: int) -> float:
    """infantWBM.m: the initial weight (kg) on day 1, else round(reference weight(age-1)/1000, 4)."""
    from ..matlab_compat import mround
    if age == 1:
        return INITIAL_WEIGHT[sex]
    w = pd.read_csv(paper_dir() / REF_WEIGHTS[sex])["Var1"].to_numpy(float)
    return float(mround(w[age - 2] / 1000, 4))


# ---------------------------------------------------------------- xlsread

def _is_number(v) -> bool:
    return isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool) and not (
        isinstance(v, float) and math.isnan(v))


def _is_empty(v) -> bool:
    return v is None or (isinstance(v, float) and math.isnan(v)) or (isinstance(v, str) and v == "")


@lru_cache(maxsize=None)
def xlsread(path: str, sheet: str | int = 0) -> tuple[np.ndarray, list[list[str]]]:
    """(num, txt) as MATLAB's basic-mode xlsread returns them; index them 1-based via `.at1()` helpers or -1."""
    raw = pd.read_excel(path, sheet_name=sheet, header=None, dtype=object).to_numpy(dtype=object)
    nonempty = np.vectorize(lambda v: not _is_empty(v), otypes=[bool])(raw)
    rows = np.flatnonzero(nonempty.any(axis=1))
    cols = np.flatnonzero(nonempty.any(axis=0))
    txt_block = raw[rows[0]:rows[-1] + 1, cols[0]:cols[-1] + 1]
    txt = [["" if (_is_empty(v) or _is_number(v)) else str(v) for v in row] for row in txt_block]
    isnum = np.vectorize(_is_number, otypes=[bool])(raw)
    nrows = np.flatnonzero(isnum.any(axis=1))
    ncols = np.flatnonzero(isnum.any(axis=0))
    block = raw[nrows[0]:nrows[-1] + 1, ncols[0]:ncols[-1] + 1]
    num = np.array([[float(v) if _is_number(v) else np.nan for v in row] for row in block], dtype=float)
    return num, txt


# ---------------------------------------------------------------- physiology (newbornPhysiolDefaultParameters)

@dataclass
class Physiology:
    sex: str
    weight: float  # kg
    age: int  # days
    organ_names: list[str]
    organ_weights: np.ndarray  # g, scaled to the body weight
    organ_fractions: np.ndarray  # of body weight, from the reference baby
    heart_rate: float = 140.0
    stroke_volume: float = 0.0
    cardiac_output: float = 0.0
    hematocrit: float = 0.4
    creatinine_ur_max: float = 61.0
    creatinine_ur_min: float = 27.0
    mcon_default_bc: float = 20.0
    mcon_default_csf: float = 20.0
    mcon_default_ur_max: float = 20.0
    mcon_default_ur_min: float = 0.0
    csf_flow_rate: float = 0.0
    csf_blood_flow_rate: float = 0.52
    urine_flow_rate: float = 0.0
    gfr: float = 40.0
    blood_flow_txt: list[list] = field(default_factory=list)  # bloodFlowData after the exclusions
    blood_flow_row: int = 5
    blood_flow_perc_col: tuple[int, int] = (2, 3)
    blood_flow_organ_col: int = 1


def physiology(sex: str, weight: float, age: int, workbook: str = "OrganWeightFractAge.xlsx") -> Physiology:
    """newbornPhysiolDefaultParameters, then create_newborn's line that sets OrgansWeights(:,2) = fraction·weight·1000.

    The second step replaces the scaled weights by fraction × body weight; with the reference fractions these are
    equal up to rounding (fraction = organ/target, scaled = organ·weight/target).
    """
    path = str(inputs_dir() / workbook)
    num, txt = xlsread(path, "OrganWeight")
    col = 0 if sex == "male" else 1
    target = num[TARGET_ROW - 1, col]
    organ = num[TARGET_ROW:, col]
    names = [row[0] for row in txt[5:]]
    if len(names) != len(organ):
        raise ValueError(f"{len(names)} organ names but {len(organ)} organ weights in {workbook}")
    frac = organ / target
    p = Physiology(sex=sex, weight=weight, age=age, organ_names=names, organ_weights=frac * weight * 1000.0,
                   organ_fractions=frac)
    p.stroke_volume = max(10.0, (1.77 + 0.28) * weight)
    p.cardiac_output = p.heart_rate * p.stroke_volume
    p.csf_flow_rate = (2.78 - 2.23 * 0 + 0.97 * math.log(age / 365) + 2.26 * math.log(weight)) / 60
    p.urine_flow_rate = 2 * weight * 24
    fnum, ftxt = xlsread(path, "OrganFlowFractionScaled")
    flow = [list(r) for r in ftxt]
    for i in range(fnum.shape[0]):  # bloodFlowData(3:end, 2:end) = num2cell(Numbers)
        for j in range(fnum.shape[1]):
            flow[2 + i][1 + j] = fnum[i, j]
    exclude = ["WBC", "Lymphocytes", "Bcells", "CD4Tcells", "CD8Tcells", "Nkcells", "Monocyte", "Platelet", "RBC"]
    p.blood_flow_txt = [r for r in flow if not any(e in str(r[0]) for e in exclude)]  # MATLAB contains()
    return p


# ---------------------------------------------------------------- daily tables

@lru_cache(maxsize=None)
def milk_model() -> np.ndarray:
    """milkModel_nbs.txt: column 0 day (1-based), column 1 milk intake in g/day; row age-1 is used for age."""
    return np.loadtxt(inputs_dir() / "milkModel_nbs.txt")


def milk_intake(age: int) -> float:
    return float(milk_model()[age - 1, 1])


@lru_cache(maxsize=None)
def activity_model(amplitude: float = 14.4) -> np.ndarray:
    a = np.loadtxt(inputs_dir() / "activityModel.txt")
    return a[:, 1] * amplitude


def activity(age: int, amplitude: float = 14.4) -> float:
    """activityModel(age) in MATLAB: row `age` (1-based) of the file, i.e. the value of day age-1."""
    return float(activity_model(amplitude)[age - 1])


@lru_cache(maxsize=None)
def brain_atp_table() -> pd.DataFrame:
    return pd.read_csv(inputs_dir() / "brainATPdemand.csv")


def brain_atp(age: int) -> float:
    """brainATP{age,2}: row `age` of the table (1-based), column Brain_atp."""
    return float(brain_atp_table().iloc[age - 1, 1])


@lru_cache(maxsize=None)
def lys_lcy_diet() -> pd.DataFrame:
    return pd.read_csv(inputs_dir() / "LysLcyDiet.csv")


# ---------------------------------------------------------------- NBS profile (integrateNBSMetaboliteConcentrations)

@lru_cache(maxsize=None)
def nbs_profile(sex: str) -> pd.Series:
    """First data row of dummy_normal_<sex>.xlsx, as readtable reads it (first row = variable names)."""
    df = pd.read_excel(inputs_dir() / f"dummy_normal_{sex}.xlsx", header=0)
    return df.iloc[0]


@lru_cache(maxsize=None)
def variation_coefficients() -> dict[str, float]:
    raw = pd.read_excel(inputs_dir() / "variation_coefficient.xlsx", header=None)
    names = raw.iloc[0].tolist()
    values = None
    for i in range(1, raw.shape[0]):  # readtable keeps the numeric row; text rows are header/description
        row = raw.iloc[i].tolist()
        if all(_is_number(v) for v in row):
            values = [float(v) for v in row]
            break
    if values is None:
        raise ValueError("no numeric row in variation_coefficient.xlsx")
    return dict(zip(names, values))


def nbs_bounds(profile: pd.Series) -> list[tuple[str, str, str]]:
    """(metabolite, min, max) in µM as strings, exactly as integrateNBSMetaboliteConcentrations builds them.

    Columns 6..end-1 (1-based) of the table row are the metabolites; the CV is capped at 0.1.
    """
    var = variation_coefficients()
    out = []
    names = list(profile.index)
    for j in range(5, len(names) - 1):
        met = names[j]
        conc = float(profile.iloc[j])
        v = min(var[met], 0.1) if met in var else float("nan")
        lo = max(conc * (1 - v), 0.0)
        hi = conc * (1 + v)
        out.append((met, num2str(lo), num2str(hi)))
    return out
