"""Diet of the infant day models: getMetaboliteFlux (COBRA @ddc4f8db2e) and NewbornsetDietConstraints (authors).

The breast-milk composition comes from COBRA's fdTable.mat (a MATLAB table, decoded with mat-io); its column
`Milk_Human_Mature_Fluid` is mmol per 100 g. The day's diet is that column times milk_intake/100.
"""

from __future__ import annotations

import re
from functools import lru_cache

import numpy as np

from ..paths import raw_dir
from .matmodel import MatModel

NUTRITION_REF = "ddc4f8db2e"
AGORA_REFS = ("855551bbb6", "478fe8d168", "6751a0e9b5")  # which one the authors used is settled by regression

DIET_COMPONENTS = ["Diet_EX_chol[d]", "Diet_EX_met_L[d]", "Diet_EX_pe_hs[d]", "Diet_EX_hmcr[d]", "Diet_EX_glc_D[d]",
                   "Diet_EX_ile_L[d]", "Diet_EX_lys_L[d]", "Diet_EX_val_L[d]", "Diet_EX_phe_L[d]", "Diet_EX_thr_L[d]",
                   "Diet_EX_leu_L[d]", "Diet_EX_thmmp[d]", "Diet_EX_gudac[d]"]
DIET_MINIMA = {
    "male": [3.5, 8.3, 30, 0.84, 8.3, 2, 3.1, 2.4, 3, 2.4, 5, 0.84, 0.84],
    "female": [3.96, 8.3, 30, 1.18, 8.3, 2, 3.1, 2.92, 3, 2.4, 5, 0.84, 0.84],
}
MISSING_DIET_50 = ["Diet_EX_asn_L[d]", "Diet_EX_gln_L[d]", "Diet_EX_chol[d]", "Diet_EX_crn[d]", "Diet_EX_elaid[d]",
                   "Diet_EX_hdcea[d]", "Diet_EX_dlnlcg[d]", "Diet_EX_adrn[d]", "Diet_EX_hco3[d]", "Diet_EX_sprm[d]",
                   "Diet_EX_carn[d]", "Diet_EX_7thf[d]", "Diet_EX_Lcystin[d]", "Diet_EX_hista[d]", "Diet_EX_orn[d]",
                   "Diet_EX_ptrc[d]", "Diet_EX_creat[d]", "Diet_EX_cytd[d]", "Diet_EX_so4[d]"]
MICRONUTRIENTS = ["Diet_EX_adocbl[d]", "Diet_EX_vitd2[d]", "Diet_EX_vitd3[d]", "Diet_EX_psyl[d]", "Diet_EX_gum[d]",
                  "Diet_EX_bglc[d]", "Diet_EX_phyQ[d]", "Diet_EX_fol[d]", "Diet_EX_5mthf[d]", "Diet_EX_q10[d]",
                  "Diet_EX_retinol_9_cis[d]", "Diet_EX_pydxn[d]", "Diet_EX_pydam[d]", "Diet_EX_pydx[d]",
                  "Diet_EX_pheme[d]", "Diet_EX_ribflv[d]", "Diet_EX_thm[d]", "Diet_EX_avite1[d]", "Diet_EX_pnto_R[d]"]
IONS = ["Diet_EX_na1[d]", "Diet_EX_cl[d]", "Diet_EX_k[d]", "Diet_EX_zn2[d]", "Diet_EX_cu2[d]"]
SO4 = ["Diet_EX_so4[d]"]


@lru_cache(maxsize=None)
def food_table():
    """(metabolite ids, {food column: values}) of fdTable.mat without the pro_D and Energy_in_Kcal rows."""
    import matio

    path = (raw_dir() / "cobratoolbox" / NUTRITION_REF /
            "src/analysis/wholeBody/Nutrition_Modelling_Toolbox/fdTable.mat")
    fd = matio.load_from_mat(str(path))["fdTable"]
    ids = [str(np.asarray(v).ravel()[0]) if np.ndim(v) else str(v) for v in fd["Var1"]]
    keep = [i for i, n in enumerate(ids) if "pro_D" not in n and "Energy_in_Kcal" not in n]
    return [ids[i] for i in keep], fd, keep


def milk_diet(milk_g: float) -> list[tuple[str, float]]:
    """getMetaboliteFlux({'Food_EX_Milk_Human_Mature_Fluid[d]', milk/100}): (Diet_EX_<met>[d], mmol/day)."""
    ids, fd, keep = food_table()
    col = fd["Milk_Human_Mature_Fluid"].to_numpy(float)[keep]
    return [(f"Diet_EX_{m}[d]", float(v * (milk_g / 100))) for m, v in zip(ids, col)]


@lru_cache(maxsize=None)
def agora_essential(ref: str) -> tuple[str, ...]:
    """AGORAEssentialMetabolites.m at a pinned commit, with EX_ -> Diet_EX_ and [u] -> [d] as the diet code does."""
    path = (raw_dir() / "cobratoolbox" / ref /
            "src/analysis/wholeBody/PSCMToolbox/hostMicrobeInteraction/AGORAEssentialMetabolites.m")
    text = path.read_text(encoding="latin-1")
    out = []
    for line in text.splitlines():
        code = line.split("%", 1)[0]
        out += re.findall(r"'(EX_[^']*)'", code)
    out = sorted(set(out))  # AGORAessential = unique(AGORAessential)
    return tuple(re.sub(r"\[u\]", "[d]", re.sub(r"EX_", "Diet_EX_", x)) for x in out)


def newborn_diet_constraints(mm: MatModel, diet: list[tuple[str, float]], sex: str, milk_g: float, age: int,
                             lys_lcy, factor: float = 1.0, agora_ref: str = AGORA_REFS[0]) -> list[list]:
    """NewbornsetDietConstraints. Returns the adjusted diet (stored as SetupInfo.DietComposition)."""
    diet = [list(x) for x in diet]
    names = [d[0] for d in diet]
    for comp, bound in zip(DIET_COMPONENTS, DIET_MINIMA[sex]):
        if comp not in names:
            diet.append([comp, bound])
            names.append(comp)
        else:
            k = names.index(comp)
            diet[k][1] = max(bound, diet[k][1])
    dnames = {d[0] for d in diet}

    tmp = mm.prefixed("Diet_EX_")
    mm.lb[tmp] = 0.0
    mm.ub[tmp] = 0.0
    missing = sorted(set(agora_essential(agora_ref)) - dnames)  # setdiff
    for n in missing:
        mm.set_all(mm.all_named(n), lb=-0.1)
    for n in MISSING_DIET_50:
        mm.set_all(mm.all_named(n), lb=-50)

    micro, ions, so4 = set(MICRONUTRIENTS), set(IONS), set(SO4)
    for name, value in diet:
        idx = mm.all_named(name)
        if name in micro and value <= 10:
            mm.set_all(idx, lb=-10 * factor)
        elif name in micro:
            raise ValueError(f"{name}: MATLAB would fail here (str2num without argument) for value {value}")
        elif name in ions:
            mm.set_all(idx, lb=-1.2 * value * 100 * factor)
        elif name in so4:
            mm.set_all(idx, lb=-1000 * factor)
        else:
            mm.set_all(idx, lb=-1.2 * value * factor)
    for name, value in diet:
        mm.set_all(mm.all_named(name), ub=-0.8 * value * factor)

    mm.set_all(mm.all_named("Diet_EX_5mthf[d]"), lb=-0.1)
    mm.set_all(mm.all_named("Diet_EX_phyQ[d]"), lb=-0.1)
    mm.set_all(mm.all_named("Diet_EX_thf[d]"), lb=-0.1)
    mm.set_all(mm.all_named("Diet_EX_pi[d]"), lb=-214)
    mm.set_all(mm.all_named("Diet_EX_lys_L[d]"), lb=float(lys_lcy.iloc[age - 1]["Lysine"]))
    if sex == "female":
        mm.set_all(mm.all_named("Diet_EX_Lcystin[d]"), lb=float(lys_lcy.iloc[age - 1]["Lcystin"]))
    lactose = ((milk_g * 0.07) / 342.3) * 1000
    mm.set_all(mm.all_named("Diet_EX_lcts[d]"), lb=-lactose)
    return diet
