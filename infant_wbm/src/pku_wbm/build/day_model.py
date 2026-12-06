"""create_newborn (infant-WBM-paper/src/create_newborn.m): one infant day model from babyBoy/babyGirl.

Steps, in the authors' order:
 1. physiology for sex, weight and age (newbornPhysiolDefaultParameters; organ weights = fraction x weight)
 2. PSCM with HMDB concentrations, then PSCM 'direct' with the newborn-screening profile in blood
 3. milk diet (getMetaboliteFlux + NewbornsetDietConstraints)
 4. water excretion scaled by milk intake
 5. ATP demands of muscle (activity), heart, brain and adipocytes
 6. whole-body objective coefficients from organ fractions; Whole in [1, 2]; maximise Whole
 7. feasibilityAdaptations
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..io.matlab import CbModel
from . import paper_inputs as pi
from .diet import AGORA_REFS, milk_diet, newborn_diet_constraints
from .matmodel import MatModel
from .pscm import pscm


@dataclass
class DayModel:
    mm: MatModel
    physiology: pi.Physiology
    diet: list
    age: int
    weight: float


def adjust_whole_body_coefficients(mm: MatModel, organ_names: list[str], fractions: np.ndarray) -> None:
    """adjustWholeBodyRxnCoeff: S(<organ>_biomass..._dummy_objective, Whole) = -fraction*100."""
    whole = mm.all_named("Whole_body_objective_rxn")
    dummy = set(mm.mets_containing("_dummy_objective"))
    S = mm.S.tolil()
    for name, frac in zip(organ_names, fractions):
        rows = sorted(set(mm.mets_prefixed(f"{name}_biomass")) & dummy)
        for r in rows:
            for w in whole:
                S[r, w] = -frac * 100
    mm.S = S.tocsc()


def feasibility_adaptations(mm: MatModel) -> None:
    c = mm.containing
    mm.set_all(c("EX_nh4[u]"), lb=0)
    mm.set_all(c("EX_co2[a]"), lb=500)
    mm.set_all(c("EX_o2[a]"), ub=-4000)
    mm.set_all(c("Muscle_EX_ala_L(e)_[bc]"), lb=0)
    mm.set_all(c("Muscle_EX_o2(e)_[bc]"), ub=0)
    mm.set_all(c("RBC_EX_dag_hs(e)_[bc]"), lb=-1)
    mm.set_all(c("RBC_EX_h2o2(e)_[bc]"), lb=0)
    mm.set_all(c("RBC_EX_h2o2(e)_[bc]"), ub=0)
    mm.set_all(c("RBC_EX_hco3(e)_[bc]"), lb=0)
    mm.set_all(c("RBC_EX_co(e)_[bc]"), lb=0)
    mm.set_all(c("Brain_EX_o2(e)_[csf]"), ub=0)


def create_newborn(base: CbModel, sex: str, weight: float, age: int, nbs_profile=None,
                   agora_ref: str = AGORA_REFS[0]) -> DayModel:
    if weight > 100:
        raise ValueError("weight must be given in kg")
    mm = MatModel(base)
    P = pi.physiology(sex, weight, age)

    pscm(mm, P)
    nbs = pi.nbs_bounds(nbs_profile if nbs_profile is not None else pi.nbs_profile(sex))
    pscm(mm, P, None, "direct", nbs, "bc")

    milk_g = pi.milk_intake(age)
    intake = milk_g / 233
    diet = newborn_diet_constraints(mm, milk_diet(milk_g), sex, milk_g, age, pi.lys_lcy_diet(),
                                    agora_ref=agora_ref)
    cb = mm.change_bounds
    for rxn, adult in (("EX_h2o[a]", 4718), ("EX_h2o[sw]", 3608), ("EX_h2o[u]", 7771), ("Excretion_EX_h2o[fe]", 555)):
        cb(rxn, adult * intake * 0.9, "l")
        cb(rxn, adult * intake * 1.1, "u")

    atp_activity = ((pi.activity(age) * weight) / 28.1250) * 1000
    mm.set_all(mm.all_named("Muscle_DM_atp_c_"), lb=atp_activity)
    heart_weight = float(P.organ_weights[[i for i, n in enumerate(P.organ_names) if "Heart" in n][0]])
    cb("Heart_DM_atp_c_", 6000 * heart_weight / 331, "l")
    brain_atp = pi.brain_atp(age)
    cb("Brain_DM_atp_c_", brain_atp, "l")
    cb("Adipocytes_DM_atp_c_", brain_atp * 0.33, "l")

    adjust_whole_body_coefficients(mm, P.organ_names, P.organ_fractions)
    whole = mm.containing("Whole")
    mm.set_all(whole, lb=1, ub=2)
    feasibility_adaptations(mm)
    return DayModel(mm=mm, physiology=P, diet=diet, age=age, weight=weight)


def infant_wbm(base: CbModel, sex: str, age: int) -> CbModel:
    """infantWBM(sex, age): the day model at the reference weight of the day before (3.3/3.2 kg on day 1)."""
    return create_newborn(base, sex, pi.infant_wbm_weight(sex, age), age).mm.to_cbmodel(f"{sex}_day_{age}")
