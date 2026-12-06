"""Whole-body phenylalanine/tyrosine model in time (clinical layer, pass 1).

One well-mixed pool per amino acid, of volume V·W(t) (V in L/kg, W the body weight in kg). Time in days,
concentrations in µmol/L, amounts in µmol:

    d(V·W·C_Phe)/dt = a·I_Phe(t) + B_Phe(t) − G_Phe(t) − r·v_PAH(C_Phe)·W − v_TA(C_Phe)·W − k_u·W·C_Phe − L0·W
    d(V·W·C_Tyr)/dt = a·I_Tyr(t) + B_Tyr(t) − G_Tyr(t) + r·v_PAH(C_Phe)·W − k_T·W·C_Tyr

    I      dietary intake: milk volume × milk content (or a prescription in mg/kg/day); a = absorbed fraction
    G      accretion into new body protein: dW/dt × protein per g of gain × amino acid per g of protein. It comes
           from the growth curve and body composition, never from the whole-body model's growth reactions (their
           proteome is recycled). Weight change in the first days is mostly water: accretion starts at zero at
           birth and reaches the growth-curve rate at `accretion_ramp` days; weight loss counts as no accretion
    B      net protein breakdown of the newborn before milk comes in: `neonatal_proteolysis` g protein/kg/day at
           birth, falling linearly to zero at `accretion_ramp` days
    v_PAH  hydroxylation to Tyr with substrate activation: Vmax · C/(Km + C) · C/(Ka + C); r is the residual
           PAH activity (1 healthy, 0 null)
    v_TA   transamination to phenylpyruvate and its products: Vmax_TA · C/(Km_TA + C)
    k_u    renal loss: glomerular filtration × fractional excretion; L0 other obligatory losses
    k_T    first-order tyrosine disposal (catabolism and urine)

Growth and L0 are switched off smoothly as the pool empties (C/(C + 5 µM)), so concentrations stay positive.
The constants and their sources are in config/clinical_constants.csv; `Params.from_csv` reads them. The three free
parameters (Vmax of PAH, Vmax_TA, k_T) and V are fitted by scripts/run_clinical.py.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, fields, replace
from pathlib import Path
from typing import Callable

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from ..paths import CONFIG_DIR, raw_dir

PHE_MW = 165.19  # g/mol
TYR_MW = 181.19
# Breast-milk volume (L/day) by age (days): lactogenesis in the first week, then exclusive breastfeeding.
MILK_KNOTS = ((0, 0.0), (1, 0.05), (2, 0.18), (3, 0.38), (4, 0.50), (5, 0.55), (7, 0.58), (14, 0.62), (30, 0.67),
              (60, 0.75), (90, 0.78), (120, 0.80), (180, 0.82))


@dataclass(frozen=True)
class Params:
    v_dist: float = 0.6          # L/kg         distribution volume of Phe and Tyr                       (fitted)
    vmax_pah: float = 12000.0    # µmol/kg/day  PAH capacity at r = 1                                    (fitted)
    km_pah: float = 510.0        # µmol/L
    ka_pah: float = 540.0        # µmol/L       substrate activation
    vmax_ta: float = 756.0       # µmol/kg/day  transamination capacity                                  (fitted)
    km_ta: float = 1370.0        # µmol/L
    k_urine: float = 0.04        # L/kg/day     GFR × fractional excretion of Phe
    l0: float = 10.0             # µmol/kg/day  other obligatory Phe losses
    k_tyr: float = 4.0           # L/kg/day     first-order Tyr disposal                                 (fitted)
    protein_gain: float = 0.12   # g protein per g of weight gain
    accretion_ramp: float = 7.0  # days after birth until accretion follows the growth curve
    neonatal_proteolysis: float = 0.5  # g protein/kg/day broken down at birth, zero from `accretion_ramp` on
    phe_protein: float = 42.0    # mg Phe per g of body protein
    tyr_protein: float = 31.0    # mg Tyr per g of body protein
    milk_phe: float = 46.0       # mg per 100 mL of mature breast milk
    milk_tyr: float = 53.0       # mg per 100 mL
    milk_early_boost: float = 0.7  # extra protein of colostrum/transitional milk at birth, as a fraction
    milk_early_tau: float = 6.0  # days: decay of that extra
    absorbed: float = 0.9        # fraction of dietary Phe/Tyr absorbed
    k_low: float = 5.0           # µmol/L       growth and L0 switch off below this
    phe_birth: float = 80.0      # µmol/L       blood Phe at birth
    tyr_birth: float = 70.0      # µmol/L

    @classmethod
    def from_csv(cls, path: Path | None = None, **overrides) -> "Params":
        """The constants of config/clinical_constants.csv whose key is a field of this class."""
        names = {f.name for f in fields(cls)}
        values = {}
        with (path or CONFIG_DIR / "clinical_constants.csv").open() as f:
            for row in csv.DictReader(f):
                if row["key"] in names:
                    values[row["key"]] = float(row["value"])
        return cls(**{**values, **overrides})


class Growth:
    """Body weight W(t) in kg and its gain dW/dt in kg/day, from daily values (linear interpolation)."""

    def __init__(self, days, kg):
        self.days = np.asarray(days, float)
        self.kg = np.asarray(kg, float)
        self.gain = np.gradient(self.kg, self.days) if len(self.days) > 1 else np.zeros_like(self.kg)

    def w(self, t):
        return np.interp(t, self.days, self.kg)

    def dw(self, t):
        return np.interp(t, self.days, self.gain)

    @classmethod
    def constant(cls, kg: float, days: float = 400.0) -> "Growth":
        return cls([0.0, days], [kg, kg])

    @classmethod
    def who(cls, sex: str, column: str = "M") -> "Growth":
        """WHO weight-for-age by day (0-1856), the median by default (column M; P3 ... P97 also exist)."""
        import openpyxl
        name = {"male": "boys", "female": "girls"}[sex]
        book = openpyxl.load_workbook(raw_dir() / "WHO_growth" / f"wfa-{name}-percentiles-expanded-tables.xlsx",
                                      read_only=True)
        rows = list(book.worksheets[0].iter_rows(values_only=True))
        j = rows[0].index(column)
        return cls([r[0] for r in rows[1:]], [r[j] for r in rows[1:]])


@dataclass(frozen=True)
class Diet:
    """Dietary Phe and Tyr intake in µmol/day as functions of age in days."""
    phe: Callable[[float], float]
    tyr: Callable[[float], float]


def milk_volume(t):
    """Breast-milk intake in L/day."""
    return np.interp(t, [k[0] for k in MILK_KNOTS], [k[1] for k in MILK_KNOTS])


def _milk(p: Params, t, mg_per_100ml: float, mw: float):
    early = 1.0 + p.milk_early_boost * np.exp(-np.asarray(t, float) / p.milk_early_tau)
    return milk_volume(t) * mg_per_100ml * 10.0 / mw * 1000.0 * early  # L/day × mg/L → µmol/day


def milk_diet(p: Params, fraction: float = 1.0) -> Diet:
    """Breast milk; `fraction` of it for Phe (the rest replaced by a Phe-free formula with the same Tyr)."""
    return Diet(phe=lambda t: fraction * _milk(p, t, p.milk_phe, PHE_MW), tyr=lambda t: _milk(p, t, p.milk_tyr, TYR_MW))


def prescribed_diet(p: Params, growth: Growth, phe_mg_per_kg: float) -> Diet:
    """A Phe prescription in mg/kg/day; Tyr as in full breast milk (the Phe-free formula supplies it)."""
    return Diet(phe=lambda t: phe_mg_per_kg * growth.w(t) / PHE_MW * 1000.0, tyr=lambda t: _milk(p, t, p.milk_tyr, TYR_MW))


@dataclass
class PheTyrModel:
    p: Params
    growth: Growth
    r: float = 1.0  # residual PAH activity

    def with_(self, **changes) -> "PheTyrModel":
        return replace(self, **changes)

    def pah_per_kg(self, c):
        """Hydroxylation at full activity, µmol/kg/day."""
        c = np.maximum(c, 0.0)
        return self.p.vmax_pah * c / (self.p.km_pah + c) * c / (self.p.ka_pah + c)

    def fluxes(self, t: float, c_phe: float, c_tyr: float, diet: Diet | None = None) -> dict[str, float]:
        """Every term of the two balances in µmol/day, all non-negative."""
        p, w, dw = self.p, float(self.growth.w(t)), float(self.growth.dw(t))
        cp, ct = max(c_phe, 0.0), max(c_tyr, 0.0)
        ramp = min(1.0, max(t, 0.0) / p.accretion_ramp) if p.accretion_ramp > 0 else 1.0
        gain = max(dw, 0.0) * 1000.0 * p.protein_gain * ramp  # g protein/day
        g_phe = gain * p.phe_protein / PHE_MW * 1000.0 * cp / (cp + p.k_low)  # accretion needs the amino acid
        g_tyr = gain * p.tyr_protein / TYR_MW * 1000.0 * ct / (ct + p.k_low)
        broken = p.neonatal_proteolysis * w * (1.0 - ramp) if p.accretion_ramp > 0 else 0.0  # g protein/day
        return dict(
            intake_phe=p.absorbed * float(diet.phe(t)) if diet else 0.0,
            intake_tyr=p.absorbed * float(diet.tyr(t)) if diet else 0.0,
            growth_phe=g_phe, growth_tyr=g_tyr,
            breakdown_phe=broken * p.phe_protein / PHE_MW * 1000.0,
            breakdown_tyr=broken * p.tyr_protein / TYR_MW * 1000.0,
            pah=self.r * float(self.pah_per_kg(cp)) * w,
            transamination=p.vmax_ta * w * cp / (p.km_ta + cp),
            urine_phe=p.k_urine * w * cp,
            other_phe=p.l0 * w * cp / (cp + p.k_low),
            tyr_disposal=p.k_tyr * w * ct,
        )

    def rhs(self, t: float, y, diet: Diet):
        f = self.fluxes(t, y[0], y[1], diet)
        w, dw = float(self.growth.w(t)), float(self.growth.dw(t))
        pool = self.p.v_dist * w
        phe = (f["intake_phe"] + f["breakdown_phe"] - f["growth_phe"] - f["pah"] - f["transamination"]
               - f["urine_phe"] - f["other_phe"])
        tyr = f["intake_tyr"] + f["breakdown_tyr"] - f["growth_tyr"] + f["pah"] - f["tyr_disposal"]
        return [phe / pool - y[0] * dw / w, tyr / pool - y[1] * dw / w]  # last term: the pool grows with W

    def simulate(self, diet: Diet, t0: float, t1: float, y0=None, step: float = 0.25, max_step: float = 0.5):
        """Blood Phe and Tyr (µmol/L) from age t0 to t1 days: returns t, phe, tyr on a grid of `step` days."""
        y0 = [self.p.phe_birth, self.p.tyr_birth] if y0 is None else y0
        t = np.arange(t0, t1 + step / 2, step)
        sol = solve_ivp(self.rhs, (t0, t[-1]), y0, method="LSODA", t_eval=t, args=(diet,), max_step=max_step,
                        rtol=1e-6, atol=1e-6)
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.t, sol.y[0], sol.y[1]

    def phe_disposal(self, t: float, c: float) -> float:
        """Net removal of Phe from the pool held at concentration c, µmol/day: growth, PAH, transamination,
        urine, other losses and the dilution of the growing pool, less the newborn's protein breakdown."""
        f = self.fluxes(t, c, 0.0)
        return (f["growth_phe"] + f["pah"] + f["transamination"] + f["urine_phe"] + f["other_phe"] +
                self.p.v_dist * c * float(self.growth.dw(t)) - f["breakdown_phe"])

    def tolerance(self, t: float, target: float = 360.0) -> float:
        """Phe tolerance at age t: the dietary intake (mg/kg/day) that holds blood Phe at `target` µmol/L."""
        return self.phe_disposal(t, target) / self.p.absorbed * PHE_MW / 1000.0 / float(self.growth.w(t))

    def steady_phe(self, t: float, intake: float, hi: float = 2e5) -> float:
        """Blood Phe (µmol/L) at which disposal balances a dietary intake (µmol/day) at age t."""
        g = lambda c: self.phe_disposal(t, c) - self.p.absorbed * intake  # noqa: E731
        if g(1e-9) >= 0:
            return 0.0
        return float(brentq(g, 1e-9, hi)) if g(hi) > 0 else float("inf")


def titrate(model: PheTyrModel, start: float, end: float, y0, first_dose: float = 55.0, low: float = 120.0,
            high: float = 360.0, step_frac: float = 0.15, interval: float = 7.0, early_interval: float = 2.0,
            early_days: float = 14.0):
    """Dietary treatment as a clinic runs it. From `start` (age in days): Phe-free feeds, checked daily, until blood
    Phe is below `high`; then a Phe prescription in mg/kg/day, starting at `first_dose` and changed by `step_frac`
    at each check whenever blood Phe is outside `low`..`high`. Checks come every `early_interval` days for the
    first `early_days` days on a prescription, then every `interval` days.
    Returns t, phe, tyr and the checks [(age, blood Phe, prescription in force until that check)]."""
    ts, ps, ys, checks = [], [], [], []
    t, y, dose, dosed_from = start, list(y0), 0.0, None
    while t < end - 1e-9:
        if dose > 0.0 and dosed_from is None:
            dosed_from = t
        gap = 1.0 if dose == 0.0 else early_interval if t < dosed_from + early_days else interval
        t1 = min(t + gap, end)
        tt, pp, yy = model.simulate(prescribed_diet(model.p, model.growth, dose), t, t1, y)
        ts.append(tt), ps.append(pp), ys.append(yy)
        t, y = t1, [pp[-1], yy[-1]]
        checks.append((t, float(pp[-1]), dose))
        if dose == 0.0:
            dose = first_dose if pp[-1] < high else 0.0
        elif pp[-1] > high:
            dose *= 1 - step_frac
        elif pp[-1] < low:
            dose *= 1 + step_frac
    return np.concatenate(ts), np.concatenate(ps), np.concatenate(ys), checks


__all__ = ["Params", "Growth", "Diet", "PheTyrModel", "milk_volume", "milk_diet", "prescribed_diet", "titrate",
           "PHE_MW", "TYR_MW", "MILK_KNOTS"]
