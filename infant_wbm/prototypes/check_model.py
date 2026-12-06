"""Smoke-test a genome-scale model for FBA and flux sampling with cobrapy.

Usage: python check_model.py <model path (.xml/.xml.gz/.mat)> <label> <n_samples>
Prints one JSON line per stage so partial results survive a timeout.
"""
import json
import sys
import time
import warnings

import cobra
from cobra.flux_analysis import fastcc
from cobra.io import load_matlab_model, read_sbml_model
from cobra.sampling import OptGPSampler

warnings.filterwarnings("ignore")
path, label, n_samples = sys.argv[1], sys.argv[2], int(sys.argv[3])


def emit(stage, **kw):
    print(json.dumps({"label": label, "stage": stage, **kw}, default=str), flush=True)


t = time.time()
model = load_matlab_model(path) if path.endswith(".mat") else read_sbml_model(path)
emit("load", seconds=round(time.time() - t, 1), cobra=cobra.__version__)

internal = [r for r in model.reactions if not r.boundary]
unbalanced = 0
for r in internal:
    try:
        if r.check_mass_balance():
            unbalanced += 1
    except Exception:
        unbalanced += 1
emit(
    "content",
    reactions=len(model.reactions),
    metabolites=len(model.metabolites),
    genes=len(model.genes),
    reactions_with_gpr=sum(1 for r in model.reactions if r.gene_reaction_rule.strip()),
    boundary_reactions=len(model.boundary),
    compartments=len(model.compartments),
    metabolites_without_formula=sum(1 for m in model.metabolites if not m.formula),
    internal_reactions_unbalanced=unbalanced,
    internal_reactions=len(internal),
    objective=str(model.objective.expression)[:100],
)

t = time.time()
sol = model.optimize()
emit("fba", status=sol.status, objective_value=sol.objective_value, seconds=round(time.time() - t, 1))

t = time.time()
try:
    consistent = fastcc(model)
    emit("fastcc", flux_consistent_reactions=len(consistent.reactions),
         blocked_reactions=len(model.reactions) - len(consistent.reactions),
         seconds=round(time.time() - t, 1))
except Exception as exc:  # report and continue to sampling
    emit("fastcc", error=repr(exc)[:300], seconds=round(time.time() - t, 1))

t = time.time()
sampler = OptGPSampler(model, processes=6, thinning=100, seed=1)
emit("sampler_warmup", seconds=round(time.time() - t, 1), warmup_points=list(sampler.warmup.shape))

t = time.time()
samples = sampler.sample(n_samples)
status = sampler.validate(samples)
emit(
    "sampling",
    n_samples=len(samples),
    seconds=round(time.time() - t, 1),
    valid_fraction=float((status == "v").mean()),
    nan_values=int(samples.isna().sum().sum()),
    reactions_varying=int((samples.std() > 1e-6).sum()),
)
emit("done")
