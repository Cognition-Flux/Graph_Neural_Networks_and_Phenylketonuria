# Roadmap: two passes

The work runs in two passes. Pass 1 reaches an end-to-end result that is reasonable and credible. Pass 2 applies full
rigour to it. A check that a first-pass reader does not need goes on the pass-2 list.

## Pass 1: a credible end-to-end result

| Step | What | Done when | Status |
|---|---|---|---|
| 1. Port tables | The authors' PKU protocol on their Recon3D/Harvey infant models, rebuilt by the port: day-1 Phe/Tyr (♀ 2 markers, ♂ 30 markers), the ♀ diet arms, and days 1/90/180 with each day's own model | the authors' stored values are reproduced to 1e-3 relative | done for ♀ (day 1, diet arms, days 1/90/180) and ♂ day 1 (41 of 60 values); 58 of 59 recomputed values agree within 2.3e-4 and the exception is a stored value that cannot be an LP optimum (register B13). Not finished with HiGHS: the male knockout Tyr and max v_Whole LPs, 7 male markers, the male days table |
| 2. Clinical layer | Genotype → residual PAH activity (BIOPKU); a whole-body Phe/Tyr model in time; Phe tolerance and blood-Phe trajectories by phenotype and age; Monte Carlo bands | the normal range and the untreated rise are fitted; washout time and tolerance are held out and fall in range | done; 5 of 7 held-out checks pass, both wash-out checks fail |
| 3. Human-GEM model v0 | The authors' whole-body structure re-expressed in Human-GEM v2.1.1 terms (metabolite IDs, gene rules, proton fixes), PAH kept only where it is expressed; reactions that differ or have no counterpart are kept and flagged | it grows on day 1 and the PKU protocol runs | done for day 1 ♀; taking every Human-GEM stoichiometry makes the model infeasible, so only proton fixes are taken |
| 4. Paper protocol on v0 | Phe, Tyr and the phenylketone markers side by side: paper, port, Human-GEM | one comparison table | done: 9 markers, day 1 ♀; no value differs by more than 0.51 % between the networks |
| 5. Lite upgrades on the models | Residual activity in the protocol; direction check of the Phe routes against Human-GEM; the PKU protocol on published infant microbiome models | one figure or table each | residual activity done (linear in r); direction check done (22 reactions, table unchanged); microbiome: the setup runs on a germ-free and one host–community model, Phe and healthy Tyr solved, knockout Tyr not solved |
| 6. Report | `REPORT.md` with the figures | — | done (`REPORT.md`) |

Changes of route in pass 1, each to be confirmed:
- **v0 is a translation of the authors' models, not the planned ftINIT build.** The ftINIT build needs the Gurobi
  licence and takes days; it heads the pass-2 list.
- **PAH capacity from kcat × abundance was dropped from pass 1** (no protein-abundance source was fetched). The
  clinical layer fits the capacity to the normal Phe range instead.

Pass-1 rules:
- one representative case instead of the full matrix (one day, one sex, one marker set), unless the full set is cheap;
- the paper's parameter set only; physiological realism enters through the clinical layer;
- open-source solvers only (HiGHS, Clarabel). Pass 1 showed their limit: several LPs do not finish with HiGHS
  (register D8, D9, D11), so those values wait for Gurobi.

## Pass 2: rigour (backlog)

Faithful port:
- every marker table (♀ 29 markers), runs on the authors' stored day models, the driver's bug-compatible Table 2 mode;
- the LPs that hit the time limit in pass 1 (register D8, D9, D11), with a second solver: male knockout Tyr and
  max v_Whole, the male days table, 7 male markers, the growth LP of days 90/180 after the diet overrides, v0
  without PAH gating, knockout Tyr in the microbiome-study models;
- why the day-180 knockout releases 1.74 mmol/day less Phe than the maximal PAH flux;
- growth optimum of all 360 days against the stored growth factors;
- min-norm QP fluxes to 1e-4 (needs Gurobi barrier or a working active-set polish; Clarabel reaches 5e-5 in the norm
  and 1e-4 in the residuals);
- f-sweep and Tyr lower-bound sweep on the real models;
- solver benchmark matrix; Gurobi cross-check.

Human-GEM model:
- organ content rebuilt from infant expression with ftINIT, with the donor/threshold ensemble (needs Gurobi);
- v0: which of the 1,196 Human-GEM stoichiometries break growth when taken; the 4,587 reactions without a
  counterpart; Human-GEM directions on the whole network;
- the physiological parameter set (non-recyclable growth, milk-level Phe);
- FASTCC, organ tasks, memote, SBML export.

Upgrades:
- clinical layer: the 32 constants entered from memory checked against their sources; a second Phe compartment
  (wash-out is 3–4 times too fast); the genotype route near the classic end; BH4 response and formula feeding;
- PAH capacity from kcat × protein abundance, as a check on the fitted value;
- two-way coupling of the time model with the whole-body models, with surrogates;
- FVA, thermodynamic FBA, enzyme-constrained organ models. Flux sampling is done for the adult liver on Human-GEM 2.2.0
  (`reports/Sampling Human-GEM - healthy and PKU liver.md`); the whole-body models and the infant liver are not sampled;
- virtual newborn-screening cohort;
- full microbiome layer (90 samples, age-matched communities, probiotics, feeding regime).

Pipeline: Snakemake DAG with pinned versions, hashes and seeds; the discrepancy register completed.
