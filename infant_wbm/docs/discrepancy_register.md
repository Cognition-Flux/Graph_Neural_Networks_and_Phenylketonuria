# Discrepancy register: the faithful port (P1)

Where the paper (Zaunseder et al., *Cell Metab* 2024), the authors' code (`ThieleLab/infant-WBM-paper`, COBRA
Toolbox files pinned in `config/sources.yaml`) and their stored results disagree, or where a result depends on a
choice the paper does not state. Each entry says what the port does.

Status:
- **verified**: checked against the authors' files or code in this repository's runs;
- **pending**: to be settled by a P1 run;
- **reported**: found by the earlier paper–code read-through and not yet re-checked line by line.

## A. Day models and growth

| ID | Topic | What happens | Port | Status |
|---|---|---|---|---|
| A1 | Day-model builder | `create_newborn` and its helpers, ported line by line, reproduce all 180 female and the male day models checked so far (days 1–3) exactly: same S, every lb/ub within 1e-9 (largest relative difference 2.8e-16), identical coupling C/d/dsense | `build/day_model.py` | verified (♀ 180/180; ♂ pending full download) |
| A2 | PSCM version | The models were built with COBRA's `physiologicalConstraintsHMDBbased.m` at 77c139adaf: CSF secretion uses `CSFBloodFlowRate` 0.52 | pinned | verified (by A1) |
| A3 | AGORA essential list | The 2020 list (COBRA 855551bbb6) | pinned | verified (by A1) |
| A4 | Activity | `makeActivityModel` is off by one: `activityModel(age)` is the value for day age−1 | reproduced | verified (by A1) |
| A5 | Male growth loop vs day models | `NB_runSimulation` keeps male weights unrounded (W(t+1) = W(t)·f), but `infantWBM` and the published day models use `round(weight, 4)`. The published male day models therefore differ from the models the growth loop solved by up to 5e-5 kg in weight | growth regression rebuilds with the loop's unrounded weights; day-model regression with the rounded ones | verified |
| A6 | Female rounding | ♀: `f = round(f, 4)` and `W = round(W·f, 4)` (MATLAB rounds half away from zero); ♂ unrounded | `matlab_compat.mround` | verified (weights); knife-edges pending |
| A7 | Authors' flux vectors | Every stored female growth vector `results180.v(t)` is feasible in the rebuilt day-t model: bounds ≤ 9.7e-7, \|Sv\| ≤ 1.3e-6, coupling rows ≤ 7.8e-7 after dividing by the row's largest coefficient | — | verified |
| A8 | Adipocyte ATP | Code: 0.33 × brain ATP; paper: one third | 0.33 (code) | reported |
| A9 | Heart ATP | Code: 6000·heart weight/331; the paper describes it as a percentage | code | reported |
| A10 | Muscle ATP | Code divides by 28.1250; the paper prints 28.12 | code | reported |
| A11 | Milk on day 2 | Code and paper differ on the day-2 milk amount (233 vs 225 g) | code | reported |
| A12 | Sweat water | Code bounds `EX_h2o[sw]`; the paper names `Skin_EX_h2o[sw]` | code | reported |
| A13 | Phe economy | The diet forces Phe intake into [2.4, 3.6] mmol/day on every day (minimum 3, window ±20 %), while day-1 milk holds 0.34 mmol and milk never reaches 2.4 mmol up to day 180. In 20/28 organs growth recycles the proteome (`PROTEOME_DEGRx`). Female day 1 is infeasible at milk-level Phe; it needs at least 3.01 mmol/day (155 mg/kg/day), and its growth optimum takes 3.6 mmol/day (186 mg/kg/day) | reproduced in the paper mode; the physiological mode (P5/P6) removes both | verified (♀ day 1; other days running) |
| A14 | Authors' vectors, male | All 180 male `results180.v(t)` are feasible in the rebuilt models too: bounds ≤ 3.0e-6, \|Sv\| ≤ 1.5e-6, coupling rows ≤ 8.2e-7 after dividing by the row's largest coefficient (0.016 unscaled, on rows with coefficient 2e4) | — | verified |

## B. PKU knockout analysis (`checkIEM_WBM`, `performIEMAnalysis`, the authors' drivers)

| ID | Topic | What happens | Port | Status |
|---|---|---|---|---|
| B1 | Phe +300 % | The healthy model must carry ≥ 0.75 of the maximum summed PAH flux z. If all Phe supply can pass through PAH, the Phe demand is (1−0.75)·S healthy and S in PKU, so KO/WT = 4 by construction | reproduced; f-sweep in P1 | verified (toy test) |
| B2 | Table 2, days 90/180 | `timepointIEMAnalysis` builds `infantWBM(sex, i)` with the loop index i, so timepoints [1 90 180] give models for days 1, 2 and 3 | both modes (bug-compatible, corrected) | verified (code) |
| B3 | Whole-body bounds | IEM setup: v_Whole ∈ [1, f] for males but [0.5, f] for females (f = max v_Whole after the diet overrides) | reproduced | verified (code) |
| B4 | Diet overrides | `Diet_EX_phe_L[d]` lb −10 always; `Diet_EX_tyr_L[d]` lb −1.5 only at timepoint 1 in `timepointIEMAnalysis` but always in `IEMDietaryTreatment`; males also `Diet_EX_xyl_D[d]` lb −1 | reproduced | verified (code) |
| B5 | Diet arms | The paper says Phe intake is "set to" p % of regular intake; the code multiplies the −10 lower bound by (1+p): p = −0.25, −0.5, −0.6, −0.75 give −7.5, −5, −4, −2.5 mmol/day. The stored results fit KO(p) = 8.9146 − 10\|p\| | as coded, plus the described variant | reported (paper), verified (code, stored values) |
| B6 | Marker set changes the values | All biomarker demands are present in every LP at (0, 1000), so adding markers can only raise each maximum. Female day 1 Phe KO: 8.2444 with 2 markers, 8.936 with 29. The paper's female Tyr −91 % comes from the 2-marker run | reproduced | verified (stored values and port, see B13) |
| B7 | Rescue retries | On an infeasible result (CPLEX status 3) the code retries with lb(D) = 1000, then 10. For PKU (z ≈ 9) both retries are infeasible by construction, so they turn a numerical failure into NaN | reproduced | verified (code) |
| B8 | Printed values | \|f\| ≤ 1e-6 prints as 0, except in the disease biomarker rows, which print the raw value | reproduced | verified (code) |
| B9 | Ignored arguments | The drivers pass `'ibm_cplex'` as reverseDirObj and the timepoint as fractionKO, but `performIEMAnalysis` calls `checkIEM_WBM` with 4 arguments, so both are ignored (maximise; complete KO) | reproduced | verified (code) |
| B10 | Male NBS table | `NBS_IEMTable_male.mat` has 30 markers (c81crn added after c8crn; absent from the model, so NA); the live script lists 29 | 30 for the male regression | verified |
| B11 | Female NaN | The stored female 29-marker run has Tyr disease = NaN (a solver failure); the 2-marker run gives 0.84526 | port value reported | 2-marker run verified (port 0.84527); the 29-marker run is on the pass-2 list |
| B12 | PKU reactions | 10 reactions in the female model and 11 in the male (RBC_r0399 and Prostate_PHETHPTOX2 in addition), all with grRule `5053.1` | `get_rxns_from_gene` | verified |
| B13 | Female 2-marker Phe in PKU | Stored: 2.234 → 8.2444. Port: 2.2340 → 8.9148 (Tyr 9.7317 → 0.84527 against the stored 9.7316 → 0.84526). The stored 8.2444 cannot be the LP optimum: adding marker demands can only raise a maximum (B6), yet the authors' 1-marker diet runs give 8.9146 at full intake (KO(x) = 8.9146 − 10x) and their 29-marker run gives 8.936. The port's 8.9148 lies between the two, as it must | port value reported | verified (monotonicity); the cause on the authors' side is unknown |
| B14 | Disease max Σ v(PAH) | `checkIEM_WBM` solves max D on the knockout model before max v_Whole. With every PAH reaction closed D = 0 on the whole feasible set, so the port's parallel path skips that LP and prints 0 when the knockout model is feasible (shown by the max v_Whole LP) | `_check_iem_cold` | verified (toy tests compare both paths) |

## C. QP

| ID | Topic | What happens | Port | Status |
|---|---|---|---|---|
| C1 | One or two stages | `QPInfants` fixes v_Whole at `QPgrowth(i)` and minimises 1e-6·½‖v‖²; with v_Whole fixed, the linear term is constant, so one- and two-stage give the same unique solution | Q = I | verified (code) |
| C2 | QPgrowth values | `QPgrowth.male` = 1.0089 (days 1–60), 1.0025, 1.0025, 1.00039, 1.0003: rounded below the growth optimum | reproduced | verified |
| C3 | Female QP file | `female_QP_fluxes_final.mat` has v_Whole = 1.0076, 1.0076, 1.0083, 1.0048, 1.0035, 1.0076, 1.0085, not `QPgrowth.female` (1.0075, 1.0075, 1.008, 1.004, 1.0025, 1.0008, 1.001). The file was made with another setup | female days solved at the stored v_Whole; not a regression target | verified |
| C4 | Infinite bounds | COBRA's ±1e6 "no bound" values break interior-point QP scaling; they are dropped for the solve and the solution is checked to stay inside them | `lp/qp.py` | verified (method) |
| C5 | QP form | With v_Whole fixed, every coupling row with one non-target entry is an exact column bound (`from_model_fixed_whole`); only the 2,430 sIEC rows, which also hold the shedding reaction, stay rows. Columns with lb = ub are substituted out before the interior-point solve: written as two inequalities they leave no interior, and v_Whole came back as 1.008883 instead of 1.0089 | `lp/container.py`, `lp/qp.py` | verified |
| C6 | QP accuracy | The min-norm objective is ≈ 5.4e8, so a relative tolerance of 1e-8–1e-10 leaves absolute errors of 1e-4 in Sv and up to 0.5 in single fluxes along flat directions. Raising the accuracy needs an active-set polish (exact KKT solve on the identified active set). The authors' own vector has \|Sv\| = 7.4e-5, so it carries the same kind of error | `lp/qp.polish` (opt-in) | deferred to pass 2: the polish works on toy QPs but finds no consistent active set on the real one; Clarabel alone reaches 5e-5 in the norm (male day 1: 5.37161e8 against 5.37169e8, v_Whole exact) |

## D. Solvers

| ID | Topic | What happens | Port | Status |
|---|---|---|---|---|
| D1 | Status codes | The MATLAB code branches on CPLEX codes (stat 1/3, origStat 3). The port maps solver states to optimal / infeasible / numerical; LP values are optimal objective values, so they do not depend on the optimal vertex | `lp/solvers.py` | verified (design) |
| D2 | QP solver | The plan's open-source fallback (HiGHS HiPO) is not in the pip build of highspy 1.16.1. On the male day-1 min-norm QP, PIQP stalls on both coupling forms; Clarabel on the lifted form converges (≈ 9 min under load) | Clarabel until Gurobi is licensed | verified |
| D3 | HiGHS interior point on the IEM LPs | On max Σ v(PAH) (female day 1) IPX converges in the primal (≈ 8.4) but the dual stalls (relative gap 0.53), ends with status Unknown and no basis, and HiGHS restarts with simplex. Treating ±1e6 as infinite or lifting the coupling does not help. Cold dual simplex: optimal, z = 8.936010 in 322 s | dual simplex first; the disease arm starts from the healthy basis | verified |
| D4 | HiGHS simplex and ±1e6 bounds | With COBRA's ±1e6 "no bound" values kept as real bounds (≈ 100k boxed columns), cold dual simplex on the female day-1 max Σ v(PAH) LP had not finished after 20 min; passed to HiGHS as infinite, it took 322 s. The port drops them and restores any bound a solution reaches, then re-solves from the current basis, so the result is exact | `HighsSession(inf_bound=1e6)` | verified (IEM runs) |
| D5 | Cold beats warm on the IEM LPs | HiGHS presolve shrinks an IEM LP from 170k × 86k to 48k × 31k, and a cold dual simplex then takes about a minute. A warm re-solve skips presolve and took 5–40 min. The ±1e5 box on the helper column D also slows a cold solve (5–8 min instead of 1), so D is left unbounded above, which changes nothing while z < 1e5 | every LP cold, biomarker LPs in parallel processes (`check_iem_wbm(workers=…)`) | verified (female day 1: same values as the warm path) |
| D6 | False "infeasible" from HiGHS | Two cases. (a) With v_Whole fixed at a point (lb = ub), presolve reports the day-model LPs infeasible: bound propagation through the chained mass balances turns a zero-width interval into a contradiction at the 1e-7 level. v_Whole therefore always keeps an interval (the IEM protocol uses [lb, f]; the microbiome setup uses [1, 1 + 1e-6]). (b) With the ±1e6 bounds dropped (D4), dual simplex calls the male day-1 growth LP infeasible (v_Whole ∈ [1, 2], optimum 1.0092); with the bounds kept, simplex and interior point both return 1.0092107556 | an "infeasible" result reached without the ±1e6 bounds is solved again from scratch with them (`HighsSession.solve`) | verified (male day 1) |
| D7 | Accuracy of the growth optimum | Equivalent LPs return max v_Whole = 1.0075625242 and 1.0075606473 (female day 1: the port's model, and the same model with merged metabolite rows, which is a relaxation and so cannot have a lower optimum). The growth optimum is therefore reliable to about 2e-6 relative with 1e-6 feasibility tolerances and coupling coefficients of 2e4. The same 1.00756065 appears as the knockout model's max v_Whole, so that difference from the healthy optimum is not a PKU effect | reported to 5 significant digits | verified |
| D8 | The setup's growth LP on days 90 and 180 | After the diet overrides, max v_Whole on the female day-90 model did not finish in 49 min with HiGHS interior point, nor in 15 min with dual simplex; day 1 takes 2–7 min, and the same day-90 LP under the paper's diet took 4 min. The bound it produces, v_Whole ≤ f, changes no later optimum: f is the largest v_Whole the model allows, so no feasible point lies above it | the growth LP runs on timepoint 1 only (`run_iem.py --growth day1`, the default); on the other days the model keeps its own upper bound and f is not reported (`iem._whole_bounds(growth="skip")`) | verified on the toy model (same table with and without the growth LP); the real day-90 value of f is left for pass 2 |
| D9 | LPs that HiGHS does not finish | Male day 1: the knockout max v_Whole (dual simplex 3600 s, interior point 3000 s), knockout Tyr (dual simplex 3000 s, primal simplex 1500 s) and both isovalerylcarnitine LPs (3600 s) ran into their limits, while 41 marker values solved and match the authors'. Same pattern where v_Whole ≥ 1 and Tyr comes from the diet alone: knockout Tyr on the microbiome study's germ-free model (2400 s) and on a host–community model (HiGHS returned no status). Female day 180: knockout max v_Whole (interior point 2400 s) | max v_Whole LPs (setup and knockout) use interior point with every bound kept; a run is rebuilt or resumed from its log (`--resume-log`, `--only`); an LP at the time limit is reported as NaN and no longer hides the other rows of its table | open: needs a second solver (Gurobi) |
| D10 | One HiGHS thread pool per process | A HiGHS instance that asks for a thread count different from the first instance of the process fails at once (status "other", 0 s) | every LP of a process asks for the same thread count; `run_iem.analyse` stops when max Σ v(PAH) has no value | verified |
| D11 | Human-GEM v0 without PAH gating | With PAH open in all ten organs of the female model, max Σ v(PAH) on v0 ran into the 3600 s limit (dual simplex, ±1e6 bounds passed as infinite); with PAH closed in the six organs that do not express it, the same LP takes about a minute and gives z = 8.936009500784, the port's value | v0 is reported with gating only | open: the cause is not traced (pass 2) |
