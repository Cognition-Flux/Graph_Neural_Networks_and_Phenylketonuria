"""FBA + PKU biomarker test on a Human2 WBM (.mat, RAVEN struct) solved directly with HiGHS.
PKU as in performIEMAnalysis: PAH = MAR08539 in every organ; WT: sum(PAH) >= 0.75*max; KO: PAH = 0;
objective = max demand of a blood [bc] metabolite. Usage: python human2_wbm_pku_highs.py <wbm.mat>
"""
import collections, json, sys, time
import numpy as np, scipy.io as sio, scipy.sparse as sp
import highspy
def emit(stage, **kw): print(json.dumps({"stage": stage, **kw}, default=str), flush=True)
t = time.time()
raw = sio.loadmat(sys.argv[1], squeeze_me=True, struct_as_record=False)
m = raw[[k for k in raw if not k.startswith("__")][0]]
S = sp.csc_matrix(m.S, dtype=float); lb = np.asarray(m.lb, float); ub = np.asarray(m.ub, float)
rxns = [str(x) for x in m.rxns]; mets = [str(x) for x in m.mets]
dup = [k for k, n in collections.Counter(mets).items() if n > 1]
emit("load", seconds=round(time.time() - t, 1), rows=S.shape[0], cols=S.shape[1], duplicate_met_ids=len(dup), dup_examples=dup[:5],
     lb_min=float(lb.min()), ub_max=float(ub.max()))
for d in dup[:3]:
    idx = [i for i, x in enumerate(mets) if x == d]
    emit("dup_detail", met=d, rows=idx, nnz=[int(S[i].nnz) for i in idx], same_row=bool((S[idx[0]] != S[idx[-1]]).nnz == 0))
ridx = {r: i for i, r in enumerate(rxns)}; midx = collections.defaultdict(list)
for i, x in enumerate(mets): midx[x].append(i)

def solve(obj_cols, extra_cols=(), extra_rows=(), bounds_override=None):
    """max sum(obj_cols); extra_cols: list of (row_index, coef, lb, ub); extra_rows: list of (cols, coefs, lb, ub)."""
    h = highspy.Highs(); h.setOptionValue("output_flag", False); h.setOptionValue("presolve", "on")
    A = S.copy().tolil() if False else S
    l, u = lb.copy(), ub.copy()
    if bounds_override:
        for j, (a, b) in bounds_override.items(): l[j], u[j] = a, b
    n = S.shape[1]; cost = np.zeros(n + len(extra_cols))
    if obj_cols != "extra":
        for j in obj_cols: cost[j] = 1.0
    cols_l = list(l) + [e[2] for e in extra_cols]; cols_u = list(u) + [e[3] for e in extra_cols]
    if extra_cols:
        add = sp.csc_matrix(([e[1] for e in extra_cols], ([e[0] for e in extra_cols], list(range(len(extra_cols))))), shape=(S.shape[0], len(extra_cols)))
        A = sp.hstack([S, add]).tocsc()
        for k in range(len(extra_cols)): cost[n + k] = 1.0 if obj_cols == "extra" else cost[n + k]
    lp = highspy.HighsLp(); lp.num_col_ = A.shape[1]; lp.num_row_ = A.shape[0]
    lp.col_cost_ = -cost; lp.col_lower_ = np.array(cols_l); lp.col_upper_ = np.array(cols_u)
    lp.row_lower_ = np.zeros(A.shape[0]); lp.row_upper_ = np.zeros(A.shape[0])
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = A.indptr; lp.a_matrix_.index_ = A.indices; lp.a_matrix_.value_ = A.data
    h.passModel(lp)
    for cols, coefs, rl, ru in extra_rows:
        h.addRow(rl, ru, len(cols), np.array(cols, dtype=np.int32), np.array(coefs, float))
    h.run()
    st = h.modelStatusToString(h.getModelStatus())
    val = -h.getInfo().objective_function_value if st == "Optimal" else None
    return st, val

obj = [i for i, r in enumerate(rxns) if "Whole_body_objective" in r]
emit("objective", ids=[rxns[i] for i in obj])
t = time.time(); st, v = solve(obj); emit("fba_whole_body", status=st, value=v, seconds=round(time.time() - t, 1))
pah = [i for i, r in enumerate(rxns) if r.endswith("MAR08539")]
emit("pah", ids=[rxns[i] for i in pah], bounds=[(float(lb[i]), float(ub[i])) for i in pah])
t = time.time(); st, z = solve(pah, bounds_override={j: (1.0, 1.0) for j in obj}); emit("pah_max_sum", status=st, z=z, seconds=round(time.time() - t, 1))
markers = {"phe_L": "MAM02724bc", "tyr_L": "MAM03101bc", "phpyr": "MAM02725bc", "4hphac": "MAM01003bc", "pac": "MAM02720bc"}
n = S.shape[1]
for name, met in markers.items():
    if met not in midx: emit("biomarker", name=name, met=met, missing=True); continue
    row = midx[met][0]
    demand = [(row, -1.0, 0.0, 1e6)]
    t = time.time()
    fix_bm = {j: (1.0, 1.0) for j in obj}   # whole-body biomass fixed at 1, as in Thiele 2020 IEM simulations
    st_wt, wt = solve("extra", demand, [(pah, [1.0] * len(pah), 0.75 * z, highspy.kHighsInf)], bounds_override=fix_bm)
    st_ko, ko = solve("extra", demand, bounds_override={**fix_bm, **{j: (0.0, 0.0) for j in pah}})
    rel = (ko - wt) / wt if (wt and ko is not None) else None
    emit("biomarker", name=name, met=met, wt=wt, ko=ko, status=[st_wt, st_ko], relative_change=rel, seconds=round(time.time() - t, 1))
emit("done")
