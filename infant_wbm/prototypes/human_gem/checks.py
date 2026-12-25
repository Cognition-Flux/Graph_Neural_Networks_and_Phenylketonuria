"""Checks of the corrected liver instance: checks.py defects|tasks|inborn|people. Four processes, about one minute each."""
import collections
import io
import multiprocessing as mp
import sys

import lab
from lab import GEM22, IEM, liver_bounds, liver_genes, load_gem, person22, relax, union22, web
from prep_fixed import Refused, prep

TASKS = "https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/142eb12c093b8c713967de3b3699e7a6d9196f13/data/metabolicTasks/metabolicTasks_%s.txt"
MODEL, TEXT = None, {}


def run(job, items):
    with mp.get_context("fork").Pool(4) as pool:
        return pool.map(job, items, chunksize=1)


def with_protons(text):
    """The same task list with H+[e] free to enter and leave: without it 77 correct tasks fail on proton bookkeeping."""
    head, *lines = text.splitlines()
    out = [head]
    for line in lines:
        out.append(line)
        cell = (line.split("\t") + [""] * 20)[:20]
        if (cell[1].strip() or cell[2].strip()) and not cell[3].strip() and not line.startswith("#"):
            row = [""] * 20
            row[4] = row[7] = "H+[e]"
            out.append("\t".join(row))
    return "\n".join(out)


def task_list(name):
    raw = load_gem(io.BytesIO(web(GEM22)))
    lb, ub = raw.lb.copy(), raw.ub.copy()
    for reaction, _, _, new in MODEL.log:
        lb[raw.ix[reaction]], ub[raw.ix[reaction]] = new
    lab.open = lambda path, *a, **k: io.StringIO(TEXT[path])
    passed, total, failed = lab.tasks(raw, lb, ub, name)
    return name, passed, total, [str(f)[:60] for f in failed][:4]


def inborn_error(gene):
    lb, ub = liver_bounds(MODEL, "healthy", cap=1000.0)
    lb, ub, _ = liver_genes(MODEL, lb, ub, {IEM[g] for g in gene.split("+") if g in IEM})
    if gene == "G6PC1":
        lb[MODEL.ix["MAR04521"]] = ub[MODEL.ix["MAR04521"]] = 0
    gap, blamed = relax(MODEL, lb, ub)
    lost = str(blamed) if gap is None else [MODEL.nm[MODEL.ix[r]].replace("Exchange of ", "")[:28] for r, *_ in blamed] if gap > 1e-6 else []
    return gene, lost


def person(job):
    condition, k = job
    lb, ub, info = person22(MODEL, condition, k, w=0.1)
    try:
        room = float(prep(MODEL.S, lb, ub, MODEL.rx, verbose=False).z)
    except Refused as error:
        return k, condition, 0.0, str(error)[:120], info["dimension"][0], info["moved"]
    return k, condition, room, "", info["dimension"][0], info["moved"]


def main(what):
    global MODEL
    MODEL = union22()
    if what == "defects":
        found = lab.defects(MODEL, MODEL.lb.copy(), MODEL.ub.copy())
        print("impossible conversions still possible:", [k for k, v in found.items() if v > 1e-6] or "none", "of", len(found))
    elif what == "tasks":
        for f in ("Essential", "Full"):
            TEXT[f] = web(TASKS % f).decode("utf-8")
            TEXT[f + " with H+"] = with_protons(TEXT[f])
        for name, passed, total, failed in run(task_list, list(TEXT)):
            print(f"{name}: {passed} of {total}", failed)
    elif what == "inborn":
        found = dict(run(inborn_error, ["none", "PCK1+PCK2"] + [g for g in IEM if g != "PCK2"] + ["G6PC1"]))
        print("healthy liver feasible:", not found.pop("none"), "| functions lost:", sum(map(bool, found.values())), "of", len(found))
        print("not lost:", [g for g, lost in found.items() if not lost])
    elif what == "people":
        found = run(person, [(c, k) for k in range(20) for c in ("healthy", "pku")])
        print("accepted:", sum(not p[3] for p in found), "of", len(found), "| smallest room:", min((round(p[2], 3), p[0], p[1]) for p in found), "| dimensions:", sorted({p[4] for p in found}))
        print("moved by more than 0.5 sd:", collections.Counter(MODEL.nm[MODEL.ix[r]] or r for p in found for r, z in p[5].items() if abs(z) > 0.5).most_common(5))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "")
