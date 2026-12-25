"""Sample one liver end to end with the rescued code: demo.py [healthy|mild|pku] [person] [threads]. About 1 minute with 3 threads."""
import sys
import time

import numpy as np

START = time.time()
from lab import completeall, fdiag, loopset, person22, union22  # noqa: E402
from prep_fixed import sample3  # noqa: E402

SHOW = {"O2 uptake": "MAR09048", "glucose output": "MAR09034", "ATP synthase": "MAR06916", "PAH": "MAR08539", "transamination": "MAR06725", "Phe uptake": "MAR09043",
        "Tyr uptake": "MAR09064", "QDPR (NADH)": "MAR03925", "QDPR (NADPH)": "MAR04523", "HPD": "MAR06772", "phenylpyruvate": "MAR11438", "phenyllactate": "MAR10440"}


def main(condition="healthy", person=None, threads=3):
    model = union22()
    lb, ub, info = person22(model, condition, person, w=0.1)
    loops = np.flatnonzero(loopset(model, lb, ub)[0])
    print(f"{model.S.shape[0]} x {model.S.shape[1]}, {len(model.log)} changed bounds, {info['closed_by_genes']} closed by genes, {info['blocked']} blocked, dimension {info['dimension'][0]}, {len(loops)} loop reactions")
    run = sample3(model.S, lb, ub, model.rx, seed=1, T=threads, label=condition, proof=True)
    remade, solved, _ = completeall(model.S, loops, lb, ub, run.v, T=threads)
    remade[np.abs(remade) < 1e-9] = 0
    flux = run.v.copy()
    flux[loops] = remade
    used = ((remade != 0).mean(1) >= 0.01) & (remade.std(1) > 1e-12)
    ess, rhat, _ = fdiag(np.ascontiguousarray(remade[used].T.reshape(flux.shape[1] // 64, 64, -1)))
    balance = max(float(np.abs(model.S @ flux[:, a:a + 500]).max()) for a in range(0, flux.shape[1], 500))
    print(f"loops removed in {int(np.sum(solved))} of {np.size(solved)} draws: balance {balance:.1e}, R-hat max {rhat.max():.4f}, ESS min {ess.min():.0f}, largest flux {np.abs(flux).max():.2f}, {int((flux != 0).any(1).sum())} reactions move")
    print("medians, mmol/gDW/h:", {k: float(f"{np.median(np.abs(flux[model.ix[r]])):.3g}") for k, r in SHOW.items()})
    print(f"failed checks: {run.failed or 'none'}; {time.time() - START:.0f} s in all")
    return 1 if run.failed else 0


if __name__ == "__main__":
    a = sys.argv[1:]
    sys.exit(main(a[0] if a else "healthy", int(a[1]) if len(a) > 1 else None, int(a[2]) if len(a) > 2 else 3))
