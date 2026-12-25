# Lane: sampler

Tasks S1 to S7 of section 8 in [README.md](../README.md), in the order of the list. Writes only in: `src/pku_wbm/sampling/`, `tests/test_sampling.py`, this file

## Brief

- Read `../README.md` whole first; sections 2, 8, 9, 10, 13 and 14 rule your work. Write only in the paths above.
- Shared contract: `src/pku_wbm/campaign_io.py` (instances, runs, safe writing). Do not change it; if it does not fit, write
  the reason under "Open problems" and go on with a local work-around.
- To develop against: instance `proto` (cases `avg_healthy`, `avg_pku`) and its runs `avg_healthy_s1`, `avg_pku_s1`, made with
  the prototype. Read them with `campaign_io.load_case("proto", "avg_pku")` and `campaign_io.read_run(run_dir("proto", ...))`.
- Tested code to port: `prototypes/human_gem/` (its README says what is where). Port it as clean, typed, documented package
  code; do not import the prototypes from `src/`. Findings behind it: `research_notes/Sampling Human-GEM/`.
- Python directly: `.venv/bin/python` or `poc/.venv/bin/python`. Both environments already have the new dependencies; do not
  install anything. If something is missing, write it under "Open problems".
- At most 3 compute threads in all: set OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and NUMBA_NUM_THREADS to 3 and pass threads=3.
- Keep every command near a minute; mark longer tests `slow` and those that need `raw_dir()` or an instance `data`.
- Git: only `bash infant_wbm/scripts/checkpoint.sh "infant_wbm: ..." path...`, run from the repository root, after each task.
  End the message with a blank line and `Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>`. Never use git add, stash,
  checkout, reset or rebase. The repository is public: no home paths, no personal data, no third-party data.
- Do not start agents, Herdr windows or other services, and do not run `scripts/fetch_inputs.py`. End your processes by number.
- Tick the tasks here as you finish them, with the numbers you measured, and keep the four sections up to date: someone without
  your conversation must be able to go on.
- Decide by the plan and write the decision down; do not wait for an answer. When every task is ticked, stop.
- `run_unit(params, out_dir, threads)`: load the case, sample, remove loops, judge, `campaign_io.write_run`. Return
  `{"files": [...], "checks": {...}}`; if a check fails raise `pku_wbm.campaign.CheckFailed(names, checks)` (the supervisor writes
  `campaign.py` now; its signature is `CheckFailed(failed: list[str], checks: dict)`). Import it inside the function.
- Same seed, same bytes with 1 and with 3 threads. No timestamps inside the files. Mix the seed with a fingerprint of the bounds.
- The package must run in `.venv`. The kernel is compiled with g++ into `~/.cache/pku_wbm/`, one file per source hash and
  processor, written aside and renamed: three workers may compile at the same time. Numba is the fallback.
- Traps found today: Numba must not compile in threads during an import (it waits for the import lock for ever).

## Done

- [x] S1 `polytope.py`: dimensions 24, 582, 2,758 (twice), 4,207, 4,624 and 4,563, all proved in rational arithmetic; 24 tests pass.
      The liver takes 2.5 s with one thread (programs 0.6, elimination 1.4, proof 0.6)
- [x] S2 `_sweeps.cpp`, `kernel.py` (compiles it, Numba fallback), `sparse_chr.py`. Healthy liver, 3 threads: 26 s, effective
      draws of the slowest flux 6,663, largest R-hat 1.0045, same SHA-256 with 1 and with 3 threads. Box, simplex and two slabs
      (400 to 1,000 dimensions, disguised) give standardised errors inside 0.9 to 1.1; healthy and PKU are independent
- [x] S3 `loops.py`: 1,851 loop reactions, dimension 1,259; same bytes with 1 and with 3 threads; about 10 s for 10,240 draws
- [x] S4 `diagnostics.py`, and `run.py` (`run_unit`), which the campaign calls. **S1 to S4 are ready for phase 3.**
      `run_unit` on `proto`, 10,240 draws, all checks green, medians of section 14 reproduced (within 6 %, most within 1 %):

      | Case | Slowest flux, effective draws | Largest R-hat | Remade fluxes: draws, R-hat | Balance | Time |
      |---|---|---|---|---|---|
      | `avg_healthy` | 6,663 | 1.0045 | 7,405; 1.0033 | 1.0e-9 | 46 s with 3 threads, 75 s with 1; same bytes |
      | `avg_pku` | 6,336 | 1.0064 | 7,033; 1.0035 | 1.2e-9 | 47 s with 2 threads |

      Against the prototype's run the means move by 0.010 standard deviations in the median; two perfect samples give 0.0095.
      Seeded errors that are seen: a wall moved by 0.1 %, still chains, a value that is not a number, a kernel with walls too far or
      too near, a contradictory case
- [x] S5 `billiard.py` (`contrast`). Liver, 360 draws: healthy, 12 paths each, rms of z at most 1.010 and largest 4.3 (82 s); PKU,
      4 paths, 1.012 and 3.8 (32 s with 2 threads). No path rejected. Draws pulled 10 % to the middle are seen
- [ ] S7 `budget.py`: uniform draws with a cap on the total flux (`sampleb` and `Budget` of `lab.py`). `run_unit` uses it when the
      parameters carry `total_flux_cap`; it replaces the loop removal of the two `budget_*` runs. Do it before S6
- [ ] S6 `tests/test_sampling.py` complete

## Next step

S7: `budget.py` (`run._under_a_cap` calls it), then S6.

## Decisions

- `polytope.prepare` returns a `Problem`; its `basis` is centred at the interior point, and the sampler asks for others with
  `problem.recentred(point)`. The proof runs once, in `prepare`: a later basis changes the centre, not the theorem.
- Numba functions use `cache=True` and are compiled at the first call, never during an import.
- `kernel.py` is a file of its own (not in section 9.3). It compiles with `-ffp-contract=off` and the Numba version uses a true
  fused multiply-add, so both kernels give the same bits. `PKU_WBM_KERNEL=numba` forces the fallback.
- Half of the chains (32) start next to vertices, each at its own one, as in the prototype.
- `remove_loops` takes what the loop reactions must balance from the loop-free fluxes, solves in umol (tolerance 1e-12 mmol) and
  respects lower bounds above zero. The prototype used the loop fluxes (up to 1,000, whose rounding makes the programs infeasible at
  that tolerance) and ignored such lower bounds. It returns the remade rows and which draws were solved.
- New check `walls`: every wall is computed again from the bounds of the reactions and compared with the one the kernel uses. The
  chord test alone does not see a single wall moved by 0.1 % (measured), so it only judges the kernel.
- `stopped` counts the fluxes that any single chain never moves; the prototype counted those that no chain moved.
- `diagnostics.summary(ids, v, ess, rhat, in_loop)` has another signature than the stub: only `run.py` calls it.
- A body that `prepare` refuses raises `CheckFailed(["refused"])` with the reason in the checks: trying again gives the same answer.
- The metadata of `fluxes.safetensors` is one JSON text under `run`: with several entries safetensors writes them in no fixed order.
- If only the remade fluxes have not converged, `run_unit` samples again with twice the spacing, at most twice.
- The billiard uses 4 paths per draw instead of 12: the correlation between start and end is already 0.03.
- Recon3D itself (4,861) is not tested: the model is not on this disk. The project's reduced one (4,207) is.

## Open problems

- For the graph lane and the report: `v` is stored in single precision, and that alone gives a balance of 4e-7 in the liver (limit
  1e-6). It is written in the checks as `stored_balance` and not judged. A cell with larger fluxes (HepG2) may pass 1e-6 there.
