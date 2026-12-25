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
- [x] S7 `budget.py` (`sample_capped`; `run_unit` uses it when the parameters carry `total_flux_cap`). A disguised body of 400 dimensions with known moments under the cap agrees; same
      bytes with 1 and 2 threads, with and without a cap (PKU, 4,096 draws). `run_unit`, 10,240 draws, one thread, all checks green:

      | Case (from the code of `v1`) | Dimension | Slowest flux, effective draws | Largest R-hat | Sums: draws, R-hat | Time |
      |---|---|---|---|---|---|
      | `budget_pku` (least total 11.5, cap 250) | 2,722 | 7,024 | 1.0049 | 10,049; 1.0021 | 115 s |
      | `hepg2_healthy` | 3,798 | 8,051 | 1.0031 | 10,175; 1.0020 | 142 s |
      | `hepg2_pku` | 3,798 | 8,442 | 1.0036 | 10,358; 1.0017 | 165 s |
      | `wide_healthy` | 2,722 | 7,345 | 1.0038 | 9,929; 1.0015 | 153 s |
      | `gem211_healthy` | 2,754 | 8,480 | 1.0038 | 9,944; 1.0020 | 83 s |
      | `nogenes_pku` | 2,966 | 8,025 | 1.0033 | 9,817; 1.0022 | 133 s |

      All 76 cases of `v1` (built between 18:26 and 18:35 UTC): dimension proved and equal to the one of `cases.parquet`, and in a short chain
      no failure of walls, balance, bounds, step or cap. Convergence was not judged there: those chains were too short for it
- [x] S6 `tests/test_sampling.py` complete: 59 tests, all pass (53 quick ones; 6 marked `slow`, which need an instance). New: hopsy
      1.7.0 goes on from our draws and must leave them as they are (E. coli core, 24 dimensions; iJO1366, 582: rms of z 0.93 to 1.05,
      largest 3.9, in three repetitions of 500 draws); a fixed order of the directions fails `collective` while every check of single
      fluxes passes; same SHA-256 with 1 and 3 threads, with and without a cap (E. coli core) and in the liver (PKU)
- [x] S8 `loops.py`: rounding of the draws no longer stops the loop removal. In the first round of the campaign `p10_pku`, `loo_MAR09048`
      and `loo_MAR09061` failed `loops_solved` (in `p10_pku` all 10,240 draws). With the new code, 10,240 draws and seed 1:

      | Case | Solved | Balance moved by at most (limit 1e-10) | Slowest remade flux, effective draws | Balance after |
      |---|---|---|---|---|
      | `p10_pku` | 10,240 | 3.1e-13 | 9,518 | 9.9e-10 |
      | `loo_MAR09048` | 10,240 | 2.5e-13 | 9,412 | 1.3e-9 |
      | `loo_MAR09061` | 10,240 | 2.6e-13 | 9,763 | 1.5e-9 |
      | `p11_healthy` | 10,240 | 4.0e-14 | 8,944 | 9.3e-10 |
      | `p19_pku` | 10,240 | 1.3e-14 | 9,749 | 9.6e-10 |
      | `gem211_healthy` | 10,240 | 1.5e-14 | 8,919 | 9.4e-10 |

      The last three had passed before: their uniform draws are the same bytes, no remade flux changes by more than 8e-9 and no median
      changes. iJO1366 with its own bounds and with bounds of 50 and 10: 4,096 of 4,096 solved each time.
      The test file has 62 tests now and all pass with the installed version

## Next step

None: every task is ticked. `src/pku_wbm/sampling/` must not change while the campaign runs.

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
- Every sweep takes the directions of a basis in a new random order (kernel version 2). With the fixed order of the prototype the slack
  that a move leaves is taken by the next flux of the list, and sums over many fluxes mix far more slowly than any flux alone: the
  test with known moments under a cap found the mean of x^2 5 % too high while R-hat (1.003) and effective draws (8,682) of every flux
  passed. In the PKU liver without a cap the same sums had R-hat 1.015 and 3,376 effective draws; now 1.001 and over 10,000.
- New check `collective`: R-hat and effective draws of 13 sums over all free fluxes (long waves along their list, sum of squares), with
  the same thresholds as the single fluxes. Nothing else would have seen the problem above.
- `walls` measures a wall in units of the slack or, if it is farther, of its distance to the centre. In slacks alone the last digit of a
  wall at 143 over a flux of 4e-9 counted as 7.7e-6 (`hepg2_healthy`).
- Cap on the total flux: weight 1 for every reaction, 0 for exchanges and for the added totals (`LIV_AA`, `LIV_KB`, ...: columns whose rows
  are all of kind `total`), which only count others again. Spacing 30, burn-in 2,000 and 12 bases as without a cap; the prototype
  needed 40 and 48 bases. The chord test knows the cap. New check `cap`: no draw above it.
- With a cap no loop is removed: `v` holds the draws, `v_uniform` is empty (draws x 0) and `in_loop` still marks the loop reactions.
- hopsy is compared by invariance (360 draws of ours, one chain of hopsy from each, change before and after), not with one long chain.
  A long chain from the interior point does not arrive in iJO1366 (540 standard deviations away), and from the centre of the largest
  ball its rms of z was 1.01 to 1.34 with nothing wrong: it needs an estimated number of effective draws and a start to forget.
- `remove_loops` takes from the balance it has to meet the part that no loop flux can balance (the conserved moieties of the loop
  reactions: 308 in the liver), before solving. The draws are balanced to about 1e-12, the tolerance of the programs is 1e-12, and the
  solver gathers the error of a whole moiety in one metabolite. How far off a body is depends mostly on its basis and not on
  the size of its fluxes: every draw of `p10_pku` failed, some of iJO1366, none of most cases. `loops_solved` and `loops_balance` are as strict as before.
- New check `loops_moved`: what was taken away, at most 1e-10 mmol/gDW/h. Rounding gives less than 1e-12; one flux of one draw changed by
  1e-8 fails. An imbalance that loop fluxes can absorb is not seen there, and does no harm: the result is balanced.
- The basis of the moieties comes from the package's own elimination, with its rank checked in exact arithmetic, and from plain loops:
  a decomposition by BLAS could change the last bits with the number of threads.
- Recon3D itself (4,861) is not tested: the model is not on this disk. The project's reduced one (4,207) is.

## Open problems

- For the graph lane and the report: `v` is stored in single precision, and that alone gives a balance of 4e-7 in the liver (limit
  1e-6). It is written in the checks as `stored_balance` and not judged. Measured: 4e-7 to 7.1e-7 in the other
  cases, HepG2 included, but 1.9e-6 and 2.0e-6 under the cap (`budget_healthy`, `budget_pku`), where internal fluxes reach 35. In double
  precision their balance is 1e-12. If those two runs enter the graph, the limit of 1e-6 from the edges (tasks 5.1) needs an exception or a
  limit relative to the turnover.
