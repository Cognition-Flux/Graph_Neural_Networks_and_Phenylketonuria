## 11. Runs, files and the chain of hashes

### 11.1 The campaign

{{ len(done) }} runs: the three average livers with seeds 1, 2 and 3, and every other case with seed 1. The list is in `config/human_gem_campaign.yaml`, and [appendix C](#appendix-c-the-83-runs) gives each run with its results. A run took {{ f"{min(d['seconds'] for d in done.values()):.0f}" }} to {{ f"{max(d['seconds'] for d in done.values()):.0f}" }} s with three threads, with three or four runs at a time on one desktop computer.

**Algorithm (A:campaign). Work through a list of units.** Several workers may run at once, and any of them may be killed at any time.

```text
hash <- SHA-256 over names and contents of the source files that the unit depends on
for each unit of the list, again and again until a full pass finds nothing to do:
    wanted <- (parameters, hash, SHA-256 of the instance)
    if DONE.json or FAILED.json holds exactly `wanted`: skip
    if the source files have changed since the worker started: stop, to start again with the new code
    take the lock of the unit's folder (flock); if another worker has it: skip
    count the attempt on disk before starting; after 3 attempts write FAILED.json
    work in the empty folder part/
    a check that does not pass  -> FAILED.json, not tried again: the same input gives the same answer
    an error                    -> recorded; may be tried again
    success -> SHA-256 of every file, fsync, rename to its place; DONE.json last
```

A finished unit becomes stale by itself when its parameters, its instance or its code change.

### 11.2 Files of a run

Folder `results/human_gem_sampling/{{ V }}/runs/<run_id>/`:

| File | Contents |
|---|---|
| `fluxes.safetensors` | `v` float32 [10,240 × fluxes that ever move], loops removed; `rxn` int32, the column of S of each column of `v`; `v_uniform`, `rxn_uniform`: the same for the uniform draws of J. Row 64 s + c is draw s of chain c |
| `summary.parquet` | one row per reaction of the network (12,685; HepG2 12,677; release 2.1.1 12,756): id, mean, sd, q05, q25, q50, q75, q95, ess, rhat, moves, in_loop |
| `DONE.json` | parameters, hashes of code, instance and files, all checks, attempts, threads, seconds, time |
| `attempts.json` | how often the unit was started with these parameters, and the errors |

Example, `avg_healthy_s1`: `v` is 10,240 × 4,792 and `v_uniform` 10,240 × 1,815, in 270,649,780 bytes.

The summary uses all 10,240 draws. The deviation divides by Q, not by Q − 1. Quantiles interpolate linearly between ordered draws. `ess` and `rhat` are empty for fluxes that never move, and for the remade fluxes of loops that fewer than 1 % of the draws use.

### 11.3 Files of an instance

Folder `results/human_gem_sampling/instances/{{ V }}/`. An instance is written once and never changed, so the sampler never reads tables that someone may be editing.

| File | Contents |
|---|---|
| `networks/<network>/S.npz` | S by columns, float64 |
| `networks/<network>/reactions.parquet` | id, name, equation, limits of the release, limits after the corrections, gene rule, whether it is added or an exchange |
| `networks/<network>/rows.parquet` | id, kind (metabolite or total), name, compartment |
| `networks/<network>/corrections.parquet` | every corrected limit, before and after, with reason and source |
| `bounds.safetensors` | `<case>.lb` and `<case>.ub`, float64, for 77 cases |
| `cases.parquet`, `inputs.parquet` | one row per case; one row per case and measured flux |
| `INSTANCE.json` | version, commit and SHA-256 of every file above. The SHA-256 of the instance is that of this list of files and hashes, written as JSON with sorted keys |

### 11.4 From the release to a number in the graph

```text
Human-GEM commit 142eb12c…  +  config/*.csv at a commit of this repository
   -> instance {{ V }}, SHA-256 {{ instance() }}
      -> run: DONE.json holds the hash of the instance, of the code and of its files
         code of the sampler, SHA-256 {{ code() }}
         -> fluxes/run_<run_id>.safetensors: its header holds the SHA-256 of the run it was made from
            -> checksums.sha256 of the graph
```

`python -m pku_wbm.campaign verify` recomputes the hashes of all finished units.
