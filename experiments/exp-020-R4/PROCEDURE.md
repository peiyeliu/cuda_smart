# exp-020 (R4): how to reproduce the paper's results

One section per result group of the paper, under its label in `EXPERIMENTS.md`, which says where the paper prints it (some numbers listed here are not printed there). Paths are relative to the repo.

## E4

Cold SMILES-to-output application catalogs; break-even scan (measured: two workloads at full size, a third as 100k probes)

**Throttling (deviation from the plan).** Above the limit: the cold-start cells (GPU pipeline, CPU engine, the RDKit library; the 100k probes, all arms). The RDKit pool in the full-size cold cells is within it. The small GPU gains (1.19x, 1.06x) are therefore uncertain. The plan's rule (a timed cell throttled by more than 1% of its wall time, summed over the cores, is rerun with fewer threads) was not applied; such timings are not valid runs in the plan's terms. The plan's rule covers the whole cell, so the other arms of these cells were to be rerun as well; their own runs stayed within the limit. After the results were known, we checked the limit for each arm and each timed repeat, without the warm-ups, and we label only the throttled arms. The answers stay valid. Cells: `results/README.md`.

### Code

```bash
git checkout d7b4bb70b94e      # pin (rc4); all R4 folders ran on this commit
```

The pinned commit `d7b4bb70b94e` (tag `pin/<experiment>/d7b4bb70b94e`, on `dev`, made by the audit tool (`audit pin`)) is the code of the cells of this result that ran on rc4; cells that ran on rc3 `ccab8808` are named in the table; `csrc/` and `python/` of the two bundles are identical, the suite files that differ are listed below. To reproduce a cell exactly, check out the commit named in its row.

### Diff evidence (from the repository root; output at the time of writing, 2026-12-22)

```bash
git diff --stat ccab8808 d7b4bb70 -- csrc python        # prints nothing: csrc/ and python/ of rc3 and rc4 are identical
git diff --name-only ccab8808 d7b4bb70 -- experiments tests   # rc3 -> rc4 suite files
```
Files differing between rc3 `ccab8808` and rc4 `d7b4bb70`: nv_select.py, tune_stage.py, arms.py, run_stage.py, disagreeing_ids.txt, ids.txt, make_overlay.py, make_subset.py, manifest.json, uniform_ids.txt, test_nv_select.py, test_runpod_perrun.py, test_runpod_suite.py. They add the optional memory modes (`--fresh-arm`, `--trim-after-run`, `--trim-alternate`), the R8 fuzz subset files and tests; without a flag the timed call is unchanged and every row of the cells cited here that has a `memory_mode` column says `default`. Both commits are ancestors of `dev` (`git merge-base --is-ancestor <commit> dev`). The pod's per-bundle MANIFEST sha256 and the rc3 -> rc4 diff stat as recorded on the pod: `results/exp-020/pod2_a100/_shared/rc4/manifest_sha256.txt`, `results/exp-020/pod2_a100/_shared/rc4/diff_stat_rc3_rc4.txt`.

### Provenance (pod runs have no job records; the commit of each folder is the `commit` field of its `manifest.json`)
RunPod pod `<pod>` (A100-SXM4-80GB, Secure Cloud EUR-IS-1, created 2026-12-21T09:46:01Z, deleted 2026-12-22T11:37:14Z), notebook entry `results/notebook/cuda_smart-exp-020-20261222-013901.md`, run summary `results/exp-020/pod2_a100/run-summary.md`, cells and their status `results/exp-020/pod2_a100/CELLS_OF_RECORD.md`. Environment of every cell: `experiments/exp-020/POD_A100.md` (pod image, four environments, `results/exp-020/pod2_a100/_shared/pod-environment.txt`, `results/exp-020/pod2_a100/_shared/pod-environment-closing.txt`).

### Cells (A100, all rc4 d7b4bb70; `results/exp-020/pod2_a100/`)
The cold-start cell `cold_w1a` (medchem alert sets, 2,458 patterns) was completed in several invocations on the same pod, bundle and environment, and its rows were merged by copying rows between folders (the copies are listed in each folder's `SEEDED.txt` with the sha256 of the source `results.jsonl` at copy time and the rows copied; `seed_r4.sh`, `seed_r4f.sh` in `_shared/tools_r4cfg/`):
| Folder | Content | Config (`_shared/tools_r4cfg/`, with `.diff` against `experiments/runpod_suite/configs/stages.json`) |
|---|---|---|
| `R4_cold_w1a/` | first invocation: the 100k probes of the four arms; no summary (stopped) | stages_A |
| `R4_cold_w1a_ph1/` | probes copied from `R4_cold_w1a`, then P (RDKit pool) full-size rep 1: 2,248.9 s | `stages_A1` (repeats 0, full_repeats 1) |
| `R4_cold_w1a_ph2/` | rows of ph1 copied, then CE_d2 and G full size (reps 0-3) | `stages_A3` |
| `R4_cold_w1a_ph3/` | rows of ph2 copied (22 rows), then P rep 2: 2,288.6 s; its `summary.json` is the merge used in the paper's Table IV (CE_d2 n = 3, G n = 3, P n = 2: rep 1 from ph1 through ph2, rep 2 from this folder; warm-up rep 0 excluded) | original `configs/stages.json`, `--pod-cap-hours 29` |
| `R4_cold_w1b/` | rd_filters (1,251 rules): probes and full-size rows of G, CE_d2 and the library L (1 row, 625.3 s) | `stages_W1B2` (repeats 2), cap 29 h |
| `R4_cold_w1b_P/` | P (pool) rows of the rd_filters cell: the three probe rows copied from `R4_cold_w1b`, then P full size 883.0 s (one run) | `stages_W1BP`, cap 29 h |
| `R4_cold_w2/` | Klekota-Roth probes (4,860 patterns) only; stopped at 10:37:09Z (`STOPPED.txt`); no summary | `stages_W2`, cap 29 h |
Not of record: `R4_cold_w1a_attempt0_missing_input/` (input file missing), `R4_cold_w1a_attempt1_libstdcxx/` (library error before timing), `R4_cold_w1a/` beyond its probe rows.

Digest comparisons (the stage compares digests only inside one run, so the cross-invocation comparisons were done by hand): `R4_cold_w1a_ph3/digest_comparison.txt` (P rep 1 of ph1 and rep 2 of ph3: equal sha256 `edc372ae...`, 12 pairs) and `R4_cold_w1b_P/digest_comparison.txt` (library row of `R4_cold_w1b` against the P row: equal sha256 `e464e6e2...`, 2,854,800 molecules).

Preload wrapper (every harness arm process L, P, CE_d2, G, P-ee of every R4 folder ran under it; evidence `arm_env_check.log` in each folder, columns `preload=1`, `libstdcxx_mapped`): `$P/env/cs_exp010/bin/python_wrap` = `#!/bin/bash`, `export LD_PRELOAD=$P/env/cs/lib/libstdc++.so.6${LD_PRELOAD:+:$LD_PRELOAD}`, `exec $P/env/cs_exp010/bin/python "$@"` (`CS_EXP010_PYTHON` points to it; text in `results/exp-020/pod2_a100/_shared/pod-environment-closing.txt`). The preloaded library `$P/env/cs/lib/libstdc++.so.6.0.36` (conda env `cs`, GCC 15 runtime) has sha256 `9ca2f79e0fd3ad6614ed0fe956efe4f97604ca82e05c137de79b16b3c1edafca` (line 86 of `results/exp-020/pod2_a100/_shared/pod-environment-closing.txt`; a 65-character version of this hash in section K and the run summary has one extra `d` and is a typing error).

Cap override: `--pod-cap-hours 29` (default 26.2) for `R4_cold_w1a_ph3`, `R4_cold_w1b`, `R4_cold_w1b_P` and `R4_cold_w2` (<coordinator>'s word; the stage's cap check over-projects our arms about 5 times: probe x 28.5 scaling; see `run-summary.md`); the `argv` of each `manifest.json` shows `--pod-cap-hours`. Input needed in the bundle: `results/exp-003/seed1_stats/e7_predicates.csv` (sha256 `1540ee483f57743a4072ad26cc7b6b6862f6c8081f73527e0387b4d2541ccb04`).

### Environment and steps
Environment: `experiments/exp-020/POD_A100.md` (the R4 environment is the exp-010 environment `cs_exp010`, `experiments/exp-010/requirements.txt` and `requirements.freeze.txt`, with the preload wrapper above). Invocation per folder: `python experiments/runpod_suite/run_stage.py --stage R4 --pod a100 --out $CS_OUT_DIR/<folder> --gpu A100 --tuned results/exp-020/pod2_a100/_shared/tuned.json --truth-dir $CS_TRUTH_DIR --data-dir $CS_DATA_DIR --cells <cold_w1a|cold_w1b|cold_w2> --stages-config <config> --pod-start-utc 2026-12-21T09:46:01Z --pod-cap-hours <26.2|29>` (exact `argv`: `manifest.json`).

### Outputs and reported numbers
All numbers are printed by `python results/exp-020/pod2_a100/R4_numbers.py` (from the repository root), which reads the files below; its output at the time of writing is in `results/exp-020/pod2_a100/R4_numbers.out.txt`. Rows: `summary.json` of the folder, key `<cell>/<arm>`, fields `median_s`, `min_s`, `max_s`, `n`.
| Reported number (the paper's Table IV and text) | File and field |
|---|---|
| medchem GPU 169.5 s (169.0-171.8, n=3) | `R4_cold_w1a_ph3/summary.json` `cold_w1a/h_G_w1a`: `median_s` 169.546, `min_s` 169.03, `max_s` 171.80, n 3. (169.546 rounds to 169.5) |
| medchem CPU engine 201.6 (195.2-204.0, n=3) | same file, `cold_w1a/h_CE_d2_w1a`: 201.56, 195.20-204.04, n 3 |
| medchem RDKit pool 2,268.7 (2,248.9-2,288.6, n=2) | same file, `cold_w1a/h_P_w1a`: 2,268.72, 2,248.88-2,288.56, n 2 (merged rows, see ph1 and ph3) |
| ratios 13.4 and 11.3; GPU over CPU engine 1.19 | computed: pool / GPU = 13.38, pool / CPU engine = 11.26, CPU engine / GPU = 1.189 |
| rd_filters GPU 181.2 (180.2-182.1, n=2) | `R4_cold_w1b/summary.json` `cold_w1b/h_G_w1b`: 181.18, 180.22-182.15, n 2. `max_s` is 182.15 (prints as 182.1) |
| rd_filters CPU engine 192.6 (192.4-192.7, n=2) | `cold_w1b/h_CE_d2_w1b`: 192.56, 192.40-192.72, n 2 |
| rd_filters library as shipped 625.3 (n=1), pool 883.0 (n=1) | `R4_cold_w1b/summary.json` `cold_w1b/h_L_w1b` 625.32; `R4_cold_w1b_P/summary.json` `cold_w1b/h_P_w1b` 882.96 |
| ratios 3.45, 3.25, GPU over CPU engine 1.06 | computed: library / GPU = 3.45, library / CPU engine = 3.25, CPU engine / GPU = 1.063 |
| 100k probes: medchem library 234.8 vs pool 90.0 | `R4_cold_w1a_ph3/summary.json` `cold_w1a_probe/h_L_w1a` 234.76 (n 3) and `cold_w1a_probe/h_P_w1a` 89.97 (n 3) |
| 100k probes: rd_filters library 21.2, pool 34.5, ours 24.9 / 25.0 | `R4_cold_w1b/summary.json` `cold_w1b_probe/h_L_w1b` 21.18, `.../h_G_w1b` 24.88, `.../h_CE_d2_w1b` 25.03; `R4_cold_w1b_P/summary.json` `cold_w1b_probe/h_P_w1b` 34.51 |
| Klekota-Roth probes: library 72.4, pool 123.6, CPU engine 46.7, GPU 49.5 | `R4_cold_w2/results.jsonl` (no summary; stopped), rows `cell` cold_w2_probe, `arm` h_L_w2 / h_P_w2 / h_CE_d2_w2 / h_G_w2, field `wall_s`: median of the repeats with `rep` >= 1 (rep 0 is the warm-up): 72.44 (n 2), 123.62 (n 2), 46.74 (n 1), 49.52 (n 1), computed by `R4_numbers.py` |
| pattern counts 2,458, 1,251, 4,860 | `info.n_patterns` of the rows of `R4_cold_w1a_ph3`, `R4_cold_w1b`, `R4_cold_w2` (`results.jsonl`) |
