# exp-020 (R3): how to reproduce the paper's results

One section per result group of the paper, under its label in `EXPERIMENTS.md`, which says where the paper prints it (some numbers listed here are not printed there). Paths are relative to the repo.

## E3

Full ChEMBL x 300..7,605 patterns, five arms; splitting ablation; kernel time model (measured: sizes; the splitting ablation and the 5,000-pattern cell were not measured).

**Throttling (deviation from the plan).** Above the limit: one of the three RTX 4090 repeats of `gpu_countfilter` at 7,605 patterns (the upper end of 170.5 to 186.8 s; the median is a repeat within the limit). The H100 cells are within it. The plan's rule (a timed cell throttled by more than 1% of its wall time, summed over the cores, is rerun with fewer threads) was not applied; such timings are not valid runs in the plan's terms. The answers stay valid. Cells: `results/README.md`.

### Code


The pinned commit `d7b4bb70b94e` (tag `pin/<this experiment>/d7b4bb70b94e`, on `dev`) is the code of every H100 cell of this result. The RTX 4090 cells ran an earlier bundle, named per cell in the table below; the library and kernel sources (`csrc/`, `python/`) of every bundle are identical to the pin (command and output below). The suite files that differ are named per bundle, with what the difference does. To reproduce a cell exactly, check out that cell's bundle commit, not the pin. Every bundle commit is an ancestor of `dev` (checked: `git merge-base --is-ancestor <commit> dev`; also contained in the `exp/exp-020-*` branches that still exist, which stay).

### Diff evidence (run from the repository root; output at the time of writing, 2026-12-22)

```bash
for c in e1496f11 c1685810 ccab8808 af9bef93 3c75d01c; do git diff --stat $c d7b4bb70 -- csrc python; done      # prints nothing for each: csrc/ and python/ identical to the pin
git diff --name-only e1496f11 d7b4bb70 -- experiments tests    # rc2 -> pin
git diff --name-only c1685810 d7b4bb70 -- experiments tests    # c1685810 -> pin
git diff --name-only ccab8808 d7b4bb70 -- experiments tests    # rc3 -> pin
```

Differing files (excluding research/, paper/, PROCEDURE.md, experiments.csv; `git diff --name-only`):
- rc2 `e1496f11` -> pin: nv_select.py, tune_stage.py, arms.py, common.py, make_truth.py, nvmolkit_run.py, preflight.sh, run_stage.py, selection_check.py, truth_fingerprint.py, truth_store.py, tune.py, disagreeing_ids.txt, ids.txt, make_overlay.py, make_subset.py, manifest.json, uniform_ids.txt, test_nv_select.py, test_runpod_perrun.py, test_runpod_suite.py, test_tune_gate.py.
- `c1685810` -> pin: nv_select.py, tune_stage.py, arms.py, common.py, make_truth.py, nvmolkit_run.py, run_stage.py, selection_check.py, truth_store.py, tune.py, disagreeing_ids.txt, ids.txt, make_overlay.py, make_subset.py, manifest.json, uniform_ids.txt, test_nv_select.py, test_runpod_perrun.py, test_runpod_suite.py, test_tune_gate.py.
- rc3 `ccab8808` -> pin: nv_select.py, tune_stage.py, arms.py, run_stage.py, disagreeing_ids.txt, ids.txt, make_overlay.py, make_subset.py, manifest.json, uniform_ids.txt, test_nv_select.py, test_runpod_perrun.py, test_runpod_suite.py.

What the differences do: `arms.py` / `run_stage.py` add the optional memory modes (`--fresh-arm`, `--trim-after-run`, `--trim-alternate`, an untimed `prime()`, a `memory_mode` column); without a flag the timed call (`t0 = perf_counter(); out = obj.run()`) is unchanged, and every row of every cell cited here has `memory_mode` "default" (column of the cell's `summary.csv`; the older bundles have no such column). `common.py`, `truth_store.py`, `truth_fingerprint.py`, `make_truth.py`, `selection_check.py`, `preflight.sh`: ground-truth storage, lazy truth loading and pre-flight checks (outside the timed interval). `tune.py`, `nv_tune/*`, `tests/gpu/test_tune_gate.py`: the tuning stage (it picks `tuned.json`, below). `nvmolkit_run.py`: the nvMolKit wrapper (no nvMolKit number is cited in this section). `experiments/splits/fuzz_audit_subset/*`: the R8 fuzz subset (not used here). Tests: `tests/cpu/*`.

### Cells

| Pod | Cell folder (results/exp-020/) | Bundle commit | memory_mode | Relation to the pin |
|---|---|---|---|---|
| H100 | `results/exp-020/pod4_h100s1b/rc4/n300/`, `n600/`, `union1155/` | d7b4bb70 | default | identical |
| H100 | `results/exp-020/pod4_h100s1b/rc4/n3000/` (three arms: perpair, countfilter, trie) | d7b4bb70 | default | identical |
| H100 | `results/exp-020/pod4_h100s1b/rc4/n7605_a/` (perpair, countfilter, trie; the cell of the E3 ratio) and `n7605_b/` (countfilter, sharedpred, trieonly) | d7b4bb70 | default | identical |
| RTX 4090 | `results/exp-020/pod1_4090/rc3b/R3_single/` (size_n7605, gpu_countfilter alone, 1+3 repeats) | c1685810 | default (no column in rc2/rc3 rows) | csrc/python identical; suite differs in: nv_select.py, tune_stage.py, arms.py, common.py, make_truth.py, nvmolkit_run.py, run_stage.py, selection_check.py, truth_store.py, tune.py, disagreeing_ids.txt, ids.txt, make_overlay.py, make_subset.py, manifest.json, uniform_ids.txt, test_nv_select.py, test_runpod_perrun.py, test_runpod_suite.py, test_tune_gate.py |

Fallback-only counts (patterns the compiler rejects or that exceed 32 steps; answered by RDKit for every molecule) are computed locally from the pattern files, not on a pod: `results/exp-020/pod4_h100s1b/fallback_only_counts.py` writes `fallback_only_counts.json`.

Provenance of the pod runs (no job records; the audit's per-job check has nothing to compare, the commit of each cell is the `commit` field of its `manifest.json`): notebook entry of the RTX 4090 pod `results/notebook/cuda_smart-exp-020-20261221-055938.md` (pod `<pod>`); H100 `results/notebook/cuda_smart-exp-020-20261221-182458.md` (pod `<pod>`).

### Environment

- H100 (pod 4, `<pod>`, RunPod Secure Cloud EUR-IS-1, created 2026-12-21T18:25:06Z): NVIDIA H100 80GB HBM3 (driver 595.112.07, CUDA 13.2), image `runpod/pytorch:2.8.0-py3.11-cuda12.8.1-cudnn-devel-ubuntu22.04`, bundle d7b4bb70b94e328f10f766c6fdb7facbad7935a2, MANIFEST.json sha256 `c5fbfdc49aeb3fa89b6c61fe163c68ffe5cbe13d6b9b5c790c122f01ef56a581`; project environment built on the pod (Python 3.14.10, RDKit 2026.03.6; full list: notebook entry `cuda_smart-exp-020-20261221-182458`, section Pod environment; CPU Intel Xeon Platinum 8470, core budget 22). Run scripts: `results/exp-020/h100_session_scripts/` (`setup.sh`, `env.sh`, `cell.sh`, `chain_small.sh`, `chain_n7605.sh`, `tune_all.sh`).
- RTX 4090 (pod 1, `<pod>`, EUR-IS-1, created 2026-12-21T05:59:44Z): NVIDIA GeForce RTX 4090 24 GB (driver 595.112.13, CUDA 13.2), image `runpod/pytorch:2.8.0-py3.11-cuda12.8.1-cudnn-devel-ubuntu22.04` (digest sha256:cb154fcca15d1d6ce858cfa672b76505e30861ef981d28ec94bd44168767d853), build toolchain nvcc 12.9.86 from the project environment, Python 3.14.10, RDKit 2026.03.6; AMD EPYC 7702, core budget 54, container memory 116.4 GiB. Bundle MANIFEST.json sha256 for rc2 `1480f26efeed2b145352ee03072b11951e6a5a7610ce931d18b8eb1ee9500e49` (bucket `exp-020/bundle-e1496f11`). Full record: `results/exp-020/pod1_4090/pod-environment.txt`, notebook entry `cuda_smart-exp-020-20261221-055938`.

### Steps

Data and ground truth are made on the pod (seed 42; split manifests under `experiments/splits/`; pattern files by sha256 in `configs/datasets.json`); nothing local is needed. On the pod: install the bundle (`setup.sh`/`transfer.py verify`), build the library, run `preflight.sh`, run the tuning stage once (writes `tuned.json`: one entry per arm, tuned once on chembl_100k_seed1 with the 1,155-pattern union, applied unchanged at every size), then the cell with `python experiments/runpod_suite/run_stage.py` using the arguments in the cell's `manifest.json` (`argv`; `--pod`, `--stage`, `--cells`, `--arms`, `--repeats`, `--out`, `--tuned`, `--truth-dir`, `--data-dir`).
- H100 sizes: `--stage R3 --cells size_n300|size_n600|size_union1155|size_n3000` with five arms (n3000 three arms, memory rule), repeats 5; `size_n7605` as the two three-arm cells of `chain_n7605.sh` (default mode, five arms do not fit 233.8 GiB). Exact arguments: `argv` in each cell's `R/manifest.json`.
- RTX 4090 `size_n7605`: `--pod rtx4090 --stage R3 --cells size_n7605 --arms gpu_countfilter --repeats 3 --time-limit-s 2400` (1 warm-up + 3 recorded; single arm; five interleaved arms do not fit 116.4 GiB), `tuned.json` = `results/exp-020/pod1_4090/run1/tuned.json` (tuned by rc2's `tune.py`; the tuned values of this arm are `budget 1000, warps 8`). The H100 uses `results/exp-020/pod4_h100s1b/rc4/tuned.json` (rc4's `tune.py`).
Analysis: `metrics.json` of each pod folder is built from the cells' `summary.csv` rows (medians over the repeats).

### Outputs and reported numbers

Ratios are computed within one cell (same process, interleaved runs), kernel ratio = `info_kernel_ms` of `gpu_countfilter` / `info_kernel_ms` of `gpu_trie`; wall ratio = `median_s` of `gpu_countfilter` / `median_s` of `gpu_trie` (rows of `results/exp-020/pod4_h100s1b/metrics.json`, `cells.<cell>`, key `arm`; the same rows are in `rc4/<cell>/R/summary.csv`, columns `median_s`, `info_kernel_ms`).
| Reported number | Source |
|---|---|
| kernel ratio 0.70 / 0.79 / 0.91 / 0.99 / 1.22 | `cells.n300`, `cells.n600`, `cells.union1155`, `cells.n3000`, `cells.n7605_a`: ratio of `info_kernel_ms` (recomputed 0.700, 0.790, 0.911, 0.993, 1.219) |
| wall ratio 0.85 / 0.94 / 0.99 / 0.97 / 1.05 | same cells, ratio of `median_s` (0.848, 0.934, 0.993, 0.974, 1.045) |
| fallback-only patterns 0 / 0 / 0 / 3 / 10 | `results/exp-020/pod4_h100s1b/fallback_only_counts.json`, key `n300`, `n600`, `union1155`, `n3000`, `n7605`, field `fallback_only_patterns` |
| RTX 4090 7,605 patterns: 170.9 s (170.5-186.8) | `results/exp-020/pod1_4090/metrics.json`, key `size_n7605_gpu_countfilter_single_arm_c1685810`: `median_s` 170.86; `min_s` 170.54 and `max_s` 186.84 from `rc3b/R3_single/R3/summary.csv` |
| RTX 4090 kernel 23.9 s | same key, `kernel_ms_median` 23902.6 ms |
| RTX 4090 decode 143.5 s | same key, `decode_s_median` 143.5 |

Checked: all numbers match their fields. The range 170.5-186.8 is `min_s`/`max_s` of the `gpu_countfilter` row in `results/exp-020/pod1_4090/rc3b/R3_single/R3/summary.csv` (170.54, 186.84; the `walls_all_s` list in `metrics.json` holds three of the four runs, 170.86-186.84).
