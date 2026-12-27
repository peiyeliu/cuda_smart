# exp-020 (R6): how to reproduce the paper's results

One section per result group of the paper, under its label in `EXPERIMENTS.md`, which says where the paper prints it (some numbers listed here are not printed there). Paths are relative to the repo.

## E6

Warm mode, Q different catalogs, GPU trie arm (measured on the H100 and the RTX 4090; the GPU-vs-CPU-engine comparison was not run in these cells).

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
| H100 | `results/exp-020/pod4_h100s1b/rc4/r6/` (rounds_chembl, gpu_trie, 1+3 repeats) | d7b4bb70 | default | identical |
| RTX 4090 | `results/exp-020/pod1_4090/rc3/R6run/` (rounds_chembl, gpu_trie, 1+4 repeats) | ccab8808 (rc3) | default (no column in rc2/rc3 rows) | csrc/python identical; suite differs in: nv_select.py, tune_stage.py, arms.py, run_stage.py, disagreeing_ids.txt, ids.txt, make_overlay.py, make_subset.py, manifest.json, uniform_ids.txt, test_nv_select.py, test_runpod_perrun.py, test_runpod_suite.py |

One sequence of 10 rounds, a different 1,155-pattern catalog each (`experiments/splits/r6_catalogs/manifest.json`), 2,854,800 molecules; Q = 1, 2, 5, 10 are prefixes of the sequence (cumulative wall time, medians over the repeats after one warm-up). The cell also lists a `cpu_d2` arm, which was not run in these cells (`--arms gpu_trie`).

Provenance of the pod runs (no job records; the audit's per-job check has nothing to compare, the commit of each cell is the `commit` field of its `manifest.json`): notebook entry of the RTX 4090 pod `results/notebook/cuda_smart-exp-020-20261221-055938.md` (pod `<pod>`); H100 `results/notebook/cuda_smart-exp-020-20261221-182458.md` (pod `<pod>`).

### Environment

- H100 (pod 4, `<pod>`, RunPod Secure Cloud EUR-IS-1, created 2026-12-21T18:25:06Z): NVIDIA H100 80GB HBM3 (driver 595.112.07, CUDA 13.2), image `runpod/pytorch:2.8.0-py3.11-cuda12.8.1-cudnn-devel-ubuntu22.04`, bundle d7b4bb70b94e328f10f766c6fdb7facbad7935a2, MANIFEST.json sha256 `c5fbfdc49aeb3fa89b6c61fe163c68ffe5cbe13d6b9b5c790c122f01ef56a581`; project environment built on the pod (Python 3.14.10, RDKit 2026.03.6; full list: notebook entry `cuda_smart-exp-020-20261221-182458`, section Pod environment; CPU Intel Xeon Platinum 8470, core budget 22). Run scripts: `results/exp-020/h100_session_scripts/` (`setup.sh`, `env.sh`, `cell.sh`, `chain_small.sh`, `chain_n7605.sh`, `tune_all.sh`).
- RTX 4090 (pod 1, `<pod>`, EUR-IS-1, created 2026-12-21T05:59:44Z): NVIDIA GeForce RTX 4090 24 GB (driver 595.112.13, CUDA 13.2), image `runpod/pytorch:2.8.0-py3.11-cuda12.8.1-cudnn-devel-ubuntu22.04` (digest sha256:cb154fcca15d1d6ce858cfa672b76505e30861ef981d28ec94bd44168767d853), build toolchain nvcc 12.9.86 from the project environment, Python 3.14.10, RDKit 2026.03.6; AMD EPYC 7702, core budget 54, container memory 116.4 GiB. Bundle MANIFEST.json sha256 for rc2 `1480f26efeed2b145352ee03072b11951e6a5a7610ce931d18b8eb1ee9500e49` (bucket `exp-020/bundle-e1496f11`). Full record: `results/exp-020/pod1_4090/pod-environment.txt`, notebook entry `cuda_smart-exp-020-20261221-055938`.

### Steps

Data and ground truth are made on the pod (seed 42; split manifests under `experiments/splits/`; pattern files by sha256 in `configs/datasets.json`); nothing local is needed. On the pod: install the bundle (`setup.sh`/`transfer.py verify`), build the library, run `preflight.sh`, run the tuning stage once (writes `tuned.json`: one entry per arm, tuned once on chembl_100k_seed1 with the 1,155-pattern union, applied unchanged at every size), then the cell with `python experiments/runpod_suite/run_stage.py` using the arguments in the cell's `manifest.json` (`argv`; `--pod`, `--stage`, `--cells`, `--arms`, `--repeats`, `--out`, `--tuned`, `--truth-dir`, `--data-dir`).
- H100: `--pod h100_s1 --stage R6 --cells rounds_chembl --arms gpu_trie --repeats 3` (1 warm-up + 3 recorded; `argv` in `rc4/r6/R/manifest.json`).
- RTX 4090: `--pod rtx4090 --stage R6 --cells rounds_chembl --arms gpu_trie --repeats 5 --time-limit-s 3000`; the time limit ended it after the warm-up and 4 recorded repeats (`rc3/R6run/R/manifest.json`).

### Outputs and reported numbers

| Reported number | Source |
|---|---|
| H100 cumulative 50.4 / 104.5 / 227.2 / 390.4 s for 1, 2, 5, 10 rounds | `results/exp-020/pod4_h100s1b/metrics.json`, `cells.r6[0]`: `info_cum_q1`, `info_cum_q2`, `info_cum_q5`, `info_cum_q10` (50.44, 104.49, 227.25, 390.38); same columns in `rc4/r6/R/summary.csv` |
| H100 range 366.0-390.4 | same row, `min_s` 365.98, `max_s` 390.39 (whole sequence, 3 repeats) |
| RTX 4090 80.4 / 151.9 / 326.8 / 559.7 s | `results/exp-020/pod1_4090/metrics.json`, key `R6_rounds_chembl_gpu_trie_rc3_ccab8808`, `cum_q_medians_s`: `cum_q1`, `cum_q2`, `cum_q5`, `cum_q10` (80.35, 151.93, 326.75, 559.67) |
| RTX 4090 range 540.5-578.0 | same key, `min_s` 540.53, `max_s` 578.02 |

Checked: all numbers match their fields.
