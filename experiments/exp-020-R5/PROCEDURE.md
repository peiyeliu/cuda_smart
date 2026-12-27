# exp-020 (R5): how to reproduce the paper's results

One section per result group of the paper, under its label in `EXPERIMENTS.md`, which says where the paper prints it (some numbers listed here are not printed there). Paths are relative to the repo.

## E5

Portability subset of E1/E3 on H100 and consumer GPU (measured on the RTX 4090).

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
| RTX 4090 | `results/exp-020/pod1_4090/R1/` (= `run1/R1/`, cell chemblfull, 1,155 patterns, nine arms, 5 repeats) | e1496f11 (rc2) | default (no column in rc2/rc3 rows) | csrc/python identical; suite differs in: nv_select.py, tune_stage.py, arms.py, common.py, make_truth.py, nvmolkit_run.py, preflight.sh, run_stage.py, selection_check.py, truth_fingerprint.py, truth_store.py, tune.py, disagreeing_ids.txt, ids.txt, make_overlay.py, make_subset.py, manifest.json, uniform_ids.txt, test_nv_select.py, test_runpod_perrun.py, test_runpod_suite.py, test_tune_gate.py |

The nine arms of this section are our own `gpu_*` arms (the paper's Table I prints five of them); the cell also ran nvMolKit and RDKit arms, whose numbers are not in this section. The tuned settings (`tuned.json`) came from rc2's `tune.py`, which differs from the pin's (tuning-gate change, see above); the tuned values are in `results/exp-020/pod1_4090/tuned.json`. H100 arms of E1/E3 are the portability counterpart and are covered in the E1 and E3 sections.

Provenance of the pod runs (no job records; the audit's per-job check has nothing to compare, the commit of each cell is the `commit` field of its `manifest.json`): notebook entry of the RTX 4090 pod `results/notebook/cuda_smart-exp-020-20261221-055938.md` (pod `<pod>`); H100 `results/notebook/cuda_smart-exp-020-20261221-182458.md` (pod `<pod>`).

### Environment

- RTX 4090 (pod 1, `<pod>`, EUR-IS-1, created 2026-12-21T05:59:44Z): NVIDIA GeForce RTX 4090 24 GB (driver 595.112.13, CUDA 13.2), image `runpod/pytorch:2.8.0-py3.11-cuda12.8.1-cudnn-devel-ubuntu22.04` (digest sha256:cb154fcca15d1d6ce858cfa672b76505e30861ef981d28ec94bd44168767d853), build toolchain nvcc 12.9.86 from the project environment, Python 3.14.10, RDKit 2026.03.6; AMD EPYC 7702, core budget 54, container memory 116.4 GiB. Bundle MANIFEST.json sha256 for rc2 `1480f26efeed2b145352ee03072b11951e6a5a7610ce931d18b8eb1ee9500e49` (bucket `exp-020/bundle-e1496f11`). Full record: `results/exp-020/pod1_4090/pod-environment.txt`, notebook entry `cuda_smart-exp-020-20261221-055938`.

### Steps

Data and ground truth are made on the pod (seed 42; split manifests under `experiments/splits/`; pattern files by sha256 in `configs/datasets.json`); nothing local is needed. On the pod: install the bundle (`setup.sh`/`transfer.py verify`), build the library, run `preflight.sh`, run the tuning stage once (writes `tuned.json`: one entry per arm, tuned once on chembl_100k_seed1 with the 1,155-pattern union, applied unchanged at every size), then the cell with `python experiments/runpod_suite/run_stage.py` using the arguments in the cell's `manifest.json` (`argv`; `--pod`, `--stage`, `--cells`, `--arms`, `--repeats`, `--out`, `--tuned`, `--truth-dir`, `--data-dir`).
The cell: `--pod rtx4090 --stage R1 --out .../run1/R1 --tuned .../run1/tuned.json --time-limit-s 5700` (`argv` in `R1/manifest.json`).
Analysis: per-arm medians over the repeats, with the cumulative fallback counters differenced per run (`results/exp-020/summaries_per_run/pod1_4090/`, analysis commit d5072f7d); written to `results/exp-020/pod1_4090/metrics.json`, key `R1_chemblfull_rc2_median_wall_s`, `arms.<arm>`.

### Outputs and reported numbers

Source of all rows: `results/exp-020/pod1_4090/metrics.json`, key `R1_chemblfull_rc2_median_wall_s`, `arms.<arm>` (fields `median_s` = `median_wall_s`, `min_s`, `max_s`, `kernel_ms`, `fallback_mols_per_run`, `fallback_cpu_s_per_run`).
| Reported number | Source |
|---|---|
| CountFilter 7.2 s (7.2-7.3) | `arms.gpu_countfilter`: `median_wall_s` 7.18, `min_s` 7.15, `max_s` 7.34 |
| kernel ratios 2.8 / 3.2 / 1.4 / 1.15 | `kernel_ms` of `gpu_perpair0` (11613.2), `gpu_perpair` (13345.9), `gpu_sharedpred` (5907.3), `gpu_trie` (4796.7) divided by `gpu_countfilter` (4174.5): 2.78, 3.20, 1.41, 1.15 |
| wall ratios 2.0 / 2.3 / 1.2 / 1.1 | `median_wall_s` of the same arms (14.49, 16.27, 8.66, 7.81) divided by 7.18: 2.02, 2.27, 1.21, 1.09 |
| fallback 14,345 mol, 351 CPU-s per run | `arms.gpu_countfilter`: `fallback_mols_per_run` 14345, `fallback_cpu_s_per_run` 351.4 |

Checked: all numbers match their fields (ratios recomputed from the fields).
