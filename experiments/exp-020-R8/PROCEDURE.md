# exp-020 (R8): how to reproduce the paper's results

One section per result group of the paper, under its label in `EXPERIMENTS.md`, which says where the paper prints it (some numbers listed here are not printed there). Paths are relative to the repo.

## E8

nvMolKit differential audit (ZINC20 on a random 1M sample, fixed seed) and fuzzed queries

**Throttling (deviation from the plan).** Above the limit: all nvMolKit timings of the audit cells. Only search times are affected, not the missed and false pairs. The plan's rule (a timed cell throttled by more than 1% of its wall time, summed over the cores, is rerun with fewer threads) was not applied; such timings are not valid runs in the plan's terms. The plan's rule covers the whole cell, so the other arms of these cells were to be rerun as well; their own runs stayed within the limit. After the results were known, we checked the limit for each arm and each timed repeat, without the warm-ups, and we label only the throttled arms. The answers stay valid. Cells: `results/README.md`.

### Code

```bash
git checkout 882ead0e0a1a      # pin (dev, with r8_classify.py); the cells themselves ran on rc4 d7b4bb70 and, for R1q/R1o/R1c, on rc3 ccab8808
```

The pinned commit `882ead0e0a1a` (tag `pin/exp-020-R8/882ead0e0a1a`, on `dev`) is the merge that contains the classification tool `r8_classify.py` (tool commit `92ba3b74`) used for the fuzz table; the library and kernel sources and the suite files of the R8 cells are those of rc4 `d7b4bb70`, and the cells that ran on rc3 `ccab8808` are named in the table. `csrc/` and `python/` are identical in all three commits.

### Diff evidence (from the repository root; output at the time of writing, 2026-12-22)

```bash
git diff --stat ccab8808 d7b4bb70 -- csrc python        # prints nothing: csrc/ and python/ of rc3 and rc4 are identical
git diff --name-only ccab8808 d7b4bb70 -- experiments tests   # rc3 -> rc4 suite files
```
Files differing between rc3 `ccab8808` and rc4 `d7b4bb70`: nv_select.py, tune_stage.py, arms.py, run_stage.py, disagreeing_ids.txt, ids.txt, make_overlay.py, make_subset.py, manifest.json, uniform_ids.txt, test_nv_select.py, test_runpod_perrun.py, test_runpod_suite.py. They add the optional memory modes (`--fresh-arm`, `--trim-after-run`, `--trim-alternate`), the R8 fuzz subset files and tests; without a flag the timed call is unchanged and every row of the cells cited here that has a `memory_mode` column says `default`. Both commits are ancestors of `dev` (`git merge-base --is-ancestor <commit> dev`). The pod's per-bundle MANIFEST sha256 and the rc3 -> rc4 diff stat as recorded on the pod: `results/exp-020/pod2_a100/_shared/rc4/manifest_sha256.txt`, `results/exp-020/pod2_a100/_shared/rc4/diff_stat_rc3_rc4.txt`.

### Provenance (pod runs have no job records; the commit of each folder is the `commit` field of its `manifest.json`)
RunPod pod `<pod>` (A100-SXM4-80GB, Secure Cloud EUR-IS-1, created 2026-12-21T09:46:01Z, deleted 2026-12-22T11:37:14Z), notebook entry `results/notebook/cuda_smart-exp-020-20261222-013901.md`, run summary `results/exp-020/pod2_a100/run-summary.md`, cells and their status `results/exp-020/pod2_a100/CELLS_OF_RECORD.md`. Environment of every cell: `experiments/exp-020/POD_A100.md` (pod image, four environments, `results/exp-020/pod2_a100/_shared/pod-environment.txt`, `results/exp-020/pod2_a100/_shared/pod-environment-closing.txt`).

### Cells (`results/exp-020/pod2_a100/`)
| Folder | What | Bundle |
|---|---|---|
| `R8a_audit_cells/` | `audit` (ChEMBL 100k x 1,155: 1,127 answered, 28 rejected), `audit_er` (Ehrlich-Rarey 616), `audit_reproducers` (48 minimal cases), nvMolKit 0.8.0 and 0.7.0, one run each | rc4 d7b4bb70 |
| `R8b_audit_fuzz/` | fuzz subset (12,635 patterns, seed 42; 9,522 answered) x 100,000 edge-case molecules, nvMolKit lib (timed) and raw, plus our arms `gpu_trie`, `gpu_perpair`; `per_pattern/` holds the per-pattern tables | rc4 d7b4bb70; per-pattern tools at dev 60118ef9 and the classification tool at 92ba3b74 / 882ead0e |
| `R8c_audit_zinc/` | 1,000,000-molecule ZINC20 sample (seed 42, `experiments/splits/zinc_audit_1m/make_sample.py`, manifest sha256 of the lines `b67e2641...`) x 1,155 patterns | rc4 d7b4bb70 |
| `R1q_common_1M/` | first 1,000,000 ChEMBL molecules x 1,155 patterns, nvMolKit 0.8.0 and 0.7.0, our arms (the 45 missed) | rc3 ccab8808 |
| `R1o_chemblfull_nvmk080_alone/` | full ChEMBL (2,854,800) x 1,155, nvMolKit 0.8.0 (the 208 missed) | rc3 ccab8808 |
| `R1c_chembl100k_19arms/` | 100k x 1,155 with 19 arms (the 10 missed also here) | rc3 ccab8808 |
Diagnostic evidence behind the statements on the cause (not numbers of the table): `H_test/` (the library's default pattern prescreen, RDKit-only checks `rdkit_patternfp_check.md`), `_shared/libcheck/`.

### Environment and steps
Environment: `experiments/exp-020/POD_A100.md`. Stage R8: `python experiments/runpod_suite/run_stage.py --stage R8 ...` with the cells above (exact `argv`: `manifest.json` of each folder). The fuzz per-pattern tables: `experiments/splits/fuzz_audit_subset/r8_per_pattern.py` (`per_pattern.csv`, `per_pattern_check.json`, `r8_truth_info.json`; the check against the suite row is in `NOTE.txt`), then
```bash
python experiments/splits/fuzz_audit_subset/r8_classify.py results/exp-020/pod2_a100/R8b_audit_fuzz/per_pattern/per_pattern.csv --out results/exp-020/pod2_a100/R8b_audit_fuzz/per_pattern/r8_classify.json --smarts <fuzz_patterns.csv>
python results/exp-020/pod2_a100/R8b_audit_fuzz/per_pattern/hrates_by_group.py results/exp-020/pod2_a100/R8b_audit_fuzz/per_pattern/per_pattern.csv <fuzz_patterns.csv> results/exp-020/pod2_a100/R8b_audit_fuzz/per_pattern/hrates_by_group.json
```
`<fuzz_patterns.csv>` is `fuzz/fuzz_patterns.csv` written by `prepare_data.py --what fuzz` (sha256 `9ae5ee63...`, column `exp004_id`). `NOTE_classify.txt` there records the command and commit. The 17,175 pairs of the 28 rejected patterns in the ZINC sample: `R8c_audit_zinc/rej28.py` -> `rejected28_truth_pairs.json`.

### Outputs and reported numbers
| Reported number | File and field |
|---|---|
| missed 10 / 10 at 100k (0.8.0 / 0.7.0), patterns 829 and 1042 | `R8a_audit_cells/results.jsonl` rows cell `audit`, arms `nvmolkit_0.8.0` and `nvmolkit_0.7.0`: `disagreement.false_negatives` 10, `false_positives` 0, `example_fn`; `info.n_answered` 1,127 |
| 45 / 45 at 1M | `R1q_common_1M/results.jsonl` rows `chemblfull_common`, arms `nvmolkit_0.8.0`, `nvmolkit_0.7.0`: `disagreement.false_negatives` 45 |
| 208 at full size | `R1o_chemblfull_nvmk080_alone/results.jsonl` row `chemblfull` / `nvmolkit_0.8.0`: `disagreement.false_negatives` 208 |
| 2,063 / 12,313 missed and 14,900 false on Ehrlich-Rarey | `R8a_audit_cells/results.jsonl` cell `audit_er`: 0.8.0 FN 2,063 FP 0; 0.7.0 FN 12,313 FP 14,900 (also `_shared/ercheck/ercheck.json`) |
| 86 / 145 on 48 minimal cases | `R8a_audit_cells/results.jsonl` cell `audit_reproducers`: `false_negatives` 86, `false_positives` 145 (both versions) |
| fuzz uniform subset n = 6,887: library 4.08% [3.64-4.57] with missed pairs, 2.28% [1.95-2.66] with false pairs | `R8b_audit_fuzz/per_pattern/r8_classify.json` `0.8.0.uniform`: `n_answered_patterns` 6,887, `fn_any.rate` / `wilson95`, `fp_any.rate` / `wilson95` |
| raw 3.79%, 2.31% | same, `0.8.0.uniform.raw.fn_any.rate`, `raw.fp_any.rate` |
| targeted n = 2,935: 69.1%, 47.9% | same, `0.8.0.targeted`: `n_answered_patterns` 2,935, `fn_any.rate` 0.691, `fp_any.rate` 0.479 |
| 664,199 of 4,761,001 missed pairs by prescreen | same file, `0.8.0.union_unique_patterns`: `prescreen_fn_pairs_by_counts` 664,199 and `fn_pairs` 4,761,001 (sum over the distinct answered patterns of both groups) |
| h rates 6.99% vs 0.40% | `R8b_audit_fuzz/per_pattern/hrates_by_group.json` `0.8.0.uniform.lib`: `h.fn_rate` 0.0699 (269 of 3,850) and `other.fn_rate` 0.0040 (12 of 3,037) |
| our arms exact on 160,273,074 pairs | `R8b_audit_fuzz/results.jsonl` rows arms `gpu_trie` and `gpu_perpair`: `n_pairs` 160,273,074, `flagged` false (`n_pairs` of the truth selection: `per_pattern/r8_truth_info.json`) |
| ZINC 1M row: true matches on answered patterns 5,155,828 (derived) | `R8c_audit_zinc/results.jsonl` arms `nvmolkit_0.8.0` / `0.7.0`: `n_pairs` 5,155,326 + `disagreement.false_negatives` 502 = 5,155,828 |
| 502 missed in both versions, 0 false | same rows: `false_negatives` 502, `false_positives` 0 for both versions |
| nvMolKit 9.1-9.3 s | same rows, `match_s` (top-level field; `wall_s` equal): 9.093 (0.8.0 rep 0), 9.085 (0.7.0 rep 0), 9.218 (0.8.0 rep 1), 9.258 (0.7.0 rep 1) |
