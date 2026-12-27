# exp-020 (R2): how to reproduce the paper's results

One section per result group of the paper, under its label in `EXPERIMENTS.md`, which says where the paper prints it (some numbers listed here are not printed there). Paths are relative to the repo.

## E2

ZINC20 x PAINS and x 1,155; Ehrlich-Rarey 114,901 x 616: generality and exactness

**Throttling (deviation from the plan).** Above the limit: all nvMolKit timings (Ehrlich and Rarey: 1.3x and 1.9x). Both ZINC20 cells, the CPU engine on Ehrlich and Rarey, and the RDKit arms are within it. The plan's rule (a timed cell throttled by more than 1% of its wall time, summed over the cores, is rerun with fewer threads) was not applied; such timings are not valid runs in the plan's terms. The plan's rule covers the whole cell, so the other arms of these cells were to be rerun as well; their own runs stayed within the limit. After the results were known, we checked the limit for each arm and each timed repeat, without the warm-ups, and we label only the throttled arms. The answers stay valid. Cells: `results/README.md`.

### Code

```bash
git checkout d7b4bb70b94e      # pin; the Ehrlich-Rarey cell R2_er ran on rc3: git checkout ccab8808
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

### Cells
| Cell folder (`results/exp-020/pod2_a100/`) | What | Bundle | Notes |
|---|---|---|---|
| `R2_er/` | Ehrlich-Rarey 114,901 molecules x 616 patterns, 9 arms, 1 + 5 | rc3 ccab8808 | `results.jsonl`, `summary.json`; nvMolKit rows labelled (pattern 570) |
| `R8a_audit_cells/` cell `audit_er` | the same data set, one run per nvMolKit version, comparison with the truth | rc4 d7b4bb70 | `results.jsonl` field `disagreement` |
| `R2_zinc_1155/`, `R2_zinc_pains/` | ZINC20, 10,000,000 molecules x 1,155 patterns and x the 480 PAINS patterns, 6 arms, 1 + 5 | rc4 d7b4bb70 | `summary.json`, `results.jsonl` |
| `R8c_audit_zinc/` arm `rdkit_pool` | RDKit pool on the 1,000,000-molecule ZINC sample (one run, not repeated) | rc4 d7b4bb70 | `results.jsonl` row `rdkit_pool` |

### Environment and steps
Environment: `experiments/exp-020/POD_A100.md`. Data and ground truth are made on the pod (ER molecules and queries by `prepare_data.py --what er`, 3 of its 619 queries are rejected, lines in `experiments/runpod_suite/configs/er_rejected_lines.json`; ZINC20 10 M sample from the private dataset repo with the checksums in `experiments/runpod_suite/configs/hf_files.json`; PAINS truth selected from the 1,155 master truth). Each cell: `python experiments/runpod_suite/run_stage.py --stage R2 --pod a100 --out $CS_OUT_DIR/<folder> --gpu A100 --tuned results/exp-020/pod2_a100/_shared/tuned.json --truth-dir $CS_TRUTH_DIR --cells <er|zinc_1155|zinc_pains> --arms <arms>` (exact argv: `manifest.json` of the folder; repeats warm-up + 5). nvMolKit counts of missed and false pairs on Ehrlich-Rarey: `python` run of the same cell in `R8a_audit_cells` (stage R8, cell `audit_er`) and the lib-versus-raw study `results/exp-020/pod2_a100/_shared/ercheck/ercheck.json` (written by the pod's `ercheck` script, commands in `results/exp-020/pod2_a100/_shared/libcheck/`).

### Outputs and reported numbers
Medians come from `summary.json` of the folder (row key `<cell>/<arm>`, fields `median_s`, `min_s`, `max_s`, `n`).
| Reported number | File and field |
|---|---|
| E&R CountFilter 0.66 s (0.61-0.67), CPU engine 0.61, per-pair 0.89, process pool 58.62, nvMolKit 0.8.0 0.83, 0.7.0 1.21 | `R2_er/summary.json` rows `er/gpu_countfilter` (0.657, 0.61-0.67), `er/cpu_d2` (0.609), `er/gpu_perpair` (0.889), `er/rdkit_pool` (58.62), `er/nvmolkit_0.8.0` (0.832), `er/nvmolkit_0.7.0` (1.213), field `median_s` |
| 2,063 missed (0.8.0), 12,313 missed and 14,900 false (0.7.0) | `R8a_audit_cells/results.jsonl` rows cell `audit_er`: `disagreement.false_negatives` / `false_positives` (0.8.0: 2,063 / 0; 0.7.0: 12,313 / 14,900); same numbers in `results/exp-020/pod2_a100/_shared/ercheck/ercheck.json` keys `0_8_0`, `0_7_0` (`fn`, `fp`) |
| ZINC20 1,155 patterns: CountFilter 19.68 s (19.58-19.88), trie 23.36, SharedPred 29.63, trie only 33.01, per-pair 65.36, CPU engine 76.30 | `R2_zinc_1155/summary.json` rows `zinc_1155/<arm>`: `median_s` (19.684, 23.358, 29.627, 33.007, 65.355, 76.298), CountFilter `min_s`/`max_s` 19.58/19.88 |
| ratios 3.9x and 3.3x of CountFilter | computed: CPU engine 76.298 / 19.684 = 3.88; per-pair 65.355 / 19.684 = 3.32 |
| RDKit pool about 7,500 s estimated from 750 s on a 1M sample, about 380x | `R8c_audit_zinc/results.jsonl` row `rdkit_pool`: `wall_s` 750.11 (one run, no repeat) x 10 = 7,501 s (extrapolation, linear in the molecule count; not measured at 10 M); 7,501 / 19.684 = 381 |
| PAINS CountFilter 5.69 s (5.50-5.94), trie 7.85, SharedPred 12.02, trie only 13.57, per-pair 30.23, CPU engine 27.57 | `R2_zinc_pains/summary.json` rows `zinc_pains/<arm>`: `median_s` (5.694, 7.847, 12.021, 13.568, 30.228, 27.569), CountFilter min/max 5.50/5.94 |
| PAINS ratios 4.8x (CPU engine / CountFilter), 5.3x (per-pair / CountFilter); trie speed 0.72, ZINC 1,155 trie speed 0.84 of CountFilter | computed: 27.569 / 5.694 = 4.84; 30.228 / 5.694 = 5.31; CountFilter / trie = 5.694 / 7.847 = 0.726 (PAINS) and 19.684 / 23.358 = 0.843 (1,155); "per-pair is slower than the CPU engine on PAINS": 30.228 > 27.569 |
| kernel time of per-pair 4.3 times that of CountFilter (1,155) | `R2_zinc_1155/summary.csv` column `info_kernel_ms` (median over the rows): `gpu_perpair` 59,240.9 / `gpu_countfilter` 13,896.2 = 4.26 |
Exactness of all cells: `flagged` 0 and `n_pairs` equal to the truth (zinc_pains 96,258; zinc_1155 51,744,860; er: our arms 6,472,063) in `results.jsonl` / `summary.csv`.
