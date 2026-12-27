# exp-020 (R1): how to reproduce the paper's results

One section per result group of the paper, under its label in `EXPERIMENTS.md`, which says where the paper prints it (some numbers listed here are not printed there). Paths are relative to the repo.

## E1

Full ChEMBL 36 (2,854,800 molecules) and a 100k sample against the 1,155 patterns: baselines including nvMolKit 0.8.0 and 0.7.0, the five arms, the deduplication ablation and the fallback comparison, on the H100, the A100 and the RTX 4090.

**Throttling (deviation from the plan).** Above the limit: the CPU engine on ChEMBL (the 3.8 at 100k, the 3.4 on full ChEMBL, and the RDKit full-size estimate of 1,943 s) and all nvMolKit timings (17x, 20x, 26x, the other nvMolKit ratios and build times). The H100 cells and our warm GPU arms are within it. The plan's rule (a timed cell throttled by more than 1% of its wall time, summed over the cores, is rerun with fewer threads) was not applied; such timings are not valid runs in the plan's terms. The plan's rule covers the whole cell, so the other arms of these cells were to be rerun as well; their own runs stayed within the limit. After the results were known, we checked the limit for each arm and each timed repeat, without the warm-ups, and we label only the throttled arms. The answers stay valid. Cells: `results/README.md`.

### Code

```bash
git checkout d7b4bb70b94e      # pin (rc4); tag pin/exp-020-R1/d7b4bb70b94e, an ancestor of dev
```

One pin, as <coordinator> ruled (`<coordinator>'s review of exp-020 (not part of this release)`, addendum ef121572): the A100's R1 and R2_er cells ran on bundle rc3 ccab8808, which differs from rc4 only in suite opt-in options (`--fresh-arm`, `--trim-alternate`, not used in those cells) and one summary field; `csrc` and `python` are identical, so the timed code path is the same. The RTX 4090's R1 cell (`results/exp-020/pod1_4090/R1`) ran on the earlier bundle rc2 e1496f11 (`manifest.json` `commit`); that bundle differs from rc4 in suite files only too.

### Diff evidence (from the repository root; output at the time of writing)
```bash
git diff --stat ccab8808 d7b4bb70 -- csrc python     # nothing
git diff --stat e1496f11 d7b4bb70 -- csrc python     # nothing
git diff --name-only e1496f11 d7b4bb70 -- experiments tests | wc -l   # 23 suite and test files (rc2 -> rc4)
for c in e1496f11 ccab8808; do git merge-base --is-ancestor $c dev && echo $c ancestor; done
```
rc3 -> rc4 suite files: see the E2 section (`experiments/exp-020-R2/PROCEDURE.md`), same list.

### Cells (commit = `commit` field of each folder's `manifest.json`; pods have no job records)
| Folder | Cell | Bundle |
|---|---|---|
| `results/exp-020/pod4_h100s1b/rc4/h2/R` | H100 SXM, 18 arms, full ChEMBL, 1 + 5 (`h2_verdict.json`) | rc4 d7b4bb70 |
| `results/exp-020/pod5_h100s2/s2c/h2/R` | H100 SXM, session 2 (replication of H2 on another pod and another card), same 18 arms, full ChEMBL, 1 + 5 (`h2_verdict.json`) | rc4 d7b4bb70 (same bundle, `manifest.json` `commit`; no code change, pin unchanged) |
| `results/exp-020/pod4_h100s1b/rc4/r1/R` | H100, five sharing arms, full ChEMBL, native fallback | rc4 d7b4bb70 |
| `results/exp-020/pod2_a100/R1c_chembl100k_19arms`, `R1b_chembl100k` | A100, 100k sample, 19 arms, 1 + 7 (reps 1-7 of R1c of record) | rc3 ccab8808 |
| `results/exp-020/pod2_a100/R1g_chemblfull_G`, `R1i_chemblfull_cpu_d2`, `R1l_chemblfull_1M_sublib_cpu_d2`, `R1o_chemblfull_nvmk080_alone`, `R1p_chemblfull_countfilter_bracket_after`, `R1q_common_1M` | A100, full-size and common-1M cells; which folder is of record: `results/exp-020/pod2_a100/CELLS_OF_RECORD.md` | rc3 ccab8808 |
| `results/exp-020/pod1_4090/R1` | RTX 4090, full ChEMBL | rc2 e1496f11 |
Not of record: `R1a_*_STOPPED_*`, `R1n_contaminated_by_R1m_orphan`, and the other R1 folders named in `CELLS_OF_RECORD.md`.

### Environment and steps
A100: `experiments/exp-020/POD_A100.md`; H100 session 1: `results/exp-020/pod4_h100s1b/run-summary.md`, `rc4/` (gate and environment files); RTX 4090: `results/exp-020/pod1_4090/pod-environment.txt`, `run-summary.md`. Each cell: `python experiments/runpod_suite/run_stage.py --stage R1 --pod <pod> --out <folder> --gpu <GPU> --tuned <tuned.json> --truth-dir <truth> --cells <cell> --arms <arms>` (exact argv: `manifest.json`; the H2 block is stage H2 with cell `h2_block`). Warm-up plus 5 timed repeats (7 for R1c). Truth: made on the pod, `experiments/runpod_suite/` `make_truth.py`.

### H100 session 2 (replication of H2; <coordinator>'s section F, `<coordinator>'s review of exp-020 (not part of this release)`)
What ran: the same 18-arm H2 block as session 1b, on a separate RunPod H100 80GB HBM3 (Secure Cloud, EUR-IS-1, bundle rc4 d7b4bb70 unchanged (bucket `exp-020/bundle-d7b4bb70`, MANIFEST sha256 c5fbfdc49aeb3fa89b6c61fe163c68ffe5cbe13d6b9b5c790c122f01ef56a581), **no tuning**: session 1b's `tuned.json` (`results/exp-020/pod4_h100s1b/rc4/tuned.json`, sha256 prefix ab6c0e9bf4f24214) used unchanged; the reference arm is chosen again from this session's own walls (`h2_verdict.py`). Times of the two sessions are never pooled.

Repeat by hand (needs the exp-020 network volume state: the tool scripts of `results/exp-020/h100_session_scripts/` (below called `<tools>/`; on the volume they were under `pods/pod4/tools`), the conda environments of `pods/pod1/env`, ChEMBL full data and the stored truth `truth/chembl_full__n7605`, truth for union1155):
1. Create a pod with one H100 80GB HBM3, the image of `pod-environment.txt`, the volume mounted at `/workspace`; read the GPU uuid and idle temperature first (probe rule below).
2. `SKIP_TESTS=1 bash <tools>/setup.sh <tag> bundle-d7b4bb70` (bundle verified against MANIFEST, copied to the local disk, preflight, GPU library build; `bundle_<tag>` must be a real copy, not a link) and copy the data folder and the stored ChEMBL truth from the volume to the pod's local disk (`cp -a`; the helper `copy_inputs.sh` is not shipped); then `bash <tools>/envrec.sh <tag>` writes `pod-environment.txt` into the output folder.
3. Thermal gate (`bash <tools>/gpu_gate.sh <tag>`; NOT TIMING): stage R1 chemblfull `gpu_countfilter`, 1 + 20 repeats, 1 s `nvidia-smi` log. Pass rule (`<tools>/gate_eval.py`): no thermal-slowdown bit (0x08, 0x20, 0x40) in the load samples, temperature at most 80 C, SM clock within 5 % of its median, every row exact, no flagged row. Pod used: 39 C, 0 bits, clock deviation 0.0 %, 21 rows exact, 0 flagged: PASS (`gate_load_verdict.txt`).
4. The block: `bash <tools>/cell.sh <tag> h2 'TIMING H2 block' R1 h2_block gpu_perpair0,gpu_perpair0_pyfb,gpu_perpair0_a128,gpu_perpair0_a128_pyfb,gpu_perpair,gpu_perpair_pyfb,gpu_perpair_a128,gpu_perpair_a128_pyfb,gpu_countfilter,gpu_countfilter_pyfb,gpu_perpair0_base,gpu_perpair0_base_pyfb,gpu_perpair0_a128_base,gpu_perpair0_a128_base_pyfb,gpu_perpair_base,gpu_perpair_base_pyfb,gpu_perpair_a128_base,gpu_perpair_a128_base_pyfb 5` (stage argv in `manifest.json`: `--stage R1 --cells h2_block --repeats 5 --tuned <tuned.json> --truth-dir <truth> --data-dir <data>`). Then `python experiments/runpod_suite/h2_verdict.py --summary <folder>/summary.json --out <folder>/h2_verdict.json`.
5. Probe rule (<coordinator>'s, for pods of this session): a new pod's first command reads the GPU uuid and idle temperature; the hot card is deleted at once. Two pods landed on the same hot card (uuid <gpu>, idle 47-57 C, 88-89 C under load, slowdown bit 0x20, 3 flagged rows each) and failed the gate: both deleted, **discarded, no timed row** (`results/exp-020/pod5_h100s2/gate_failed_1/` and `gate_failed_2/`). The third pod (a different card, idle 26 C; folder `s2c/`) is the session of record. Timeline, costs and checklist: `results/exp-020/pod5_h100s2/run-summary.md`; notebook entries `cuda_smart-exp-020-20261222-120724`, `-121928`, `-142222`.

### Outputs and reported numbers
Medians: `summary.json` (row `<cell>/<arm>`, fields `median_s`, `min_s`, `max_s`, `n`) or `summary.csv` (columns `median_s`, `info_kernel_ms`, `info_loop_s`, `info_tail_s`, ...).
| Reported number | File and field |
|---|---|
| H100: CountFilter native 9.03 s against per-pair 0 (16.70 s), ratio 1.85, band "clear" | `results/exp-020/pod4_h100s1b/rc4/h2/R/h2_verdict.json`: `countfilter_native_wall_s` 9.0256, `reference_wall_s` 16.700, `ratio` 1.8503, `band` |
| H100: with the Python fallback 7.8 s, ratio 2.15 | same file, `all_medians_s.gpu_countfilter_pyfb` 7.752 (16.700 / 7.752 = 2.15, computed) |
| H100 session 2 (replication): CountFilter native 7.96 s (7.30-8.38) against per-pair 0 (16.46 s, 16.30-16.74), ratio 2.07, band "clear"; with the Python fallback 7.41 s (6.94-8.10), ratio 2.22 | `results/exp-020/pod5_h100s2/s2c/h2/R/h2_verdict.json`: `countfilter_native_wall_s` 7.9567, `reference_wall_s` 16.4643, `ratio` 2.0692, `band`; `countfilter_python_fallback.wall_s` 7.4061, `.ratio_reference_to_it` 2.2231; min, max and n from `summary.json` rows `h2_block/<arm>` |
| H100: kernel ratio 3.2 (13.6 s against 4.3 s) | `h2/R/summary.csv`: `info_kernel_ms` of `gpu_perpair0` 13,555.9 and of `gpu_countfilter` 4,274.7; 13,555.9 / 4,274.7 = 3.17 |
| H100 sharing arms (the paper's Table I) and fallback comparison | `h2/R/summary.csv` and `r1/R/summary.csv`: `median_s`, `min_s`, `max_s`, `info_kernel_ms`, `info_loop_s`, `info_tail_s`, `info_decode_s`, `info_fallback_mols`, `info_fallback_cpu_s` (every table cell is one column of the arm's row) |
| A100 full size: CountFilter 10.24 s, CPU engine 35.07 s, ratio 3.4 (3.42; CPU engine throttled, deviation from the plan) | `pod2_a100/R1g_chemblfull_G/summary.json` `chemblfull/gpu_countfilter` 10.24; `R1i_chemblfull_cpu_d2/summary.json` `chemblfull/cpu_d2` 35.07; 35.07 / 10.24 = 3.42 (computed) |
| A100 100k: CountFilter 0.41 s, RDKit sublibrary 85.87 s, ratio 211 | `R1c_chembl100k_19arms/summary.json` `chembl100k/gpu_countfilter`, `chembl100k/rdkit_sublib` `median_s`: 85.87 / 0.41 = 211.3 (computed from the unrounded medians); the other A100 arms at 100k: same file, all 19 rows |
| A100 common 1M: nvMolKit 0.8.0 81.44 s against CountFilter 3.14 s, ratio 26 (nvMolKit at its default thread settings, throttled run, deviation from the plan) | `R1q_common_1M/summary.json` `chemblfull_common/nvmolkit_0.8.0`, `.../gpu_countfilter`: 81.44 / 3.14 = 25.9 |
| RTX 4090 full size, CountFilter 7.18 s, per-pair 16.27, per-pair 0 14.49 | `pod1_4090/R1/summary.json` rows `chemblfull/gpu_countfilter`, `gpu_perpair`, `gpu_perpair0` |
Further ratios of E1 and their bootstrap intervals are computed from the same `results.jsonl` / `summary.csv` rows by <coordinator>'s scripts; the intervals resample whole repeats. I did not recheck each of those here; the rows above are the ones checked against their files.
