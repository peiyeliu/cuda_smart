# exp-007 A — dedup vs leaf sharing on GPU (post-hoc extension)
Job **exp-007-20261124-081946-3wew** (code = snapshot on branch `exp-007`; driver `experiments/exp-007/run_A.sh`, `t_pipeline.py`; raw: `runs.jsonl`, `gpu_clocks.csv` in the job dir; derived `A/metrics.json`).
Arms (all: global-memory P matrix, mode 11/12, 16 warps, budget 1e5, H1 pipeline `--coo [--merge]`, interleaved with rotated order, 1 warm-up + 5 repeats on 100k / 1+3 on full): **b2g** = b2-global (dedup catalog, K+R = 918 rows), **b2ndsl** = b2-nodedup-sl (no-dedup catalog, 14,625 per-occurrence rows, **shared leaf scans**), **b2nd** = b2-nodedup (per-occurrence rows and per-occurrence leaf scans).
**Exactness gate (repetition 0, vs R3_full): 0 FP / 0 FN for all three arms on both datasets** (640,645 hits on 100k; 18,301,565 on full). Clocks: SM median 1,140 MHz while busy, throttle reason 0x4 (software power cap, as in earlier sessions) in 98% of busy samples; no other reason.

| dataset | arm | wall s (mean ± sd) | kernel s |
|---|---|---|---|
| 100k | b2g | 0.493 ± 0.006 | 0.452 |
| 100k | b2ndsl | 1.512 ± 0.008 | 1.473 |
| 100k | b2nd | 1.619 ± 0.013 | 1.578 |
| full | b2g | 12.79 ± 0.04 | 12.44 |
| full | b2ndsl | 41.23 ± 2.44 | 40.76 |
| full | b2nd | 45.65 ± 0.26 | 45.28 |

Ratios (point estimate [bootstrap 95% CI over repeats]; the ±6% cross-session rule applies to cross-session comparison only):
| | 100k wall | full wall | full kernel |
|---|---|---|---|
| **R_pe** = b2ndsl / b2g (predicate/environment dedup alone) | 3.07 [3.03, 3.10] | **3.22** [3.00, 3.34] | 3.28 [3.03, 3.41] |
| **R_leaf** = b2nd / b2ndsl (leaf sharing alone) | 1.07 [1.06, 1.08] | **1.11** [1.07, 1.19] | 1.11 [1.07, 1.20] |
| total = b2nd / b2g | 3.29 [3.24, 3.32] | 3.57 [3.55, 3.59] | 3.64 |
The total reproduces the exp-005 S figure (3.53×) within 1.2%; R_pe · R_leaf = 3.57 (full wall).

## Outcome per the pre-registered rule (full ChEMBL)
R_pe = 3.22 ≥ 1.5 → *"deduplicating predicates and environments alone gives 3.2× on GPU (full ChEMBL, 1155 patterns), leaf sharing a further 1.11×"* (post-hoc extension, exp-007). The CPU bracket (2.1×–6.4×, exp-005 job vron) is reported next to it; the exp-005 S outcome text stays as is.

## Notes / caveats
- "Dedup" here also shrinks the per-molecule predicate matrix (918 vs 14,625 rows to zero and to fill, and a level schedule of 918 vs 14,625 entries); R_pe measures the merged effect of fewer evaluations **and** a smaller matrix, not evaluation count alone. Leaf sharing removes only the repeated field comparisons, which are cheap relative to the per-occurrence bookkeeping (atomics, row stores), hence the small R_leaf.
- b2ndsl full-ChEMBL wall has a larger spread (sd 2.4 s over 3 repeats, 6%); one repeat is ≈ 3 s slower. R_leaf CI is [1.07, 1.19].
- The sl kernel is a copy of the b2 kernel with an added leaf phase (`match_kernel_b2sl`, mode 12; unit test `tests/gpu/test_gpu_exactness.py::test_nodedup_sl_equal_rdkit`); existing arms' kernels are unchanged.
