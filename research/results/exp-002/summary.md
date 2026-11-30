# exp-002 arm (a) summary (<worker-2>; X3, X5, X6)
Code: `src/cuda/arm_a.cu`, `src/cspk/gpu.py`, driver `experiments/exp-002/x3_arm_a.py`; commit in metrics.json. Job `exp-002-20261121-123941-cqks` (quiet machine, all four steps chained). Raw rows: `runs.jsonl`; numbers: `metrics.json`; figure `figures/arm_a_vs_nvmolkit.png`.
Design: 1 block (4 warps) per molecule, 1 lane per pattern (per-pair recursion, no sharing), step budget 1e5 → escape queue; size classes ≤64/≤128 atoms on GPU, >128 atoms (586 in 100k, 15,893 full) + escaped pairs go to a 16-process RDKit pool running concurrently. All 1155 patterns supported.
Commands: `x3_arm_a.py --packed data/chembl36/packed_100k --label sub100k_quiet --reps 1+5 --sub100k --procs 16`; `--packed data/chembl36/packed --label full --reps 1+3`; X6 `--fallback-only` on packed_100k / packed with `--reps 1+3`.

## X3 exactness (S3): PASS
100k × 1155 (115.5M pairs) and full ChEMBL 36 (2.85M × 1155): **0 FP, 0 FN** vs R3_full (incl. fallback; 1678 escaped pairs on full, 43 on 100k). Checked on the warm-up repeat.

## X5 timing (matching stage, packed chunks, mean ± std over timed repeats)
| | 100k (5 rep) | full (3 rep) |
|---|---|---|
| end-to-end wall s | 6.68 ± 0.05 | 120.9 ± 1.7 |
| kernel (CUDA events) s | 6.25 ± 0.1 | 112.5 ± 1.5 |
| H2D / D2H s | 0.06-0.16 / 0.01 | 1.1 / 0.05 |
| hit decode s | ~0.2 | see metrics.json |
| fallback tail after GPU loop s | ~0 | 0.35 |
| fallback CPU-s (hidden, overlapped) | 13-15 | ~305 |
Refs (exp-001): nvMolKit lib DFS 5.33 s / 159.5 s, raw DFS 13.2 s; R3 43.5 s / 946.5 s.
- S4: not slower than raw DFS (13.2 s) → stop rule not triggered. Arm (a) is **25% slower than nvMolKit lib DFS at 100k but 24% faster on full** (120.9 vs 159.5 s). Kernel-dominated (93%); H2D/D2H and fallback are negligible. This number (6.7 s/100k, kernel 6.25 s) is the H1b per-pair reference.
- Note: full has 28.7× the molecules but takes only 18× the time of 100k (per-mol cost lower on full; the 100k run has many small W2 launches). CUPTI kernel-busy not measured separately (CUDA-event kernel time used).
- Not yet tuned (warps/block, budget, blocks): in-scope for follow-up.

## X6 size class (S6)
Fallback-only wall (16 procs, no GPU overlap): >128-atom molecules in 100k (586): 1.55 s (≈23% of arm (a) 100k time); all 15,893: 21.0–24.5 s (≈18% of full time, partly noisy). Both exceed the 10% criterion → **per the plan, add the ≤256 path in exp-003**. Caveat: in the pipeline this fallback is fully overlapped with the GPU loop (tail 0 s at 100k, 0.35 s full), so it costs wall time only once the kernel gets faster than the fallback (kernel 6.25 s vs 1.55 s now). <worker-P> may weigh this.
## Known issues
Escaped pairs run through RDKit (43/100k, 1678 full). The 100k run time is stable but the first repeat is faster (5.9 s) – unexplained (GPU clock/thermal).  CPU throttle log not recorded for these runs.

---
# Update: kernel tuning and a0 variant (requested by <coordinator>; H1b reference)
Code: `src/cuda/arm_a.cu` (kernels `match_kernel` = a1 thread-per-pair/block-per-molecule, `match_kernel_a0` = a0 one warp per pair, lanes split the root atoms; options `cs_set_mode/warps/perm`), `src/cspk/gpu.py` (`cost_perm`: patterns ordered by (#recursive envs, #steps) so a warp sees similar work), `tests/exp002/tune.py`, `tune_a0.py`. Driver flags `--mode a0|a1 --warps N --perm id|cost --budget B`. Sweep job `exp-002-20261121-131403-u8vl`, full job `exp-002-20261121-131725-itrp`; rows in `tuning/runs.jsonl`. Exactness (FP/FN vs R3_full) is 0/0 for every row below (checked on repeat 0).
## 100k, end-to-end wall (1+3 reps, quiet machine)
| config | wall s | kernel s | escaped pairs | fallback tail s |
|---|---|---|---|---|
| a1, 4 warps, id order, 1e5 (untuned) | 5.33 ± 0.03 | 4.95 | 43 | 0 |
| a1, 8 warps, cost order, 1e5 | 4.39 ± 0.03 | 4.03 | 43 | 0 |
| a0, 8 warps, cost, 1e6 | 2.62 ± 0.03 | 2.24 | 0 | 0 |
| a0, 8 warps, cost, 1e5 | 2.52 ± 0.01 | 2.14 | 0 | 0 |
| **a0, 8 warps, cost, 1e4 (chosen)** | **1.97 ± 0.08** | 1.37 | 133 | 0.18 |
| a0, 8 warps, cost, 1e3 | 1.88 ± 0.04 | 0.82 | 609 | 0.60 (fallback-bound) |
Note: the 6.7 s in the first table above is the earlier build (kMaxSteps 64, ballot output); the same a1 config now gives 5.33 s after reducing kMaxSteps to 32 (max pattern needs 29 steps). Warps/block sweep on a1 (1/2/4/8): 8 best; the cost ordering gives -12%; the budget is the dominant lever for a0 (a few heavy pairs dominate the kernel, they are escaped to the overlapped RDKit pool). Chunk size / streams not explored (kernel-bound, H2D<1% of time).
## Full ChEMBL (2.85M × 1155), a0 8 warps cost 1e4 (3 timed reps): **32.0 ± 0.8 s**, kernel 22.7 s, 3,866 escaped pairs, fallback tail 0.25 s, 0 FP / 0 FN. vs nvMolKit lib DFS 159.5 s (5.0×), RDKit R3 946.5 s (30×). Wall minus kernel (≈9 s) is host work (file read, hit decode, H2D 1.5 s).
## H1b reference
Faster non-sharing arm = **a0** (warp per pair): 1.97 s/100k, 32.0 s full. a1 (best tuned): 4.39 s/100k. S4 holds. Because the kernel now takes ~1.4 s per 100k, the >128-atom fallback (1.55 s standalone at 100k) is at the edge of the GPU time: S6 (>10%) → the ≤256-atom GPU path belongs in exp-003 (also removes it from the critical path).

---
# X4 metamorphic test on the tools (10k subsample seed 0 × patterns, 3 variants: 2 random-SMILES reparses, 1 atom renumbering)
Script `experiments/exp-002/x4_tools.py`, job `exp-002-20261121-153009-xyye`; hit files `data/chembl36/x4/hits_{ours,nv}_v*.npz` (gitignored), reports `x4_ours_invariance.json`, `x4_nv_invariance.json`.
| tool | patterns | hits (orig) | variant vs orig (v1/v2/v3) | orig vs RDKit |
|---|---|---|---|---|
| RDKit (<worker-1>) | 1155 | 69,882 | 0 / 0 / 0 changes | – |
| ours, a0 8 warps, cost, budget 1e4 (+RDKit fallback) | 1155 | 69,882 | **0 / 0 / 0 changes** (S3 X4 PASS) | 0 FP, 0 FN |
| nvMolKit 0.7.0 lib DFS | 1127 | 68,757 | 0 / 0 / 0 changes | 0 FP, **1 FN** (known E4 issue; see summary_gpu.md) |
