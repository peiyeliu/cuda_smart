# Audit: `match_coo` initial buffer (<worker-2>, 2026-11-24)
**Defect.** `gpu.match_coo` allocated the compacted hit-pair buffer for `max(65,536, n_mols_of_chunk × 16)` pairs. The kernel always counts all pairs (atomic counter) but stores only the first `cap`; if the count exceeded `cap`, the Python loop re-launched the *whole kernel* with `cap = count + 1024` (up to 4 times). `kernel_ms` reports the timing of the **last** launch only; wall time (and `gpu_loop_wall_s`) include every launch. Exactness is unaffected: the pair count is deterministic, the second launch has a large enough buffer, and the loop exits only when `count ≤ cap` (a result with `count > cap` after 4 launches would be truncated; this never occurred — all archived runs below with a re-launch are exactness-gated 0 FP / 0 FN, and cannot reach a third launch because count is identical in every launch).
**Fix** (commit "gpu.match_coo: remember pair-count hint"): each catalog remembers its largest pair count (+12.5%), later chunks start with that capacity. Old behaviour can be reproduced with `CUDA_SMARTS_NO_COO_HINT=1`. Note the first (warm-up) repetition of a session still re-launches once; timed repetitions do not.

## Which archived GPU results are affected (pair counts from the archived ground truth, per run configuration; `experiments/exp-007/coo_audit.py`, job exp-007-20261124-zhib, table `coo_audit_table.json`)
| result (sessions) | chunks | pairs / molecule | max pairs / buffer | chunks relaunched | verdict |
|---|---|---|---|---|---|
| ChEMBL 100k × 1155 (H1, T2, A, rule 7, exp-003/004/005/006 sessions; ≤256 and ≤128 paths, merged 100k) | 3 / 2 | 6.4 | 0.39 | 0 | **unaffected** |
| ChEMBL full × 1155 (H1, T2, A, exp-003 T4/T8…; both paths) | 36 / 24 | 6.4 | 0.69 | 0 | **unaffected** |
| ZINC-10M × 1155 union (exp-004 Zg) | 40 | 5.2 | 0.37 | 0 | **unaffected** |
| ZINC-10M × PAINS 480 (Zg; the throughput table) | 40 | 0.0096 | 0.0015 | 0 | **unaffected** |
| ChEMBL × 1127 / PAINS subsets, E2E runs | same chunks as above, fewer patterns | ≤ 6.4 | < 0.7 | 0 | **unaffected** |
| **E&R × 619, one chunk of 114,901 molecules (exp-005 T2 `ER` rows, `ER_rerun`)** | 1 | **57.4** | **3.59** | **1 (all pairs)** | **affected: wall ≈ 2× too high** |
| exp-006 quickstart GPU (E&R) and GPU tests | use `gpu.match` (dense bit matrix), not `match_coo` | | | | unaffected |
| exp-004 fuzz GPU (`fuzz_gpu.py`, `match_coo` per chunk, ~5.7 M pairs on ~10⁴ molecules) | per batch | ≫ 16 | > 1 | yes | **timings affected (`wall_s` in the fuzz reports) but not used for any paper claim; exactness (FP/FN, 0/0) unaffected** |
| exp-007 B sessions azus, psnj, lxid (100k) and 5j3f (full K=3000) at K ≥ 2000 | | 47–120 | > 1 | yes | affected by the same bug → **superseded** by the fixed reruns (raw rows kept) |
| exp-007 full K=1155 (js46) | | 6.4 | < 0.7 | 0 | valid |
Rule of thumb: a configuration re-launched iff hits per molecule > 16 on the chunk average (E&R, fuzz, pools with K ≥ 2000).

## Same-session re-measurement of the affected E&R arms (job exp-007-20261124-150615-972y; `experiments/exp-007/run_er_coo.sh`)
Arms/settings of exp-005 T2 (a0′ = a0 1000:4, c2 300:8, d2 1000:8, b2 300:8), 1 warm-up + 5 repeats, two rounds each in the order old, new, new, old (processes); matching-stage wall, mean ± sd over 10 repeats (s). Exactness vs R3_er in repetition 0: 0 FP / 0 FN for all 16 runs.
| arm | old buffer (reproduces T2) | fixed buffer | ratio fixed/old | archived T2 / ER_rerun (old buffer) |
|---|---|---|---|---|
| a0′ (a0) | 0.768 ± 0.179 | 0.341 ± 0.063 | 0.44 | 0.796 ± 0.159 / 0.706 ± 0.171 |
| b2 | 0.397 ± 0.095 | 0.184 ± 0.030 | 0.46 | 0.375 ± 0.075 / 0.365 ± 0.094 |
| c2 | 0.340 ± 0.057 | 0.187 ± 0.042 | 0.55 | 0.395 ± 0.035 / 0.333 ± 0.066 |
| d2 | 0.490 ± 0.110 | 0.250 ± 0.067 | 0.51 | 0.524 ± 0.123 / 0.478 ± 0.126 |
So the **E&R GPU wall times in the paper (exp-005 T2) are about 2× too large for all four arms** (the old-buffer rerun in this session reproduces them within their spread, confirming the cause); the corrected values are in the right-hand column of the new rows (medians: a0′ 0.314, b2 0.170, c2 0.163, d2 0.216 s; kernel time of the last launch 0.267/0.124/0.109/0.169 s). The ordering changes slightly: c2 ≈ b2 < d2 < a0′ (old: c2 < b2 < d2 < a0′ within spread). The E&R ratios against RDKit R3 (15.7 s) and the CPU engine (cpu-d2/c2) therefore grow by ≈ 2× in the GPU's favour; CPU, nvMolKit and RDKit rows are unaffected. To be corrected by <worker-W>/<worker-P> (paper `tab:er`, the text quoting E&R GPU speedups, H-verdict sentences on E&R); no ChEMBL/ZINC number changes.
Caveat: E&R runs are short (0.17–0.34 s per repetition), so relative spread is 15–25%; a fresh interleaved E&R session with more repeats (≥ 10) is cheap if the <worker-P> wants tighter bars.
