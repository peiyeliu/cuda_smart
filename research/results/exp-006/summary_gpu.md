# exp-006 — GPU / CUDA part (<worker-2>)
Branch `release-prep` (local only). Hardware: RTX 5090 Laptop (sm_120), nvcc 12.9 (conda `cs_build`). Tested only on sm_120; sm_80/sm_90 are compile-checked.

## Delivered
| pkg | what | where |
|---|---|---|
| P2 CUDA | `gpu.py` finds the library via `_native.find` (env `cuda_smarts_ARM_A_LIB` → packaged `_libs/` → source-checkout JIT in `~/.cache/cuda_smarts`); nvcc from `NVCC`/`CUDA_HOME`/PATH, no hard-coded paths; arch `cuda_smarts_CUDA_ARCH` (default sm_120). CMake `-DWITH_CUDA=ON` build verified (libarm_a.so) and used by the tests. **Note:** the system `/usr/bin/nvcc` is 12.0 and cannot target sm_120 (error message says CUDA ≥ 12.8 is needed). | `python/cuda_smarts/gpu.py`, `CMakeLists.txt` (<worker-1>) |
| P4 | multi-arch compile check: sm_80/90/120 all compile (112 kernel instantiations each); 20 of 102 launch configurations exceed an arch's dynamic-smem opt-in limit (listed). | `release/multiarch/`, `tools/multiarch_check.py`, job exp-006-20261122-221219-kfkn |
| P4 guard | launcher compares requested dynamic smem with `cudaDevAttrMaxSharedMemoryPerBlockOptin`; on excess: stderr message and `RuntimeError` in Python (outputs of valid launches unchanged; the known failing config a0' W=4 16 warps = 102,400 B > 101,376 B on sm_120 is tested). | `csrc/cuda/arm_a.cu` (`launch_match`) |
| P5 GPU | `tests/gpu/test_gpu_exactness.py` (modes a0, a0p, b, b2, c2, d2, d2-nofilter × 4/8 warps, no-dedup b2, W=4 chunk, budget/escape on planted heavy pair (never a FP; exact with large budget), smem guard), `test_catalog_1k.py` (slow: 1,000 ChEMBL × 1,155 patterns, a0p/b2/c2/d2, 0 FP / 0 FN vs RDKit), `test_er_slice.py` (slow: E&R first chunk vs archived GT, b2/c2/d2, 0/0), `test_baselines.py` (baseline). Legacy research scripts moved to `experiments/exp-002|003/scripts/` (imports fixed). | `tests/gpu/` |
| P8 | baseline wrappers (RDKit R1 loop, R3 pool, R2/R4 FilterCatalog, R5 SubstructLibrary; nvMolKit raw/lib, optional import, batch 4096) | `python/cuda_smarts/baselines/` |
| P9 | 14 nvMolKit reproducers + RDKit re-parse note + expected outputs (nvMolKit 0.7.0, fresh interpreter, job exp-006-20261122-221303-mixe passes); upstream issue **drafts only** | `repro/nvmolkit/`, `repro/rdkit_reparse/` |
| P10 GPU | list of 65 GPU-result tables (run records, session summaries, exactness/invariance, nvMolKit runs) for `repro/build_archive.py` | `repro/extra_files.txt` |

## Test evidence (local, rule 3)
`pytest -m "gpu or slow or baseline" tests`: 29 passed (80 s) with the CMake-built / JIT-built CUDA library, nvMolKit 0.7.0 installed (baseline tests not skipped).

## Rule 7 (GPU equivalence, seed-0 100k × 1155, H1 pipeline settings) — job exp-006-20261123-080800-lyzb (code: snapshot on cce333f)
Packaged engine (python/cuda_smarts) via `experiments/exp-006/rule7_gpu.sh`; 1 warm-up + 5 repeats, interleaved. Exactness vs R3_full ground truth: **0 FP / 0 FN, 640,645 hits for every arm** (identical to the archived H1 runs).
Matching-stage wall time, mean ± sd (s) vs archived H1_100k (exp-004/H1, job dy1t session, mean of 7):
| arm | packaged | archived H1 | ratio |
|---|---|---|---|
| a0' ≤128 path (a0@128) | 1.096 ± 0.022 | 1.047 | 1.05 |
| a0 | 1.202 ± 0.041 | 1.349 | 0.89 |
| b2 | 0.811 ± 0.031 | 0.994 | 0.82 |
| c2 | 0.848 ± 0.016 | 0.881 | 0.96 |
| d2 | 0.824 ± 0.017 | 0.885 | 0.93 |
Within ±10% for a0@128, c2, d2. a0 (−11%) and b2 (−18%) are *faster* than the archived session, outside the ±10% band; no arm is slower than the archive by more than 5%. Different session (clocks/thermals not controlled here, not a new result); the ranking d2 ≈ c2 ≈ b2 < a0 < a0@128-path vs reference is unchanged except that b2 now ties d2. Reported, not interpreted: cross-session spread was ≈ ±6% in earlier sessions.

## Known issues / for the <coordinator>
- `src/cspk/` is still tracked and the research drivers in `experiments/exp-00{2..5}` import `cspk`; only `experiments/exp-006/t_pipeline_pkg.py` (copy of exp-003/t_pipeline.py with package imports) runs against the package. Layout owner (<worker-1>) decides whether to shim.
- sm_80/sm_90 never executed. The no-dedup catalog exceeds smem on all archs for W≥2 (guarded error).
- `repro/nvmolkit/run_all.py` must run in the env with nvMolKit 0.7.0 (it reports DIFF otherwise).
