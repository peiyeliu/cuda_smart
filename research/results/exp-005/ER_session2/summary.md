# exp-005 E&R — correction re-run ("ER_session2"), one session, fixed COO buffer
**Why.** exp-005 T2's E&R GPU rows used `match_coo` with a buffer of 16 pairs/molecule; E&R has 57 hits/molecule, so every GPU repetition ran the kernel twice (`research/results/exp-007/coo_audit.md`). This is a correction re-run (bug fix + re-run, within exp-005 Scope) with all arms in **one job** (exp-005-20261124-181241-h2c2; script `experiments/exp-007/run_er_session2.sh`; code = snapshot with the `match_coo` hint fix), quiet machine, phases back to back (no overlap): GPU arms interleaved → nvMolKit → CPU engines → RDKit R3 → RDKit R1. 1 warm-up + 10 repeats per arm (R1: 1 + 2). GPU clocks/power at 1 Hz in `gpu_clocks.csv`; load average at start in `env_load.txt`. Raw rows: `runs.jsonl` (GPU, CPU), `er_runs.jsonl` (RDKit), `nv_er/*.json`.
**Exactness (repetition 0), all arms 0 FP / 0 FN:** GPU arms on the 616 compiler-supported patterns (6,472,063 hits = GT restricted to that scope), CPU engines on all 619 patterns incl. RDKit-answered unsupported ones (6,597,667 hits = full R3_er). Differences between scopes: the 3 patterns the compiler does not support are answered by RDKit (125,604 hits); they are **not** in the GPU rows' wall, **are** in the CPU `total_wall` (fallback tail ≈ 0.29 s) — compare the GPU rows with the CPU `engine loop` column, and R3/R1 (all 619 patterns) with either only as an order of magnitude.

| arm | scope | wall s: median [min–max], 10 repeats | kernel / engine s (median) | vs d2 (median wall) |
|---|---|---|---|---|
| GPU c2 (300:8) | 616 | **0.186** [0.146–0.263] | 0.140 (kernel) | 0.71× |
| GPU b2 (300:8) | 616 | 0.204 [0.163–0.266] | 0.158 | 0.78× |
| GPU d2 (1000:8) | 616 | **0.262** [0.203–0.323] | 0.217 | 1× |
| GPU a0′ (a0, 1000:4) | 616 | 0.392 [0.303–0.491] | 0.344 | **1.50×** |
| GPU a0″ (a0p, 1e6:4) | 616 | 0.400 [0.307–0.489] | 0.317 | 1.53× |
| CPU cpu-c2, 22 thr, engine loop (decode incl.) | 616 | 0.646 [0.626–0.686] | 0.406 (engine) | 2.5× |
| CPU cpu-d2, 22 thr, engine loop | 616 | 0.759 [0.749–0.816] | 0.519 | 2.9× |
| CPU cpu-c2 total incl. RDKit tail for 3 patterns | 619 | 0.941 [0.906–0.983] | | 3.6× |
| CPU cpu-d2 total incl. RDKit tail | 619 | 1.056 [1.024–1.157] | | 4.0× |
| nvMolKit 0.7.0 library DFS (b4096; 618 patterns accepted) | 618 | 1.382 [1.364–1.415] (build 2.35 s extra) | | 5.3× |
| nvMolKit 0.7.0 raw DFS (b4096, chunk 50k) | 618 | 4.036 [3.96–4.25] | | 15.4× |
| RDKit R3 pool, 22 proc | 619 | 16.14 [15.95–16.27] | | 62× |
| RDKit R1 single process (1 + 2 repeats) | 619 | 170.6 [170.1–171.0] | | 651× |
nvMolKit hit sets are as in the archived exp-005 `nv_er_exactness.json` (known defects); not re-validated here. Ratios use medians of single arms, ranges overlap for c2/b2 and for a0′/a0″ — do not rank those pairs.
**Corrections relative to the archived T2 E&R rows (old buffer):** a0′ 0.796 → 0.392 s, b2 0.375 → 0.204, c2 0.395 → 0.186, d2 0.524 → 0.262 (about 2× faster); ordering c2 ≈ b2 < d2 < a0′; **a0′/d2 = 1.50×** (archived T2 old-buffer rows: 1.52); GPU d2 vs cpu-d2 (engine loop) 2.9×; d2 vs R3 62× (the E&R GPU rows exclude the 3 RDKit-answered patterns).
Noise: sd 15–20% of the median for the GPU rows (runs of 0.15–0.5 s); the CPU rows ≤ 5%.

## Provenance
Job exp-005-20261124-181241-h2c2, snapshot ref `refs/jobrunner/jobs/exp-005-20261124-181241-h2c2` (e7b624b6da, base 3ca8d61e87, dirty tree). Every file the job used was compared byte-for-byte with the committed versions on branch `exp-007`: `csrc/cuda/arm_a.cu`, `python/cuda_smarts/{pipeline,split,exactness,compile,compile2,pack,_native}.py`, `experiments/exp-007/{t_pipeline.py,mk_masks.py,run_er_session2.sh}`, `experiments/exp-005/{er_baseline,nv_er}.py`, `experiments/exp-004/cpu_pipeline.py` are identical to HEAD; `python/cuda_smarts/gpu.py` equals the committed version at 3db2a12 (it has the `match_coo` pair-count hint; HEAD additionally re-launches when the escape list is too small — E&R had ≤ 6 escapes, so no effect). Nothing the job ran was uncommitted. See also `research/results/exp-007/summary.md` (Provenance).
