# exp-003 summary — GPU side (<worker-2>). Tier C chain, H1a/b/c, H2, ≤256 path
Data: seed-0 100k (packed256_100k) and full ChEMBL 36 (packed256: W=1/2/4, 3,299 molecules >256 atoms or isotope>255 on the RDKit pool). Catalog: experiments/exp-003/catalog/catalog_v2.npz (v2.1, compiler by <worker-1>; selectivity from seed-1 only). Code: src/cuda/arm_a.cu, src/cspk/{gpu,pipeline}.py, experiments/exp-003/*. Raw rows: T4/runs.jsonl, T6/runs.jsonl, T1/runs.jsonl, T7/runs.jsonl, tuning*/runs.jsonl, cupti/*.json; metrics.json aggregates. Figures: figures/T4_arm_chain.png, T7_msweep.png.
**Deviations from protocol (all disclosed):** (1) T3 (all grids), the first T4 run (100k + full) and early diagnostics ran OUTSIDE the jobrunner job runner because `jobrunner job run` silently registered nothing (lead-approved; manifests in logs/*manifest.json, direct logs in logs/*_direct.log); T5, T6, T1, T7 ran as jobs (jobs 183450-niwu, 183630-0h6q, 191211-kxzq, 191234-dxwt). (2) Extended budget grid 1e2/3e2 (plan v1.1), F1 budget fix and a bounded "d v2" kernel iteration (~5 h, <worker-P>/<coordinator> approved, no v3) were inserted after the T3 early warning (research/plans/exp-003-interim.md). (3) d−sharing was NOT built (see below). (4) Only the 100k/full numbers below use the same-day nvMolKit re-run for H1a.

## G0 exactness (T2/T4)
All 11 arm configurations (a0', a0'', a1', b, c, d v1, d v1−filter, b2, c2, d2, d2−filter) give **0 FP / 0 FN on full ChEMBL × 1155 patterns** (exactness checked on the warm-up repetition of the T4 full run) and on seed-0 100k (115.5M pairs); T6: c2 and d2 on the 1127 nvMolKit patterns: 0/0 on 3.2G pairs. Bug fixed on the way: an overflowed *environment* search under `!$()` could yield a false hit (8 FP seen in a0p at B=100); every arm now escapes the pair instead (tests/exp002/test_nofp.py: 0 FP at B=30/100/300). T0 for d (metamorphic variants) not re-run by me (<worker-P>: <worker-1> / T0).

## Budget definition B (per arm; escape queue → RDKit pool, fallback pool = 16 procs for every arm)
- a0, b, c (v1): per-lane step counter (lanes split the root atoms) incl. environment evaluation in a0; b/c/d compute environments once per molecule with B per (environment, anchor atom).
- a1: **F1:** B × n_atoms per pair (pre-F1: B per whole pair). d v1: **F1:** per root item B × (unresolved patterns in its subtree) (pre-F1: B per root item over the whole subtree).
- v2 family (b2, c2, d2, d2−filter): transposed predicate matrix; DFS candidate sets intersected with predicate bitsets, so only predicate-true placements count as steps. **B is therefore not comparable between the v1 and v2 families**; each arm is tuned by the same rule. a0'' (a0p) = a0 with pair-local per-step predicate bitsets, no sharing across pairs.
- Tuning rule (pre-registered, T3): min median wall over budget {1e2…1e6} × warps {4,8,16} (a1, a0p: {4,8}), 100k seed-0, 1+3; pattern order = cost (same for all). Tables with escapes and GPU-answered fraction: tuning/summary_T3.md (original and extended grid, pre-F1 and F1, v2).

## T4 main timing (interleaved, rotated arm order; 100k 1+7, full 1+5; wall = packed chunks in host memory → decoded hits incl. fallback tail; disk read excluded). Mean ± sd of repeats; ratios = median(ref)/median(arm), 95% bootstrap CI over repeats.
Chosen configs (T3 extended grid): a0 1e3/w4, a0p 3e2/w8, a1 1e2/w8, b 1e3/w16, c 3e2/w16, d(v1) 1e2/w8, d−filter(v1) 1e2/w16, b2 3e2/w8, c2 3e2/w8, d2 1e3/w8, d2−filter 1e2/w8.
| arm (c = "shared bitmatrix + count filter", not Tier C) | 100k wall s | escapes / GPU-answered | ref/arm | full wall s | escapes / GPU-answered | ref/arm |
|---|---|---|---|---|---|---|
| a0' | 1.59 ± 0.04 | 883 / .998702 | 0.91 | **26.30 ± 0.08 (ref)** | 23,745 / .998836 | 1.00 |
| a0'' (a0p) | **1.44 ± 0.04 (ref)** | 2,580 / .998688 | 1.00 | 29.87 ± 1.42 | 70,258 / .998822 | 0.88 |
| a1' | 3.89 ± 0.06 | 587 / .998705 | 0.37 | 70.72 ± 0.37 | 15,731 / .998838 | 0.37 |
| b (v1) | 0.73 ± 0.02 | 859 / .998703 | 1.97 | 14.53 ± 0.16 | 39,230 / .998831 | 1.81 |
| c (v1) | 0.70 ± 0.02 | 2,671 / .998687 | 2.07 | 12.60 ± 0.06 | 72,501 / .998821 | 2.09 |
| **d v1 (trie)** | 0.95 ± 0.02 | 59,873 / .998192 | 1.51 [1.43,1.55] | 17.39 ± 0.08 | 1,776,353 / .998304 | 1.51 [1.50,1.53] |
| d v1−filter | 1.21 ± 0.01 | 46,534 / .998307 | 1.19 | 24.51 ± 0.06 | 1,423,192 / .998411 | 1.07 |
| b2 | 0.67 ± 0.01 | 5,101 / .998666 | 2.15 [2.07,2.20] | 11.87 ± 0.14 | 118,426 / .998807 | 2.22 [2.16,2.23] |
| c2 | **0.65 ± 0.02** | 1,292 / .998699 | 2.22 [2.05,2.29] | **11.14 ± 0.11** | 33,074 / .998833 | 2.36 [2.33,2.40] |
| **d2 (Tier C, final)** | 0.76 ± 0.02 | 181 / .998708 | **1.89 [1.83,2.00]** | 13.93 ± 0.21 | 14,596 / .998839 | **1.89 [1.87,1.95]** |
| d2−filter | 0.84 ± 0.01 | 12,473 / .998602 | 1.72 | 16.75 ± 0.13 | 469,451 / .998701 | 1.57 |
(GPU-answered fraction = 1 − (escaped pairs + CPU-only molecules × 1155)/(molecules × 1155).) Kernel seconds in T4/T4_summary.json. nvMolKit reference (exp-001, same machine): 5.33 s / 159.5 s.
- **H1b (central), pre-registered ratio ref/d** with ref = min(a0', a0'', a1') per dataset: d v1 1.51× (100k) and 1.51× (full); **d v2 (final Tier C): 1.89× and 1.89×** → **partial support (1.5–3×)**; not ≥3× on either. The 100k reference in this interleaved session is slower than in the T3 session (a0' 1.59 vs 1.20 s; GPU state differs between sessions), ratios inside a session are comparable. Mechanism: kernel-only ratios 100k: a0' 1.37 s vs d2 0.52 s = 2.6×.
- Fastest arm is c2 ("shared bitmatrix + count filter", 2.2–2.4×), not the trie: Tier C (trie) is 1.17× slower than c2 on both sizes. The trie cuts pattern DFS steps 4.6× vs c (D1) but its per-step cost is higher; the count filter alone prunes 73.7% of pairs but gives ~1.05× in c.
- **H3 components (d2 vs removals):** filter 0.84/0.76 = 1.11× (100k), 1.20× (full) [d2−filter / d2]; trie: c2 is faster than d2 (trie component <1×); sharing: d−sharing not built — evidence for the sharing component from the chain a0'/a0'' → b2: 2.2–2.4× (not a single-component removal from d, different DFS structure).
- d−sharing decision: skipped. A faithful removal (each pattern evaluating its own predicates and environments inside the trie) needs on-demand predicate and environment evaluation in the d kernel (separate recursion/caching design), more than the 2-day cap given the extra v2 iteration; reported chain only, as the plan allows.
## T5 / H1c — CUPTI kernel-busy (torch.profiler, 100k, median of 5; cupti/*.json; our matching kernels only, escapes excluded by budget)
| arm | ×1155 patterns | ×1127 patterns |
|---|---|---|
| a0' (1e3/w4) | 1.366 s | 0.995 s |
| c2 (3e2/w8) | 0.402 s | 0.381 s |
| **d2 (1e3/w8)** | 0.573 s | **0.525 s** |
H1c: d2 on 100k × 1127 = 0.525 s vs threshold ≤0.51 s (⅓ of nvMolKit's 1.52 s) → **just misses the support threshold (3% above), far from the refuted region (>1.01 s)** → partial. c2: 0.381 s would pass but is not the Tier C arm. CUDA-event kernel time agrees with CUPTI within 4%.
## T6 / H1a — system vs nvMolKit on the 1127 nvMolKit patterns (same day, lib DFS b4096; T6/T6_summary.json, T6_nv/)
| | nvMolKit lib DFS | c2 | d2 (Tier C) |
|---|---|---|---|
| 100k wall s | 5.15 (5.10–5.16) | 0.52 ± 0.02 (×9.99 [9.80,10.95]) | 0.62 ± 0.01 (**×8.27 [8.15,8.51]**) |
| full wall s | 137.0 (133.3–138.7) | 9.68 ± 0.15 (×14.2) | 12.15 ± 1.12 (**×11.3 [10.9,14.6]**) |
Escapes: 100k c2 866 / d2 0; full c2 21,242 / d2 9,016 (GPU-answered ≥ .99883). Exactness 0/0 on 3.2G pairs. **H1a supported** (thresholds ≤1.78 s/100k and ≤53 s full; ≥3×): a system result (not attributed to fusion). nvMolKit was run with exp-001's nv_bench through experiments/exp-003/nv_rerun.py (results in T6_nv/, exp-001 files untouched); its wall in the full run excludes library build, as in exp-001.
## T7 / H2 — M sweep (seed-0 100k; arms a0' 1e3/w4 and d2 1e3/w8 at fixed configs; M∈{10,30,100,300,1000}×5 draws + M=1155; T7/msweep_slopes.json)
| M | 10 | 30 | 100 | 300 | 1000 | 1155 |
|---|---|---|---|---|---|---|
| a0' wall s | 0.25 | 0.25 | 0.25 | 0.50 | 1.47 | 1.62 |
| d2 wall s | 0.25 | 0.24 | 0.25 | 0.28 | 0.69 | 0.73 |
| a0' kernel s | .03 | .04 | .09 | .35 | 1.26 | 1.40 |
| d2 kernel s | .02 | .02 | .05 | .13 | .47 | .51 |
OLS log-log slope over M≥100 (CI by bootstrap over draws): **wall: d2 0.45 [0.42,0.48], a0' 0.77 [0.75,0.79]; kernel-only: d2 0.99 [0.95,1.05], a0' 1.16 [1.10,1.23]**. By the pre-registered wall metric d2 is "sublinear" (b<0.8, CI upper <0.86), but this is a floor artifact: wall has a ~0.25 s fixed floor at 100k (host pipeline: decode, H2D, fallback pool) so slopes are flattened; the **kernel itself scales linearly in M for Tier C (slope ≈1.0)** and even a0' kernel is superlinear. H2 as "sublinear in M" is not supported at the mechanism level; the <worker-P> should decide which metric counts. (Slope computed by me; <worker-1>'s bootstrap/analysis may replace it.)
## T1 / ≤256-atom path (fallback before/after, d2 unless noted; T1/runs.jsonl)
| | molecules on CPU | 100k fallback tail s | 100k wall | full tail s | full wall | CPU-s fallback (100k / full) |
|---|---|---|---|---|---|---|
| ≤128 GPU path | 586 / 15,893 | 1.12 | 1.68 | 8.62 | 21.2 | 14 / 321 |
| ≤256 GPU path | 129 / 3,299 | 0.08 | 0.74 | 0.54 | 13.7 | 9 / 112 |
(a0': 100k 1.72→1.52 s; full 23.1→26.2 s — a0 is slower with W=4 molecules on the GPU, the heavy-tail pairs of big molecules; d2 benefits.) Criterion ">128 fallback tail ≤5% of d's 100k wall": remaining tail 0.08 s = 11% of 0.74 s (it now mostly resolves escaped pairs, not >256-atom molecules) → **reported as a limitation**. Size scan (first N molecules of packed256, d2/a0', total wall incl. tail; GPU-loop wall in runs.jsonl): 10k 1.54/1.55 s, 100k 2.58/2.61, 1M 6.44/10.46, full 13.7/26.2. The small-N walls are dominated by a ~1.5 s fixed fallback overhead (RDKit workers loading whole chunk pickles to fetch molecules for escapes), visible only when the kernel is shorter than that; on the seed-0 100k runs it is hidden behind the kernel.
## Summary against pre-registered criteria
H1b: **partial** (1.89× on both; d v1 1.51×). H1c: partial (0.525 s vs ≤0.51). H1a: **supported** (8.3× / 11.3×). H2: wall slope supports, kernel slope does not (≈1.0). H3: filter 1.1–1.2×, trie <1× vs c2 (c2 = "shared bitmatrix + count filter" is the fastest), sharing not isolated. Exactness (G0): met by every arm. ≤256 path: tail criterion missed (limitation).
## Known issues / notes
- Session-to-session GPU variance (a0' 1.20 s in T3, 1.59 s in T4) → use within-session ratios. Clocks/power were not logged for our runs (only nvMolKit's sampler); fallback pool 16 procs for every arm.
- Budget semantics differ between v1 and v2 families (see above); GPU-answered fractions are in every table; they differ by ≤0.0005 except d v1 variants.
- T8 (end-to-end with packing), T0 for d (GPU metamorphic) and the msweep bootstrap belong to <worker-1> / follow-up.

---
# T4b — drift check of a0' (<worker-P> request after exp-003 review; job exp-003-20261121-193636-6qyg; script experiments/exp-003/run_t4b.sh; T4b/runs.jsonl, gpu_clocks.csv)
One session, interleaved, a0' (budget 1e3, w4) built from the T3 commit 4809f45 (git worktree, same driver) vs the current commit 6c776ac, on the ≤128 (packed) and ≤256 (packed256) paths; 100k 1+7 (2 rounds, old/new alternating) and full 1+5; all runs 0 FP / 0 FN.
| a0' (median wall s) | 100k ≤128 | 100k ≤256 | full ≤128 | full ≤256 |
|---|---|---|---|---|
| T3-commit build | 1.84 / 1.74 | 1.52 / 1.57 | 22.44 | 25.58 |
| current build | 1.74 / 1.86 | 1.62 / 1.59 | 23.00 | 26.02 |
(100k: rounds 1/2.) Old vs new differ by ≤5%, within the run-to-run spread: **the a0' slowdown from T3 (1.20 s) to T4/T1/T7 (1.5–1.6 s) is not a code/build change.** Current-commit arms in the same session (T4b_100k / T4b_full): a0' 1.54 / 26.09, a0'' 1.41 / 29.67, b2 0.69 / 11.97, c2 0.67 / 11.04, d2 0.73 / 13.78 s: reproduce T4 (d2 vs a0' ref 2.1× on 100k with a0' as the ref here, 1.89× full).
- Path: a0' is faster on the ≤128 path for full (22.4–23.0 vs 25.6–26.0 s; the 12.6k W=4 molecules cost it +3 s kernel) and equal at 100k (1.74–1.86 vs 1.52–1.62 wall: ≤128 has lower kernel, 0.95 vs 1.35 s, but a longer fallback tail).
- GPU state (clock log, 1 Hz, util>50%): median SM clock 1402 MHz (min 180, max 2520), median power 55 W, throttle reasons 0x4 (SW power cap) and 0x400 recorded throughout: the GPU is power-capped, so clocks drift down once it is hot.
- Most likely explanation for 1.20 s in T3: in the T3 `--tune` process a0 budget 1e3 / w4 was the very first configuration run (cold GPU, boost clocks); the next two configs of the same budget (w8, w16) measured 1.45 and 1.42 s although w4/w8/w16 behave alike elsewhere. No clock log exists for the T3 session, so this is a hypothesis, not a measurement. Consequence: the a0' T3 pick (1e3/w4) is still a sensible config (all T4/T4b/T1/T7 use it), but the 1.20 s figure should not be used as a0' time; T4/T4b interleaved numbers are the reference. The d2/b2/c2 numbers did not shift because they were tuned later in hot state in both sessions.
- T7: a0' kernel slope 1.16 (>1) — one-line explanation (hypothesis, not tested): a0' interprets predicate bytecode and step arrays from global memory for every candidate, so with small M the catalog slice fits L1/L2 and the per-pattern cost rises as the catalog grows past the cache (M=1155: ~0.25 MB of steps+bytecode+offsets); d2's kernel reads predicates from the shared-memory bitsets, hence its slope ≈1.0.
