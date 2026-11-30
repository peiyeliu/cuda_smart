# exp-004 CPU engine (F1, F2, H5, C1-on-CPU) — <worker-1>
Engine: src/cpu/cpu_engine.cpp (C++17/OpenMP, over molecules) + src/cspk/cpu.py; driver experiments/exp-004/cpu_pipeline.py, runner run_f2.sh, analysis analyze_f2.py. Same compiled catalog_v2.1 as the GPU arms. Arms: cpu-a (pair-local lazy predicates/environments, no sharing), cpu-b2 (shared eager predicate/environment bit-columns), cpu-c2 (+count filter), cpu-d2 (+trie = CPU Tier C), cpu-d2-nofilter. Predicates are evaluated as bitset programs over cached leaf bitsets (one scan per unique (field, lo, hi) leaf per molecule, or per pair in cpu-a); pattern/env search by DFS with bitset candidate sets; step budget 1e5, escapes to RDKit (none occurred). >256-atom molecules and escapes go to the same RDKit pool afterwards (wall = engine + decode + RDKit tail).
## F1 exactness (gate G0 for the CPU engine)
All 5 arms: **0 FP / 0 FN on full ChEMBL 36 (2.85M molecules) × 1155 patterns = 3.30G pairs** (research/results/exp-004/cpu_F1/runs.jsonl; 0 escapes). (An earlier engine version without leaf bitsets was also exact; results discarded after the rewrite.)
## F2 / H5 timing (22 threads, interleaved arms, 1 warm-up + 5 timed on 100k, 1+3 on full; RDKit pool = threads)
Same-session RDKit R3 (22 procs, sub100k, 5 timed): median 39.1 s.
| arm | 100k wall s (median ± sd) | engine s | RDKit tail s | R3/arm [95% CI] | full wall s |
|---|---|---|---|---|---|
| cpu-d2 | 1.95 ± 0.10 | 1.16 | 0.59 | 20.08 [18.81, 21.03] | 35.3 |
| cpu-c2 | 2.01 ± 0.06 | 1.15 | 0.59 | 19.47 [18.51, 20.72] | 34.0 |
| cpu-b2 | 2.03 ± 0.08 | 1.20 | 0.58 | 19.26 [18.16, 20.07] | 36.6 |
| cpu-d2-nofilter | 2.04 ± 0.06 | 1.21 | 0.58 | - | 35.4 |
| cpu-a | 5.04 ± 0.26 | 4.21 | 0.57 | 7.77 [7.39, 8.54] | 100.6 (1 rep) |

**H5 (pre-registered): cpu-d2 on 100k × 1155 at 22 threads = 1.95 s ≤ 14.5 s → SUPPORTED, 20.08 [18.81, 21.03]× vs same-session R3** (threshold ≥3×). Full ChEMBL: cpu-d2 35.3 s vs R3 946.5 s (exp-001, single run) = 26.8×.
## C1 on CPU (fixed rule: pays if CI lower bound ≥1.2)
| component | ratio (100k) [95% CI] | pays? | full |
|---|---|---|---|
| sharing (cpu-a / cpu-b2) | 2.48 [2.24, 2.58] | **yes** | 2.75 (point, 1 rep) |
| trie (cpu-c2 / cpu-d2) | 1.03 [0.94, 1.08] | no | 0.96 [0.95, 0.98] |
| filter (cpu-b2 / cpu-c2) | 1.01 [0.97, 1.08] | no | 1.07 [1.04, 1.09] |
| d2 filter (d2-nofilter / d2) | 1.05 [0.95, 1.11] | no | 1.00 [1.00, 1.02] |
Outcome (plan wording): **sharing pays on CPU (2.5×, engine-only 3.5×), the trie does not pay on either CPU or GPU, the filter does not pay on CPU** — the GPU findings of C1 hold on CPU. Reason: after bitset evaluation, ~90% of the per-molecule time is shared predicate/environment evaluation (~0.09 ms/mol/thread total, of which pattern search is ~0.05 ms), which neither trie nor filter reduces.
## Thread scaling (cpu-d2, 100k, wall s)
1 thread 13.48; 4 threads 3.81; 16 threads 2.08; 22 threads 1.95. Beyond 16 threads the fixed RDKit tail for >256-atom molecules (~0.6 s of the ~1.95 s) dominates (Amdahl), not the engine (engine-only 22 threads 1.16 s).
## Caveats
- Machine not perfectly quiet: <worker-2>'s network-bound ZINC sampler (4 procs, ~10% of one core) ran in the background; no GPU/GT job ran during F2. Clock/power not logged (WSL reports constant nominal MHz; load average recorded per run in runs.jsonl).
- Full-ChEMBL R3 baseline is the single exp-001 run (946.5 s); cpu-a on full has 1 timed repetition.
- Engine tuning (schedule(dynamic,32), budget 1e5) was not grid-searched; same code path for all arms.

## F3 CPU M-sweep (16 threads, seed-0 100k, 1+3, nested sub-catalogs as T7: 5 draws per M; job yfdp; wall incl. RDKit tail; GPU columns = <worker-2>'s T7 rows, different session)
| M | cpu-c2 s | cpu-d2 s | GPU d2 s | GPU a0' s | CPU d2 / GPU d2 |
|---|---|---|---|---|---|
| 10 | 0.418 | 0.437 | 0.252 | 0.252 | 1.73 |
| 30 | 0.464 | 0.479 | 0.242 | 0.246 | 1.98 |
| 100 | 0.527 | 0.576 | 0.253 | 0.251 | 2.27 |
| 300 | 0.831 | 0.868 | 0.279 | 0.480 | 3.11 |
| 1000 | 1.935 | 2.018 | 0.704 | 1.475 | 2.87 |
| 1155 | 1.979 | 2.154 | 0.733 | 1.624 | 2.94 |
OLS log-log slope over M ≥ 100 (95% two-level bootstrap): cpu-d2 0.548 [0.521, 0.575], cpu-c2 0.560 [0.538, 0.584]; GPU d2 0.445, GPU a0' 0.770.
**No CPU/GPU crossover in M at 100k**: the 16-thread CPU engine is 1.7× (M=10) to 3.1× (M=300) slower than GPU d2 at every M; the CPU wall is floored at ~0.43 s (decode + RDKit tail for >256-atom molecules + hit extraction), the GPU at ~0.25 s. The sub-linear wall slopes (0.55) are again largely fixed cost. Caveat: CPU and GPU sessions differ (GPU rows from exp-003 T7).
## Hardware note (<worker-P> request)
CPU = Intel Core Ultra 9 275HX, 24 cores (8 P + 16 E), no SMT (lscpu as seen in WSL2; WSL hides which logical CPU is a P or E core). All multi-thread CPU timings here (F2, F3, same-session R3) are **unpinned** with 22 (F2) or 16 (F3) threads/processes for both the cpu-* arms and RDKit R3, so neither side is placed on P-cores only; they use whichever cores the scheduler assigns. Per-core numbers (P1) are reported as "per core (mixed P/E)". The single-thread ZINC R1-PAINS baseline (job nfz9) is pinned with `taskset -c 21` (core type unknown; a Python micro-benchmark gave identical times on cores 0, 3, 12, so no large P/E gap is visible from inside WSL); the 1-thread cpu-d2 row of F2 is unpinned. Clocks/power were not logged (WSL reports constant nominal MHz).
