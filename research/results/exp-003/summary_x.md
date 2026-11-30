# exp-003 CPU side (<worker-1>): P2 compiler v2, ≤256 packer, T0, T8, analysis tooling
Main GPU results are in research/results/exp-003/summary.md (<worker-2>). Commit base: see git log (`[<worker-1>]` commits after cfa42be); raw numbers: T0/, T8/, test_v2_10000.json, trie_stats_v2.json, x1_validation_packed256.json.

## P2 compiler v2 + CPU reference (gate before GPU work)
- src/cspk/compile2.py: schedule of K=552 atom predicates + R=366 environments (dependency order), count-filter arrays (natoms, ring-bonds, per-predicate popcounts), greedy shared-prefix trie (7,638 nodes for 10,750 steps = 28.9% shared, max depth 28), rarest-first children. Selectivity statistics only from the disjoint seed-1 100k sample (data/chembl36/chunks/subsample100k_seed1_idx.npy; stats research/results/exp-003/seed1_stats/).
- CPU reference of arms b, c, d, d−filter (src/cspk/refmatch2.py): **0 FP / 0 FN vs RDKit R3_full on 9,995 molecules × 1155 patterns** (test_v2_10000.json); count filter 0 false rejections, keeps 24.3% of pairs alive.
- Sub-catalogs keep P=1155 ids (unselected patterns unsupported and absent from sched/filter/trie): catalog_v2_1127.npz (T6) and msweep/catalog_v2_M{10,30,100,300,1000}_d{0..4}.npz (T7), checked with the CPU reference (0 mismatches on 59 mols each).
## ≤256 packer
W=4 class (129–256 atoms): full pack W1 2,786,517 / W2 52,390 / W4 12,594; fallback 3,299 molecules (>256 atoms or isotope >255). **X1: 0 mismatches over 2,851,501 molecules / 87.8M atoms** (x1_validation_packed256.json).
## T0 (X4 metamorphic, GPU arms)
10k molecules × 1155 patterns × 3 variants (2 random-SMILES reparse, 1 atom permutation), arms a0, d (v1), c2, d2: **0 hit changes** in every variant and **0 FP / 0 FN vs RDKit** for the original (69,882 hit pairs; 20 oversize molecule-instances on the RDKit path; no escapes at budget 1e5). T0/x4_gpu_invariance.json. Gate G0 (T0) met.
## T2
Exactness of every arm on full ChEMBL × 1155 was checked by <worker-2> on the warm-up repetition of T4 (0 FP/0 FN, 11 arm configs, summary.md); not duplicated here.
## T8 secondary end to end (pack + disk load + GPU match + fallback tail), 1 warmup + 3 timed, fresh pack each repetition, 16 pack procs, de-serialised chunk-parallel pack driver
| data | pack s | disk load s | match s a0' | match s d2 | e2e a0' | e2e d2 | e2e ratio a0'/d2 [95% CI] |
|---|---|---|---|---|---|---|---|
| 100k | 3.70 | 0.09 | 1.64 | 0.88 | 5.43 | 4.64 | 1.17 [1.03, 1.29] |
| full | 94.4 | 2.7 | 26.3 | 14.1 | 123.2 | 110.8 | 1.11 [1.07, 1.16] |
**Packing now dominates the end-to-end cost at full scale** (94 s of ~110–121 s); the old serial-parent driver needed 12.9 s/100k at 22 procs, the de-serialised one 3.7 s at 16. Stages run sequentially (no pack/match overlap), so e2e is an upper bound; the d2 vs a0' ratio shrinks to 1.1–1.2× because the unaccelerated pack stage is common to both. Pack is CPU RDKit-object work (mol blob → atom/bond fields); the next lever is faster packing (C++/vectorised) or overlapping pack with matching.
## Tooling
experiments/exp-003/analysis.py (bootstrap ratio CIs, log-log slope with two-level bootstrap); make_subcatalogs.py; x4_gpu.py; t8_e2e.py; test_v2.py. Notes: jobrunner job logs for X1 validators once reached 15 GB (RDKit deprecation warnings) — fixed.
