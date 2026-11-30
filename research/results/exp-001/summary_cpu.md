# exp-001 CPU track summary (E0, E1, E7, E2) — <worker-1>
Code commit of final analysis: see `git log` (scripts in `experiments/exp-001/`); every timed run is in `runs.jsonl` (modes R1–R5, tags `main`, `full_gt`, `sweep`) with commit hash and the `jobrunner jobs` snapshot. Raw numbers: `metrics_cpu.json`.

## Deviations from the plan
- **nvMolKit 0.8.0 does not exist**; 0.7.0 (conda-forge build, `cuda-version=12.9`, py3.14) used; RDKit 2026.03.6 for everything. The default CUDA-13.5 conda build lacks sm_120 SASS and its PTX JIT segfaults on this driver; the 12.9 build ships sm_120 cubins (no source build needed). Details: `env/E0_notes.md`, `env/conda_env.yml`.
- Ground-truth hit matrices are stored in `data/chembl36/gt/` (not `experiments/exp-001/gt/`; jobrunner job snapshots relocate relative outputs under `experiments/`). Not committed (gitignored).
- Patterns were recovered from the serialized FilterCatalog entries (the Python API has no SMARTS accessor): the embedded query mol is unpickled and written with `MolToSmarts`. R1 (reparsed SMARTS) and R2 (original entries) agree exactly (V2), so the round-trip is faithful.
- R3/R4 timings exclude pool start-up but include per-chunk mol deserialisation in workers (~tens of µs/mol, negligible against ~0.4 ms/mol matching). R3 full: 1 run, 22 procs, 250k-chunk streaming was not needed (blobs held in the parent, ~5 GB peak).
- Pool size 22 (jobrunner grant), not 24. R1/R2 ran concurrently with each other (1 core each) and with a few GPU-side jobs of <worker-2> (snapshot in `runs.jsonl`); CV: R1 7.3%, R2 5.7% (≤10% gate).

## E1 data (V1)
ChEMBL 36 `chemreps`: 2,854,815 rows, 2,854,800 parsed (15 failed, 99.9995%, list in `parse_failures.txt`). Heavy atoms: mean 31.1, median 28, 99th pct 98, max 780; **>64: 2.39% (68,277), >128: 0.56% (15,892)** (nvMolKit CPU-fallback candidates). 100k subsample (seed 0): `experiments/exp-001/subsample_100k_seed0_ids.txt`.
Catalogs: 13 families, **1585 entries → 1155 unique SMARTS** (`catalogs/union.csv`, `family_map.csv`). 25 entries are count-thresholded (minCount 2–41: e.g. “carbons”) – their SMARTS is deduplicated with min-count-1 patterns, so the pattern-level GT is plain has-match. **25 of the 1155 patterns have at least one count-thresholded entry; 12 of them come only from a single (count-thresholded) entry** (the other 13 are shared with other entries, where I did not record which entries carry the threshold); 187 patterns use recursive `$()`. All other entries are single plain SmartsMatchers.
GT coverage 100% (2,854,800 × 1155; 18,301,565 hits, rate 0.555%). **V1 pass.** GT restricted to the 100k subsample is identical to the direct 100k R3 hit set.

## E2 timings (100k mols × 1155 patterns, matching stage, 5 timed repeats after 1 warm-up; median, 95% bootstrap CI)
| ID | config | median s | 95% CI | CV | mols/s | pairs/s | vs R3 |
|---|---|---|---|---|---|---|---|
| R1 | 1 thread HasSubstructMatch loop | 396.2 | 381.1–453.5 | 7.3% | 252 | 2.9e5 | 9.1× slower |
| R2 | 1 thread FilterCatalog.GetMatches | 521.3 | 501.3–572.9 | 5.7% | 192 | 2.2e5 | 12.0× slower |
| **R3** | pool(22) HasSubstructMatch | **43.5** | 43.2–45.3 | 2.0% | **2301** | 2.66e6 | 1× |
| R4 | pool(22) FilterCatalog | 59.5 | 59.2–60.0 | 0.5% | 1679 | 1.94e6 | 1.37× slower |
| R5 | SubstructLibrary+PatternHolder, 22 threads | 69.0 | 68.2–71.5 | 1.8% | 1450 | 1.68e6 | 1.59× slower (+21.2 s build, reported separately) |

Full ChEMBL R3: **946.5 s** (single run, 22 procs, 3016 mols/s, doubles as GT). **H5 reference (D6): best CPU baseline = R3**; a CPU Tier C must reach ≤ 14.5 s on 100k (3×).
Parallel efficiency R1→R3 is 9.1× on 22 procs (laptop CPU, mixed P/E cores + WSL2).

## V2
R1, R3, R5 hit sets identical (0 symmetric difference); R2 = R4 identical. R1 vs R2 differ only through the 25 count-thresholded entries (raw diff 339,884 pairs); **excluding those patterns the difference is 0**. Pass.

## R-sweep (R3, 100k mols, nested random sub-catalogs, draws 0–4, 1 run each; M=1155 uses the R3 main median)
Mean time by M: 10→0.71 s, 30→0.91, 100→2.91, 300→9.50, 1000→34.9, 1155→43.5. Log-log slope **b = 0.92, 95% CI 0.89–0.94** (bootstrap over draws). Sub-linear at small M because of fixed pool/IPC overhead (~0.5 s). Per-pair tool has b≈1 as expected. Figure: `figures/rdkit_msweep.png`, `figures/rdkit_throughput.png`.

## E7 catalog statistics (`e7_stats.json`, `e7_predicates.csv`)
- Atom predicates: **T = 10,750, K = 447 unique, K/T = 0.042**. Bond predicates: T = 10,685, K = 20 (0.002). Recursive environments: T = 1046 occurrences (187 patterns), **K = 366 unique (0.35)**. Mean 9.3 atoms/pattern.
- Predicate frequency over the 100k subsample: per-predicate atom fraction quantiles 10/50/90% = 1.4e-4 / 0.051 / 0.52; fraction of molecules containing ≥1 satisfying atom: 0.4% / 69% / 99.96%.
- **Count-filter pruning** (10k mols × 1155 patterns, “mol has ≥ c_k atoms satisfying predicate k, for all k”): rejects **75.6% of all pairs (76.1% of non-matching pairs), 0 false rejections** (all true hits retained; hit rate 0.6%). Using only non-recursive predicates: 70.3%, 0 false rejections.
- **D5: K/T = 0.04 ≤ 0.8 and prune = 76% ≥ 50% → NOT flagged; high sharing potential** for Tier C (atom-predicate dedup ratio ~24×).

## Decision-rule inputs from this track
D5 above (no low-sharing flag); D6 target: R3 = 43.5 s on 100k (2301 mols/s); D4 CPU baseline slope b=0.92 (per-pair, as expected). GPU-side D1–D4 come from <worker-2>.

## Files
`metrics_cpu.json`, `runs.jsonl`, `figures/rdkit_*.png`, `e7_*`, `data_stats.json`, `env/`, logs in `logs/`. Reproduce: `experiments/exp-001/{prep_chembl,extract_catalogs,catalog_stats,rdkit_baselines,run_sweep.sh,analyze_cpu}.py`.


## Addendum: clean R1/R2 and supported-subset R3 reruns (2026-11-21, after reboot)
Single-proc R1/R2 reruns ran sequentially with the machine mostly quiet (job 2s6e, 5 timed repeats + warmup, 100k sub-sample x 1155 patterns). Caveat: a nice'd 4-proc pack job and an <worker-2> GPU job (X5) overlapped part of the time; CVs stayed <4%.

| mode | tag | median s | mols/s | CV |
|---|---|---|---|---|
| R1 | main (contended) | 396.2 | 252 | 6.5% |
| R1 | clean | 324.6 | 308 | 3.9% |
| R2 | main (contended) | 521.3 | 192 | 5.1% |
| R2 | clean | 403.4 | 248 | 3.0% |
| R3 (22 procs, all 1155 pats) | main | 43.5 | 2301 | 1.8% |
| R3 (22 procs, 1127 supported pats) | supported_subset | 36.1 | 2769 | 2.1% |

The original R1/R2 numbers were ~18-23% slower (contention from concurrent jobs); use the *clean* rows as the CPU baseline (R1 308 mols/s, R2 248 mols/s). An earlier clean attempt was killed by a machine restart (5 partial R1 rows kept as tag clean_partial_interrupted, excluded). cpufreq log (logs/cpufreq_r1r2_clean.csv) shows a constant 3072 MHz (WSL2 reports nominal), so it carries no information on throttling. Raw numbers: metrics_cpu.json -> rerun_clean_20261121.
