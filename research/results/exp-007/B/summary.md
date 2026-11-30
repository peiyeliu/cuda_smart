# exp-007 B — catalogs beyond 1,155 patterns (post-hoc extension; GPU side by <worker-2>; catalogs and ground truth by <worker-1>)
Pool: 7,605 unique public patterns (C1k, Klekota–Roth, PubChem, InteLigand, MACCS, E&R; `catalogs/README.md`); nested series K_pool ∈ {1155, 2000, 3000, 5000, 7605} (K = 8k was dropped: the pool is smaller). **GPU scope** = patterns the compiler supports, with ≤ 32 steps and ≤ 64 environments: 1155/1999/2997/4994/7595; the other 0/1/3/6/10 are answered by RDKit and are **not** in the timed GPU rows (reported, not timed). Ground truth: RDKit R3 pool (seed-0 100k: all columns; full ChEMBL: columns ≥ 1155, <worker-1>), 0 flagged patterns.
**Sub-catalog limits** (`step0.md`): K ≤ 1000 predicate bits, ≤ 1,280 supported patterns (trie bitset kBW=40), K+R ≤ 1,300 rows (shared-memory arms at W=4), ≤ 32 steps/pattern. Policies: *naive* (id order) and *grouped* (greedy overlap packing, deterministic; `python/cuda_smarts/split.py`). Sub-catalogs run in sequence on each uploaded chunk, hits OR-ed / concatenated.
| K_pool | patterns | K bits | R envs | sub-catalogs naive / grouped | splitting overhead (Σ rows over parts / rows of the unsplit catalog) naive / grouped |
|---|---|---|---|---|---|
| 1155 | 1155 | 552 | 366 | 1 / 1 | 1.00 / 1.00 |
| 2000 | 2000 | 670 | 431 | 2 / 2 | 1.09 / 1.04 |
| 3000 | 2999 | 776 | 485 | 3 / 3 | 1.19 / 1.09 |
| 5000 | 4996 | 892 | 564 | 4 / 4 | 1.35 / 1.07 |
| 7605 | 7597 | 1056 | 684 | 6 / 7 | 1.59 / 1.10 |
The pattern-count limit (1,280) is what forces splitting at K ≥ 2000; only the full pool exceeds the 1,000-bit limit. Raising the static bitset in the trie kernel would cut the sub-catalog count (not done: existing kernels are out of scope).
## Exactness
Every (K, policy, arm) cell of the valid sessions passed the gate in repetition 0: 100k vs the full RDKit ground-truth hit set (0 FP / 0 FN); full ChEMBL by a 128-bit multiset checksum of (molecule, pattern) over the GPU scope against the ground truth (hits streamed, not stored: 929 M pairs at K=7605), including RDKit-answered escape pairs. Escapes at 100k, K=7605: d2 4,021, b2 grouped 33,007, b2 naive 357,694; full K=7605: d2 grouped/naive 17,670/68,076 (per run), b2 grouped 874,415, b2 naive 9,665,407.
## Results (matching-stage wall / kernel seconds, medians, interleaved arms and policies in one process per K; 100k 1+5 repeats, full 1+3)
Full ChEMBL (2.85 M molecules; K=1155: job js46; K=3000: 15m6; K=7605: qq0u):
| K (pool) | GPU patterns | d2+grouped wall / kernel | d2+naive wall / kernel | b2+grouped wall / kernel | b2+naive wall / kernel | a0′+grouped wall / kernel |
|---|---|---|---|---|---|---|
| 1155 | 1155 | 13.46 / 12.34 | 13.62 / 12.40 | 12.00 / 10.75 | 11.97 / 10.82 | 29.47 / 28.62 |
| 3000 | 2997 | 27.89 / 25.35 | 30.86 / 28.03 | 27.12 / 24.63 | 28.65 / 26.07 | 70.35 / 67.84 |
| 7605 | 7595 | 56.15 / 50.01 | 71.59 / 64.92 | 71.42 / 64.86 | 80.98 / 68.12 | 192.20 / 182.41 |

100k (job oxwu):
| K (pool) | GPU patterns | d2+grouped wall / kernel | d2+naive wall / kernel | b2+grouped wall / kernel | b2+naive wall / kernel | a0′+grouped wall / kernel |
|---|---|---|---|---|---|---|
| 1155 | 1155 | 0.84 / 0.38 | 0.84 / 0.38 | 0.83 / 0.32 | 0.82 / 0.32 | 1.38 / 0.99 |
| 2000 | 1999 | 1.09 / 0.58 | 1.08 / 0.62 | 1.10 / 0.51 | 1.12 / 0.54 | 2.02 / 1.62 |
| 3000 | 2997 | 1.34 / 0.87 | 1.50 / 0.99 | 1.34 / 0.81 | 1.37 / 0.85 | 2.84 / 2.42 |
| 5000 | 4994 | 1.93 / 1.36 | 2.09 / 1.53 | 2.14 / 1.41 | 2.20 / 1.48 | 4.85 / 4.03 |
| 7605 | 7595 | 2.37 / 1.75 | 2.93 / 2.31 | 2.78 / 2.27 | 3.14 / 2.40 | 7.06 / 6.41 |
Note: at K=1155 'grouped' and 'naive' are the same single catalog (differences = noise ≈ 1%). 'Wall' includes the RDKit fallback tail and decode; 'kernel' is the sum over sub-catalog launches in the timed repetition (relaunches removed by the buffer fixes).
**Scaling exponent β** (log–log fit of median time vs GPU-scope patterns; **three points** on full, five on 100k; `B_beta_fits.json`): d2 full, grouped: **wall 0.76, kernel 0.74**; d2 naive 0.88/0.88; b2 grouped 0.95, naive 1.01; a0′ 1.00. 100k (kernel): d2 grouped 0.84, naive 0.96, b2 1.05/1.08, a0′ 0.99 (100k wall exponents are lower, 0.57–0.88, because of fixed per-run costs).
**a0′/d2 (wall, grouped, full):** 2.19 (K=1155) → 2.52 (3000) → 3.42 (7605); 100k: 1.65 → 1.86 → 2.11 → 2.50 → 2.98. b2/d2 (full): 0.89 → 0.97 → 1.27.
**Grouped vs naive (naive/grouped wall, full):** d2 1.01 / 1.11 / **1.28**, b2 1.00 / 1.06 / **1.13** at K=1155/3000/7605.
## Outcome per the pre-registered rules (full ChEMBL, d2) — post-hoc extension
- β(d2, grouped) = 0.76 ≤ 0.85 → "sub-linear in catalog size up to 7.6k patterns" (3-point fit; the naive split gives 0.88, 'about linear'; the claim holds for the grouped policy only).
- a0′/d2 at the largest K (3.42) ≥ at 1155 (2.19) → "the advantage over the per-pair reference holds (and grows) at 7.6k patterns".
- grouped faster than naive by ≥ 5% at the largest K (d2 22%, b2 12%) → **grouped is adopted as the default split policy**.
No claim beyond K = 7,605 patterns, no claim on other GPUs (sm_120 only).
## Items not done
nvMolKit on 100k at K ∈ {1155, 5000} (descriptive) was **not run** (planned as descriptive only). Full ChEMBL at K = 2000/5000 not run (plan: {1155, 3000, all}). "t(split run)/t(sum of parts alone)" not measured separately: sub-catalogs are launched strictly in sequence on the same chunk, so the split overhead is the table above (Σ rows) plus the per-launch pattern loop.
## All sessions (raw rows archived in `research/results/exp-007/<job>/runs.jsonl`; superseded ones are not used for any statement above)
| session | job | status / reason |
|---|---|---|
| 100k #1 | exp-007-20261124-112903-azus | superseded — bug: the exactness mask included RDKit-only patterns (spurious FN at K ≥ 3000) and K=7605 grouped crashed (W=4 shared memory; split limit on K+R added). Ratios had been seen; not the reason. |
| 100k #2 | …124133-psnj | superseded — the corrected rerun of #1 (same design, policies in separate processes, gates 0/0) |
| 100k #3 | …142042-lxid | superseded — design change after seeing psnj: grouped r1/r2 runs disagreed by up to 30% (order/cold-start effect of separate processes) → interleave policies and arms in one process, streaming checksum gate. Motivated by noise, not by the direction of a ratio. |
| 100k #4 | …145930-oxwu | **valid** — rerun after the match_coo buffer bug (kernel re-launched when > 16 hits/molecule; affected #1–#3 and 5j3f at K ≥ 2000: `coo_audit.md`) |
| full K=1155 | …142936-js46 | valid (K=1155 never re-launched) |
| full K=3000 | …143524-5j3f | superseded (buffer bug) |
| full K=3000 | …152142-15m6 | **valid** |
| full K=7605 | …153549-0p7m | superseded — b2+naive arm failed the gate (escape list capped at 2^20: 33,472 pairs lost, `escape_audit.md`); other arms agreed with qq0u within 1% |
| full K=7605 | …183246-qq0u | **valid** (all arms 0/0 after the escape-list fix) |
Reruns were made for bugs and a design/noise reason fixed before any claim; none followed an unfavourable result for the hypotheses of B (the policy comparison changed sign only through the buffer bug: with the bug, grouped looked 15% slower in full wall).
