# T3 tuning summary (seed-0 100k, packed256_100k incl. W=4, 1+3 repeats, pattern order = cost, same rule for all arms: min median wall)
Run outside the jobrunner job runner (`job run` registers nothing; <coordinator>-accepted); manifests in logs/T3*_manifest.json. 188 configurations, all 0 FP / 0 FN vs GT. Raw: tuning/runs.jsonl (pre-F1 + extended a0/b/c), tuning_F1/runs.jsonl (F1 a1/d/d_nofilter + extended); tables T3_table_preF1_and_ext_abc.json, tuning_F1/T3_table_F1.json. GPU-answered pair fraction = 1 - (escaped pairs + 129 molecules >256 atoms x 1155) / (1e5 x 1155).

## Budget definition per arm (B)
- a0: per-lane DFS step counter (lanes split the root atoms), shared by the pair's environment evaluations and root searches in that lane, i.e. ~B steps per (molecule, pattern, root atom) incl. environments.
- b, c: environments are shared, computed once per molecule with B per (environment, anchor atom); pattern DFS: per-lane counter as a0.
- a1 pre-F1: B per whole pair (all roots and environments of one thread) -> stricter than a0 by ~n_atoms. **F1: B x n_atoms per pair.**
- d pre-F1: B per root item (root child, atom) over the whole trie subtree (many patterns). **F1: B x (unresolved patterns in that root child's subtree at item start)**; on overflow only unresolved patterns of the subtree escape.

## Tables (grids: original 1e3..1e6, extended 1e2..1e6 approved in plan v1.1)

### PRE-F1 (a1, d, d_nofilter with the original budget semantics; a0/b/c unchanged) — original grid 1e3..1e6 (min median wall; warps in {4,8,16}, a1 {4,8})
| arm | budget | warps | wall s | kernel s | escaped pairs | GPU-answered pair fraction | fallback tail s | fallback CPU-s |
|---|---|---|---|---|---|---|---|---|
| a0 | 1e+03 | 4 | 1.20 | 1.03 | 882 | 0.998702 | 0.05 | 9 |
| a1 | 1e+03 | 8 | 3.04 | 1.53 | 449343 | 0.994820 | 0.89 | 47 |
| b | 1e+03 | 16 | 0.72 | 0.49 | 859 | 0.998703 | 0.07 | 9 |
| c | 1e+03 | 16 | 0.74 | 0.46 | 641 | 0.998704 | 0.08 | 9 |
| d | 1e+03 | 8 | 0.97 | 0.64 | 123886 | 0.997637 | 0.15 | 10 |
| d_nofilter | 1e+04 | 8 | 1.15 | 0.96 | 27016 | 0.998476 | 0.05 | 8 |

H1b-style ratio min(a0',a1')/d = 1.20/0.97 = **1.24x**; b/d = 0.74, c/d = 0.77, d_nofilter/d = 1.19

### PRE-F1 (a1, d, d_nofilter with the original budget semantics; a0/b/c unchanged) — extended grid 1e2..1e6 (min median wall; warps in {4,8,16}, a1 {4,8})
| arm | budget | warps | wall s | kernel s | escaped pairs | GPU-answered pair fraction | fallback tail s | fallback CPU-s |
|---|---|---|---|---|---|---|---|---|
| a0 | 1e+03 | 4 | 1.20 | 1.03 | 882 | 0.998702 | 0.05 | 9 |
| a1 | 1e+03 | 8 | 3.04 | 1.53 | 449343 | 0.994820 | 0.89 | 47 |
| b | 1e+03 | 16 | 0.72 | 0.49 | 859 | 0.998703 | 0.07 | 9 |
| c | 3e+02 | 16 | 0.68 | 0.44 | 2603 | 0.998687 | 0.09 | 9 |
| d | 1e+03 | 8 | 0.97 | 0.64 | 123886 | 0.997637 | 0.15 | 10 |
| d_nofilter | 1e+04 | 8 | 1.15 | 0.96 | 27016 | 0.998476 | 0.05 | 8 |

H1b-style ratio min(a0',a1')/d = 1.20/0.97 = **1.24x**; b/d = 0.74, c/d = 0.71, d_nofilter/d = 1.19

### F1 (a1: B x n_atoms per pair; d: B x unresolved patterns per root item) — original grid 1e3..1e6 (min median wall; warps in {4,8,16}, a1 {4,8})
| arm | budget | warps | wall s | kernel s | escaped pairs | GPU-answered pair fraction | fallback tail s | fallback CPU-s |
|---|---|---|---|---|---|---|---|---|
| a0 | 1e+03 | 4 | 1.20 | 1.03 | 882 | 0.998702 | 0.05 | 9 |
| a1 | 1e+03 | 8 | 6.35 | 6.15 | 211 | 0.998708 | 0.04 | 7 |
| b | 1e+03 | 16 | 0.72 | 0.49 | 859 | 0.998703 | 0.07 | 9 |
| c | 1e+03 | 16 | 0.74 | 0.46 | 641 | 0.998704 | 0.08 | 9 |
| d | 1e+05 | 8 | 1.36 | 1.23 | 0 | 0.998710 | 0.00 | 4 |
| d_nofilter | 1e+06 | 16 | 1.51 | 1.40 | 0 | 0.998710 | 0.00 | 4 |

H1b-style ratio min(a0',a1')/d = 1.20/1.36 = **0.88x**; b/d = 0.53, c/d = 0.55, d_nofilter/d = 1.11

### F1 (a1: B x n_atoms per pair; d: B x unresolved patterns per root item) — extended grid 1e2..1e6 (min median wall; warps in {4,8,16}, a1 {4,8})
| arm | budget | warps | wall s | kernel s | escaped pairs | GPU-answered pair fraction | fallback tail s | fallback CPU-s |
|---|---|---|---|---|---|---|---|---|
| a0 | 1e+03 | 4 | 1.20 | 1.03 | 882 | 0.998702 | 0.05 | 9 |
| a1 | 1e+02 | 8 | 3.97 | 3.72 | 587 | 0.998705 | 0.05 | 8 |
| b | 1e+03 | 16 | 0.72 | 0.49 | 859 | 0.998703 | 0.07 | 9 |
| c | 3e+02 | 16 | 0.68 | 0.44 | 2603 | 0.998687 | 0.09 | 9 |
| d | 1e+02 | 8 | 0.94 | 0.71 | 59445 | 0.998195 | 0.07 | 10 |
| d_nofilter | 1e+02 | 16 | 1.24 | 1.00 | 46108 | 0.998311 | 0.05 | 10 |

H1b-style ratio min(a0',a1')/d = 1.20/0.94 = **1.28x**; b/d = 0.77, c/d = 0.73, d_nofilter/d = 1.32

## Diagnostics D1–D3 (seed-0 100k, 8 warps; research/results/exp-003/diag/diag.json)
### D1 DFS steps and count-filter pruning (budget 1e6, no escapes)
| arm | pattern DFS steps | env steps | pairs pruned by filter | kernel s |
|---|---|---|---|---|
| a0 | 4.19G | 3.06G | - | 6.95 |
| a1 | 7.23G | 0.00G | - | 9.02 |
| b | 4.19G | 1.66G | 0.0% | 3.51 |
| c | 1.51G | 1.66G | 73.7% | 2.43 |
| d | 0.33G | 1.66G | 73.7% | 1.56 |
| d_nofilter | 0.62G | 1.66G | 0.0% | 1.71 |
(a0 counts environment steps per pair, no sharing: 3.06G vs 1.66G shared in b/c/d.)

### D2 kernel time split (ms, best of 3; budget 1e5)
| arm | predicate+env phase | +count filter | full kernel |
|---|---|---|---|
| b | 188 | 202 | 1783 |
| c | 188 | 236 | 1675 |
| d | 194 | 198 | 1269 |
(decode is overlapped on a separate thread: ~0.3 s per 100k, see runs.jsonl decode_s.)

### D3 escaped-pair sets (F1 semantics for d)
- budget 1000: sizes {'a0': 882, 'b': 859, 'c': 641, 'd': 56}, Jaccard {a0-b: 0.97, a0-c: 0.73, a0-d: 0.06, b-c: 0.75, b-d: 0.07, c-d: 0.04}
- budget 10000: sizes {'a0': 195, 'b': 195, 'c': 163, 'd': 0}, Jaccard {a0-b: 1.00, a0-c: 0.84, a0-d: 0.00, b-c: 0.84, b-d: 0.00, c-d: 0.00}

## Reading
- The count filter prunes 73.7% of pairs (c and d), but in c it saves only ~1.05x of the kernel (b 1.78 s -> c 1.67 s at 1e5) and phase 1 (predicate+environment bitmatrix) costs only 0.19 s.
- The trie cuts pattern DFS steps 4.6x vs c (0.33G vs 1.51G) and 12.6x vs b, but d's kernel is not faster per the rule: its per-step cost is ~8x higher than b's (3.2 ns vs 0.4 ns per step; thread-per-root-item, per-child subtree-resolved range scans, local-memory stacks, atomics on shared bitsets). The implementation of d, not the algorithm, limits Tier C right now.
- With F1 the escape unit of d is per-root-item subtree and the rule moves d to larger budgets (orig grid 1e5), where d is slower than b and c.

---
# Update: v2 kernels (d v2 iteration, <worker-P> go / <coordinator> conditions)
Effort: ~5 h of kernel work (<worker-P> cap: 1 day, final implementation, no v3). Same T3 rule and extended grid (tuning_v2/runs.jsonl, best-per-arm in tuning_v2/T3_v2_best.txt); all 84 v2 configs exact (0 FP / 0 FN). d v1 and the v1 b/c rows above stay as reported.
What changed in "v2" (b2, c2, d2, d2−filter share it): (1) predicate/environment matrix stored transposed (one atom-bitset per predicate bit: PT[bit][W]); DFS candidate sets are intersected with PT[pred], so only predicate-true atoms are ever stepped (and the budget now counts only such placements; B is therefore not comparable across the v1 and v2 families, each is tuned by the same rule); count filter popcounts columns directly. (2) d2: dynamic work queue (atomic item counter) over (root child, first-level child) items so heavy root subtrees are split over threads, plus cheaper subtree-resolved tests, depth-32 stacks, word-wise live-pattern popcount. (3) Fix found on the way (a0p test, budget 1e2): an overflowed *environment* search could produce a wrong hit under `!$()`; now every arm escapes the pair instead (tests/exp002/test_nofp.py: 0 FP for all arms at B=30/100/300); T3/T4 numbers for a0/b/c/d v1 rows were exact and unaffected.
a0'' = a0p (the <coordinator>'s fairness request): a0 with pair-local per-step predicate bitsets (computed per pair, no sharing across pairs): 3.2x faster than a0 at B=1e6 (heavy tail included), but under the T3 rule (small B, tail escaped) it gives no gain: a0p best 1.37 s (B=3e2, w8) vs a0' 1.20 s (B=1e3, w4). The H1b reference therefore stays a0' (1.20 s); a0'' is reported alongside.
## v2 results (min median wall, ext grid): b2 0.67 s (3e2, w8), c2 0.65 s (3e2, w8), d2 0.75 s (1e3, w8), d2−filter 0.88 s (1e2, w8), a0'' 1.37 s. Kernel-only: a0' 1.03, a0'' 1.14, b2 0.41, c2 0.38, d2 0.51.
Ratios (wall): min(a0', a1', a0'')/d2 = 1.20/0.75 = **1.60x** (d v1 under F1: 1.28x). b2 1.79x, c2 1.85x. d2−filter/d2 = 1.17. Kernel-only ratio a0'/d2 = 2.0x, a0'/c2 = 2.7x.
Wall minus kernel for b2/c2/d2 is now 0.25–0.3 s (decode ~0.3 s overlapped, H2D, fallback tail 0.07–0.12 s): the host side starts to limit the fastest arms.
