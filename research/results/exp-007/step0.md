# exp-007 Step 0 — fixed facts (<worker-2>; branch `exp-007` from `release-prep`)

## 1. Where the "K ≤ 1000 bits per GPU pass" limit comes from (csrc/cuda/arm_a.cu)
Not the shared-memory predicate matrix. Two **static** per-block tables in the count-filter / trie kernels:
- `__shared__ uint16_t s_cnt[1024]`: per-predicate atom counts, indexed by predicate id `k < K` (kernels b/c with FILT, d, d2, c2 = modes 3, 4, 6, 9; also declared, unused, in b2/d without filter). **K ≤ 1024** (K = distinct atom predicates, *without* the R environments).
- `__shared__ uint32_t s_res[kBW], s_hit[kBW], s_over[kBW]` with `kBW = 40`: the trie arm (d, d2: modes 4–7) holds one bit per supported pattern: **≤ 1,280 supported patterns per catalog** (ceil(n_sup/32) ≤ 40). This is the limit that bites first for large catalogs: a 3k-pattern catalog has far fewer than 1,024 predicates only if predicates are shared as in the union catalog (1155 patterns: K = 552, R = 366).
- The sharing arms b2/c2/d2 keep the predicate+environment matrix `P[(K+R)][W]` in shared memory (`(K+R)·W·8` B on top of the molecule tile; guard of exp-006 reports > opt-in limit) or, for b2-global (mode 11) and the new mode 12, in a per-block **global scratch** of `(K+R)·W` words (no static limit; `nbw` is not used by the b2 layout).
- Non-filter modes (a0, a0', b2 without count filter, b2-global, b2-nodedup) have **no K limit**; c2/d2 (count filter, trie) do.
- Pattern ids are `uint16` in the trie/COO tables (≤ 65,535 patterns) and `cf_pred` is `uint16` (K ≤ 65,535), so the static tables above are the binding limits.
- Before this work an over-limit catalog silently read/wrote out of bounds in c2/d2; the launcher now returns an error (stderr message, Python `RuntimeError`) for K > 1024 (modes 3, 4, 6, 9) and n_sup > 1280 (modes 4–7). Outputs of valid launches are unchanged.
- **Consequence for B:** a sub-catalog must satisfy K ≤ 1024 **and** supported patterns ≤ 1280 **and** (K+R)·W·8 within smem (shared layout) — the compiler's splitter enforces all three (limits are named constants; the plan's "1000 bits" is the K bound with 24 spare).

## 2. Memory layout of the exp-005 b2-nodedup arm
`b2nd` = mode 11 (`match_kernel_b2<W, NW, FILT=false, GP=true>`) on `experiments/exp-005/catalog_v2_nodedup.npz` (K = 13,579 columns, R = 1,046, 14,625 bits/atom): the predicate/environment matrix lives in **global memory, one `(K+R)·W`-word scratch per persistent block, for every W** (shared memory would need 117 KB at W=1, >248 KB at W=2: exp-006 `release/multiarch`). The deduplicated control `b2g` is the same kernel and mode 11 on `catalog_v2.npz` (K+R = 918 rows). Both: no count filter, per-pair DFS reading precomputed bits. Settings in T2: b2g 1e6/16 warps, b2nd 1e5/16 warps (S1 gate: 300/8).

## 3. New arm definitions (code flags)
| arm | `t_pipeline.py --t4` name | cs mode | catalog | predicate/env evaluation | leaf (prim,lo,hi) scans |
|---|---|---|---|---|---|
| b2-global | `b2g` | 11 | catalog_v2 (dedup) | merged (K=552, R=366) | per predicate |
| **b2-nodedup-sl** | `b2ndsl` | **12** | catalog_v2_nodedup (`GpuCatalog(..., leaf=True)`) | per occurrence | **shared**: every unique (prim, lo, hi) leaf evaluated once per atom into a leaf bitset (`P` rows `K+R .. K+R+n_leaf`), `Instr.pad` = leaf id; programs read the bit |
| b2-nodedup | `b2nd` | 11 | catalog_v2_nodedup | per occurrence | per occurrence |
Same kernel body for all three (`match_kernel_b2` / `match_kernel_b2sl` differ only in the leaf phase and `eval_pred<..., LF>`), same global-memory layout, same pipeline.

## 4. Latent limit found while preparing B (disclosed; no archived result affected)
Kernels size per-pattern arrays with `kMaxSteps = 32` (DFS `cand[]`/`mp[]`, a0' per-warp `s_pm[]`, trie depth), `kMaxRec = 64` (environments per pattern, enforced by `limit_envs`), but the compiler does not reject patterns with more than 32 steps (the interface note says 64). The union catalog (max 29 steps), its 1127/PAINS subsets, the no-dedup catalog (29) and the E&R catalog (27) are all ≤ 32, so every archived run is unaffected; the new 7.6k pool has 2 patterns with 33–40 steps, and a0' on a K=2000 sub-catalog gave false positives (2,354 pairs on 100k) before the fix. Fix (no output change for valid catalogs): `GpuCatalog.gpu_unsupported` flags patterns with > 32 steps (and > 64 environments); `split.py` leaves them out of the sub-catalogs, so they are answered by RDKit like other unsupported patterns (counted in the B tables). Not changed: kernel constants.
