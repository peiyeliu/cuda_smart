# exp-003 interface v2 (DRAFT, <worker-1> -> <worker-2>). Extends experiments/exp-002/INTERFACE.md v1.2; everything not listed here is unchanged.
Producer: `src/cspk/` (python/numpy). Catalog file: `experiments/exp-003/catalog/catalog_v2.npz` (+ `catalog_v2.json`). All v1.2 arrays are still present with the
same meaning (arms a0'/a1' and b/c can keep using `steps/back/rec_*` unchanged, so v2 is a superset).

## 1. Packer: size class W in {1,2,4}
W = 1: <=64 atoms, W = 2: 65-128, **W = 4: 129-256** (three-word class is not used: 129-192 go to W=4). `adj` is `u64[n_atoms][6][W]` (W=4 -> 192 B/atom + 16 B AtomRec;
a 256-atom molecule = 53 KB shared memory for atoms+adj, <worker-2> decides whether to stage it). >256 atoms or isotope >255 -> `fallback_idx.npy` (RDKit pool).
Files `chunk_{ci:03d}_W{W}.cspk`, header version stays 1 (W field already generic). `pack_all.py` is now chunk-parallel (no serial parent concatenation).

## 2. Predicate/environment schedule (shared bitmatrix P)
Per molecule atom `a` a bit row `P[a]` of `NB = K + R` bits: bit `k` (k < K) = atom predicate k (`pred_code`) holds at a; bit `K + r` = recursive result of env r at a.
(v1.2 `REC(r)` instruction reads bit r of the "recursive-result row": in v2 it reads **bit K+r of P[a]**, i.e. the same row, shifted. If you keep a separate recres row, use
`rec_bit_base = K`.) `sched` u16[K+R] gives the evaluation order (dependency order): entry `e < 0x8000`: evaluate predicate e (it may reference REC(r) only for envs that
appear EARLIER in sched); entry `0x8000 | r`: evaluate env r (anchored at each atom: step-0 predicate bit set, then DFS over env steps using already-computed P bits). All K+R
entries are always evaluated for every molecule in arms b/c/d (that is the point of sharing). `pred_atoms_per_env_step` is not needed: env steps reference P bits through `pred`.
Match step semantics with P: step `pred` = bit index into P (`P[a] >> pred & 1`) instead of re-evaluating bytecode. (Pattern/env `steps` already store predicate ids = bit k.)

## 3. Count filter (arm c, and any arm that wants it)
For pattern p (supported): necessary conditions on a molecule, all evaluated from P / adj before any DFS (a pattern failing any condition is "dead", hit bit 0, no DFS):
- `pat_natoms` u8[P]: molecule needs >= this many atoms (= pattern atoms).
- `pat_nring_bonds` u8[P]: molecule needs >= this many ring bonds (pattern bonds whose bond mask can only be satisfied by ring bonds, i.e. mask subset of classes 5..9); ring bonds of a
  molecule = popcount(adj row 5 over all atoms)/2.
- `cf_off` u32[P+1], `cf_pred` u16[], `cf_cnt` u8[]: for each (pattern, unique predicate bit k among its steps, incl. REC-containing ones) c = number of pattern steps with that
  predicate: molecule needs `popcount over atoms of P[:,k]` >= c  (per-molecule column counts `cnt[k]`, computed once with the P bitmatrix; 16-bit counters).
Verified: 0 false rejections (python reference, 10k x 1155; seed-0 prune 75.6% of pairs per exp-001 E7).

## 4. Trie (arm d = Tier C)
Greedy shared-prefix trie over all supported patterns, step order per pattern chosen greedily to continue existing trie paths, ties by rarest predicate (statistics ONLY from the
seed-1 sample). The trie stores its OWN copy of pattern steps (the arrays `steps/back/pat_step_off` of v1.2 remain the fixed-order version used by a/b/c).
Nodes in DFS (pre-order) numbering (subtrees contiguous). Children are NOT contiguous in node ids: `tn_child_idx` u32[] lists child node ids; node i's children = `tn_child_idx[tn_first_child[i] : +tn_n_child[i]]`, the virtual root's children = `tn_child_idx[trie_root_first : +trie_root_n]`; arrays (N nodes):
- `tn_step` Step[N] (same `Step` layout; `parent` = depth-index of the already-placed neighbour **within the path from the root**, i.e. relative to this node's depth: path depth 0 = first placed atom), `tn_back` Back[] (index via `back_off`),
- `tn_depth` u8[N] (0 for children of root), `tn_first_child` u32[N] (offset into tn_child_idx), `tn_n_child` u16[N],
- `tn_end_off` u32[N+1], `tn_end_pat` u16[]: patterns whose LAST step is this node (a pattern is matched when the DFS reaches such a node with a full embedding),
- `tn_sub_lo`, `tn_sub_hi` u32[N]: range into `tn_pat_order` (u16[n_supported]) of all patterns ending in this node's subtree (subtrees are contiguous in the pre-order). Used for pruning:
  skip a subtree when all its patterns are already hit or dead (dead = failed count filter).
- `trie_root_first`, `trie_root_n`. Max depth <= 64 (path stack), n_back as v1.2.
Semantics: DFS from each root child: candidates for the node's step = (parent image bond row & back rows) & ~used & P-bit; recursing; on reaching a node with `tn_end_pat`
entries set those hit bits (idempotent), then continue into children unless pruned (after a pattern is matched its other work in this subtree is skipped by the sub-range rule).
Order of patterns inside the trie never changes semantics (the match is the same existential query).

## 5. Hit vectors, fallback, escape
Unchanged. A molecule whose DFS exceeds the step budget returns "unresolved" pattern bits -> RDKit pool (<worker-2> defines the escape record; compiler needs nothing).

## 6. Statistics file
`trie_stats_v2.json`: nodes, shared fraction, depth histogram, filter prune fractions on seed-0 100k (evaluation) and seed-1 100k (selection), per-condition false-rejection counts.

## 7. Clarifications (v2.1, after <worker-2> review)
- `tn_pat_pos` u16[P]: inverse of `tn_pat_order` (0xFFFF for unsupported). Subtree of node i = positions `[tn_sub_lo[i], tn_sub_hi[i])`.
- Each node's children (and the root's) are listed in `tn_child_idx` **rarest predicate first** (seed-1 selectivity). Children are contiguous in `tn_child_idx`, NOT in node ids.
- `tn_step.parent` and `tn_back.other` are path depths (depth 0 = first placed atom of the path), never atom ids; `parent = -1` = free start (disconnected component).
- Pack sizes: W=4 header value (not 3) for 129-256 atoms. Full pack with fallback_idx.npy: `data/chembl36/packed256/`.

## 8. exp-005 S0: no-dedup catalog (`--no-dedup`; <worker-1> -> <worker-2>)
Compiler flag: `compile_v2(..., dedup=False)` / `python experiments/exp-005/make_nodedup_catalog.py --no-dedup --out X.npz` (default dedup=True reproduces catalog_v2.npz bit for bit). Format = catalog_v2 unchanged; only the tables are bigger and un-merged:
- **one atom-predicate column per pattern-atom occurrence** (10,750 top-level steps) **plus one per atom occurrence inside environments** (2,829): `K = n_pred = 13,579` (dedup: 552); **one environment per occurrence**, nested ones duplicated: `R = n_env = 1,046` (dedup: 366). Bits per atom NB = K + R = **14,625** (dedup 918; the plan's 11.8k omitted the 2,829 environment-internal atoms). PT per molecule: 117 KB (<=64 atoms), 234 KB (<=128), 468 KB (<=256) (16 B/atom-row rounding aside).
- `steps[].pred` and `rec_steps[].pred` are column ids < 13,579 (u16 ok); `REC(r)` ops carry env ids < 1,046 (i16 ok); `rec_bit_base = K`; `sched` (u16, K+R = 14,625 entries) lists every column and env once, dependency order as before (env bit = 0x8000|r). Every predicate column used by exactly one step (count-filter conditions all have c=1: weak; not used by b2).
- Trie arrays are EMPTY (trie_root_n = 0): this catalog is for b2-style arms (b2-nodedup, cpu-b2-nodedup) only; c2/d2 stay on catalog_v2.npz. Bytecode, step/back format, bond masks, supported[], P=1155 ids unchanged. Evaluation work is the same program per column, so phase-1 work scales with K+R (14,625 vs 918 per atom).
- File: `experiments/exp-005/catalog_v2_nodedup.npz` (union, 1155/1155 supported). Sub-catalogs (E&R, sub-100) via `--keep ids.npy`. CPU engine check: cpu-b2 and cpu-a on it 0 bad molecules on 400 test molecules; python reference 10k x 1155 test: job a12d (research/results/exp-005/s0_unit_test.json).
