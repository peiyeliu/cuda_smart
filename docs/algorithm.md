# Algorithm notes

What the code does today (v0.2 line). The earlier draft of these notes described a plan from the starter version; it is kept only in `docs/DESIGN.md`.

## Pipeline

1. **Compile** (`compile.py`, `compile2.py`). Each SMARTS is parsed by RDKit and turned into (a) *predicates*: Boolean programs over one atom's features (element, charge,
   hydrogens, degree, ring data, ...) and one bond's features, shared between patterns; (b) *environments*: the recursive `$()` sub-patterns, each a small search;
   (c) per pattern a *step list*: a matching order over the pattern atoms with a back-reference to an already matched neighbour. Patterns the compiler cannot express
   (see `docs/smarts_coverage.md`) are marked and answered by RDKit.
   Sharing is syntactic. A predicate is shared when its compiled code is byte-equal. An environment is shared when the SMARTS text of the nested query is equal; two
   nested queries that are written differently stay separate (this costs time, never correctness). Predicates and environments together are the *rows* of the matrix.
   Their *level* is 1 plus the highest level of an entry they depend on, counting both kinds (an environment depends on the predicates of its steps, a predicate depends
   on the environments it refers to), and 0 for an entry without dependencies, so an environment made of plain predicates has level 1. The GPU computes the levels
   when a catalog is loaded; the entries of one level are evaluated in parallel, level after level.
2. **Pack** (`pack.py`, `pack_native.cpp`). By default every molecule of at most 256 atoms (option `max_atoms`: 256 or 128) becomes 16-byte atom records and six adjacency
   bit rows per atom (five bond types and the ring-bond row; `W` = 1, 2 or 4 words, i.e. up to 64, 128 or 256 atoms). With the option `oversized="gpu"` (CUDA backend,
   mode 13) molecules of 257 to 1,024 atoms are packed with `W` = 8 or 16 and matched with their tile in global memory, not in shared memory; larger molecules, and all
   molecules above `max_atoms` without the option, are answered by RDKit. RDKit decides the features (aromaticity, ring data, valence), so molecule perception equals RDKit's.
3. **Match.** For every (molecule, pattern) pair the engine answers "is there at least one match", with a depth-first search over the step list, bounded by a
   **step budget** `B`. In `SharedPred`, `+CountFilter`, the per-pair arms and the global-memory and no-dedup controls, one lane has `B` steps for one pair, spent over all the root
   atoms that lane takes. In the trie arms (`+Trie` and trie only) a work item is one root subtree of the trie with one root atom; its budget is `B` times the number of
   patterns still open in that subtree, and if it runs out, those patterns escape. During the evaluation of an environment the budget starts again for each environment and atom. The bit-matrix arms first evaluate every predicate and environment once per molecule (a matrix of one bit set per row, kept in shared memory for
   `SharedPred`, `+CountFilter`, `+Trie` and trie only, in global memory for the global-memory control) so that patterns only read bits. In the per-pair arm the predicates
   are evaluated per pair.
4. **Escapes.** A pair whose search exceeds the budget is *escaped* and answered by RDKit. Molecules and patterns outside the compiled format are answered by RDKit
   too. Nothing is truncated silently: an overflowing list causes a larger re-launch or an exception.
   **Environment overflow.** If the search of a nested environment runs out of budget, the bits of that environment are incomplete. In the arms with a shared matrix
   (`SharedPred`, `+CountFilter`, `+Trie`, trie only, global-memory and no-dedup controls, mode 13) the count filter is then not applied, and **every supported pattern of that
   molecule in the sub-catalog being matched escapes** (a hit found meanwhile is not reported and the pair escapes: this is tested in `tests/gpu/test_overflow_hit.py`; the kernel still runs the searches and discards the result). In the per-pair arm
   only the pairs of patterns that use the overflowed environment escape.

## Arms (CPU engine and GPU kernels)

| Name | Idea |
|---|---|
| per-pair (`PerPair`, GPU mode 10) | one warp per (molecule, pattern): its 32 lanes split the root atoms of the search; no sharing across patterns |
| shared predicates (`SharedPred`) | the predicate x atom matrix is computed once per molecule and shared by all patterns |
| `+CountFilter` | before the search, per-pattern necessary conditions reject pairs cheaply: the molecule has at least as many atoms and ring bonds as the pattern, and for every predicate at least as many atoms that satisfy it as the pattern has vertices with it |
| `+Trie` (default) | patterns with the same step prefix share the search prefix (a trie over the step lists) |
| trie only (no filter), global-memory and no-dedup controls | ablations used in the evaluation. The no-dedup control has one row per occurrence but still evaluates each distinct primitive test (one atom field against one value range) once per atom |
| CPU engine (`cpu-c2`, `cpu-d2`) | the same compiled catalog on OpenMP threads, with shared rows and the count filter (`cpu-c2`), and also the trie (`cpu-d2`, the arm the paper reports), with a step budget of 100,000 that was not tuned |

**Limits of one sub-catalog** (a larger catalog is split, `python/cuda_smarts/split.py`): at most 1,000 predicates (count-filter tables hold 1,024), at most 1,280 supported
patterns (trie bit sets), at most 1,300 rows in total (predicates plus environments; there is no separate limit for environments), and for the shared-memory arms
the matrix must fit the block's shared memory: `3072*W^2 + 1024*W + 8*W*(K+R)` bytes plus about 2 KB of static tables (K predicates, R environments), at `W` = 4 at most
the device's per-block limit (device dependent; 101,376 bytes on one tested GPU, as an example). The formula does not apply to the per-pair arm, the global-memory control or mode 13.

GPU modes are selected by name through `Matcher(gpu_arm=...)`; `docs/api.md` lists the names. Kernel launch and the host layer are described in the `csrc/` layout table of the README.

## Exactness

Equal to RDKit's `HasSubstructMatch` with default parameters (chirality ignored) is checked against RDKit ground truth on ChEMBL 36 (100,000 molecules x 1,155 patterns and
the full set), Ehrlich-Rarey and generated edge cases; see `EXPERIMENTS.md` and the records under `results/`. A pair is either answered by a compiled engine or by RDKit.
Results hold for the RDKit version of the environment only.
