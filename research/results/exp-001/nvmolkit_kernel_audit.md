# E6 — nvMolKit substructure source audit (exp-001)

Author: <worker-2>, 2026-11-20. Extends `research/literature/notes/nvmolkit_source.md` (not repeated).

## Version audited — important deviation from plan
- **There is no nvMolKit v0.8.0 tag or release.** PyPI and conda-forge top out at **0.7.0**. GitHub `main`
  (commit `b1158dd`, 2026-11-16, `pyproject.toml: version = "0.8.0"`) is an unreleased dev tree.
- Audited `main@b1158dd`. `git diff v0.7.0 HEAD -- src/substruct src/subgraph` touches 7 files, +57/−71
  lines (`warp_reduce.cuh`, `graph_labeler.cuh`, `molecules.cpp` (13 lines), `pattern_screen.{cu,h}`,
  `substruct_kernels.cu` (9), `substruct_search.cu` (16: `uniquify` + `maxMatches` interplay only)).
  **Every conclusion below holds for v0.7.0 too**; the installable baseline is v0.7.0.
- Paths below are relative to `src/substruct/` unless noted. Line numbers are at `b1158dd`.

## (a) Is any work shared across queries? — Essentially no.
| Candidate | Shared? | Evidence |
|---|---|---|
| Target load | **No.** One block (GSI) / one warp (DFS) per (target,query) pair; target atoms and bonds are re-read from global and copied to shared memory in every pair. | `substruct_kernels.cu:332-380` (`substructMatchKernelT`, `blockIdx.x -> pairIndices[launchIdx]`; `targetIdx = pair / numQueries`); DFS `:659-710` (`launchIdx = blockIdx.x*kWarpsPerBlock + warp`). |
| Label matrix (atom predicate × target atom) | **No.** Computed per pair by a separate kernel, written to global memory, re-read by the match kernel. A predicate occurring in 1000 queries is evaluated 1000×. | `labelMatrixKernelT` `substruct_kernels.cu:215-246` (one block per pair); `graph_labeler.cuh:63-110` `populateLabelMatrix`. |
| Query atom order / search prefix | **No sharing.** Search order is the identity over query atoms; no trie/prefix merging; "most-constrained-first" is a TODO. | `substruct_dfs.cuh:26`, `:47`, `:166`. |
| Bond-class adjacency tables | Per pair only. They are shared among the edges of *one* query, not across queries. | `subgraph/class_adjacency.cuh:55-90`, `subgraph/candidate_tables.cuh` (back-edge table + Uniform/Dual/General classification per pair). |
| Recursive SMARTS | **Dedup within one query only**: key `depth:MolToSmarts` in a map declared *inside* the per-query loop. Identical `$()` in different queries produce separate pattern molecules and separate paint work. Paint kernels run once per (target, pattern-entry) pair. | `recursive_preprocessor.cu:49-58` (map inside `for queryIdx`), `:123-150` (`perQueryPatterns`), `:159-180` (`allQueriesPatternsAtDepth` = concatenation); paint kernels `substruct_kernels.cu:259-330`, `:514-650`, DFS `:718-775`. |
| Pattern table / device data | The *table* is built once and shared across mini-batches (read-only), but this is memory reuse, not work sharing. | `recursive_preprocessor.h:75-91`. |
| Result for a (target, query) pair across calls | No cross-call cache. | `SubstructLibrary` keeps packed targets + fingerprints, nothing else. |

**D1 verdict:** no cross-query sharing of prefixes, predicates, targets or recursive environments exists in
the kernels. The only cross-query-adjacent feature is the library's fingerprint prescreen (c), which is
per query vs the stored target set, not shared among queries.

## (b) Scheduling and batching
- **Pair space** = `numTargets × numQueries`, enumerated target-major: `pair = target*numQueries + query`
  (`minibatch_planner.cpp:96-111`). So consecutive pairs in a mini-batch share a target but have different queries,
  yet nothing exploits it (each pair reloads the target).
- **`SubstructSearchConfig.batchSize` is a number of PAIRS (default 1024), not targets**
  (`substruct_results.h:33`). `targetsPerBatch = max(1, batchSize / numQueries)` (`substruct_search.cu:723`).
  **With ~1.5k queries and the default 1024, each mini-batch holds ONE target** (`batchSize` < M). The plan's
  "target batch size ∈ {10k, 50k, 250k}" for N-batch must therefore be read as `batchSize` in pairs
  (suggest {1024, 16k, 128k, 1M}, i.e. 1 to ~700 targets per mini-batch); memory per mini-batch scales with it
  (`estimateSubstructSearchWorkspaceBytes` `substruct_search.cu:1481-1492`: ≈ batchSize × (2048+2·2048·64·1.5) B per executor).
- Per mini-batch pipeline: host prep (`prepareMiniBatch`, builds pair index lists + per-pair match-offset capacity,
  `minibatch_planner.cpp:90-125`) → pinned H2D → label-matrix kernel → recursive paint kernels by depth (events
  between depths, `substruct_search.cu:338-358`) → match kernel → D2H counts → host accumulate
  (`substruct_search_internal.cpp:321-345`). Several worker threads × executors per runner (default 4 workers,
  3 executors for one runner; `substruct_search.cu:1478`) overlap CPU prep and GPU work.
- Backend: GSI = block-per-pair (BFS queue with overflow buffers); DFS = warp-per-pair, 8 warps/block
  (`substruct_kernels.cu:1165-1200`, `:1314-1350`). Kernel template picked per mini-batch from max target/query
  atoms (T∈{32,64,128}×Q∈{16,32,64}×B∈{4,6,8}).
- **Has-match mode** = `maxMatches=1` run through the *same* matching pipeline
  (`substruct_search.cu:1353-1385`): per-pair early exit at the first embedding (`substruct_dfs.cuh:356`, `maxMatchesToFind`);
  the output is still the generic sparse `SubstructSearchResults` map converted to a bool matrix on the host
  (`:1380-1386`). There is **no specialised has-match kernel**, and the result type
  `HasSubstructMatchResults` is dense (`numTargets*numQueries` flags): an E3 run on full ChEMBL × ~1.5k patterns
  = 3.6 GB per call → **must chunk targets** (plan already says so).
- Raw API loads/packs targets per call (`buildTargetBatchParallelInto`, `substruct_search.cu:~930`); the
  *persistent* API (`makePersistentDeviceTargets`, `:1370`) packs once but accepts **one query per call**.

## (c) What does the SubstructLibrary prescreen filter on?
- `SubstructLibrary(config, usePatternFingerprints=true)` (`substruct_library.h:35`). Each target gets RDKit's
  `PatternFingerprintMol` (2048 bits) at `addMols` (`substruct_library.cpp:230-253`), transposed into per-bit bitmaps
  over targets ("bit slices") (`pattern_screen.h:30-45`, `substruct_library.cpp:475-478`).
- Per query: compute the query's pattern fingerprint, order its bits rarest-first, AND the bit slices on GPU
  (`pattern_screen.cu:23`, `:153`), plus a **target-atom-count ≥ query-atom-count** test
  (`pattern_screen.h:75-79`). Survivor indices come back to the host, and only those go through the GSI/DFS search
  as `candidateTargetIndices` (`substruct_library.cpp:660-700`, `substruct_search.cu:1409`).
  Result is exact ("never changes results"). Molecules whose fingerprint failed or that go to RDKit are checked on
  the CPU with `AllProbeBitsMatch` (`:640-650`).
- **Queries with recursive SMARTS bypass the screen** (`substruct_search.cu:1249-1253`: selection dropped when any
  query has patterns), so the union catalog's recursive entries (many in CHEMBL_* and PAINS) get no screen benefit.
  Screening is **per query, sequential API** (`getMatches/hasMatch` take one query); queries may run concurrently up
  to `maxConcurrentQueries()` (GPU-memory-limited, `substruct_library.h:63`) — E3 must drive it with a thread pool
  or it will be latency-bound (M × per-query launch+sync overhead).
- Fingerprint is RDKit's pattern fingerprint, which has weak selectivity for SMARTS with query atoms
  (OR/NOT/generic atoms contribute few bits) — expected low prune rate for PAINS/Brenk-style patterns; E3 should
  report survivors/target per pattern to measure this.

## (d) RDKit-fallback triggers and rejections
**Falls back to RDKit CPU** (still correct; counted as fallback):
1. Target atoms > 128 (`kMaxTargetAtoms`, `substruct_constants.h`; `substruct_search.cu:907`) — whole target × all queries.
2. `requiresRDKitFallback(target)` (`molecules.cpp:2251-2297`): any atom degree > 8; isotope > 255; atom ring
   count > 15; implicit H > 15; bond type other than single/double/triple/aromatic; ring-bond count > 15;
   heteroatom-neighbor count > 15.
3. Output overflow / partial-match overflow in a pair (`substruct_search_internal.cpp:333-340`; GSI queue overflow
   buffers `kOverflowEntriesPerBuffer=2048`) — per pair.
4. Queries whose recursive nesting depth ≥ `kMaxSmartsNestingDepth` (4) → all pairs of that query
   (`substruct_search.cu:1209-1212`, `:1263`).
- Fallback matcher: `RDKit::SubstructMatch` with `uniquify=false, useChirality=false, useQueryQueryMatches=false`
  (`substruct_search_internal.cpp:141-146`), run opportunistically on the preprocessing CPU threads.
- **Persistent targets (and so SubstructLibrary GPU path) reject** targets needing fallback with
  `invalid_argument` (`substruct_search.cu:1394-1399`); the library instead keeps them in `rdkitIds_` and matches
  them with RDKit (`substruct_library.cpp:59-61`, `:640-650`). Fallback share therefore shows up as CPU time in
  the library path.

**Throws for a query (excluded from nvMolKit runs, count toward D3)** (`molecules.cpp`):
- > 64 query atoms (`:1601`, `:1681`); disconnected / fragment query (`:1608`, `:1688`);
- ring-bond `@` primitive (`:505`), unsaturated `$`-like `AtomUnsaturated` (`:508`), chirality (`:511`, `:1265`),
  XOR (`:1122`), unknown atom query (`:517`);
- boolean expression needing > `kMaxBoolScratchSize` scratch (`:1648`, `:1728`);
- > 32 recursive patterns in a query (`:1134`, `:1821`, `:1981`);
- count values beyond 4-bit fields: ring-bond count, implicit H, hetero-neighbor count, isotope > 255 (`:984-1018`);
- unsupported bond type in a query (`:298`); degree > 8 in a query atom (`:1591`).

## Implications for exp-001 (for <worker-P>)
1. **Baseline version:** use pip/conda **0.7.0**; optionally main@b1158dd built from source (numerically same
   algorithms). Plan wording "0.8.0" is not satisfiable as a release.
2. **N-batch** axis: `batchSize` is in pairs; default 1024 ⇒ 1 target/mini-batch at M≈1.5k. Sweep pairs.
3. **N3/N4 (library) semantics:** one query per call; per-query overhead × M. Expect it to be latency-bound
   unless concurrent queries are used; recursive queries skip the screen.
4. **H1 headroom (D2):** has-match runs the full label-matrix kernel + (recursive paint) + match kernel as separate
   launches with global-memory round trips per pair — substantial redundant work exists in principle for Tier C,
   but only nsys (E5) can say what fraction of wall time it is.
5. Dense `HasSubstructMatchResults` ⇒ must chunk targets (≈ 1.5k × chunk bytes) in E3.
