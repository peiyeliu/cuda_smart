# API

Has-match only: for each molecule, which patterns have at least one match, equal to RDKit's `Mol.HasSubstructMatch(query)` with default
parameters (chirality is ignored, as in RDKit's default). No match atom indices, no match counts.

```python
import cuda_smarts as cs

hits = cs.match(["CCO", "c1ccccc1O"], ["[OX2H]", "c1ccccc1"])                  # bool array [n_mols, n_patterns], CPU engine
hits = cs.match(smiles, smarts, backend="cuda")                                # CUDA kernels
keep = cs.filter(smiles, alert_smarts, backend="cuda")                         # bool [n_mols]: True = matches no pattern

with cs.Matcher(smarts, backend="cuda") as m:                                  # compile once, match many times
    for matrix in m.match_stream(chunks):                                      # chunks: iterable of lists of molecules
        ...
    corpus = m.pack(smiles)                                                    # warm mode: parse and pack once
    cs.save(corpus, "corpus_dir")
    hits = m.match(cs.load("corpus_dir"))
    m.match(corpus, sink=lambda rows, cols: ...)                               # large corpora: hits as sorted (row, col) blocks, no dense matrix
```

## Functions

| call | returns |
|---|---|
| `match(mols_or_smiles, patterns, backend="cpu", **options)` | bool array `[N, M]` |
| `filter(mols_or_smiles, patterns, backend="cpu", **options)` | bool array `[N]`, `True` where no pattern matches |
| `pack(mols_or_smiles, procs=None, mol_fn=None, invalid="raise")` | `PackedCorpus` (independent of any pattern list) |
| `save(corpus, path)` / `load(path)` | write / memory-map a corpus directory; `load` refuses a corpus packed with another RDKit version |
| `Matcher(patterns, backend="cpu", **options)` | `.match(x, sink=None)`, `.match_stream(chunks)`, `.pack(x)`, `.info()`, `.stats`, `.reset_stats()`, `.close()` |

`mols_or_smiles` is a sequence of SMILES strings and/or RDKit `Mol` objects (or, for `match` and `filter`, a `PackedCorpus`).
Mol objects must be sanitized (property cache and ring information present). `patterns` is a sequence of SMARTS strings. Rows and columns
keep the input order.

## Options

| option | default | meaning |
|---|---|---|
| `procs` | all cores, at most 32 | worker processes (fork). `<= 1`: everything in the calling process. Inputs of at most 2,000 molecules are always processed in process by `match` |
| `mol_fn` | `Chem.MolFromSmiles` | SMILES to `Mol`, run in the workers: use it to reproduce another library's molecule preparation |
| `invalid` | `"raise"` | `"false"`: an unparsable molecule (or `None`) gives an all-`False` row and is counted; `filter` reports it as not passing |
| `task_size` | from the input size | molecules per worker task |
| `extra_fn` | `None` | `Mol` to a tuple of numbers, run in the workers: `match_stream(..., with_extra=True)` yields `(matrix, extras)`; `pack` stores `corpus.extra` |
| `freq` | `None` | `{predicate SMARTS: atom frequency}`; changes search order and speed, never results |
| `cpu_arm` | `"cpu-d2"` | CPU engine arm (`"cpu-d2"` or `"cpu-c2"`) |
| `budget` | 100000 (CPU), 1000 (CUDA) | DFS step budget; a pair over budget is re-answered by RDKit |
| `packer` | `"python"` | `"native"`: C++ threads parse and pack (needs the native library, SMILES input and the default parser); the environment variable `CUDA_SMARTS_PACKER` sets the default |
| `threads`, `engine_threads` | the core budget | OpenMP threads of the native packer and of the CPU engine. The core budget is the smaller of the CPU affinity and the container CPU quota (`cuda_smarts.fallback.core_budget()`); `procs` defaults to it too. Each pool takes the budget separately: with the CPU engine, the fallback threads run beside the engine threads |
| `mol_fn_native` | `False` | with `packer="native"`: the caller states that `mol_fn` gives the same molecule as `Chem.MolFromSmiles` |
| `extra_packed` | `None` | `(atom_off, atoms)` to tuple, equal to `extra_fn`, computed from the packed arrays on the native path |
| `fallback` | `"native"` | who answers the RDKit share and the escaped pairs: `"native"` (C++ and OpenMP, also for warm packed input) or `"python"` (RDKit process pool). `delegate` is the older name of the same option. An unreadable molecule raises an error naming it; a missing native library falls back to `"python"` with a warning |
| `delegate` | `"native"` | the older name of `fallback`; same values |
| `esc_cap`, `coo_cap` | 1,048,576, from the input | CUDA only: capacities of the escape and hit lists; a full list causes a re-launch with a larger one |
| `trace` | `False` | collect per-stage intervals (monotonic clock) in `Matcher.trace` |
| `gpu_arm` | `"trie"` | CUDA only: `"trie"` (mode 6, default), `"countfilter"` (9), `"sharedpred"` (8), `"perpair"` (10), `"trieonly"` (7), `"global"` (11), `"nodedup"` (12), `"perpair0"` (mode 0, for the experiments). A pattern the arm cannot hold (perpair: more than 64 recursive environments) is answered by RDKit. Results do not depend on the arm |
| `warps` | 8 | CUDA only: warps per block, 4, 8 or 16 |
| `oversized` | `"rdkit"` | CUDA only: molecules of 257 to 1,024 atoms: `"rdkit"`, or `"gpu"` (mode 13, a global-memory tile kernel) |
| `max_atoms` | 256 | CUDA only: 256 or 128; molecules above it go to mode 13 with `oversized="gpu"`, otherwise to RDKit |
| `kernel_variant` | `"final"` | CUDA only, arms `perpair` and `perpair0`: `"final"` lets the warps of a block fetch pattern positions from a shared counter (same hits and escapes); `"base"` keeps the fixed stride of the first version. Other arms have one version |
| `split` | `"greedy"` | CUDA only: how the catalog is cut into sub-catalogs: `"greedy"` (overlap-grouped), `"input"` (patterns in input order), `"none"` (one catalog; the `perpair` and `perpair0` arms only); `Matcher.split_info` reports the policy, the number of groups and the matrix rows |

## What goes to RDKit

The compiled path does not answer everything. The rest is answered by RDKit inside the same call, and counted in `Matcher.stats`:

- patterns the compiler rejects (chirality or bond stereo queries, some query primitives), patterns with more than 32 atoms, patterns whose
  atom expressions are too deeply nested for the engine (`Matcher.rdkit_patterns` lists them);
- molecules with more than 256 atoms (more than `max_atoms`; with `oversized="gpu"` up to 1,024 atoms go to the GPU), an isotope label above 255, or no atoms: every pattern (`stats["rdkit_mols"]`);
- (molecule, pattern) pairs that exceed the step budget (`stats["escaped_pairs"]`).

For the CUDA backend a catalog larger than one kernel pass is split into sub-catalogs (`Matcher.n_sub`; `stats["sub_catalog_passes"]`).
A full hit or escape list causes a re-launch with a larger one (`stats["relaunch_coo"]`, `stats["relaunch_esc"]`). A limit that cannot be
met raises an exception; nothing is truncated silently.

## Output through a sink

`m.match(corpus, sink=f)` (a `PackedCorpus` only) calls `f(rows, cols)` with `rows` int64 and `cols` int32 arrays, blocks sorted by (row, column), in increasing row order; the call
returns `None`. The result does not depend on the number of threads. Without a sink the dense matrix is returned (decoded by the OpenMP decoder `cuda_smarts.cpu.decode_dense`).

## Statistics

`Matcher.stats` (reset with `reset_stats()`): counts (`n_mols`, `n_invalid`, `rdkit_mols`, `rdkit_pairs`, `escaped_pairs`, `gpu_pairs`, `gpu_answered_frac`, `fallback_mols`, `fallback_pairs`), times
(`wall_s`, `loop_s`, `tail_s`, `upload_s`, `parse_s`, `pack_s`, `engine_s`, `decode_s`, `rdkit_s`, `fallback_cpu_s`, `fallback_wall_s`, `kernel_ms`, `h2d_ms`, `d2h_ms`) and the fallback description (`fallback_native`, `fallback_threads`).
`tail_s` is the time after the GPU loop that the call waited for the fallback.

## Errors

`ValueError`: invalid SMARTS, unparsable or unsanitized molecule, unknown backend. `TypeError`: wrong input types.
`RuntimeError`: no CUDA compiler or device library for `backend="cuda"`, or a kernel failure. There is no silent fallback from `"cuda"` to the CPU.

## Notes

- The CUDA backend was run only on one GPU architecture (see the README for build settings and tested platforms).
- Results are equal to the RDKit version in the environment; other RDKit versions may perceive molecules differently.
- The result of one call is dense (`N × M` booleans). For large corpora use `match_stream` and consume chunk by chunk.
- Worker processes are forked; on platforms without `fork` use `procs=1`.
