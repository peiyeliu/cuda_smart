# cuda-smarts v0.2.0: release notes

Release date: 2026-12-22 (tag and publication by the authors). This release accompanies the paper *Cross-Pattern Predicate Sharing and Bit-Parallel Subgraph Matching for Exact SMARTS Screening on CPUs and GPUs*; how to repeat each of its results: `EXPERIMENTS.md`.

## Correctness fix: the count filter could miss matches in v0.1.0 (modes 3 and 9)

**What happened.** In v0.1.0 the filtered bit-matrix kernels (research arms `+CountFilter`, GPU mode 9, and the older mode 3 with the same code) could
silently miss a match when the step budget was very small. If the search of a recursive environment (`$()`) ran out of budget, the kernel left that environment's
bit unset, the count filter then judged the pattern impossible, and the pair was dropped without being reported as an escape (so RDKit never re-checked it).

**Who was affected.**
- The public `Matcher` of v0.1.0 was **not** affected: its default GPU arm is `+Trie` (mode 6), whose trie kernels escape every pattern of a molecule when an environment overflows, and the CPU engine
  escapes the molecule before filtering. Modes 2, 8, 11, 12 and 13 run without the filter.
- Only code that launched modes 3 or 9 directly with a very small budget could miss matches. In the low-budget regression test (1,000 ChEMBL molecules x 1,155 patterns, 13 modes x 10 budgets; test `tests/gpu/test_low_budget.py`) modes 3 and 9 missed matches at budgets 1, 2, 3, 5, 10 and 20 and at no budget from 50 upwards; no other mode missed anywhere. On v0.1.0, 12 of the 130 cells (mode x budget) of that test failed (modes 3 and 9 at the six budgets named); after the fix, none fails and no cell has a silent miss or a false positive.
- **No published number is known to be affected.** Every archived mode 9 run behind the v0.1.0 paper used a budget of 100 or more, and the runs behind paper numbers compared their hits with RDKit ground truth with no difference. The runs that had no comparison were repeated with the v0.1.0 kernels at budget 300 and 8 warps, on 100,000 ChEMBL molecules and on all of ChEMBL against 1,155 and 1,127 patterns, and on Ehrlich–Rarey against 616 patterns: no silent miss and no false positive in any of them, and the 73.7% statistic of the v0.1.0 paper was reproduced with no escapes.

**The fix (v0.2.0).** When an environment search overflows, the filter no longer rejects patterns of that molecule: every supported pattern of the molecule escapes to the fallback. Only modes 3 and 9 change machine code;
the other kernels are byte-identical to v0.1.0 (checked per kernel). A regression test runs all GPU modes and the CPU arms at budgets 1 to 1,000 against RDKit. The fix sends more pairs to the RDKit fallback at small budgets (3 to 5 times more at budget 300 on ChEMBL); this costs fallback time, not exactness.

## New in v0.2.0
- Restructured C++/CUDA sources under `csrc/` (`common/`, `cpu/`, `cuda/{kernels,host,internal,include}`); library names, public C symbols and modes are unchanged, `cs_last_error()` is new, and CUDA failures raise Python errors with a message instead of aborting the process. A zero-regression gate (per-kernel resources and machine code, launch parameters, output digests of all modes, a 100,000-molecule ground-truth comparison and paired timing) passed before the restructured sources were adopted.
- Native fallback: the (molecule, pattern) pairs that RDKit must answer run in C++ on OpenMP threads, also for warm (packed) input; `Matcher(..., fallback="native" | "python")` chooses who answers them (`delegate=` is the older alias). Unreadable molecules raise an error naming the molecule.
- One core budget (`core_budget()`: CPU affinity and container CPU quota) is the default for `procs` and for every thread count, each pool separately (with the CPU engine, the fallback threads run beside the engine threads).
- CPU-engine decoding of hit bits runs on OpenMP threads (`cpu.decode`, `cpu.decode_dense`); the result does not depend on the thread count.
- **Behaviour change for users who set nothing:** none of the default arms (`gpu_arm="trie"`, mode 6) changes. Only the arms `perpair` and `perpair0` (arms of the study, not defaults) now use the final kernel by default: the warps of a block fetch pattern positions from a shared counter (T3). Hits and escapes are identical. `kernel_variant="base"` selects the kernels of the first version. Every other arm, and mode 13, has one version, byte-identical to v0.1.0 (checked per kernel).
- Selectable GPU arms (`gpu_arm=`: `trie` (default), `countfilter`, `sharedpred`, `perpair`, `trieonly` and the controls), a 128-atom limit (`max_atoms=128`), molecules of up to 1,024 atoms on the GPU (`oversized="gpu"`, mode 13) and a streaming result sink (`Matcher.match(mols, sink=...)`).
- `docs/smarts_coverage.md` rewritten from the compiler's actual behaviour, with tests; `docs/algorithm.md` rewritten; `docs/DESIGN.md` marked historical.
- Python 3.12 is supported (full test suite passed on 3.12.16); Python 3.11 is not possible with the pinned NumPy 2.5.

## Where the paper's numbers come from
Every number of the paper comes from this code: the engine sources (`csrc/`, `python/`, `CMakeLists.txt`) of this release are identical to those of the commit `d7b4bb70` (release candidate rc4) that produced them, apart from the version strings, docstrings and source layout. The timed runs ran on RunPod Linux hosts (NVIDIA H100 SXM, A100 SXM 80 GB, RTX 4090), not under WSL2, and no number depends on data of the v0.1.0 research tree. The records are in `results/`, and `EXPERIMENTS.md` maps each result group to its record, procedure and pinned commit.

Some of the paper's timings are a deviation from the experiment plan: the container throttled the CPU in those cells and the planned reruns with fewer threads were not made. This concerns all nvMolKit timings (the 17x to 26x), our CPU engine on ChEMBL (the 3.8x and 3.4x), the cold-start cells and one RTX 4090 repeat at 7,605 patterns; the answers are not affected. The plan's rule covers the whole cell, so the other arms of these cells were to be rerun as well; their own runs stayed within the limit. The ratio over our CPU engine rests on the ZINC20 cell (3.9x). Details: `README.md` and `results/README.md`.

## Compatibility
Existing results are unchanged for the default `+Trie` arm and the default CPU arm. Python defaults keep their results.

Tested Python versions: 3.12, 3.13 and 3.14 (NumPy 2.5, RDKit 2026.03.6); CUDA builds need `nvcc >= 12.8`. Not part of this release: the `legacy/` snapshot and the research drivers of the first release (tag `v0.1.0`).
