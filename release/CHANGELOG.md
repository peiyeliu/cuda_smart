# Changelog

## 0.2.0 (2026-12-22)

Correctness fix, restructured sources, native fallback and the cloud benchmark suite behind the paper. Details: `release/RELEASE_NOTES_v0.2.0.md`.

### Fixed
- **Count filter (GPU modes 3 and 9):** with a very small step budget, an environment search that ran out of budget could make the filter drop a pair without an escape to RDKit (v0.1.0). Now every supported pattern of the molecule escapes. The public `Matcher` of v0.1.0 (default arm `trie`, mode 6) was not affected, and no published number is known to be affected. Regression test: `tests/gpu/test_low_budget.py`.

### Added
- Native C++/OpenMP fallback for the pairs RDKit must answer, also for packed input; `Matcher(fallback="native"|"python")`.
- One core budget (CPU affinity and container quota) as the default for processes and threads.
- CPU-engine hit decoding on OpenMP threads (`cpu.decode`, `cpu.decode_dense`).
- Selectable GPU arms (`gpu_arm=`), `max_atoms=128`, molecules up to 1,024 atoms on the GPU (`oversized="gpu"`), a streaming result sink, `kernel_variant="final"|"base"` for the per-pair arms.
- `cs_last_error()` in the C interface; CUDA failures raise Python errors with a message.
- The cloud benchmark suite (`experiments/runpod_suite/`), dataset splits and checksums, the sanitized result records of the paper (`results/`), `EXPERIMENTS.md` (result label to record, procedure and pinned commit) and the per-ID procedures (`experiments/*/PROCEDURE.md`).
- Python 3.12 and 3.14 support (tested 3.12.16, 3.13.18, 3.14.10).

### Changed
- Sources restructured under `csrc/` (`common/`, `cpu/`, `cuda/{kernels,host,internal,include}`); library names, public C symbols and modes unchanged.
- Arms `perpair` and `perpair0` use the final kernel (shared position counter) by default; hits and escapes are identical. No default arm of the public API changes.
- `docs/smarts_coverage.md` and `docs/algorithm.md` rewritten; `docs/DESIGN.md` marked historical.
- The `legacy/` snapshot and the experiments of the first release are not in this tree (tag `v0.1.0` only).

## 0.1.0 (2026-11-30)

First public release: CPU (C++/OpenMP) and CUDA engines for exact batched SMARTS has-match against RDKit, Python API, adapters for common alert-filter pipelines, research record of the first study.
Known defect: count-filter modes 3 and 9 at very small step budgets (fixed in 0.2.0, see above).
