# exp-015: code cleanup after all timing (<worker-1>, 2026-11-29): **all seven release checks pass**
No research claim. Cited job ids keep pointing at pre-cleanup snapshots; the release code is the cleaned code on branch `exp-010-apps`.

## Step 0 (`audit.md`)
No cited run used the old silent fallback of `launch_match`. Pre-cleanup reference commit bd90271.

## Changes (one commit per item)
| item | commit | what changed |
|---|---|---|
| 1 split | 214277f | `csrc/cuda/arm_a.cu` -> `matcher.cu` (host API, pool, launch) + `kernel_{common,pair,warp,bitmatrix,trie}.cuh`, one translation unit; two mislabelled section comments corrected; the JIT cache key of `_native.py` now covers the headers |
| 3 globals | 8b5e3a2 | `g_mode`, `g_warps`, `cs_set_mode`, `cs_set_warps` removed; `gpu.match` / `match_coo` (and `pipeline.run`) take `mode=1, warps=4` (the old initial values) per call; `Matcher` passes 6, 8 as before |
| 4 raise | b7a0182 | unsupported warps or word width: error (`RuntimeError`, message on stderr); new `tests/gpu/test_unsupported_launch.py` |
| 5 versions | 0f9e8ff | `pyproject.toml`: Python >=3.13,<3.15, NumPy 2.5.x, rdkit 2026.3.6, pytest 9.2; unused `cuda` (cupy) extra removed |
| 2 format | 2773930 | `.clang-format` (19.1.7) applied to `csrc/` |
| 4 (C1) | 323e059 | an unknown kernel mode number raises too (host-side check; audit: no cited run requested one) |

## Checks
**Final code: 323e059.** After clarification C1 checks 1-4, 6 passed again (job exp-015-20261129-222755-eqep) and the GPU PTX is still identical to bd90271.
See `checks.md` (jobs exp-015-20261129-214229-ilsr, -221012-cojn, -221042-xbx3). Check 5: matching-stage medians within -1.2% to +2.3% of the pre-cleanup
code, digests equal; GPU in the high-power state.

## Clarification C2
The public copy ships the unmodified pre-cleanup library in `legacy/library-pre-cleanup/`; its checks passed (`checks.md`; jobs exp-015-20261130-134041-1ib4, -134042-d88d).

## For the paper / release
Reproducibility text: the release is the cleaned code; the cited job ids are pre-cleanup snapshots; equivalence was checked by items 1-5 (smoke timing job
exp-015-20261129-221012-cojn) with identical GPU PTX.

## Limits and open points
- API change for direct users of the low-level wrapper: the setter calls are gone; a caller of `gpu.match` that relied on an earlier setter now gets mode 1 / 4 warps unless it passes them.
- Research scripts under `experiments/` that call `cs_set_mode` / `cs_set_warps` (incl. the exp-008 cloud bundle scripts and its builder when run on the new tree) no longer run on the cleaned code; run them from their job snapshots, or build the exp-008 bundle from bd90271.
- The library name `arm_a` (`libarm_a.so`, `CUDA_SMARTS_ARM_A_LIB`) is kept: renaming it would be an API change.
- The exp-008 cloud bundle is built from bd90271 (clarification C1). exp-016 was skipped, so no cited job runs on the cleaned code.
- Python 3.10-3.12 can no longer install the package (they were never tested). `release/`, `docs/` and `experiments/` still name `arm_a.cu` where they record history.
- `repro/check_paper_numbers.py` was not run (not among the checks).
