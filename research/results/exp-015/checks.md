# exp-015 release checks (repeat after any later change of the library code)
Cleaned code, final: commit **323e059** (clarification C1, section below); first pass on 2773930. Pre-cleanup reference:
commit **bd90271** (library code equal to the gated eb1a383); last timed job refs `refs/jobrunner/jobs/exp-011-20261129-172934-h8ld` and the exp-013 job puhl.

| # | check | command (job) | result |
|---|---|---|---|
| 1 | `pytest tests/` (CPU and GPU, all markers), Python and native packer as default, incl. the byte-identity tests | `run_checks.sh bd90271` -> `run_gate.sh tests` (ilsr) | **pass**: 133 passed, 2 skipped (nvMolKit not installed), each packer |
| 2 | exactness, G (d2), CE-d2, CE-c2, 1155 union, edge100k + ChEMBL 100k vs an RDKit-pool ground truth made in the job | `gate.py digests --workloads u1155 --corpora edge,s100k` (ilsr) | **pass**: 6/6 equal |
| 3 | H6a digests, five workloads, edge100k + first ChEMBL chunk, vs X0 (7l3v) | `step0_digests.py` (Python packer); `gate.py digests ... --max-files 1` (native) (ilsr) | **pass**: 30/30 and 30/30 equal |
| 4 | packed bytes, both packers, `chembl36_sample1000.smi` and edge100k, vs the pre-cleanup build | `check4_bytes.py bd90271` (ilsr) | **pass**: all sections, routing lists and blobs identical |
| 5 | smoke timing vs pre-cleanup, one quiet job, interleaved, d2 and CE matching stage, ChEMBL 100k and one 250k chunk, 1 + 5 | `run_smoke.sh bd90271` (cojn) | **pass** (table below) |
| 6 | unsupported W / warps raise | `tests/gpu/test_unsupported_launch.py` (20 cases, in check 1) | **pass** |
| 7 | fresh clone, new env from `environment.yml`, CMake build and `pip install .` with CUDA, quick paths | `run_clean_build.sh` (xbx3; commit 960fc56) | **pass**: quickstart cpu-d2 and gpu-d2 0 FP / 0 FN; `repro/make_figures.py` ran |

Additional evidence (not a plan check): the PTX of the CUDA matcher is identical to bd90271's after the split, the global removal, the new error and the
formatting (`ptx_compare.sh`; 136 entry points; run by hand, no job); `format_check.py` shows the formatting commit changed layout only.

## Check 5 numbers (job exp-015-20261129-221012-cojn; median matching-stage seconds of 5 timed repeats; limit +-6%)
| data | arm | pre-cleanup | cleaned | difference | digests |
|---|---|---|---|---|---|
| ChEMBL 100k | G (d2) | 1.017 | 1.041 | +2.3% | equal |
| ChEMBL 100k | CE (c2) | 1.565 | 1.546 | -1.2% | equal |
| first chunk, 250k | G (d2) | 1.403 | 1.391 | -0.8% | equal |
| first chunk, 250k | CE (c2) | 3.698 | 3.742 | +1.2% | equal |

**GPU power state of this job:** high-power state (median busy power 186 W, SM clock 2130 MHz, from 14 busy samples at 1 s), not the ~55 W state of the
pre-registered sessions. The comparison is within one job only; no number here is a result.

## Re-check after clarification C1 (commit 323e059: an unknown kernel mode raises)
| # | check | job | result |
|---|---|---|---|
| 1 + 6 | `pytest tests/`, both packers (incl. 6 new unknown-mode cases) | exp-015-20261129-222755-eqep | **pass**: 139 passed, 2 skipped, each packer |
| 2 | exactness vs RDKit pool | eqep | **pass**: 6/6 |
| 3 | H6a digests, Python and native packer | eqep | **pass**: 30/30 and 30/30 |
| 4 | packed bytes vs pre-cleanup | eqep | **pass** |
| - | PTX vs bd90271 (`ptx_compare.sh`, run by hand) | - | **identical** (136 entry points) |

Check 5 not repeated (PTX identical); check 7 not repeated (no build file changed). Check 5 and 7 results above are those of the first pass.

## Clarification C2: the public copy carries the pre-cleanup library in `legacy/library-pre-cleanup/` (2026-11-30)
| C2 check | what | job | result |
|---|---|---|---|
| 1 | `diff -r` of the directory against `git archive bd90271 csrc python` (README excluded); archive SHA-256 `aeee1c85ab3f901304a632e5268bd04d9c3c987f9ca5c85803115aa13a3d87c8` | by hand, no job | **identical** (22 files) |
| 2 (release check 7) | clean build from a fresh clone of the public copy (commit c0f2ced), new env, quick paths | exp-015-20261130-134042-d88d | **pass**: quickstart cpu-d2 and gpu-d2 0 FP / 0 FN; figures written |
| 3 | `experiments/exp-007/t_pipeline.py`, d2, 100k x 1,155, in a clone of the public copy with `python/` and `csrc/` symlinked to the legacy directory, empty library cache | exp-015-20261130-134041-1ib4 | **pass**: library imported from the legacy directory; 115,500,000 pairs, 640,645 hits, 0 FP / 0 FN |
| 4 | release inventory updated (`release/INVENTORY.md`, `make_inventory.py` rule; the inventory tool belongs to an earlier restructuring step and was not re-run) | - | done |

