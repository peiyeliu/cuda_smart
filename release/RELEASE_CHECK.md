# Release check (exp-006 P12) — CPU side by <worker-1>, GPU side by <worker-2> (details: research/results/exp-006/summary_gpu.md)

**Historical record** of the checks of an earlier step of the code. Some files it names (a manuscript, a figure and number-check bundle, planning documents) are not part of this repository; the figure script is now `repro/figures/make_figures.py`.

Fresh clone of branch `release-prep` (HEAD at check time: see `git log`), fresh conda env from `environment-cpu.yml` (solved and installed from scratch, python 3.14.10, RDKit 2026.03.6).

| Rule | Result | Evidence |
|---|---|---|
| 1 Fresh-clone install (CPU env) | PASS | `conda env create -f environment-cpu.yml`; `pip install . --no-deps --no-build-isolation` (CMake build, wheel contains `_libs/libcpu_engine.so`); no other steps. Full `environment.yml` / baselines: conda solve dry-run OK, GPU install check = <worker-2> |
| 2 Quickstart (CPU) | PASS | `scripts/quickstart_er.py`: 6,597,667 hits, FP 0 / FN 0; engine 0.62 s, RDKit fallback 7.2 s, GT 21.6 s; whole script ≈ 1 min incl. download (limit 15 min) |
| 3 Tests | PASS (CPU + GPU) | 31 passed in 11 s against the *installed* package (`-o pythonpath=`); CI steps (install + `pytest tests/cpu`) are exactly what was run. GPU/slow/baseline: `pytest -m "gpu or slow or baseline"` 29 passed (80 s) locally with the CUDA library and nvMolKit 0.7.0 (<worker-2>) |
| 4 Multi-arch | PASS | sm_80/90/120 all compile (112 kernel instantiations each); 20 of 102 launch configurations exceed an arch's dynamic-smem opt-in limit, listed in `release/multiarch/multiarch.md`; the launcher raises `RuntimeError` instead of a wrong answer. sm_80/sm_90 never executed |
| 6 Hygiene | PARTIAL | no `/tmp` builds (cache dir `~/.cache/cuda_smarts`), no ZINC data; hard-coded `<home>` paths remain only in `experiments/` (research record, byte-identical; 26 files). Tracked files >3 MB under `research/results/exp-005/*/worktree-outputs/data/er/` were untracked on the branch (history still contains them; author decides, see HUMAN_DECISIONS). `src/cspk/__init__.py` stays as a documented import alias for `experiments/` (legacy module name). Licence notes for E&R/ChEMBL are in README and `data/scripts/README.md` |
| 7 Equivalence (seed-0 100k × 1155) | PASS (±10% on most arms) | **CPU** (job exp-006-20261123-081258-dzvw, packaged engine, 22 threads, 1+5): cpu-d2 and cpu-c2, portable and `-march=native` builds: hit set identical to RDKit ground truth R3_full on 99,871 packed molecules (638,618 hits, 0 FP / 0 FN, 0 escapes); engine time cpu-d2 1.21 s (portable) / 1.25 s (native) vs 1.16 s archived (F2): +4% / +7%, within ±10%. **GPU** (job exp-006-20261123-080800-lyzb): 0/0, 640,645 hits for every arm; wall within ±10% for a0@128, c2, d2; a0 (−11%) and b2 (−18%) faster than the archived session, so outside the band in the favourable direction (different session, not a new result) |

Final fresh-clone re-check on HEAD b722872 (new env, install, 31 CPU tests, quickstart 6,597,667 hits 0/0): PASS.

## Rule 7: what exactly each run compared (reconciliation of 638,618 vs 640,645)
Both runs: seed-0 100k sample (`subsample100k_idx.npy`), all 1,155 patterns (catalog_v2, all compiled), ground truth `data/chembl36/gt/R3_full.npz` (RDKit HasSubstructMatch). The GT has 640,645 hits on the 100,000 molecules.
- **CPU run (<worker-1>)** times and checks the engine alone, on the 99,871 molecules that fit the packed formats (<=256 atoms; `packed256_100k`): 638,618 hits, 0 FP/0 FN. Step-budget escapes (0 here) are taken from RDKit. The 129 molecules >256 atoms are not part of the engine and not in this count.
- **GPU run (<worker-2>)** is the full matching-stage pipeline (H1 settings), which includes the RDKit fallback for those 129 molecules: 640,645 hits = the GT total.
- Difference 640,645 - 638,618 = **2,027 = exactly the GT hits of the 129 unpacked molecules** (verified from R3_full.npz and the packed chunks' mol_gid). No inconsistency; the CPU rule-7 number is engine-only (its RDKit tail is the same fallback the paper reports separately).


## GPU fresh-clone check (<worker-2>, merged verbatim from RELEASE_CHECK_gpu.md)
# Release check — GPU fresh-clone part (<worker-2>)
Fresh `git clone -b release-prep` at 28110e2; fresh conda env from `environment.yml` (solved from scratch, nvcc 12.9.86); `WITH_CUDA=1 CMAKE_ARGS="-DCMAKE_CUDA_ARCHITECTURES=120" pip install . --no-deps --no-build-isolation` → wheel contains `_libs/libcpu_engine.so` and `_libs/libarm_a.so`. Hardware RTX 5090 Laptop (sm_120).
| rule | result | evidence |
|---|---|---|
| 1 install (CUDA env) | PASS | no steps beyond README Install |
| 2 quickstart GPU | PASS | `python scripts/quickstart_er.py --engine gpu-d2`: 6,597,667 hits, FP 0 / FN 0; ≈80 s wall incl. pinned download and RDKit ground truth (limit 15 min) |
| 3 GPU tests | PASS | installed package (`-o pythonpath=`), `pytest -m "gpu or slow" tests`: 24 passed, 5 skipped (nvMolKit not in this env; E&R data not in the clone). In the dev env with nvMolKit 0.7.0 and E&R data: 29 passed |
| 4 multi-arch | PASS | release/multiarch (sm_80/90/120 compile; exceeding configs listed; guarded by RuntimeError, tested) |
| 7 GPU equivalence | PASS (see RELEASE_CHECK.md) | job exp-006-20261123-080800-lyzb |

## Re-check after merging exp-007 into release-prep (local fast-forward; <worker-1>, CPU side)
`release-prep` was an ancestor of `exp-007` (66 commits behind: silent-cap fixes, escape relaunch, `split.py`, modes 12/13, GPU tests, exp-007 results); merged by fast-forward (`git log release-prep..exp-007` = 66 before, 0 after), then 2 follow-up commits on the release branch. Check on a **fresh clone of commit 454276e** (new env from `environment-cpu.yml`):
| item | result |
|---|---|
| install | PASS (`pip install .` → cuda-smarts 0.0.1) |
| CPU tests | PASS, 31 passed (against the installed package) |
| quickstart (E&R, cpu-d2) | PASS: 6,597,667 hits, 0 FP / 0 FN |
| hygiene | no tracked file > 5 MB (largest 2.6 MB); CDK-derived pattern lists (`pool.tsv`, `drops.tsv`, `catalog_K*.smarts`) untracked + gitignored, rebuilt by `experiments/exp-007/build_catalogs.py` (same SHA-256 verified); exp-007 data (GT matrices ≈ 6 GB, raw CDK files) not tracked; README limitations list the silent caps |
| GPU fresh-clone/tests on the merged HEAD | PASS, see section "GPU part on HEAD 9c3deb0" below (<worker-2>) |

## GPU part on HEAD 9c3deb0 (<worker-2>, fresh clone of `release-prep`, local)
Fresh `git clone -b release-prep` (9c3deb0); conda env from `environment.yml`; `WITH_CUDA=1 CMAKE_ARGS="-DCMAKE_CUDA_ARCHITECTURES=120" pip install . --no-deps --no-build-isolation` → wheel contains `_libs/libarm_a.so` and `libcpu_engine.so`. RTX 5090 Laptop (sm_120), nvcc 12.9. Run directly in the clone (a `jobrunner job` runs the main checkout, not the clone).
| check | result |
|---|---|
| GPU/slow tests on the installed package (`pytest -o pythonpath= -m "gpu or slow" tests`) | **PASS: 36 passed, 5 skipped** in 19.5 s — includes mode 12 (b2-nodedup-sl), mode 13 (b2-big up to 900 atoms), split catalogs (naive/grouped), escape-list re-launch, smem guard, 1k × 1155 and the full-catalog tests; the 5 skips are nvMolKit-dependent baseline tests (not in this env) and the E&R-slice tests (data not downloaded in a clone). Nothing needing the untracked CDK pool was selected (no failure) |
| `scripts/quickstart_er.py --engine gpu-d2` | **PASS: 6,597,667 hits, FP 0 / FN 0**, engine 1.6 s, RDKit fallback 10.4 s, RDKit ground truth 23.0 s (16 processes; total about a minute, not separately timed) |
| multi-arch compile (`tools/multiarch_check.py`, nvcc 12.9) | **PASS**: sm_80 / sm_90 / sm_120 all compile, 136 kernel instantiations (modes 12, 13 added); 20 of 102 launch configurations exceed an arch's dynamic-shared-memory limit and are guarded by the launcher error; outputs refreshed in `release/multiarch/` |
| 14 nvMolKit reproducers (`repro/nvmolkit/run_all.py`, nvMolKit 0.7.0 env) | **PASS: 14/14 match `expected/`** |
Not run on non-sm_120 hardware (compile-checked only); no new experiments.

## Re-check after adding the application-study code (review-5 B1; <worker-1>, 2026-11-28)
`release-prep` received from `exp-010-apps` (selected paths, not a branch merge): `python/cuda_smarts/{api.py,gpu.py,__init__.py}`, `tests/`,
`experiments/exp-010/` (adapters, drivers, fetch scripts, SHA-256 files), README (sections "Python API" and "Application study"),
`.gitignore`, `research/plans/exp-010*.md` and the result tables / raw rows in `research/results/exp-010/`. **Not** carried over: `paper/`
(unchanged on this branch), job `arm_logs/` and `logs/`, `*.smi` inputs, `upstream_drafts.md`.

Check on a **fresh clone of commit 1910550** with new environments created from the clone's files only (`PYTHONNOUSERSITE=1`):

| item | result |
|---|---|
| rule 1, CPU install | PASS: `environment-cpu.yml`; `pip install . --no-deps --no-build-isolation`; `_libs/libcpu_engine.so` |
| rule 3, CPU tests | **PASS: 39 passed**, 56 deselected (gpu/slow/baseline), installed package (`-o pythonpath=`), incl. the new `tests/cpu/test_api.py` |
| rule 1, CUDA install | PASS: `environment.yml`; `WITH_CUDA=1` build for sm_120; `_libs/libarm_a.so` and `libcpu_engine.so` |
| rule 3, GPU tests | **PASS: 48 passed, 8 skipped**, 39 deselected (`-m "gpu or slow"`, installed package), incl. `test_api_gpu.py` and the pattern-set limit tests of `test_exp010_limits.py`. Skipped for absent data/tools: 2 nvMolKit, 3 E&R data, 3 `test_exp010_limits.py` cases that need the ChEMBL chunks (these 3 ran on the paper machine before the exp-010 gates, not in this check) |
| application-study environment | first attempt **FAILED**: `requirements.txt` lacked `mordredcommunity` and `huggingface_hub` (skfp is installed with `--no-deps`). Fixed in 1910550; a second new environment then built from the file. `pip check` reports only the known skfp `rdkit<=2026.3.5` bound |
| pattern fetch | PASS: `fetch_patterns.py --check`, all sets equal `patterns.sha256.json` |
| `adapters_smoke.py 1000` | **PASS**: library vs CPU and CUDA adapters on the 1,000 test molecules, 5 workloads, 0 differences, equal digests, incl. rd_filters warm mode; native libraries built from the clone into an empty cache |
| hygiene | no tracked file > 5 MB; no pattern file, corpus or third-party (LGPL) code added (`fetch_talus.py` only downloads); no hard-coded home paths in `python/`, `csrc/`, `tests/`, `src/`; they remain in 7 research drivers of `experiments/exp-010/` (`SUBMIT.md`, `harness_session.py`, `run_gate_pee.sh`, `run_session.sh`, `step0_tune.sh`, `x0_gate.py`, `x6_sklearn.py`), which need the paper machine's runner and data |

GPU part: job `exp-006-20261128-061115-55nh` (`research/results/exp-006/<job>/`: script, log, manifest). The job runner's code snapshot is the
main checkout; the code under test is the clone named above (printed first in the log). Quickstart, multi-arch and equivalence (rules 2, 4,
7) were not repeated: `csrc/` is unchanged since the previous check. `python/cuda_smarts/gpu.py` did change (launch counters, errors on a
still-full output list); it is covered by the GPU tests above.

## Application-study figure script (2026-11-28)
`paper/figures/make_figures.py` updated to the version of `exp-010-apps` (adds Fig. "fig_app", sec:app; inputs
`research/results/exp-010/figures/{stage_bars,breakeven_N,breakeven_M}.csv`, already on this branch). Checked in a fresh clone with the CPU
environment (`environment-cpu.yml`): `python paper/figures/make_figures.py` runs to the end and writes all figure PDFs.

## Public copy (this one-commit tree), checked 2026-11-28
Fresh `git clone --single-branch` of the public branch; the checked tree differs from the shipped commit only by this section. Environments
as built from the environment files in the previous check (files unchanged), with the package reinstalled from the clone.

| item | result |
|---|---|
| history / size | PASS: 1 commit, 1,389 blobs, none > 3 MB (largest tracked file below 3 MB), clone about 38 MB |
| path and identity scan of file contents (incl. gzip, npz and PDF streams) | PASS: no home-directory path, user name, e-mail address or machine name; the author's name stays in `LICENSE`, `CITATION.cff`, `pyproject.toml` |
| redistribution | no ZINC molecules or ID list, no CDK-derived or third-party / LGPL pattern files, no pattern strings of the application-study sets beyond the RDKit-derived catalog already used (`experiments/exp-001/catalogs/union.csv`), no keys or tokens |
| CPU install + tests | PASS: 39 passed, 56 deselected (installed package) |
| CUDA install + GPU tests (job runner, `exp-006-20261128-101145-onnr`) | PASS: 48 passed, 8 skipped (nvMolKit, E&R data, ChEMBL chunks absent), 39 deselected |
| `adapters_smoke.py 1000` | PASS: 5 workloads, CPU and CUDA, 0 differences |
| scripts | `fetch_patterns.py --check` matches; `paper/figures/make_figures.py` and `repro/make_figures.py` run; all `.py` / `.sh` files parse; all `.json` files load |

## Paper, experiment index and licence update (2026-11-28; <worker-1>)
Fresh `git clone --single-branch` of the public branch (the checked tree differs from the shipped commit only by this section).
| item | result |
|---|---|
| history / size | PASS: 8 commits before this one, 1,464 blobs, none > 3 MB (largest 2.57 MB) |
| content scan (all tracked files, incl. gzip, npz and PDF streams) | PASS: no user home path, user name, e-mail address or key/token in file contents; the repository URL is the only occurrence of the account name; one `/home/conda` build path inside a third-party log message |
| `EXPERIMENTS.md` | all referenced job folders (with manifest) and result files/folders exist |
| code | no change since the previous section: tests not repeated |
