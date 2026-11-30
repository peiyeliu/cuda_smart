# Paper experiments E1–E13 → result folders and run records

The study's experiments are numbered E1–E13. Each section below names the result folder and the main job folders. A job folder holds
`manifest.json` (command, recorded code state, packages, GPU) and, for some jobs, result rows, masks and clock or load logs; many jobs wrote
their rows into the experiment's sub-folders, so a job folder may hold only the manifest. Not every job is listed; each manifest states its own
command and status.

Limits of this record: this repository has a fresh history, so commit hashes and branch names in manifests do not resolve here; records are
path-sanitised (`release/PUBLISH_NOTES.md`); experiment-level logs are included for E1–E5 only, and large data files are not included. `research/results/exp-006/` is the
packaging check of this repository, not a paper experiment. The tables behind the figures are copied to `repro/figures/data/` (script: `repro/figures/make_figures.py`).
**Some early runs have no job record** (the tuning runs and the first matching-stage comparison of E3; see there).

## E1 — data and catalog statistics, CPU and nvMolKit baselines, nvMolKit audit and exactness (Tables 1–2)

Results: `research/results/exp-001/` (scripts: `experiments/exp-001/`). Main files and sub-folders: `summary_cpu.md`, `summary_gpu.md`, `data_stats.json`, `e7_stats.json`, `metrics_cpu.json`, `metrics_gpu.json`, `runs.jsonl`, `nv/`, `e4_exactness.json`, `disagreements/`, `nvmolkit_kernel_audit.md`.

| Job folder(s) | Role |
|---|---|
| `exp-001-20261120-214522-eeqv`, `exp-001-20261120-214522-paoo`, `exp-001-20261120-222643-mx44`, `exp-001-20261120-222643-4y21`, `exp-001-20261120-222643-63gj` | RDKit baseline arms R1–R5 on the 100k sample |
| `exp-001-20261120-222643-686m` | RDKit R3 on full ChEMBL (ground truth) |
| `exp-001-20261121-101912-75zv` | RDKit catalog-size sweep |
| `exp-001-20261121-111434-2s6e` | repeat RDKit timing on a quiet machine, then R3 on the nvMolKit-supported subset |
| `exp-001-20261120-214503-n3cq`, `exp-001-20261120-223849-vgh3` | nvMolKit batch-size sweep and full-ChEMBL runs |
| `exp-001-20261121-002048-uy1b` | nvMolKit catalog-size sweep |
| `exp-001-20261121-101951-lzbw` | nvMolKit kernel profile |

Other job folders under this directory are runs that were stopped, failed or never started; their manifests give the status.

## E2 — packer, first GPU matcher and its validation; 10k metamorphic test

Results: `research/results/exp-002/` (scripts: `experiments/exp-002/`). Main files and sub-folders: `summary.md`, `summary_x.md`, `metrics.json`, `metrics_x.json`, `runs.jsonl`, `x1_validation.json`, `x4_ours_invariance.json`, `x4_nv_invariance.json`, `x4_rdkit_invariance.json`, `x7_runs.jsonl`, `tuning/`, `trie_stats.json`, `coverage.md`.

| Job folder(s) | Role |
|---|---|
| `exp-002-20261121-111452-o8gu`, `exp-002-20261121-123941-bz4v` | packing and packer validation |
| `exp-002-20261121-125632-hn9n` | compiler against the reference matcher |
| `exp-002-20261121-111621-68b2`, `exp-002-20261121-123941-cqks`, `exp-002-20261121-131403-u8vl`, `exp-002-20261121-131725-itrp` | first GPU matcher: timing and exactness, 100k and full |
| `exp-002-20261121-132435-4b97`, `exp-002-20261121-153009-xyye` | further timing runs and the invariance (metamorphic) tests |

## E3 — compiled catalog, tuning, matching-stage arms, catalog-size sweep, 256-atom path, end-to-end timing

Results: `research/results/exp-003/` (scripts: `experiments/exp-003/`). Main files and sub-folders: `summary.md`, `summary_x.md`, `metrics.json`, `tuning/`, `tuning_F1/`, `tuning_v2/`, `T0/`, `T1/`, `T4/`, `T4b/`, `T6/`, `T6_nv/`, `T7/`, `T8/`, `cupti/`, `x1_validation_packed256.json`, `logs/`.

| Job folder(s) | Role |
|---|---|
| `exp-003-20261121-161704-jnd3`, `exp-003-20261121-162153-kc4b`, `exp-003-20261121-162119-7ecb`, `exp-003-20261121-161936-t9tc` | packing for the 256-atom path, its validation, compiler tests |
| `exp-003-20261121-161314-j0xt`, `exp-003-20261121-161430-w1sd` | catalog statistics on the seed-1 sample |
| `exp-003-20261121-183450-niwu` | CUPTI kernel counters |
| `exp-003-20261121-183630-0h6q` | nvMolKit re-run of the same day (`T6`) |
| `exp-003-20261121-191211-kxzq` | pipeline timing (`T1`) |
| `exp-003-20261121-191234-dxwt` | catalog-size sweep (`T7`) |
| `exp-003-20261121-193451-amj3` | GPU invariance test |
| `exp-003-20261121-193615-5jy2` | `T8` runs |
| `exp-003-20261121-193636-6qyg` | clock-drift check (`T4b`) |

**No job record:** the tuning runs (`tuning/`, `tuning_F1/`, `tuning_v2/`) and the first matching-stage comparison (`T4/`), together with some early
diagnostics, ran outside the job runner, which had silently registered nothing. Their evidence is the result rows in those folders and the hand-written
manifests and direct logs `logs/*_direct.manifest.json` and `logs/*_direct.log`; there is no job-runner snapshot of their code.

## E4 — final matching session, ZINC20, CPU engine, 1M metamorphic test, fuzzing, positioning, overlapped end to end

Results: `research/results/exp-004/` (scripts: `experiments/exp-004/`). Main files and sub-folders: `summary.md`, `H1/`, `Zg/`, `zinc/`, `cpu/`, `cpu_F2/`, `cpu_F3/`, `cpu_P1/`, `metamorphic/`, `fuzz/`, `fuzz_gpu_raw/`, `fuzz_gpu_libapi/`, `fsched/`, `positioning.md`, `upstream/`.

| Job folder(s) | Role |
|---|---|
| `exp-004-20261122-013438-dy1t` | pre-registered final matching session (`H1/`) |
| `exp-004-20261121-222553-wp8k`, `exp-004-20261121-230400-dsoe`, `exp-004-20261121-232941-y13y` | ZINC20 sample: draw, parse and pack, packer validation |
| `exp-004-20261122-025348-pq3o`, `exp-004-20261121-233440-oyq1`, `exp-004-20261122-031136-nfz9` | RDKit baselines on ZINC20 |
| `exp-004-20261122-031145-tgad`, `exp-004-20261122-042920-do2t` | GPU runs on ZINC20 (`Zg/`) |
| `exp-004-20261121-222047-5ps0`, `exp-004-20261121-225755-yfdp`, `exp-004-20261122-061130-kiip` | CPU engine sessions (`cpu_F2/`, `cpu_F3/`, `cpu_P1/`) |
| `exp-004-20261121-224814-1u9u` | RDKit reference of the CPU session |
| `exp-004-20261121-211557-axmm`, `exp-004-20261121-212320-crqj` | 1M metamorphic test (`metamorphic/`) |
| `exp-004-20261121-230249-yk4o`, `exp-004-20261121-232344-zv4r`, `exp-004-20261122-001159-p5hb` | fuzzing, CPU arms and ground truth (the first two stopped part way) |
| `exp-004-20261122-045430-df22`, `exp-004-20261122-070246-vtc3`, `exp-004-20261122-104146-uljb` | fuzzing, GPU arms and nvMolKit (library API, raw API), validation |
| `exp-004-20261122-104439-dqcc` | timing of the RDKit fallback tail |

## E5 — deduplication isolation, tuning on a disjoint sample, Ehrlich–Rarey subset

Results: `research/results/exp-005/` (scripts: `experiments/exp-005/`). Main files and sub-folders: `summary.md`, `metrics.json`, `T2/`, `S1/`, `tuning_seed1/`, `cpu/`, `cpu_leaf/`, `ER_session2/`, `upstream/`.

| Job folder(s) | Role |
|---|---|
| `exp-005-20261122-173427-ly7g`, `exp-005-20261122-175034-153a` | exactness gates of the deduplication arms |
| `exp-005-20261122-173453-30aw`, `exp-005-20261122-175432-1ueo` | disjoint seed-1 sample and tuning on it (`tuning_seed1/`) |
| `exp-005-20261122-180932-uxqi` | deduplication session (`T2/`) |
| `exp-005-20261122-185740-lxhs`, `exp-005-20261122-192710-vron` | CPU sessions (`cpu/`, `cpu_leaf/`) |
| `exp-005-20261122-180713-4ydp`, `exp-005-20261122-180851-qp88` | Ehrlich–Rarey preparation and RDKit ground truth |
| `exp-005-20261122-190241-4tit`, `exp-005-20261122-192505-csh0` | nvMolKit disagreements on Ehrlich–Rarey: minimisation, validation |
| `exp-005-20261124-181241-h2c2` | final Ehrlich–Rarey session (`ER_session2/`; driver script under `experiments/exp-007/`), which supersedes the earlier tables (`7ng1`, `ER_rerun/`) |

## E6 — post-hoc extensions: leaf sharing, large catalogs, large molecules, end to end

Results: `research/results/exp-007/` (scripts: `experiments/exp-007/`). Main files and sub-folders: `summary.md`, `A/`, `B/`, `C/`, `C2/`, `catalogs/`.

| Job folder(s) | Role |
|---|---|
| `exp-007-20261124-081946-3wew` | leaf sharing / deduplication (`A/`) |
| `exp-007-20261124-145930-oxwu` | large catalogs, 100k |
| `exp-007-20261124-142936-js46` | large catalogs, full ChEMBL, 1,155 patterns |
| `exp-007-20261124-152142-15m6` | full ChEMBL, 2,997 patterns |
| `exp-007-20261124-183246-qq0u` | full ChEMBL, 7,595 patterns |
| `exp-007-20261124-112646-bl7f` | molecules above 256 atoms (`C/`) |
| `exp-007-20261124-191157-4b2w` | end to end (`C2/`) |
| `exp-007-20261124-202833-h7rv` | end to end, exploratory (8 tasks per chunk) |
| `exp-007-20261124-112903-azus`, `exp-007-20261124-124133-psnj`, `exp-007-20261124-142042-lxid`, `exp-007-20261124-143524-5j3f`, `exp-007-20261124-153549-0p7m` | superseded catalog sessions, not used: `azus` exactness-mask bug and a shared-memory crash at 7,605 patterns; `psnj` noise-prone design; `lxid` design changed to interleaved; `5j3f` hit-buffer bug; `0p7m` escape-list cap (the naive-split arm failed the exactness gate with 33,472 false negatives; the other arms agreed within 1% with `qq0u`) |

## E7 — application study (medchem, rd_filters, scikit-fingerprints)

Results: `research/results/exp-010/` (scripts: `experiments/exp-010/`). Main files and sub-folders: `summary.md`, `metrics.json`, `step0.md`, `gate/`, `figures/`, `licences.md`.

| Job folder(s) | Role |
|---|---|
| `exp-010-20261126-163617-ejc7` | tuning |
| `exp-010-20261126-174739-7l3v` | exactness gate, main |
| `exp-010-20261126-181328-m1f0`, `exp-010-20261127-064929-jfo0` | exactness gate, warm policies (ChEMBL and edge-case set) |
| `exp-010-20261127-092635-5cip` | exactness gate, early-exit pool |
| `exp-010-20261126-230011-cfod` | cold sessions: W1a, W1b, default, NC |
| `exp-010-20261127-122006-3r83` | cold session: W2, talus |
| `exp-010-20261127-122007-bkcw` | early-exit pool |
| `exp-010-20261127-122009-6niq` | warm mode |
| `exp-010-20261127-122008-iq66` | molecules-per-call sweep |
| `exp-010-20261127-122009-imsm` | catalog-size sweep |
| `exp-010-20261127-220248-g8rn` | ZINC20 sample |
| `exp-010-20261126-173437-mzux` | scikit-learn check |

Software of these runs: Python 3.13, medchem 2.1.1, rd_filters `11a3b31`, scikit-fingerprints `db5504a`, RDKit 2026.03.6 (`experiments/exp-010/requirements.freeze.txt`).

## E8 — native packer: equivalence gate, cold end-to-end retest (post-hoc)

Results: `research/results/exp-011/` (scripts: `experiments/exp-011/`). The two largest timeline files are not included (see the folder's README). The planned break-even sweep with the native packer was not run.

| Job folder(s) | Role |
|---|---|
| `exp-011-20261128-221205-be2n` | environment digests |
| `exp-011-20261128-224653-w50t` | gate: byte identity and output digests (exit 1: three test failures from our own bug, fixed) |
| `exp-011-20261129-011353-8bom` | gate: tests after the fix |
| `exp-011-20261129-012323-e2fl` | task-size rule |
| `exp-011-20261129-021413-6ifx` | matching benchmark session |
| `exp-011-20261129-083034-s4ua` | killed session (memory exhaustion); only its disclosed warm-up values |
| `exp-011-20261129-093650-k3oe`, `exp-011-20261129-093839-eiv8` | re-gate and memory check after the fix |
| `exp-011-20261129-101516-9dl2` | alert workloads, cold session |
| `exp-011-20261129-172934-h8ld` | Klekota–Roth, cold session |

## E9 — nvMolKit recheck on its development main (post-hoc)

Results: `research/results/exp-014/` (scripts: `experiments/exp-014/`). 

| Job folder(s) | Role |
|---|---|
| `exp-014-20261129-030451-vpc1` | build |
| `exp-014-20261129-030731-cr24` | tests |
| `exp-014-20261129-072911-kxyz` | defect cases |
| `exp-014-20261129-072927-6rde` | timing |

## E10 — SIGMo baseline attempt, stopped at its correctness check (post-hoc)

Results: `research/results/exp-009/` (scripts: `experiments/exp-009/`). The check failed on our toolchain; the cause is not established. No SIGMo timing or error rate is claimed. SIGMo and Intel oneAPI binaries are not included.

| Job folder(s) | Role |
|---|---|
| `exp-009-20261128-224636-4ric` | step G2: sample run |
| `exp-009-20261129-011024-z4w1`, `exp-009-20261129-011816-0r4z` | step G3: first run and debugging (crashes) |
| `exp-009-20261129-020946-6kxy`, `exp-009-20261129-021334-1c6l` | step G3: correctness check and diagnosis |
| `exp-009-20261128-221448-834x`, `exp-009-20261128-224747-ke5t` | failed runs |

## E11 — catalog-size series in one session, trie and filter separated (post-hoc)

Results: `research/results/exp-013/` (scripts: `experiments/exp-013/`). GPU power states: `research/results/exp-013/gpu_power_states.md`.

| Job folder(s) | Role |
|---|---|
| `exp-013-20261129-184732-7i5i` | exactness gate |
| `exp-013-20261129-191001-puhl` | timed session |
| `exp-013-20261129-184557-le04` | cancelled |

## E12 — one rented H100: build, exactness, matching stage and end to end, two sessions (post-hoc)

Results: `research/results/exp-008/` (`summary.md`: what is citable from each session and why; scripts: `experiments/exp-008/`). These were remote runs without job ids.

| Folder / record | Role |
|---|---|
| `research/results/exp-008/h100/`, `research/notebook/cuda_smart-exp-008-20261130-164636.md` | session 1 (exactness and GPU arms citable with labels; its CPU-engine and end-to-end timings are marked invalid: CPU oversubscribed) |
| `research/results/exp-008/h100-run2/`, `research/notebook/cuda_smart-exp-008-20261130-212608.md` | session 2 (ran with hand-set environment variables; deviations in the summary) |
| `research/results/exp-008/h100-run2-attempt1/` | failed first attempt of session 2 (our script fault: library built for the wrong architecture) |

Step logs, local dry runs, result tarballs and the data bundle are not included. The runs used the library code from before the cleanup of E13.

## E13 — equivalence checks of the cleaned release code

Results: `research/results/exp-015/` (`summary.md`, `checks.md`, `audit.md`; scripts: `experiments/exp-015/`). The code in this repository is the cleaned code; the job ids of E1–E12 refer to snapshots from before the cleanup.

| Job folder(s) | Role |
|---|---|
| `exp-015-20261129-214229-ilsr` | tests, exactness, digests, packed bytes (first pass) |
| `exp-015-20261129-221012-cojn` | smoke timing against the pre-cleanup code |
| `exp-015-20261129-221042-xbx3` | clean build from a fresh clone |
| `exp-015-20261129-222755-eqep` | re-checks after the last change (unknown kernel mode raises) |

## Which code runs what

`python/`, `csrc/`, `tests/`, `repro/` and the adapters are the released library (v0.1.0) and run as documented in the README. The scripts under
`experiments/exp-002` … `experiments/exp-008` are the research record. 25 of them call `cs_set_mode` / `cs_set_warps`, two process-global setters that
v0.1.0 removed (kernel family and warp count are now arguments of each call), so they fail on v0.1.0 with an attribute error. The scripts put the
repository's own `python/` first on the import path, so setting `PYTHONPATH` is not enough. To run one, use a scratch copy of the repository in which
`python/` and `csrc/` are replaced by (or symlinked to) `legacy/library-pre-cleanup/python` and `legacy/library-pre-cleanup/csrc`; the library is then
built from that source as in the README. That directory is the library exactly as it was at development commit bd90271 (SHA-256 of the archive:
`aeee1c85ab3f901304a632e5268bd04d9c3c987f9ca5c85803115aa13a3d87c8`, of `git archive --format=tar bd90271 csrc python`); the release-equivalence checks
compare v0.1.0 with it. The E11 sessions, both H100 sessions of E12 and the final alert-filtering and Klekota–Roth sessions of E8 ran exactly this
code; the matching-benchmark session of E8 and the E9 sessions of 29 November predate the disclosed task-split fix and differ from it in that one
file. It is provided unmodified and is not maintained, built or tested by this repository's CI. Sessions before 29 November 2026 ran on earlier states
of this code; their exact code is recorded per job in the development repository (not public; on request). The scripts also expect the original data
layout (`data/`, not distributed in full) and the job runner used during the project.

## Not run

- `experiments/exp-012/` (warm-mode study): **not run** as an experiment; harness only.
- `experiments/exp-016/` (core-count sensitivity): **not run**; harness only.
