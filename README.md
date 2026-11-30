# cuda-smarts

Code and research records of the study *Sharing Work Across a SMARTS Catalog: An RDKit-Exact CPU and GPU Screening Engine and a Study of What Pays*.

Exact, batched SMARTS catalog matching: for each molecule, which of a fixed catalog of SMARTS patterns has at least one match
(**has-match**, equal to RDKit's `HasSubstructMatch`). The compiler turns the catalog into a table of shared atom predicates and recursive
environments plus a match plan; the matcher evaluates the table once per molecule and searches patterns on bitset adjacency, on the GPU (CUDA) or on the CPU
(C++/OpenMP). Anything the compiled path cannot answer is answered by RDKit, so results are RDKit-exact.
The records behind the study (experiment scripts, result summaries, run records and notebook entries) are in `experiments/` and `research/`; `EXPERIMENTS.md` says which folder belongs to which experiment. The manuscript and the planning documents are not part of this repository.

## Install

**Requirements: Python 3.13 or 3.14** (`requires-python = ">=3.13,<3.15"`: only these versions were tested), NumPy 2.5, RDKit 2026.03.6.

CPU only (no CUDA needed):
```bash
conda env create -f environment-cpu.yml && conda activate cuda-smarts-cpu
pip install . --no-deps --no-build-isolation      # builds the C++ engine with CMake (OpenMP, portable x86-64-v3 flags)
```
With CUDA (nvcc 12.9 + gcc ≤ 14; default architecture `sm_120`, change with `CMAKE_CUDA_ARCHITECTURES`):
```bash
conda env create -f environment.yml && conda activate cuda-smarts
WITH_CUDA=1 CMAKE_ARGS="-DCMAKE_CUDA_ARCHITECTURES=120" pip install . --no-deps --no-build-isolation
```
`environment-baselines.yml` adds nvMolKit 0.7.0 (used only for the baseline comparisons). `NATIVE_ARCH=1` opts in to `-march=native` for the CPU engine (what the
paper's timings used). From a source checkout without installing, the CPU engine is compiled on first use into `~/.cache/cuda_smarts` (set `CUDA_SMARTS_CPU_ENGINE_LIB` to use a prebuilt library).

### Native packer (optional)

`Matcher(..., packer="native")` parses and packs SMILES in C++ threads (`csrc/cpu/pack_native.cpp`); the default stays `packer="python"`
(`CUDA_SMARTS_PACKER` overrides). It links the RDKit C++ libraries, so it needs the RDKit and Boost development files **of the same build as the
Python `rdkit` package** (checked at import). The tested environment is conda-forge `rdkit` / `librdkit-dev` 2026.03.6 with `libboost-devel` 1.90
and a C++ compiler (`experiments/exp-011/environment.yml`, `conda-explicit.txt`); the pip `rdkit` wheel has no headers and cannot be used.
```bash
conda create -n cuda-smarts-native -c conda-forge python=3.13 rdkit=2026.03.6 librdkit-dev=2026.03.6 libboost-devel=1.90 libboost-headers=1.90 \
      cxx-compiler cmake make scikit-build-core numpy=2.5 pytest && conda activate cuda-smarts-native
WITH_NATIVE_PACKER=1 pip install . --no-deps --no-build-isolation        # add WITH_CUDA=1 (and nvcc >= 12.8) for the GPU library
```
From a source checkout the library is built on first use. The two commands were run on a fresh clone of this repository (build, native-packer tests and a match with `packer="native"`; CPU only).
Without the library the package falls back to the Python packer and says so in `Matcher.info()`.

## Quickstart (about 1 minute on a 24-thread CPU, including the RDKit ground truth)

Ehrlich–Rarey reduced benchmark: 114,901 molecules × 619 SMARTS (7.1×10⁷ pairs), pinned download with SHA-256 check, CPU engine `cpu-d2`, compared with RDKit computed in the same script:
```bash
python scripts/quickstart_er.py
```
Expected output (the hit count is deterministic):
```
molecules 114901, patterns 619 (compiled 616, via RDKit 3); K=347 predicate bits, R=174 environments; ...
cpu-d2: engine ~0.6 s (24 threads), RDKit fallback ~10 s (0 escaped pairs, 3 unsupported patterns); total hits 6597667
RDKit ground truth: ~23 s (24 processes); hits 6597667
FP 0  FN 0  | expected hits 6597667: OK
```
(Timings: Core Ultra 9 275HX, 24 threads, WSL2; the RDKit fallback time is the 3 unsupported patterns evaluated serially.) GPU quickstart: see the section below (needs the CUDA build).
A second recipe on a 100k ChEMBL slice: `python data/scripts/prepare_chembl.py --out data/chembl36` (downloads 0.4 GB, ~10 min), then the drivers in `experiments/exp-004/`
(`cpu_pipeline.py`); the 1,155-pattern catalog is `experiments/exp-001/catalogs/union.csv`.

## Python API

Has-match only, equal to RDKit's `HasSubstructMatch` with default parameters (chirality ignored, no atom indices, no counts).

```python
import cuda_smarts as cs

hits = cs.match(smiles, smarts)                      # bool array [n_mols, n_patterns], CPU engine
hits = cs.match(smiles, smarts, backend="cuda")      # CUDA kernels (no silent fallback to the CPU)
keep = cs.filter(smiles, alert_smarts)               # bool [n_mols]: True = matches no pattern

with cs.Matcher(smarts, backend="cuda") as m:        # compile once
    for matrix in m.match_stream(chunks):            # chunks: iterable of lists; one matrix per chunk, in order
        ...
    corpus = m.pack(smiles)                          # parse and pack once
    cs.save(corpus, "corpus_dir")
    hits = m.match(cs.load("corpus_dir"))            # same RDKit version required
```

Molecules are SMILES strings or sanitized RDKit `Mol` objects. Options of `Matcher` and the functions: `procs` (forked workers; inputs up to
2,000 molecules are matched in the calling process), `mol_fn` (SMILES to `Mol`, to reproduce another tool's preparation), `invalid`
(`"raise"`, or `"false"` for all-`False` rows), `extra_fn` (per-molecule values computed in the workers), `task_size`, `freq`, `cpu_arm`,
`budget`. Patterns and molecules the compiled path does not answer, and step-budget escapes, are answered by RDKit inside the same call and
counted in `Matcher.stats`; errors are raised for invalid input or an unmeetable engine limit, nothing is truncated. See the docstrings in
`python/cuda_smarts/api.py`.

## Application study: drop-in adapters (exp-010)

`experiments/exp-010/adapters/` replaces the substructure search inside four public data-preparation steps and returns each library's
output: medchem `CommonAlertsFilters` (without its `mol` column), rd_filters, the scikit-fingerprints Klekota-Roth fingerprint (including
the library's atom-count pruning) and RDKit's `fr_` fragment counts, binarised. They need a separate environment (pinned in
`experiments/exp-010/requirements.txt`; the install commands are in its header). No third-party pattern set is part of this repository:
`experiments/exp-010/fetch_patterns.py` extracts them from the installed packages into the gitignored `data/exp010/` and `--check` compares
them with `patterns.sha256.json`. From the repository root, in that environment:
```bash
python experiments/exp-010/fetch_patterns.py --check
python experiments/exp-010/adapters_smoke.py 1000      # library vs CPU and CUDA adapters on the 1,000 test molecules: SMOKE PASSED
```
The smoke test needs the CUDA build (`NVCC`). Gate and timing drivers are in `experiments/exp-010/` (they use corpora built by
`make_corpus.py` from ChEMBL and ZINC files that are not redistributed, and paths and the job runner of the paper machine); summaries and raw rows are in
`research/results/exp-010/`.

## Tests

```bash
pytest                      # CPU tests only (markers gpu, slow, baseline are deselected by default)
pytest -m gpu               # needs the CUDA build and a GPU
```
The CPU tests include 0 FP / 0 FN of all CPU engine arms against RDKit on 1,000 ChEMBL molecules × 1,155 patterns (`tests/data/chembl36_sample1000.smi`, ChEMBL CC BY-SA 3.0).

## Layout

| Path | Content |
|---|---|
| `python/cuda_smarts/` | package: packer (`pack`), compilers (`compile`, `compile2`), reference matchers (`refmatch`, `refmatch2`), CPU/GPU wrappers (`cpu`, `gpu`), exactness harness (`exactness`) |
| `csrc/cpu`, `csrc/cuda` | C++ engine (arms cpu-a/b2/c2/d2) and native packer; CUDA matcher (`matcher.cu` + one header per kernel family). The code was cleaned after the timed runs (the experiments E1–E12 ran earlier versions; E13 is the equivalence check): `research/results/exp-015/summary.md` |
| `tests/` | `cpu/` (default), `gpu/` (marker `gpu`), `data/` |
| `legacy/library-pre-cleanup/` | the library as it was before the release cleanup, unmodified, for the research drivers (its README; `EXPERIMENTS.md`, "Which code runs what"). Not part of the package |
| `data/scripts/` | data acquisition (ChEMBL, E&R, ZINC recipe, seeds) with licence notes and checksums |
| `repro/` | `figures/` (redraws the figures from copies of the result tables), `nvmolkit/` and `rdkit_reparse/` (reproducers); see `repro/README.md` |
| `experiments/`, `research/` | research record: scripts as run (they import the old module name `cspk` through the alias in `src/cspk/`), `research/results/`, `research/notebook/` |

## GPU quickstart

Needs an NVIDIA GPU and CUDA toolkit with `nvcc` >= 12.8 (the matcher was run on an RTX 5090 Laptop, sm_120, and, in the version before the code cleanup, on one rented H100, sm_90; sm_80 is compile-checked only, see `release/multiarch/`).
Install with the CUDA library (`WITH_CUDA=ON pip install .`; `CMAKE_CUDA_ARCHITECTURES` defaults to 120), or use a source checkout and point `NVCC` (or `CUDA_HOME`) at nvcc: the library is then built once into `~/.cache/cuda_smarts`.

    python scripts/quickstart_er.py --engine gpu-d2

Same data, ground truth and checks as the CPU quickstart. Expected output: `total hits 6597667`, `FP 0  FN 0 ... OK`. On the paper machine the engine call takes a few seconds (plus the one-time library build on first use); the RDKit fallback for the 3 unsupported patterns and the RDKit ground truth dominate the wall time. Timings are indicative.
A launch whose dynamic shared memory exceeds the device limit raises a `RuntimeError` instead of failing silently. GPU tests: `pytest -m "gpu or slow"`; baselines (nvMolKit installed): `pytest -m baseline`.

## Limitations

- Has-match only (no all-match enumeration).
- Chirality/stereo, reaction SMARTS and some query features go to the RDKit path (the compiler lists each with its reason); molecules with more than 256 atoms and step-budget escapes are answered by RDKit (and counted).
- Silent caps (documented, enforced by checks or RDKit fallback, never by wrong answers): one GPU pass holds K ≤ 1000 predicate bits (count-filter tables) and ≤ 1280 supported patterns (trie bitsets); predicate + environment rows ≤ 1300 for the shared-memory arms; patterns with more than 32 match steps are answered by RDKit; the DFS stack is uint8 (> 256 atoms only in the global-memory path). Larger catalogs are split into sub-catalogs (`cuda_smarts/split.py`, policies `naive` and `grouped`); sub-catalog hits are disjoint and merged by OR. Launches whose shared memory exceeds the GPU's opt-in limit raise a `RuntimeError`.
- The optional GPU path for molecules of 257–1024 atoms (mode 13) is exact but not faster end to end; the default answers them with RDKit.
- Developed and timed on one GPU (RTX 5090 Laptop, sm_120) and one CPU (Core Ultra 9 275HX, WSL2). **H100 exactness (E12, post-hoc):** on one rented H100 (sm_90) the library code from before the cleanup passed its tests and the exactness gate (100k and full ChEMBL × 1,155 patterns, no failure) in two sessions, with end-to-end outputs equal to the references; timings and their limits: `research/results/exp-008/summary.md`. The cleaned code in this repository has run only on sm_120. sm_80 is compile-checked only.
- Exactness means equality with RDKit 2026.03.6; other RDKit versions may differ (e.g. aromaticity perception).
- Timings are from one laptop; its GPU power state differs between sessions (named with each result). nvMolKit comparisons use version 0.7.0 (a recheck on its development main is E9). The SIGMo comparison stopped at its correctness check (E10; no timing, cause not established); no comparison with commercial engines. ZINC data are not redistributed.

## About this public copy

This repository is a snapshot with a fresh history. Home-directory paths in code and records were replaced (scripts resolve paths
relative to the repository; records use `<repo>`, `<home>`, `<conda>`, `<scratch>`, `<job-runs>`, `<host>`), large and non-redistributable
files are listed instead of shipped (`data/README.md` and the `README.md` of the affected result folders), and commit hashes and branch
names recorded in manifests and notes refer to the private development history. Details and the list of excluded files:
`release/PUBLISH_NOTES.md`.

## Figures

```bash
python repro/figures/make_figures.py        # numpy and matplotlib; writes repro/figures/out/
```

## Data and licences

ChEMBL 36 (CC BY-SA 3.0, attribution required), the E&R benchmark files from the SIGMo repository (Apache-2.0; derived from Ehrlich & Rarey 2012), ZINC20 (recipe only, no data redistributed). Each download script prints the source's terms.
Licences: code Apache-2.0 (`LICENSE`); result data CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`). Third-party-derived files are not relicensed: see `DATA_LICENSE.md`.
Which result folders belong to the experiments E1–E13: `EXPERIMENTS.md`.
