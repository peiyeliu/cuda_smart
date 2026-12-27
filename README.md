# `cuda-smarts`

[![License](https://img.shields.io/badge/Code%20License-Apache%202.0-blue.svg)](LICENSE)
[![Data License](https://img.shields.io/badge/Data%20License-CC%20BY%204.0-lightgrey.svg)](LICENSE-CC-BY-4.0.txt)
[![Python](https://img.shields.io/badge/Python-3.12%20%7C%203.13%20%7C%203.14-blue.svg)](pyproject.toml)
[![CUDA](https://img.shields.io/badge/CUDA-sm__120%20%7C%20sm__90-76b900.svg)](#installation)

**Official code and reproducibility records for:**
*Cross-Pattern Predicate Sharing and Bit-Parallel Subgraph Matching for Exact SMARTS Screening on CPUs and GPUs* (Peiye Liu, 2026), release `v0.2.0`

`cuda-smarts` is a compiled **CPU (C++/OpenMP)** and **GPU (CUDA)** engine for exact, batched SMARTS catalog screening (**has-match**, bit-for-bit identical to RDKit's `HasSubstructMatch`). Across large SMARTS catalogs (such as PAINS, Brenk, structural-alert sets, and substructure-key fingerprints), atom predicates and recursive environments (`$(...)`) are highly redundant—13,579 atom-predicate occurrences in a 1,155-pattern union (recursive environments included) collapse to just **552 unique predicates**. `cuda-smarts` compiles the catalog into a deduplicated predicate/environment table, evaluates it **once per molecule** into a bitmatrix, and runs bit-parallel DFS on bitset adjacency—routing any unsupported feature, >256-atom molecule, or step-budget escape to RDKit for guaranteed **0 FP / 0 FN** exactness.

---

## Key Results

Numbers of the paper (all from the v0.2.0 engine code, on RunPod Linux hosts: NVIDIA H100 SXM and A100 SXM 80 GB; each result is traced to its record in [`EXPERIMENTS.md`](EXPERIMENTS.md), which also explains the labels E1 to E9 used below).

| Benchmark | Workload | `cuda-smarts` result | Exactness vs. RDKit |
|---|---|---|---|
| **H100, full ChEMBL 36 (2.85M mols)** | 1,155-pattern union | count-filter arm **1.85x** in wall time (replicated at 2.07x on a second pod and card) and **3.2x** in kernel time over the best per-pair GPU matcher | **0 FP / 0 FN** |
| **A100, ChEMBL 100k and drug-like ZINC20 10M** | 1,155 patterns | **3.9x** over our multi-core CPU engine on ZINC20 (3.8x on the ChEMBL 100k sample, where the CPU engine was CPU-throttled: a deviation from the plan, see *Thread settings*); **211x** over RDKit's substructure library on the 100k sample | **0 FP / 0 FN** |
| **A100, nvMolKit 0.8.0** | ChEMBL 100k and 1M common molecules | **17x** and **26x** faster, at nvMolKit's default thread settings, in CPU-throttled runs (a deviation from the plan, see *Thread settings*); on a uniform sample of fuzzed patterns nvMolKit had missed pairs for 4.08 % and false pairs for 2.28 % of the patterns (E8) | ours: **0 FP / 0 FN** (on the fuzzed queries: the trie and per-pair arms, the two run there) |
| **Cold start (E4)** | SMILES to hit matrix, full ChEMBL | **3.2x to 13x** faster than the faster library baseline; the GPU adds only **1.06x to 1.19x** over our CPU engine (throttled cells, see *Thread settings*) | **0 FP / 0 FN** |
| **Catalog size (E3)** | 300 to 7,605 patterns | count-filter arm on the H100: the CPU fallback limits the wall time at 600 to 3,000 patterns, the GPU loop (mostly hit decoding) at 7,605; per-pair is limited by its GPU loop at every size | **0 FP / 0 FN** |

**Thread settings.** Every arm ran under the same core quota. The GPU arms and the RDKit baselines use at most as many worker threads or processes as allowed cores; two arms exceed this number. Our CPU engine runs one thread per allowed core and, on ChEMBL, the same number of fallback threads beside them. nvMolKit ran with its default thread settings. Its library build starts one thread per core that the machine shows, which is 255 on the A100 pod for a quota of 27.2; its search uses one worker and one preprocessing thread per query, and several queries can run at once. The container throttled both programs. For nvMolKit, the counters cover loading, building and searching together, and in every cell more than half of its CPU time (median run) falls outside the timed search. We did not measure either program with other thread settings. Our plan asked for more. A timed cell in which the CPU throttling, summed over the cores, exceeds 1% of the wall time was to be rerun with fewer threads, the same number for all arms, and a run outside the core quota does not count as valid. We did not make these reruns, which is a deviation from the plan. Read as written, the rule calls for a rerun of the whole cell if one arm is above the limit. This covers every cell with nvMolKit, the ChEMBL cells with the CPU engine and the cold cells, and with them the ratios over RDKit at 100k molecules (211x over its substructure library). After the results were known, we checked the limit for each arm and each timed repeat, without the warm-ups, and we label only the throttled arms. We keep the times of the other arms, because the arms ran one after another and these arms stayed within the limit. It concerns all timings of nvMolKit, those of the CPU engine on ChEMBL (including the 3.8x, and the 3.4x measured on full ChEMBL), the cold-start cells, and one of the three repeats with 7,605 patterns on the RTX 4090. In the warm A100 cells only the baselines were throttled, so our gains over them may be overstated there. In the cold cells the container also throttled our arms and the library, by 2 to 15% of the wall time summed over the cores at full size, and the process pool by less than 1%. All H100 cells and the ZINC20 cells stayed within the limit. The answers (matches, missed and false pairs) do not depend on time and stay valid. The cells are listed in `results/README.md`.

> **Practical takeaway:** cross-pattern sharing roughly halves exact GPU kernel time or better, while for one-off SMILES-to-output data preparation the compiled **CPU engine** is sufficient and needs no GPU.

---

## Reproducing the paper

The results of the paper are grouped under the labels E1 to E6, E8 and E9 (labels of this repository; the paper does not print them). [`EXPERIMENTS.md`](EXPERIMENTS.md) says where the paper prints each group and maps it to its record folder under `results/`, the procedure section (`experiments/<exp>/PROCEDURE.md`), and the pinned commit. `results/README.md` says what each folder holds and how the records were sanitized, and `results/MANIFEST.sha256` checks them (`sha256sum -c results/MANIFEST.sha256` from the `results/` folder). `experiments/experiments.csv` lists, per label, the numbers as printed and their procedure. The engine code behind the paper's numbers is the code of this release (commit `d7b4bb70`, whose `csrc/` and `python/` code is that of this release apart from docstrings and source layout; the notes are in `release/RELEASE_NOTES_v0.2.0.md`).

The code of the first release (`v0.1.0`, with the legacy research drivers) stays in the `v0.1.0` tag and is not part of this tree. `v0.1.0` has a correctness defect in the count-filter modes 3 and 9 at very small step budgets (the public `Matcher` is not affected); see `release/RELEASE_NOTES_v0.2.0.md` and `release/CHANGELOG.md`.

---

## Installation

**Tested requirements:** Python **3.12, 3.13 or 3.14** (`requires-python = ">=3.12,<3.15"`; the full suite passed on 3.12.16 in exp-018; 3.11 is impossible because NumPy 2.5 has no 3.11 wheel), NumPy 2.5, RDKit 2026.03.6.

### 1. CPU Engine (Recommended Default — No CUDA Needed)
```bash
conda env create -f environment-cpu.yml && conda activate cuda-smarts-cpu
pip install . --no-deps --no-build-isolation
```
*(Builds the C++/OpenMP engine with portable `x86-64-v3` flags; pass `NATIVE_ARCH=1` for `-march=native` as used in the paper's timings.)*

### 2. GPU Engine (CUDA)
Requires `nvcc >= 12.8` (tested with `nvcc 12.9` + `gcc <= 14`; default target `sm_120`, set `CMAKE_CUDA_ARCHITECTURES` for other architectures such as `90` for H100):
```bash
conda env create -f environment.yml && conda activate cuda-smarts
WITH_CUDA=1 CMAKE_ARGS="-DCMAKE_CUDA_ARCHITECTURES=120" pip install . --no-deps --no-build-isolation
```
*(From a source checkout without installing, the CPU/GPU shared libraries compile on first use into `~/.cache/cuda_smarts`.)*

### 3. Optional Native C++ Packer
`Matcher(..., packer="native")` parses and packs SMILES in C++ OpenMP threads (`csrc/cpu/pack_native.cpp`, avoiding Python `Mol` objects). It links against RDKit's C++ libraries and requires `librdkit-dev` matching the installed Python `rdkit` build (the PyPI `rdkit` wheel lacks headers):
```bash
conda create -n cuda-smarts-native -c conda-forge \
  python=3.13 rdkit=2026.03.6 librdkit-dev=2026.03.6 libboost-devel=1.90 libboost-headers=1.90 \
  cxx-compiler cmake make scikit-build-core numpy=2.5 pytest
conda activate cuda-smarts-native
WITH_NATIVE_PACKER=1 pip install . --no-deps --no-build-isolation   # add WITH_CUDA=1 for GPU
```
Without the native packer library, `cuda-smarts` falls back automatically to `packer="python"` (reported in `Matcher.info()`).

---

## Quickstart

Run the pinned Ehrlich–Rarey benchmark (**114,901 molecules × 619 SMARTS** = 7.1×10⁷ pairs, ~1 minute on a 24-thread CPU including RDKit ground-truth verification):

```bash
# CPU engine
python scripts/quickstart_er.py

# GPU engine (requires CUDA build)
python scripts/quickstart_er.py --engine gpu-d2
```

Expected output (deterministic hit count):
```text
molecules 114901, patterns 619 (compiled 616, via RDKit 3); K=347 predicate bits, R=174 environments; ...
cpu-d2: engine ~0.6 s (24 threads), RDKit fallback ~10 s (0 escaped pairs, 3 unsupported patterns); total hits 6597667
RDKit ground truth: ~23 s (24 processes); hits 6597667
FP 0  FN 0  | expected hits 6597667: OK
```

---

## Python API

Returns boolean **has-match** matrices identical to RDKit's `HasSubstructMatch` with default parameters (chirality ignored, no match enumeration or counts):

```python
import cuda_smarts as cs

# One-shot screening
hits = cs.match(smiles, smarts)                   # bool[n_mols, n_patterns], CPU engine
hits = cs.match(smiles, smarts, backend="cuda")   # CUDA kernels (raises if unavailable; no silent fallback)
keep = cs.filter(smiles, alert_smarts)            # bool[n_mols]: True if no alert matches

# Compile once, stream or reuse packed corpora
with cs.Matcher(smarts, backend="cuda") as m:
    for matrix in m.match_stream(chunks):         # chunks: iterable of SMILES/Mol batches
        ...
    corpus = m.pack(smiles)                       # parse & pack once
    cs.save(corpus, "corpus_dir")
    hits = m.match(cs.load("corpus_dir"))         # requires matching RDKit version
```

Inputs accept SMILES strings or sanitized RDKit `Mol` objects. Unsupported patterns, >256-atom molecules, and step-budget escapes are resolved automatically by RDKit in the same call and logged in `Matcher.stats`. See docstrings in `python/cuda_smarts/api.py` for all options (`procs`, `mol_fn`, `invalid`, `extra_fn`, `packer`, `budget`, `cpu_arm`).

---

## Application Adapters & Reproducibility

### Drop-in Pipeline Adapters (`experiments/exp-010/`)
Exact SMARTS-stage replacements for `medchem` (`CommonAlertsFilters`), `rd_filters`, `scikit-fingerprints` (Klekota–Roth keys), and RDKit `fr_` functional groups live in `experiments/exp-010/adapters/` (pinned environment in `experiments/exp-010/requirements.txt`). Third-party pattern lists are extracted locally from the installed packages rather than redistributed:
```bash
python experiments/exp-010/fetch_patterns.py --check
python experiments/exp-010/adapters_smoke.py 1000
```

### Tests & Paper Figures
```bash
pytest                      # CPU test suite (includes 0 FP / 0 FN on 1,000 ChEMBL mols × 1,155 SMARTS)
pytest -m gpu               # GPU tests (requires CUDA build and NVIDIA GPU)
pytest -m baseline          # nvMolKit baseline tests (requires environment-baselines.yml)
python repro/figures/fig_sizes.py      # data of the paper's Figure 4, written to repro/figures/out/
python repro/figures/fig_gpu_gain.py   # data of the paper's Figure 5
```

---

## Repository Layout

| Path | Description |
|---|---|
| `python/cuda_smarts/` | Python package: packers (`pack`), catalog compilers (`compile`, `compile2`), CPU/GPU wrappers (`cpu`, `gpu`), catalog splitter (`split`), and exactness harness (`exactness`) |
| `csrc/` | C++/OpenMP matching engine, native C++ packer and CUDA matcher; layout in the table below |
| `tests/` | `cpu/` (default CI), `gpu/` (`-m gpu`), and `data/` (1,000-molecule ChEMBL test slice) |
| `repro/` | Figure regeneration (`repro/figures/`) and minimal exactness reproducers (`repro/nvmolkit/`, `repro/rdkit_reparse/`) |
| `data/scripts/` | Dataset download and preparation scripts (ChEMBL 36, Ehrlich–Rarey, ZINC20 sampling recipe) with checksums and license notes |
| `experiments/` | Experiment drivers, the cloud suite (`runpod_suite/`), splits and the procedure of each result group (`PROCEDURE.md`); indexed in `EXPERIMENTS.md` |
| `results/` | Sanitized result records of the paper (CC BY 4.0), with `MANIFEST.sha256` and `README.md` |
| `release/` | Release notes, release check, excluded-files list and the multi-architecture compile check |

The `v0.1.0` legacy snapshot and the experiments of the first release are in the `v0.1.0` tag only.

### `csrc/` layout

| Path | Contents |
|---|---|
| `csrc/common/` | `types.hpp` (record layouts, `u64`, every shared numeric limit), `status.hpp` (status codes, `Error`) |
| `csrc/cpu/` | `cpu_engine.cpp` (library `cpu_engine`), `pack_native.cpp` (library `pack_native`); C interface in `cpu/include/cuda_smarts/cpu_c_api.h` |
| `csrc/cuda/kernels/` | one `.cu` per kernel family (`pair_kernel`, `warp_kernel`, `bitmatrix_kernel`, `trie_kernel`, `compact_kernel`), each with its launch function |
| `csrc/cuda/host/` | `catalog_store.cu` (uploads, RAII buffers), `dispatcher.cu` (validation, kernel choice, launch), `c_api.cpp` (the only `extern "C"` block; exceptions become status codes) |
| `csrc/cuda/internal/` | headers shared inside the CUDA library: device types and operations, `kernel_launch.cuh`, checked CUDA calls, device buffers |
| `csrc/cuda/include/cuda_smarts/` | `cuda_c_api.h`, the C interface of library `arm_a` (`cs_*`, `cs_last_error()`) |

The source-checkout build (`python/cuda_smarts/_native.py`) and CMake compile every `.cu` / `.cpp` under `csrc/cuda/`; the cache key of the source-checkout build covers all sources and all headers under `csrc/common/` and the source folders, nested ones included.

---

## Scope & Limitations

- **Has-match only:** Evaluates boolean match existence (no match enumeration, atom indices, chirality/stereochemistry, or reaction SMARTS; unsupported features route to RDKit).
- **Checked capacity limits (never silent wrong answers):** One GPU pass holds up to $K \le 1{,}000$ predicate bits, $\le 1{,}280$ supported patterns, and $\le 1{,}300$ predicate+environment rows in shared memory; patterns with $>32$ steps and molecules with $>256$ atoms route to RDKit, and larger catalogs split automatically via `cuda_smarts/split.py`. Dynamic shared-memory launches exceeding a GPU's opt-in limit raise `RuntimeError`.
- **Hardware & RDKit version:** Exactness is verified against RDKit 2026.03.6 on NVIDIA H100 (`sm_90`), A100 (`sm_80`) and RTX 4090 (`sm_89`) RunPod hosts (the hosts of the paper's timings) and on an RTX 5090 workstation (`sm_120`, the default build target; it runs the test suite). All timing ratios of the paper are computed within one session on one host; the compile check for the three architectures is in `release/multiarch/`.

---

## Citation & Licenses

If you use `cuda-smarts` in academic work, please cite `CITATION.cff` or:

```bibtex
@software{liu2026cudasmarts,
  author  = {Liu, Peiye},
  title   = {cuda-smarts: Cross-Pattern Predicate Sharing and Bit-Parallel Subgraph Matching for Exact SMARTS Screening on CPUs and GPUs},
  year    = {2026},
  version = {0.2.0},
  url     = {https://github.com/peiyeliu/cuda_smart}
}
```

- **Code:** Apache-2.0 (`LICENSE`)
- **Benchmark result records:** CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`)
- **Third-party datasets:** ChEMBL 36 (CC BY-SA 3.0), Ehrlich–Rarey (Apache-2.0 via SIGMo), ZINC20 (recipe only, not redistributed). See `DATA_LICENSE.md` for full details.
