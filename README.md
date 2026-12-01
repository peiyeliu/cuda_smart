# `cuda-smarts`

[![License](https://img.shields.io/badge/Code%20License-Apache%202.0-blue.svg)](LICENSE)
[![Data License](https://img.shields.io/badge/Data%20License-CC%20BY%204.0-lightgrey.svg)](LICENSE-CC-BY-4.0.txt)
[![Python](https://img.shields.io/badge/Python-3.13%20%7C%203.14-blue.svg)](pyproject.toml)
[![CUDA](https://img.shields.io/badge/CUDA-sm__120%20%7C%20sm__90-76b900.svg)](#installation)

**Official code and reproducibility records for:**
*Cross-Pattern Predicate Sharing for RDKit-Exact SMARTS Screening on CPUs and GPUs* (Peiye Liu, 2026)

`cuda-smarts` is a compiled **CPU (C++/OpenMP)** and **GPU (CUDA)** engine for exact, batched SMARTS catalog screening (**has-match**, bit-for-bit identical to RDKit's `HasSubstructMatch`). Across large SMARTS catalogs (such as PAINS, Brenk, structural-alert sets, and substructure-key fingerprints), atom predicates and recursive environments (`$(...)`) are highly redundant—10,750 atom-predicate occurrences in a 1,155-pattern union collapse to just **447 unique predicates**. `cuda-smarts` compiles the catalog into a deduplicated predicate/environment table, evaluates it **once per molecule** into a bitmatrix, and runs bit-parallel DFS on bitset adjacency—routing any unsupported feature, >256-atom molecule, or step-budget escape to RDKit for guaranteed **0 FP / 0 FN** exactness.

---

## Key Results

| Benchmark | Workload | `cuda-smarts` Result | Exactness vs. RDKit |
|---|---|---|---|
| **ChEMBL 36 (2.85M mols)** | 1,155-pattern union (matching stage) | **10.52 s** on RTX 5090 (**90×** vs. 22-core RDKit; **11.3×** vs. nvMolKit 0.7.0; **2.0–2.2×** vs. per-pair GPU) | **0 FP / 0 FN** |
| **ZINC20 (10M mols)** | PAINS 480 SMARTS (matching stage) | **6.44 s** on RTX 5090 (**159×** vs. 22-core RDKit; **1,621×** vs. 1 CPU core) | **0 FP / 0 FN** |
| **NVIDIA H100 (`sm_90`)** | ChEMBL 36 × 1,155 SMARTS | **2.3×** kernel speedup over per-pair GPU; **1.19–1.30×** GPU/CPU end-to-end (23 vCPUs) | **0 FP / 0 FN** |
| **Large Catalog Scaling** | 300 → 7,605 SMARTS on ChEMBL 36 | **2.52×** wall / **3.4×** kernel over per-pair GPU at 7,605 patterns | **0 FP / 0 FN** |
| **End-to-End Pipelines** | `medchem` (2,458), `rd_filters` (1,251), Klekota–Roth (4,860) | **6.6–29.8×** cold speed-up with native C++ packer (**CPU engine alone captures nearly the full gain**) | **0 FP / 0 FN** |

> **Practical takeaway:** Cross-pattern sharing roughly halves exact GPU kernel time, while for one-off SMILES-to-output data preparation our compiled **CPU engine** is sufficient and requires no GPU.

---

## Installation

**Tested requirements:** Python **3.13 or 3.14** (`requires-python = ">=3.13,<3.15"`), NumPy 2.5, RDKit 2026.03.6.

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
python repro/figures/make_figures.py   # regenerates paper figures into repro/figures/out/
```

---

## Repository Layout

| Path | Description |
|---|---|
| `python/cuda_smarts/` | Python package: packers (`pack`), catalog compilers (`compile`, `compile2`), CPU/GPU wrappers (`cpu`, `gpu`), catalog splitter (`split`), and exactness harness (`exactness`) |
| `csrc/cpu/`, `csrc/cuda/` | C++/OpenMP matching engine, native C++ packer (`pack_native.cpp`), and CUDA kernels (`matcher.cu` + per-family headers; verified equivalent to pre-cleanup snapshots in `research/results/exp-015/summary.md`) |
| `tests/` | `cpu/` (default CI), `gpu/` (`-m gpu`), and `data/` (1,000-molecule ChEMBL test slice) |
| `repro/` | Figure regeneration (`repro/figures/`) and minimal exactness reproducers (`repro/nvmolkit/`, `repro/rdkit_reparse/`) |
| `data/scripts/` | Dataset download and preparation scripts (ChEMBL 36, Ehrlich–Rarey, ZINC20 sampling recipe) with checksums and license notes |
| `experiments/`, `research/` | Full experiment drivers, result summaries, and sanitized run records (indexed in `EXPERIMENTS.md`) |
| `legacy/library-pre-cleanup/` | Unmodified pre-cleanup library snapshot retained solely for re-running legacy research drivers |

---

## Scope & Limitations

- **Has-match only:** Evaluates boolean match existence (no match enumeration, atom indices, chirality/stereochemistry, or reaction SMARTS; unsupported features route to RDKit).
- **Checked capacity limits (never silent wrong answers):** One GPU pass holds up to $K \le 1{,}000$ predicate bits, $\le 1{,}280$ supported patterns, and $\le 1{,}300$ predicate+environment rows in shared memory; patterns with $>32$ steps and molecules with $>256$ atoms route to RDKit, and larger catalogs split automatically via `cuda_smarts/split.py`. Dynamic shared-memory launches exceeding a GPU's opt-in limit raise `RuntimeError`.
- **Hardware & RDKit version:** Exactness is verified against RDKit 2026.03.6 on both NVIDIA RTX 5090 (`sm_120`) and NVIDIA H100 (`sm_90`); `sm_80` is compile-checked only (`release/multiarch/`). Primary timings were measured on an RTX 5090 workstation across two logged GPU power states (capped ~55 W and higher-power ~120–190 W; all ratios computed within-session).

---

## Citation & Licenses

If you use `cuda-smarts` in academic work, please cite `CITATION.cff` or:

```bibtex
@software{liu2026cudasmarts,
  author  = {Liu, Peiye},
  title   = {cuda-smarts: Cross-Pattern Predicate Sharing for RDKit-Exact SMARTS Screening on CPUs and GPUs},
  year    = {2026},
  version = {0.1.0},
  url     = {https://github.com/peiyeliu/cuda_smart}
}
```

- **Code:** Apache-2.0 (`LICENSE`)
- **Benchmark result records:** CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`)
- **Third-party datasets:** ChEMBL 36 (CC BY-SA 3.0), Ehrlich–Rarey (Apache-2.0 via SIGMo), ZINC20 (recipe only, not redistributed). See `DATA_LICENSE.md` and `release/PUBLISH_NOTES.md` for full details.
