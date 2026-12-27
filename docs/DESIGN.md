Historical design notes (v0.1.0); some files named here are not in this release. They describe the first release, v0.1.0, and the files it names are in the `v0.1.0` tag.

# Design Doc: `cuda-smarts` — Batched SMARTS Substructure Matching on GPU

**Status:** HISTORICAL DRAFT (v0.1, 2026-05-20). It describes the plan of the starter version, not the code. For what the code does see `docs/algorithm.md`, `docs/smarts_coverage.md` and `docs/api.md`.
**Author:** Pyl
**Last updated:** 2026-05-20

---

## 1. Motivation & Problem Statement

Substructure search via SMARTS patterns is one of the oldest and most-used primitives in cheminformatics. Every medicinal chemistry workflow touches it:

- **Library filtering** — flagging PAINS, REOS, Brenk, NIH, or in-house alert patterns over screening libraries (10⁵–10⁷ compounds).
- **Functional-group annotation** — labeling reactive sites, hydrogen-bond donors/acceptors, pharmacophore features.
- **Reaction template application** — the SMARTS half of every retrosynthesis or forward-synthesis pipeline.
- **Substructure-based fingerprinting** — generating bit vectors keyed on the presence of named substructures.

The de-facto open-source implementation, RDKit's `GetSubstructMatch` / `GetSubstructMatches` / `FilterCatalog`, is single-threaded C++. There is no batched API and no GPU path. As reported in the RDKit community ([rdkit#7277, 2024](https://github.com/rdkit/rdkit/discussions/7277)), the standard workaround for screening many patterns over many molecules is a brute-force nested loop:

```python
for mol in molecules:           # 10^6 - 10^7
    for pattern in smarts_lib:  # 100 - 3000
        mol.GetSubstructMatch(pattern)
```

For a typical PAINS filter (~480 patterns) over a 10 M ZINC subset, this is a multi-hour, single-core job. The community has built CPU-side wrappers around `FilterCatalog` ([rd_filters](https://github.com/PatWalters/rd_filters), [sa-filter](https://pypi.org/project/sa-filter/)) but none of them parallelize beyond Python `multiprocessing`.

### Why GPU is a natural fit here

Unlike MCS, SMARTS matching is **massively data-parallel at the outer loop**:
- Each molecule's match check is independent of every other molecule.
- Each pattern's match check is independent of every other pattern.
- The inner per-pair search is a *polynomial-time* subgraph isomorphism (VF2/Ullmann), not exponential backtracking.

The SIMT-unfriendly parts (state-stack management, ring-membership lookups, recursive SMARTS) are bounded: typical SMARTS patterns have 5–15 atoms, typical drug molecules ≤60 heavy atoms. Both fit comfortably in 64-bit bitsets, so a single warp can carry an entire match state in registers and shared memory.

### Why this gap is open

The leading GPU cheminformatics library, NVIDIA's [`nvMolKit`](https://github.com/NVIDIA-Digital-Bio/nvMolKit) (v0.4, Feb 2026), explicitly targets data-parallel-friendly primitives first: Morgan fingerprinting, Tanimoto/Cosine similarity, Butina clustering, ETKDG conformer generation, MMFF optimization. **Substructure search is not on the roadmap.** The general-graph GPU subgraph-matching literature ([Gunrock GSM, 2020](https://arxiv.org/abs/2003.01527)) targets large graphs (social networks, knowledge graphs) and is poorly tuned for the small, dense, labeled graphs typical of chemistry.

### Goals

1. Open-source GPU library providing batched SMARTS matching with a drop-in API compatible with RDKit's `GetSubstructMatches` and `FilterCatalog`.
2. Demonstrate ≥100× wall-clock speedup vs. RDKit single-threaded on the headline benchmark (PAINS catalog over 10 M ZINC compounds).
3. Bit-exact correctness vs. RDKit on a 1 M-pair correctness suite.
4. Reusable infrastructure (graph adapter, CI, benchmarking harness, conda packaging) that will be inherited by a follow-on MCS project (`cuda-fmcs`).

### Non-goals (v0)

- Full SMARTS specification coverage. v0 covers the ~95% subset actually used in PAINS / Brenk / REOS / ChEMBL alerts.
- Recursive SMARTS (`$(...)`). Defer to v0.2; falls back to CPU for now.
- Chirality / stereochemistry in matching. Defer to v0.2.
- Reaction SMARTS (`>>`). Out of scope; that is a separate project.
- Replacing the entire RDKit query system. Match the common-case API.

---

## 2. Related Work

### 2.1 CPU implementations

| Library | Approach | Notes |
|---|---|---|
| RDKit `GetSubstructMatches` | VF2-style backtracking | Single-threaded; the primary baseline |
| RDKit `FilterCatalog` | Catalog of named SMARTS, single-threaded | Used by PAINS / Brenk / NIH filters |
| RDKit `SubstructLibrary` | Pattern-fingerprint pre-screen + verify | The "fast path" but still CPU |
| OpenEye `OESubSearch` | Commercial; screen + verify pipeline | [Described publicly](https://www.eyesopen.com/blog/searching-speed-byte-accelerating-similarity-substructure-searches); closed source |
| ChemAxon JChem | Commercial; database-integrated | Closed; different niche (enterprise DBs) |
| [`rd_filters`](https://github.com/PatWalters/rd_filters) (Walters) | Python wrapper around `FilterCatalog` + `multiprocessing` | The community standard for parallel filtering today |
| [`sa-filter`](https://pypi.org/project/sa-filter/) | ChEMBL-23 alerts, RDKit-based | Same model as `rd_filters` |

### 2.2 Algorithmic background

| Algorithm | Year | Idea |
|---|---|---|
| Ullmann | 1976 | Backtracking with matrix-relaxation refinement |
| VF2 (Cordella et al.) | 2004 | State-space search with feasibility rules; RDKit's algorithm |
| BitBound (Swamidass & Baldi) | 2007 | Fingerprint-based bound for similarity, adapted to substructure |
| Glasgow Subgraph Solver | 2018 | SOTA exact subgraph isomorphism on general graphs |

VF2 is a strong choice on small dense labeled graphs (i.e., molecules) and is what we implement.

### 2.3 GPU subgraph-isomorphism prior art

| Reference | Hardware | Domain | Limitation for our use |
|---|---|---|---|
| Wang et al., "Fast Gunrock Subgraph Matching on GPUs", 2020 ([arxiv:2003.01527](https://arxiv.org/abs/2003.01527)) | CUDA | General graphs (social, web) | Tuned for large sparse graphs; molecular workloads (10⁷ small dense graphs) are not the target |
| GSI / GpSM / various academic GPU subgraph matchers | CUDA | Property-graph databases | Memory-bound; assume one query graph against one large data graph, not our M×N batched setting |
| FPGA substructure search ([arxiv:2109.06355](https://arxiv.org/abs/2109.06355)) | FPGA | Cheminformatics | FPGA, not GPU; Tanimoto only, not SMARTS |
| [gpusimilarity (Schrödinger)](https://github.com/schrodinger/gpusimilarity) | CUDA | Cheminformatics | Fingerprint similarity only, not substructure |

### 2.4 Where `cuda-smarts` sits

| Differentiator | Existing tools | `cuda-smarts` |
|---|---|---|
| Hardware | CPU (RDKit, JChem) or research GPU (Gunrock GSM) | Production-grade CUDA, consumer GPUs supported |
| Granularity | One molecule × one pattern per call | Batched **M patterns × N molecules** in a single kernel launch |
| API surface | `mol.GetSubstructMatches(patt)` (no batching) | `cuda_smarts.match(mols, patterns)` + `FilterCatalog` shim |
| Pattern coverage | Full SMARTS (RDKit) | ~95% of the patterns used in PAINS/Brenk/REOS/ChEMBL alerts |
| Distribution | pip / conda | pip + conda-forge from day one |

---

## 3. Technical Approach

We layer the implementation in three tiers, each independently useful. Tier A is a quick win; Tiers B and C are the core technical contribution.

### 3.1 Tier A: GPU pattern-fingerprint pre-screening

**Insight.** A SMARTS pattern that, e.g., requires an aromatic nitrogen attached to a carbonyl, can be summarized as a fixed set of fingerprint bits that **must** be set in any molecule that matches. If a target molecule's fingerprint is missing any of those bits, the pattern provably cannot match — no exact check needed.

**Implementation.**
1. At pattern-registration time, compile each SMARTS into:
   - A `pattern_fp` (set of required bits)
   - An RDKit query molecule (for the slow-path verify)
2. Stage all molecule fingerprints in GPU memory as a dense `N × 2048`-bit matrix.
3. Stage all pattern fingerprints as a dense `M × 2048`-bit matrix.
4. Kernel: for each (mol, pattern) pair, compute `(pattern_fp & ~mol_fp) == 0`. Output an `N × M` candidate bitmap.
5. Iterate non-zero entries of the bitmap on CPU and run RDKit's exact match as verification.

This alone delivers a 5–20× speedup on selective catalogs (most PAINS patterns reject >95% of compounds at this stage) and is essentially free engineering — it's a batched bitwise AND.

### 3.2 Tier B: Warp-level VF2 matching on GPU

This is the technical centerpiece.

**Mapping problem to hardware.**
- One warp (32 threads) handles one molecule.
- The 32 threads cooperatively explore the search tree for a single pattern (start by assigning each thread a different candidate starting atom).
- All molecule and pattern state lives in registers + shared memory; no per-thread heap allocation.

**Data structures, all 64-bit bitsets.**
- `mol_atoms`: which atom indices are in the molecule (always = `(1 << n_atoms) - 1`).
- `candidates[p]`: for pattern atom `p`, which molecule atoms are still feasible candidates.
- `mapped`: which molecule atoms are already mapped to pattern atoms.
- Adjacency is a small `64 × 64` bit matrix stored in shared memory (4 KB per molecule, fits 2–3 molecules per SM concurrently).

**Search loop.** Iterative DFS with an explicit stack in shared memory (no CUDA recursion, no dynamic-parallelism limit):

```
push initial state
while stack not empty:
    pop state
    if all pattern atoms mapped: report match, continue
    p = next unmapped pattern atom
    for each candidate m in candidates[p]:
        if feasible(p, m):           // VF2 feasibility rule
            push extended state
```

**SIMT-friendly feasibility check.** The VF2 feasibility test (atom-label match + bond-label match + look-ahead pruning) is rewritten as warp-collective bit operations: each lane checks one neighbor in parallel, results combined with `__ballot_sync`. This eliminates the per-thread divergence that kills naïve ports.

**Atom-size buckets.** Molecules are pre-sorted by atom count into three buckets:
- ≤32 atoms (the common case for drug-like): single warp, 32-bit bitsets, register-resident.
- 33–64 atoms: single warp, 64-bit bitsets, shared-memory adjacency.
- ≥65 atoms: CPU fallback.

This is the key insight that lets us avoid the trap Quer et al. (2019) hit with their GPU MCS implementation — they capped at 24 atoms due to CUDA's recursion depth limit. We sidestep both limits via iterative search and atom-size bucketing.

### 3.3 Tier C: Multi-pattern fused matching

The opportunity Tier B leaves on the table: when matching M patterns against N molecules, each molecule's adjacency matrix is loaded M times from global memory.

**Fused kernel.** Load each molecule once into shared memory, then iterate M patterns against it within the same kernel launch. Each warp processes one molecule; within the warp, the patterns are batched in groups of 4–8 (limited by register pressure).

**Pattern packing.** Patterns are pre-compiled into a compact "match script" — a linear sequence of `(atom_query, neighbor_pattern_atom, bond_query)` tuples — and packed into constant memory (read-only, cached across SMs). For a catalog of 480 PAINS patterns averaging 10 atoms, this is ~50 KB, well within constant memory's 64 KB limit.

**Expected impact.** On the catalog workload (M >> 1), Tier C delivers another 5–10× on top of Tier B, saturating GPU memory bandwidth instead of being compute-bound.

### 3.4 What we explicitly don't do

- **Recursive SMARTS** (`$(...)`): falls back to CPU. About 8% of PAINS patterns use it; this is acceptable.
- **Chirality** (`@`, `@@`): falls back to CPU.
- **Reaction SMARTS** (`>>`): not in scope.
- **Atom-list queries** with very large `[…]` enumerations: pre-expanded at compile time.

These will be flagged at compile time; users will see a one-time warning that pattern X uses unsupported features and will be matched on CPU.

---

## 4. Test Data Sources

All sources are public and freely redistributable.

### 4.1 Molecule libraries (targets)

| Dataset | Size | Use | Source |
|---|---|---|---|
| **ChEMBL 35** | ~2.4 M | Primary benchmark, drug-like compounds | https://www.ebi.ac.uk/chembl/ via [`chembl-downloader`](https://github.com/cthoyt/chembl-downloader) |
| **ZINC22 subset** | 10 M (sampled from 37 B) | Headline benchmark for scale | https://cartblanche22.docking.org/ |
| **DrugBank** | ~11 k | Approved drugs, correctness regression | https://go.drugbank.com/ |
| **ChEBI** | ~150 k | Includes natural products, edge cases | https://www.ebi.ac.uk/chebi/ |

### 4.2 SMARTS catalogs (queries)

| Catalog | # patterns | Source |
|---|---|---|
| **PAINS** (Baell & Holloway 2010) | 480 | RDKit `Data/Pains/wehi_pains.csv` |
| **Brenk** (Brenk et al. 2008) | ~100 | RDKit `FilterCatalog.BRENK` |
| **NIH** (NIH MLSMR alerts) | ~120 | RDKit `FilterCatalog.NIH` |
| **ChEMBL alerts** (8 sets combined) | ~3000 | [PatWalters/rd_filters](https://github.com/PatWalters/rd_filters) |
| **Lilly MedChem rules** | ~275 | [IanAWatson/Lilly-Medchem-Rules](https://github.com/IanAWatson/Lilly-Medchem-Rules) |
| **Daylight SMARTS examples** | ~50 | Spec test cases, parser correctness |

### 4.3 Benchmark tiers

| Tier | Targets × Patterns | Purpose | Wall-clock budget (RDKit baseline) |
|---|---|---|---|
| `tiny` | 1 k × 10 | CI smoke test | <10 s |
| `small` | 100 k × 100 | Per-commit benchmark | ~5 min |
| `medium` | 1 M × 480 (PAINS) | Realistic medicinal chemistry filter | ~1.5 h |
| `large` | 10 M × 480 (PAINS) | Headline benchmark | ~14 h projected |
| `catalog` | 1 M × 3000 (ChEMBL all alerts) | Stress test multi-pattern fusion (Tier C) | ~9 h projected |
| `correctness` | 1 M × 480 | Bit-exact agreement with RDKit | n/a |
| `pathological` | hand-picked recursive + large patterns | Coverage limits | n/a |

### 4.4 Reference numbers we publish

- **RDKit baseline**: single-thread `Chem.MolFromSmiles` + `mol.HasSubstructMatch(patt)` loop.
- **CPU SOTA**: `rd_filters` with 8-process `multiprocessing.Pool`.
- **GPU**: `cuda-smarts` v0.x on RTX 4090 (local dev) and A100 (cloud burst).

### 4.5 Headline benchmark we aim for

```
Workload: 10 M ZINC compounds × 480 PAINS patterns

RDKit single-thread:          ~14 hours (projected)
rd_filters, 8-process pool:    ~2 hours
cuda-smarts on RTX 4090:       ~90 seconds  (target)

Speedup: ~80× vs 8-core CPU, ~560× vs single-thread
```

Numbers will be measured, not projected, before release.

---

## 5. Repository Skeleton

```
cuda-smarts/
├── README.md                      # Pitch, install, quickstart, headline benchmark
├── LICENSE                        # Apache 2.0
├── CITATION.cff
├── CHANGELOG.md
├── CONTRIBUTING.md
├── pyproject.toml                 # scikit-build-core, Python ≥ 3.10
├── CMakeLists.txt
├── .clang-format / .clang-tidy
├── .github/
│   └── workflows/
│       ├── ci.yml                 # build + unit tests on Linux (gcc-12, clang-15)
│       ├── benchmark.yml          # nightly on self-hosted GPU runner
│       └── lint.yml
├── docs/
│   ├── design.md                  # this document
│   ├── algorithm.md               # VF2 primer + GPU adaptation notes
│   ├── smarts_coverage.md         # what's supported / what falls back
│   ├── api.md                     # Python + C++ API reference
│   └── benchmarks/                # one .md report per release tag
│
├── src/                           # C++/CUDA core
│   ├── core/
│   │   ├── mol_graph.hpp / .cpp   # GPU-friendly molecule representation
│   │   ├── pattern.hpp            # compiled SMARTS pattern
│   │   ├── smarts_compiler.cpp    # RDKit query mol → linear match script
│   │   └── fingerprint.cpp        # pattern fingerprint extraction
│   ├── cuda/
│   │   ├── prescreen.cu           # Tier A: fingerprint AND check
│   │   ├── match_warp.cu          # Tier B: warp-level VF2
│   │   ├── match_multi.cu         # Tier C: fused multi-pattern
│   │   ├── feasibility.cuh        # VF2 feasibility rules as warp ops
│   │   ├── bitset.cuh             # device bitset primitives
│   │   └── stack.cuh              # shared-memory iterative-DFS stack
│   ├── api/
│   │   ├── filter.cpp             # has_match(mols, patterns) → bool[N, M]
│   │   ├── catalog.cpp            # screen_catalog(mols, catalog) → alerts
│   │   └── matches.cpp            # get_matches(mol, pattern) → atom-index tuples
│   ├── cpu_fallback/
│   │   └── rdkit_fallback.cpp     # unsupported SMARTS features → RDKit
│   └── bindings/
│       └── python.cpp             # pybind11
│
├── python/cuda_smarts/
│   ├── __init__.py
│   ├── _core.pyi                  # type stubs
│   ├── api.py                     # high-level functional API
│   ├── catalog.py                 # FilterCatalog-compatible wrapper
│   └── compat.py                  # rdkit.Chem.FilterCatalog drop-in shim
│
├── tests/
│   ├── unit/
│   │   ├── test_compiler.py       # SMARTS → match script
│   │   ├── test_bitset.cpp        # gtest
│   │   ├── test_feasibility.cpp
│   │   └── test_api.py
│   ├── correctness/
│   │   ├── test_vs_rdkit.py       # 1 M ChEMBL × 480 PAINS; bit-exact
│   │   ├── test_pains_catalog.py
│   │   ├── test_recursive_fallback.py
│   │   └── test_pathological.py
│   └── conftest.py
│
├── benchmarks/
│   ├── run_benchmark.py
│   ├── tiers/
│   │   ├── tiny.py / small.py / medium.py / large.py / catalog.py
│   ├── baselines/
│   │   ├── rdkit_baseline.py
│   │   └── rd_filters_baseline.py
│   ├── plots/
│   │   └── make_plots.py          # speedup bars, scaling curves
│   └── results/                   # checked-in JSON per release
│
├── data/
│   ├── README.md
│   ├── download_chembl.py
│   ├── download_zinc.py
│   ├── catalogs/
│   │   ├── pains.csv
│   │   ├── brenk.csv
│   │   ├── nih.csv
│   │   ├── chembl_alerts.csv
│   │   └── lilly_medchem.csv
│   └── pathological/
│       └── recursive_smarts.smi
│
├── examples/
│   ├── 01_pains_filter.ipynb      # "filter your screening library in 1 minute"
│   ├── 02_custom_catalog.ipynb
│   ├── 03_drop_in_rdkit.ipynb     # API parity demo
│   └── 04_reaction_prep.ipynb     # functional-group annotation
│
└── admin/
    ├── container/
    │   └── Dockerfile             # CUDA 12.6 + RDKit + cuda-smarts
    └── conda-recipe/
        └── meta.yaml              # for conda-forge submission
```

### 5.1 Design rules

- **RDKit is the oracle.** The CPU fallback path is a vendored RDKit call, and every CI run cross-checks GPU results against RDKit on a 100 k-pair sample. Any mismatch fails the build.
- **Two API tiers.**
  - High-level: `cuda_smarts.filter(mols, catalog="PAINS")` for the 90% use case.
  - Low-level: `cuda_smarts.match(mols, patterns, return_indices=True)` for downstream tools.
- **`compat` module is the adoption lever.** `from cuda_smarts.compat import FilterCatalog as RDKitFilterCatalog` should make existing `rd_filters` users get GPU acceleration with zero code change beyond the import line.
- **Benchmarks are first-class.** Every tagged release ships with a `benchmarks/results/{tag}/` directory of JSON + plots, generated by CI on a self-hosted GPU runner. Reviewers and recruiters can verify claims at any time.
- **Reusability for `cuda-fmcs`.** `src/core/mol_graph.hpp`, `src/cuda/bitset.cuh`, the CI infrastructure, the data-download scripts, and the conda recipe are all designed to be lifted into the follow-on MCS project.

---

## 6. Milestones & Success Criteria

| Week | Phase | Deliverable |
|---|---|---|
| 1 | Profiling + scaffolding | RDKit baseline numbers across all tiers; repo skeleton; CI green on a no-op stub. Blog post #1: *"How slow is RDKit substructure search, really?"* |
| 2 | Tier A | Fingerprint pre-screen kernel; 5–20× speedup demonstrated on `medium` tier; correctness suite green |
| 3 | Tier B MVP | Warp-level VF2 working for non-recursive, non-chiral SMARTS; PAINS catalog passes |
| 4 | Tier B polish | Ring-membership queries, atom/bond property queries, full PAINS / Brenk / NIH coverage; 50–100× over RDKit single-thread |
| 5 | Tier C | Fused multi-pattern kernel; headline benchmark (10 M × 480) runs |
| 6 | Polish & release | Docs, examples, conda-forge submission, v0.1.0 tag. Blog post #2: announcement with numbers |

### Definition of success

- Working `pip install cuda-smarts` and `conda install -c conda-forge cuda-smarts`
- ≥100× speedup on the headline benchmark vs. RDKit single-thread (≥10× vs. `rd_filters` 8-process)
- Bit-exact correctness on ≥99.5% of (mol, pattern) pairs in the correctness suite (mismatches must be in documented fallback categories)
- 2 blog posts and 1 ChemRxiv preprint
- ≥50 GitHub stars within 3 months of v0.1 release (proxy for community pickup)
- ≥3 external issues or PRs from real users

### Risks & mitigations

| Risk | Mitigation |
|---|---|
| Recursive SMARTS coverage is more important than expected for real users | CPU fallback is in place from day one; track which patterns fall back and prioritize for v0.2 |
| RTX 4090 / consumer GPU performance is worse than projected because of fewer SMs | Validate Tier B on A100 in week 3; if consumer-GPU numbers are not competitive, reposition as a datacenter-GPU tool |
| Bit-exact correctness with RDKit turns out to require matching subtle SMARTS-semantics edge cases | Vendor an RDKit-call-based ground-truth oracle; treat mismatches as bugs, not features |
| `nvMolKit` announces SMARTS support mid-project | Open a coordination issue on their repo; pivot toward Tier C (multi-pattern fused) as the unique contribution they won't have day one |

---

## 7. References

### SMARTS specification & RDKit
1. Daylight SMARTS theory. http://www.daylight.com/dayhtml/doc/theory/theory.smarts.html
2. Landrum, G. RDKit: Open-source cheminformatics. https://www.rdkit.org/
3. RDKit `GetSubstructMatches` documentation. https://www.rdkit.org/docs/GettingStartedInPython.html
4. RDKit `FilterCatalog` documentation. https://www.rdkit.org/docs/source/rdkit.Chem.rdfiltercatalog.html
5. RDKit Book: substructure search and threading. https://www.rdkit.org/docs/RDKit_Book.html

### Algorithms
6. Ullmann, J. R. "An algorithm for subgraph isomorphism." *J. ACM* 23(1), 1976. DOI: 10.1145/321921.321925
7. Cordella, L. P., Foggia, P., Sansone, C., & Vento, M. "A (sub)graph isomorphism algorithm for matching large graphs." *IEEE T-PAMI* 26(10), 2004. DOI: 10.1109/TPAMI.2004.75 (VF2)
8. Ehrlich, H.-C. & Rarey, M. "Systematic benchmark of substructure search in molecular graphs — From Ullmann to VF2." *J. Cheminformatics*, 2012. https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3586954/
9. Swamidass, S. J. & Baldi, P. "Bounds and algorithms for fast exact searches of chemical fingerprints in linear and sublinear time." *J. Chem. Inf. Model.* 47(2), 2007. (BitBound for pre-screening.)
10. McCreesh, C., Prosser, P., & Trimble, J. "The Glasgow Subgraph Solver: using constraint programming to tackle hard subgraph isomorphism problem variants." *ICGT*, 2020.

### GPU subgraph matching
11. Wang, L., Yang, Y., Davis, T. A., & Owens, J. D. "Fast Gunrock Subgraph Matching (GSM) on GPUs." 2020. https://arxiv.org/abs/2003.01527
12. Almasri, M. et al. "Parallelizing Maximal Clique Enumeration on GPUs." 2022. https://arxiv.org/abs/2212.01473
13. Wang, M. et al. "GSI: GPU-friendly Subgraph Isomorphism." *ICDE* 2020.

### Structural alerts & filtering
14. Baell, J. B. & Holloway, G. A. "New substructure filters for removal of pan assay interference compounds (PAINS) from screening libraries..." *J. Med. Chem.* 53, 2010. (PAINS.)
15. Brenk, R. et al. "Lessons learnt from assembling screening libraries for drug discovery for neglected diseases." *ChemMedChem* 3(3), 2008. (Brenk filters.)
16. Walters, W. P., Stahl, M. T., & Murcko, M. A. "Virtual screening — an overview." *Drug Discov. Today* 3(4), 1998. (REOS.)
17. Bruns, R. F. & Watson, I. A. "Rules for identifying potentially reactive or promiscuous compounds." *J. Med. Chem.* 55(22), 2012. (Lilly medchem rules.) Code: https://github.com/IanAWatson/Lilly-Medchem-Rules
18. Chakravorty, S. J. et al. "Nuisance Compounds, PAINS Filters, and Dark Chemical Matter in the GSK HTS Collection." *SLAS Discov.* 23(6), 2018. (Survey of SMARTS-filter catalogs in industrial practice.)
19. Saubern, S., Guha, R., & Baell, J. B. "KNIME Workflow to Assess PAINS Filters in SMARTS Format. Comparison of RDKit and Indigo Cheminformatics Libraries." *Mol. Inf.* 30(10), 2011. (Documents PAINS conversion to SMARTS, RDKit-vs-Indigo differences.)

### Software & datasets
20. NVIDIA `nvMolKit`. https://github.com/NVIDIA-Digital-Bio/nvMolKit
21. Walters, W. P. `rd_filters`. https://github.com/PatWalters/rd_filters
22. `sa-filter`. https://pypi.org/project/sa-filter/
23. ChEMBL. https://www.ebi.ac.uk/chembl/
24. Hoyt, C. T. "Improving reproducibility of cheminformatics workflows with `chembl-downloader`." 2025. https://arxiv.org/abs/2507.17783
25. ZINC22. Tingle, B. I. et al. "ZINC-22 — A Free Multi-Billion-Scale Database of Tangible Compounds for Ligand Discovery." *J. Chem. Inf. Model.* 63(4), 2023. https://cartblanche22.docking.org/
26. ChEMBL Structure Pipeline. https://github.com/chembl/ChEMBL_Structure_Pipeline
27. Community thread on parallel SMARTS filtering: https://github.com/rdkit/rdkit/discussions/7277

---

## 8. Open Questions

1. **Should the v0 API match RDKit's exactly, or offer a more batch-native shape?** Current plan: ship both — `compat.FilterCatalog` mirrors RDKit's per-molecule API, while `cuda_smarts.match(mols, patterns)` is the native batch shape. Real users will pull us toward one or the other.

2. **How important is the `get_matches` (return atom indices) path vs. just `has_match` (boolean)?** Indices cost roughly 2× memory and ~30% more time. We assume both are needed because reaction-template applications require indices. Validate with potential users early.

3. **Should the project also support OpenEye/ChemAxon-style SMARTS extensions** (e.g. recursive `$(...)` with extra operators)? Defer; stick to Daylight SMARTS in v0 and only add what real users ask for.

4. **conda-forge vs. NVIDIA NGC for distribution?** Plan: conda-forge primary (matches RDKit's distribution), NGC as a future option if NVIDIA's biology team takes notice.

5. **Project naming and future merger.** `cuda-smarts` and `cuda-fmcs` (the planned MCS follow-on) share ~60% of their codebase. Open question: ship as two separate packages with a shared `cuda-cheminfo-core` dependency, or as one umbrella package with submodules? Decide before v0.2.
