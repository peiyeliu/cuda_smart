# Licences: code and result data

| Material | Licence |
|---|---|
| Code: `python/`, `csrc/`, `src/`, `scripts/`, `tools/`, `tests/`, `experiments/`, `data/scripts/`, `legacy/`, build and environment files, and every script (`.py`, `.sh`) wherever it lies (including those under `repro/` and `research/results/`) | Apache-2.0 (`LICENSE`) |
| Result data: `research/results/` and `repro/figures/data/` (measurements, summaries, tables, figures, run records) | CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`), except as listed below |
| Everything else (README files, `release/`, `research/notebook/`, `repro/` outside `repro/figures/data/`) | as before, under the repository's `LICENSE`, except as listed below |

Attribution for CC BY 4.0 material: the author named in `CITATION.cff`, with the repository URL
https://github.com/peiyeliu/cuda_smart.

## Third-party material: not relicensed, original terms apply

The files below are, or contain, material that comes from other sources. Neither licence of this repository is granted for that
material. Where a file mixes it with our measurements, the licence above covers only our own contribution. Where we are unsure which terms
apply, we say so instead of relicensing.

| Files | Third-party content | Terms |
|---|---|---|
| `tests/data/chembl36_sample1000.smi`, `experiments/exp-001/subsample_100k_seed0_ids.txt`, `research/results/exp-001/parse_failures.txt` | ChEMBL 36 molecules or identifiers | CC BY-SA 3.0 (attribution, share-alike), https://www.ebi.ac.uk/chembl/ |
| `research/results/exp-001/disagreements/` | ChEMBL molecules and identifiers; catalog pattern strings (next row but one) | CC BY-SA 3.0 for the ChEMBL content |
| `research/results/exp-004/metamorphic/e4_reparse_diffs_vs_rdkit.json`, `research/results/exp-004/metamorphic/rdkit_reparse/`, `repro/rdkit_reparse/reparse_cases.json` | ChEMBL molecules (SMILES, RDKit binaries); catalog pattern strings | CC BY-SA 3.0 for the ChEMBL content |
| `experiments/exp-001/catalogs/`, `research/results/exp-007/catalogs/catalog_K1155.smarts`, compiled catalogs `experiments/*/catalog/**/*.npz` and `experiments/exp-005/catalog_v2_nodedup.npz` | the 1,155-pattern union of RDKit `FilterCatalog` sets (PAINS, BRENK, NIH, ZINC, ChEMBL and others) | distributed with RDKit (BSD-3-Clause); the individual filter sets have their own publications and sources (the ChEMBL sets come from ChEMBL, CC BY-SA 3.0). Unsure per pattern: not relicensed |
| `research/results/**/nv/supported_patterns.json`, `research/results/**/e7_predicates.csv` | pattern strings or fragments of that catalog | as the previous row (unsure) |
| `research/results/exp-005/upstream/`, `research/results/**/nv_er_exactness.json`, `research/results/exp-005/*/worktree-outputs/data/er/`, `repro/nvmolkit/er_pattern_*.py`, `repro/nvmolkit/expected/er_pattern_*.txt` | queries (and compiled queries) of the Ehrlich–Rarey benchmark, from the SIGMo repository; minimised molecules derived with them | Apache-2.0 (SIGMo); derived from Ehrlich & Rarey 2012: cite both |
| `research/results/exp-004/fuzz/`, `research/results/exp-004/fuzz_gpu_raw/`, `research/results/exp-004/fuzz_gpu_libapi/`, `research/results/exp-004/upstream/fuzz/` | generated patterns, part of them mutations of the catalog patterns; minimised test molecules | generator output is ours; the catalog-derived part is as in the catalog row (unsure) |
| `research/results/exp-009/` | queries and molecules of the Ehrlich–Rarey benchmark (SIGMo repository) quoted in result rows; output text of SIGMo and the Intel toolchain | Apache-2.0 (SIGMo) for the benchmark strings, cite both; program output not claimed |
| `research/results/exp-014/`, `research/results/exp-015/` | pattern strings of the RDKit catalog union, generated patterns derived from it and ChEMBL molecules quoted in defect cases | as the catalog and ChEMBL rows (unsure per pattern: not relicensed) |
| `data/zinc/tranche_index.tsv` | listing of ZINC20 tranche files and sizes | ZINC terms, https://zinc.docking.org (unsure; not relicensed) |

Also: molecule or pattern strings quoted inside any other result file or log (for example nvMolKit reproducer patterns in logs
and summaries) keep the terms of their source (ChEMBL, RDKit catalog, SIGMo). Library and tool names, output text of third-party programs in
logs are not claimed. Pattern sets of the application study (medchem, rd_filters,
scikit-fingerprints, talus) are not redistributed; see `research/results/exp-010/licences.md`. This table is the authors' inventory, not
legal advice.
