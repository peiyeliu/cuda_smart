# Data acquisition scripts

Nothing here is run by the tests. All data land under `data/` (git-ignored). Each script prints its source's terms and checks checksums.

| Data | Script | Terms | Checksum |
|---|---|---|---|
| **ChEMBL 36** (2,854,815 rows) + seeded 100k subsamples | `prepare_chembl.py --out data/chembl36 --seeds 0 1` | CC BY-SA 3.0 (attribution, share-alike), https://www.ebi.ac.uk/chembl/ | chemreps `f9c2fa73…cc4`, verified by the script |
| **E&R reduced set** (619 queries, 114,901 molecules; SIGMo repo, pinned commit `b470d3c0…`) | `download_er.py --out data/er` | Apache-2.0 (SIGMo); derived from Ehrlich & Rarey 2012: cite both | `query.smarts 80e009e6…`, `data.smarts 04371f72…`, verified |
| **ZINC-10M** sample | recipe below (not redistributed) | ZINC: no redistribution of major portions; check https://zinc.docking.org terms | `results/exp-004/zinc/zinc10m.sha256` |
| Fuzz patterns, edge-case set | recipe below | generated, nothing downloaded | seeds below |

The 1,155-pattern catalog is `experiments/exp-001/catalogs/union.csv` (RDKit FilterCatalog union; in the repository; columns: `experiments/exp-001/catalogs/README.md`, where `chirality` is explained).

## ZINC-10M recipe (data are **not** shipped; whether the ID list may be shipped is an author decision)
Details and counts: `results/exp-004/zinc/README.md`. Steps (all scripts in this directory, they print progress and are resumable):
1. `zinc_crawl.py` lists ZINC20 2D tranche files at https://files.docking.org/2D/ → `data/zinc/tranche_index.tsv`; pool = first-level tranches with MW letter C–H and logP letter B–I (1,721 files).
2. `zinc_sample.py` streams each file once and keeps each line with probability p = 0.00693 (`data/zinc/sample_p.json`), per-file RNG seeded `crc32(tranche+file) ^ 0x5eed0` (~87 GB transfer, ~2 h).
3. `zinc_assemble.py` drops duplicate substance IDs (first occurrence in sorted part order) and draws exactly 10,000,000 with `numpy.random.default_rng(0).choice(n, 10_000_000, replace=False)` → `zinc10m.smi.gz`; compare to the checksum above. ZINC is a live resource: the same seeds on a later snapshot give a different sample.
4. `zinc_parse.py` / `build_blobstore.py` parse to RDKit blobs (`data/zinc/blobs.bin`).

## Fuzz patterns and edge-case set (seeds)
- Fuzz SMARTS (100,000 patterns, seed 0; about 80 % from a grammar over the SMARTS primitives, 20 % mutations of catalog patterns, `H` and `h` oversampled): `python experiments/exp-004/fuzz_gen.py --n 100000 --seed 0 --out out/fuzz` (deterministic given the seed; the archived list is `results/exp-004/fuzz/patterns.tsv.gz`). The paper's source set holds 99,983 of them: 17 are left out because RDKit's own search ran too long (`experiments/splits/fuzz_excluded/`).
- Edge-case molecule set: `python experiments/exp-004/edge_set.py` (seed 2, drawn disjoint from the seed-0 evaluation sample; needs ChEMBL prepared as above).
