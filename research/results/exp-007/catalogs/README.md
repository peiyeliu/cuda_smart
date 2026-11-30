# exp-007 B: public SMARTS catalog pool (post-hoc extension; no existing verdict changes)

**Not tracked on the release branch (`release-prep`):** the pattern lists derived from CDK (LGPL) — `pool.tsv`, `drops.tsv`, `catalog_K*.smarts` — are gitignored; rebuild them (deterministic, same SHA-256) with `python experiments/exp-007/build_catalogs.py` after fetching the raw CDK files at the pinned commit (see below). They remain in the history of branch `exp-007`.

Built by `experiments/exp-007/build_catalogs.py` (deterministic; seed 0 for the shuffle). Result: **7,605 unique patterns** (the plan expected 7–9k and said the largest point is then the full pool; `K = 8k` was therefore dropped, the series is **K_pat ∈ {1155, 2000, 3000, 5000, 7605}**). Files: `pool.tsv` (pool_id, first source, source name, all sources, SMARTS), `catalog_K<k>.smarts` (the first k pool patterns, one per line; nested prefixes), `drops.tsv`, `stats.json`, `compile_stats.json`.

## Sources (public; nothing synthetic)
| source | patterns taken | where from | licence / terms |
|---|---|---|---|
| C1k | 1,155 | the paper's catalog, `experiments/exp-001/catalogs/union.csv` (RDKit FilterCatalog, 13 families) | RDKit (BSD-3-Clause) |
| Klekota–Roth | 4,860 string literals | CDK `KlekotaRothFingerprinter.java` (Klekota & Roth, Bioinformatics 2008) | CDK is LGPL-2.1-or-later (`raw/CDK_LICENSE.txt`); only the SMARTS strings are extracted, the Java files are not committed |
| PubChem | 618 | CDK `PubchemFingerprinter.java`, the SMARTS passed to `countSubstructure` (every key is used as has-match ≥ 1; count thresholds of the original fingerprint are not reproduced) | CDK LGPL-2.1+; PubChem fingerprint specification is public domain (NCBI) |
| InteLigand / Laggner functional groups | 307 | CDK `SMARTS_InteLigand.txt` (written by C. Laggner, © 2005 Inte:Ligand) | as distributed in CDK (LGPL-2.1+); copyright notice kept in the source file |
| MACCS | 163 of 166 | RDKit `MACCSkeys.smartsPatts` (entries with SMARTS "?" skipped) | RDKit BSD-3-Clause (MACCS keys: MDL) |
| E&R | 619 | `data/er/query.smarts` (SIGMo repo pinned commit b470d3c, Apache-2.0; derived from Ehrlich & Rarey 2012); the reduced set has no single-atom queries | Apache-2.0 |
| RDKit FilterCatalog | 0 new | all FilterCatalog sets the installed RDKit offers (BRENK, CHEMBL_*, NIH, PAINS_A/B/C, ZINC) are already in C1k | — |
CDK commit pinned: `2883a854064690b92ec0299ba5c399b6d7480d51 2026-11-24T13:59:20Z` (github.com/cdk/cdk, main on 2026-11-24). Raw files (gitignored in `raw/`, re-fetched from raw.githubusercontent.com at that commit) and their SHA-256:
- `CDK_LICENSE.txt` ff7c97939bbe385b950aab505ca9378ffa717f23e9c3753a825430b661c36ff6
- `KlekotaRothFingerprinter.java` cc02848329834a225d8e9411345d80c8bed8d06b1433b0e1d686f57949828e75
- `PubchemFingerprinter.java` 079c92fed1e7700974782b3dc80139867d5e6e960c3ef46a8c0763413bfd168e
- `SMARTS_InteLigand.txt` 21ea618cc4559a0def4294a5c467f37d81cff6b847d0fb307fdac12474faf6be
- `StandardSubstructureSets.java` 1390d82b539b0a6a29ecf2efdb178f0324cb9e8774e2c329577c9053008f2182
- `SubstructureFingerprinter.java` 69f9e8bead03bc5c7239d909ce7b0821e2ec7c1083bc57560e3a73b75abc00af
- `cdk_commit.txt` c368afa31d2062769934452161cebb144f69a6c0b32102cae9ffe147699706b7
- `maccs.txt` 643249f0745bf5cc1b50631f9557eb325421d10a2bfaefb9cf184af7d2765e48
Please verify licence compatibility before redistributing the pattern lists outside this repository (CDK is LGPL-2.1+; SMARTS strings are short expressions, but the decision is the author's).

## Parsing, dedup, drops
Every pattern is parsed with RDKit (`Chem.MolFromSmarts`); the dedup key is `Chem.MolToSmarts` of the parsed query (exact string match, not graph isomorphism, so some semantically equal patterns remain). **117 drops** (`drops.tsv`): 116 duplicates (a duplicate keeps its first occurrence and records all sources in `pool.tsv`), 1 unparseable (InteLigand "Salt": `([-1,-2,…]).([+1,…])`). Unique by first source: C1k 1155, Klekota–Roth 4849, PubChem 616, E&R 538, InteLigand 305, MACCS 142.

## Nested series and compiler facts
Order = C1k (ids 0–1154, unchanged) then the other 6,450 shuffled with `numpy.random.default_rng(0)`; K_pat series are prefixes. Compiled with compiler v2 (predicate statistics from the seed-1 sample, `compile_stats.json`): 

| K_pat | supported by the compiler | predicate bits K | environments R |
|---|---|---|---|
| 1155 | 1155 | 552 | 366 |
| 2000 | 2000 | 670 | 431 |
| 3000 | 2999 | 776 | 485 |
| 5000 | 4996 | 892 | 564 |
| 7605 | 7597 | 1056 | 684 |
Patterns the compiler rejects go to RDKit as before (8 at the full pool). The full pool exceeds the K ≤ 1000-bit limit (1,056 predicate bits), so it needs the sub-catalog split.

## Ground truth
Seed-0 100k: `experiments/exp-007/gt_pool.py 100k` (RDKit has-match, 22 processes, exp-004 watchdog; patterns whose GT times out are flagged and excluded for every tool). Full ChEMBL: only columns ≥ 1155 are computed; columns 0–1154 are `R3_full.npz` (exp-001). GT matrices live in gitignored `data/exp007/gt/`.

## GT files (job exp-007-20261124-100201-hibl, `--mem 12`; gitignored under `data/exp007/gt/`)
- `gt_100k.npz` (row int64, col int32) = job 3ih6; `gt_100k_int32.npz` (row int32, col uint16) = re-run in the sharded script, **identical hit set** (32,756,169 hits, 0 flagged).
- `gt_full.npz`: ChEMBL 36 full × pool columns 1155–7604 (6,450 patterns): **917,595,314 hits**, 0 flagged/timeouts, 4,758 s on 22 processes; columns < 1155 come from `data/chembl36/gt/R3_full.npz` (exp-001). Row = global molecule index (int32), col = pool id (uint16).
- First attempt of the full job (4iw5) was killed at 23 GB RSS (hit lists accumulated in the parent); no result of it was used.
