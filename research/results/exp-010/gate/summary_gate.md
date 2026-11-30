# exp-010 X0 / H6a: gate section for summary.md (owner <worker-1>)

Status: **all X0 gates complete and passed** (main, warm policies on ChEMBL, warm policies on edge100k).

## H6a on ChEMBL 36 and edge100k (job exp-010-20261126-174739-7l3v, code commit 2491432)

**0 output differences and 0 digest mismatches** against the library as shipped, in 195 comparisons: 5 workloads x (ChEMBL 36 full,
2,854,800 molecules in 12 files; edge100k) x 3 arms (G = CUDA, CE-d2, CE-c2 = CPU engine in 22 single-threaded worker processes).

| workload | library output compared | patterns | answered by RDKit (patterns) | RDKit pair share, ChEMBL (G) | sub-catalogs (G) |
|---|---|---|---|---|---|
| w1a medchem, all 23 sets | pass_filter, status, reasons | 2458 | 28 (26 > 32 pattern atoms, 2 bond stereo) | 1.25e-2 | 3 |
| w1b rd_filters, all 8 sets | full output table and the passing subset (property filters included) | 1251 | 25 (> 32 pattern atoms) | 2.11e-2 | 1 |
| w1b_default rd_filters as shipped | same | 91 | 0 | 1.16e-3 | 1 |
| w2 skfp Klekota-Roth | uint8 matrix | 4860 | 2 (> 32 pattern atoms) | 1.57e-3 | 4 |
| nc RDKit fr_, count > 0 | uint8 matrix | 85 | 0 | 1.16e-3 | 1 |

Molecules answered entirely by RDKit (> 256 atoms, isotope > 255 or no atoms): 3,299 of ChEMBL, 1,862 of edge100k.
Full table (escapes, re-launches, per arm): `gate/coverage.md`; per file: `<job>/gate/runs.jsonl`; reference digests: `<job>/gate/ref_{chembl,edge}.json`.

## Warm policies on ChEMBL 36, for X2 / H6d (job exp-010-20261126-181328-m1f0, code commit 5f4c007)

**0 differences, 0 digest mismatches in 240 comparisons**: 10 rd_filters policies (policies.json) x 12 files (2,854,800 molecules) x 2 arms,
G (cold, one policy per run) and Gw (each file packed once, saved, loaded and matched by every policy), against the library as shipped.
The CPU engine was not run per policy (X2 does not time it; it is gated on w1b and w1b_default above). Library references for all ten
policies (pol1-pol3 are the ones Pw is checked against): `exp-010-20261126-181328-m1f0/gate/refs.json`, `ref_chembl.json`. Peak summed PSS 10.4 GB.

| policy | rule sets | patterns | answered by RDKit | RDKit pair share (G) |
|---|---|---|---|---|
| pol1 | Inpharmatica | 91 | 0 | 1.16e-3 |
| pol2 | PAINS | 481 | 25 | 5.31e-2 |
| pol3 | BMS, Dundee, Glaxo | 340 | 0 | 1.16e-3 |
| pol4 | BMS | 180 | 0 | 1.17e-3 |
| pol5 | Dundee | 105 | 0 | 1.16e-3 |
| pol6 | Glaxo | 55 | 0 | 1.16e-3 |
| pol7 | SureChEMBL | 166 | 0 | 1.16e-3 |
| pol8 | MLSMR | 116 | 0 | 1.16e-3 |
| pol9 | Inpharmatica, LINT, PAINS | 629 | 25 | 4.09e-2 |
| pol10 | all eight | 1251 | 25 | 2.11e-2 |

## Warm policies on edge100k (job exp-010-20261127-064929-jfo0, snapshot d85dba0, repository commit 8085c0e)

**0 differences, 0 digest mismatches in 20 comparisons** (10 policies x G and Gw, 100,000 molecules; 1,862 answered entirely by RDKit,
1 invalid row). RDKit pair share (G) 1.9e-2 (pol1, 3-8) to 7.0e-2 (pol2); escapes at most 6,714 pairs (pol10). Engine, adapters and
policy file unchanged since the earlier gates. Peak summed PSS 6.2 GB. References: `<job>/gate/ref_edge.json`.

## What the claim rests on (state these with H6a)
- **W1a reference** = medchem 2.1.1 with `n_jobs=22`, `batch_size=200` (its own option, plan C2; step0.md). Default batching vs batched:
  0 differences on 300 molecules. Our medchem output has the library's `pass_filter`, `status`, `reasons` columns but **not `mol`** (the
  parsed input molecule, which the adapter does not send back from the workers).
- **W2 is not a flat substructure match.** skfp's tree skips a pattern when atom counts are below a node requirement, and those counts ignore
  explicit hydrogen neighbours, so some bits of deuterated molecules are 0 in the library although the SMARTS matches (6 of 20,000
  molecules in a pre-check). The adapter applies the same requirement filter after matching, with counts from the library's own method.
  Upstream draft (not posted): `upstream_drafts.md`.
- edge100k enters as the canonical SMILES of the stored molecules (`edge.smi`), because the libraries take SMILES; the one molecule whose
  SMILES does not parse is left out for w2 / nc (their libraries raise on it) and is an invalid row for medchem / rd_filters.
- Exactness is equality with these library versions on RDKit 2026.03.6, on these corpora. ZINC-10M is gated inside X5.

## Run conditions
Untimed run (walls in runs.jsonl are not results). 16 pack tasks per chunk, 22 workers, `--mem 22`. Peak summed PSS of the gate's process
tree **25.8 GB, above the plan's 24 GB target** (w2 arms 24.3-25.8 GB: reference matrix, our matrix and the comparison temporary are held
together, plus idle library workers). Other workloads <= 15.5 GB. Snapshot vs commit and the killed earlier attempts: `gate/NOTES.md`.
