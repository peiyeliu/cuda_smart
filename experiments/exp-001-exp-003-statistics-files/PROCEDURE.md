# exp-001, exp-003 (statistics files): how to reproduce the paper's results

One section per result group of the paper, under its label in `EXPERIMENTS.md`, which says where the paper prints it (some numbers listed here are not printed there). Paths are relative to the repo.

## E9

Catalog and data set statistics: the 1,155-pattern union catalog and its family map, the ChEMBL 36 molecule statistics, and the predicate statistics of the catalog. Static properties, no timed run. The pattern counts of the E4 catalogs are in the E4 section (`experiments/exp-020-R4/PROCEDURE.md`).

### Code

```bash
git checkout 882ead0e0a1a      # pin (dev, tag pin/exp-001-exp-003-statistics-files/882ead0e0a1a)
```

The three scripts below produced the committed files at the release commit `164521b6` ("cuda-smarts 0.1.0: code and research records"); the pin `882ead0e0a1a` is a later commit of `dev`. Evidence that the scripts and the files are unchanged between them (run from the repository root; prints nothing):

```bash
git diff --stat 164521b6 882ead0e0a1a -- experiments/exp-001/extract_catalogs.py experiments/exp-001/prep_chembl.py experiments/exp-003/catalog_stats_seed1.py experiments/exp-001/catalogs results/exp-001/data_stats.json results/exp-003/seed1_stats
git merge-base --is-ancestor 164521b6 882ead0e0a1a && echo ancestor
```

### Environment
Conda environment of `results/exp-001/env/conda_env.yml` (Python 3.14, RDKit `librdkit` 2026.03.6); creation log and notes in the same folder. ChEMBL 36 `chembl_36_chemreps.txt.gz` (sha256 `f9c2fa730ac5000da9b0c0d4033c99bfd8fe2b99950f19df1d842c6e73dd7cc4`, from `results/exp-020/pod0_cpu/data-manifest.json`) is in the gitignored `data/chembl36/`. The files were made on the local machine in the release phase (before the pods); this static row has no job record.

### Steps
```bash
python experiments/exp-001/extract_catalogs.py      # RDKit FilterCatalog, 13 families -> experiments/exp-001/catalogs/union.csv, family_map.csv
python experiments/exp-001/prep_chembl.py           # reads data/chembl36/chembl_36_chemreps.txt.gz -> results/exp-001/data_stats.json (and the mol chunks, gitignored)
python experiments/exp-003/catalog_stats_seed1.py 22   # argument = number of processes -> results/exp-003/seed1_stats/e7_stats.json, e7_predicates.csv
```
The counts that come from `union.csv` alone are printed by (from the repository root; output at the time of writing: 1155 patterns, natoms 1-29, median 8, mean 9.31, recursive 187, disconnected 25, `chirality` column 73; that column marks ring-bond marks, not chirality, see `experiments/exp-001/catalogs/README.md`):
```bash
python3 -c "
import csv, statistics as st
r = list(csv.DictReader(open('experiments/exp-001/catalogs/union.csv')))
n = [int(x['natoms']) for x in r]
print(len(r), min(n), max(n), st.median(n), round(st.mean(n), 2),
      sum(x['recursive'] not in ('', '0') for x in r), sum(x['disconnected'] not in ('', '0') for x in r), sum(x['chirality'] not in ('', '0') for x in r))"
```

The predicate matrix rows with and without deduplication, the matrix sizes S in bytes for W = 1, 2, 4 (S = 3072 W^2 + 1024 W + 8 W (K + R)), and the chiral and bond-stereo marks of the patterns are printed by (CPU only; prints `True 552 366 918 [11440, 29024, 82624]`, `False 13579 1046 14625 [121096, 248336, 521248]` and `0 0`):
```bash
PYTHONPATH=python python3 -c "
import csv
from rdkit import Chem
from cuda_smarts.compile2 import compile_v2
S = [r['smarts'] for r in csv.DictReader(open('experiments/exp-001/catalogs/union.csv'))]
for dedup in (True, False):
    C = compile_v2(S, {}, dedup=dedup)[0]; K, R = len(C.preds), len(C.rec_order)
    print(dedup, K, R, K + R, [3072*W*W + 1024*W + 8*W*(K + R) for W in (1, 2, 4)])
Q = [Chem.MolFromSmarts(s) for s in S]
print(sum(any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in q.GetAtoms()) for q in Q), sum('/' in s or chr(92) in s for s in S))
"
```

### Outputs and reported numbers
| Reported number | File and field |
|---|---|
| 1,155 patterns in 13 families, 1,585 family rows | `experiments/exp-001/catalogs/union.csv` (rows) and `family_map.csv` (rows; column `family`: PAINS_A 16, PAINS_B 55, PAINS_C 409, BRENK 105, NIH 180, ZINC 50, CHEMBL_BMS 180, Dundee 105, Glaxo 55, Inpharmatica 91, LINT 57, MLSMR 116, SureChEMBL 166) |
| atoms per pattern 1-29, median 8, mean 9.31 | `union.csv` column `natoms`; mean also `e7_stats.json` `atoms_per_pattern_mean` 9.307 |
| 187 patterns with recursive SMARTS, 25 disconnected, 73 with ring-bond marks (`@`, `!@`), none with chirality or bond stereo | `union.csv` columns `recursive`, `disconnected`, `chirality` (counts of non-zero; the last column marks ring-bond marks); 187 also `e7_stats.json` `patterns_with_recursive`; no chirality or bond stereo: second command above (`0 0`) |
| ChEMBL 36: 2,854,815 records, 2,854,800 parsed, 15 failed, mean 31.1 heavy atoms, 68,277 above 64 and 15,892 above 128 heavy atoms | `results/exp-001/data_stats.json`: `total`, `parsed`, `failed`, `heavy_mean` (31.125), `n_gt64`, `n_gt128` |
| matrix rows with deduplication 918 (K = 552 predicate rows + R = 366 environment rows), without 14,625 (13,579 + 1,046), 15.9 times; S = 11,440 / 29,024 / 82,624 bytes, without deduplication 121,096 / 248,336 / 521,248 bytes (W = 1, 2, 4) | second command above; 552 and 366 are also in `results/exp-020/example_figure/example_figure.json` (field `catalog`). Bond expressions are not rows: each search step holds its bond mask. `e7_stats.json` counts the pattern predicates outside recursive environments (`atom_T` 10,750 / `atom_K` 447, `bond_T` 10,685 / `bond_K` 20, `rec_T` 1,046 / `rec_K` 366); its atom and bond counts are not the matrix rows |

Notebook entry: none (static row, no run); <coordinator> decides whether a notebook entry is needed.
