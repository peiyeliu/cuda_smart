# K = 447 vs 552 (and bond 20 vs 16): reconciliation (<worker-1>)
Computed from experiments/exp-003/catalog/catalog_v2.npz (script inline in this note's commit; reproducible with np.load).
| quantity | E7 (exp-001, catalog_stats.py) | compiler v2 | meaning |
|---|---|---|---|
| unique atom predicates in the 1155 top-level patterns | **447** (unique `MolFragmentToSmarts` strings of pattern atoms) | **447** (`np.unique(steps.pred)`) | identical after bytecode canonicalisation; no merging/splitting happened |
| unique atom predicates used inside recursive `$()` environments | not counted | 165 (of which **105** occur only inside environments) | atoms of the 366 environment sub-patterns |
| **total predicate table K (P-bitmatrix predicate bits)** | – | **552 = 447 + 105** | what the GPU evaluates per atom |
| recursive environments R | 366 (unique `$()` strings) | 366 | same; matrix has NB = K + R = 918 bits per atom (<worker-2> quotes 813 = 447 + 366 for pattern preds + envs only in an earlier layout; v2.1 schedule uses all 552) |
| bond predicates | 20 (unique textual DescribeQuery of pattern bonds) | 16 (unique 10-class masks in top-level steps/back; 10 inside environments, union 16) | textual variants collapse to the same class mask |
**What the paper should quote:** "447 distinct atom predicates in the 1155 patterns (10,750 atom occurrences, 4.2% unique; E7), 366 distinct recursive environments (1,046 occurrences, 35%), compiled to a table of K = 552 atom predicates (the 447 plus 105 that appear only inside environments) and R = 366 environments." For per-atom cost statements use K + R = 918 bits. Bond predicates: 20 textual / 16 compiled masks.
Note (<worker-2>'s 813-bit remark): 447 + 366 = 813 counts top-level predicates only; the implemented schedule has 552 + 366 = 918 bits per atom (about 15 u64).
