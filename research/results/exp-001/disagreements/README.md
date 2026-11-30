# E4 — nvMolKit 0.7.0 vs RDKit ground truth (full ChEMBL 36, 2,854,800 mols × 1127 supported patterns = 3.2e9 pairs)
GT = `data/chembl36/gt/R3_full.npz` (RDKit HasSubstructMatch per pattern, restricted to the 1127 patterns nvMolKit accepts). Script `experiments/exp-001/e4_exactness.py`; raw numbers `../e4_exactness.json`.

| config | FP | FN | hits nv / GT |
|---|---|---|---|
| lib dfs b2048 | 0 | 208 | 17,997,663 / 17,997,871 |
| lib gsi b1024 | 0 | 214 | 17,997,657 / 17,997,871 |
| raw dfs b4096 | 0 | 208 | same |
| raw gsi b4096 | 0 | 208 | same |

Zero false positives (rule-of-three 95% upper bound on FP rate ≈ 3/3.2e9 ≈ 9e-10 per pair). False-negative rate 6.5e-8 per pair (1.2e-5 of true hits). Only **3 patterns** disagree; all four configs agree with each other except lib-GSI (+6).

| pattern id (family) | SMARTS | FN | smallest example | provisional cause |
|---|---|---|---|---|
| 1042 (CHEMBL_SureChEMBL) | `[C&!$(CN)](=O)!@[C;h1,h2;H1,H2][F,Cl,Br,I]` | 128 (all 4) | `O=C[C@H](Br)CBr` (6 atoms; RDKit matches, nvMolKit not) | `h` (implicit-H count) primitive on an atom whose H is written inside brackets (`[C@H]`: explicit H=1, implicit 0, total 1). RDKit's `h` query accepts it, nvMolKit's packed implicit-H count apparently does not (H-count semantics) |
| 829 (CHEMBL_Inpharmatica) | `[$([!#1&!#6&!#7&!#8&!#9&!#15&!#16&!#17&!#35&!#53]~*),$([...&h])]` | 80 (all 4) | `[SeH2]` (1 atom; matches via the `&h` branch) | same `h` semantic with bracket H |
| 879 (CHEMBL_Inpharmatica) | `a1aaaa2ccc3ccccc3c12` | 6 (**lib-GSI only**) | 74-atom polycyclic fullerene-like mol (`COC1CC(=O)CC23C4=c5c6...`) | GSI-path search/queue overflow not recovered by the library's RDKit fallback (DFS and raw GSI are correct); hypothesis, not verified in source |

Full example records: `top10_examples.json` (only 3 patterns exist). Candidate upstream reports (do not file yet): the `h`/explicit-H discrepancy and the lib-GSI overflow miss. The `h` cause is a hypothesis from the example; confirm with `getNumImplicitHs` handling in `molecules.cpp` before reporting.
Note: the 28 unsupported patterns (chirality, fragment queries, >32 recursive, etc., see `../nv/supported_patterns.json`) are excluded, not counted as disagreements.
