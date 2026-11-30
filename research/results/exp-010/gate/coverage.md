# exp-010 X0 gate (H6a): exactness and coverage

Reference = the library as shipped (arm L; medchem with its `batch_size` option, plan C2). `diff` = molecules whose output differs.

## Result

| workload | corpus | arm | files | molecules | excluded | diff | digest mismatches | job(s) |
|---|---|---|---|---|---|---|---|---|
| w1a | edge | G | 1 | 100000 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1a | edge | CE-d2 | 1 | 100000 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1a | edge | CE-c2 | 1 | 100000 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1a | chembl | G | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1a | chembl | CE-d2 | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1a | chembl | CE-c2 | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1b | edge | G | 1 | 100000 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1b | edge | CE-d2 | 1 | 100000 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1b | edge | CE-c2 | 1 | 100000 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1b | chembl | G | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1b | chembl | CE-d2 | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1b | chembl | CE-c2 | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1b_default | edge | G | 1 | 100000 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1b_default | edge | CE-d2 | 1 | 100000 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1b_default | edge | CE-c2 | 1 | 100000 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1b_default | chembl | G | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1b_default | chembl | CE-d2 | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w1b_default | chembl | CE-c2 | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w2 | edge | G | 1 | 99999 | 1 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w2 | edge | CE-d2 | 1 | 99999 | 1 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w2 | edge | CE-c2 | 1 | 99999 | 1 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w2 | chembl | G | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w2 | chembl | CE-d2 | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| w2 | chembl | CE-c2 | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| nc | edge | G | 1 | 99999 | 1 | 0 | 0 | exp-010-20261126-174739-7l3v |
| nc | edge | CE-d2 | 1 | 99999 | 1 | 0 | 0 | exp-010-20261126-174739-7l3v |
| nc | edge | CE-c2 | 1 | 99999 | 1 | 0 | 0 | exp-010-20261126-174739-7l3v |
| nc | chembl | G | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| nc | chembl | CE-d2 | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| nc | chembl | CE-c2 | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-174739-7l3v |
| pol1 | chembl | G | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol1 | chembl | Gw | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol2 | chembl | G | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol2 | chembl | Gw | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol3 | chembl | G | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol3 | chembl | Gw | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol4 | chembl | G | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol4 | chembl | Gw | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol5 | chembl | G | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol5 | chembl | Gw | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol6 | chembl | G | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol6 | chembl | Gw | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol7 | chembl | G | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol7 | chembl | Gw | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol8 | chembl | G | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol8 | chembl | Gw | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol9 | chembl | G | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol9 | chembl | Gw | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol10 | chembl | G | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol10 | chembl | Gw | 12 | 2854800 | 0 | 0 | 0 | exp-010-20261126-181328-m1f0 |
| pol1 | edge | G | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol1 | edge | Gw | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol2 | edge | G | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol2 | edge | Gw | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol3 | edge | G | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol3 | edge | Gw | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol4 | edge | G | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol4 | edge | Gw | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol5 | edge | G | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol5 | edge | Gw | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol6 | edge | G | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol6 | edge | Gw | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol7 | edge | G | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol7 | edge | Gw | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol8 | edge | G | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol8 | edge | Gw | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol9 | edge | G | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol9 | edge | Gw | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol10 | edge | G | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |
| pol10 | edge | Gw | 1 | 100000 | 0 | 0 | 0 | exp-010-20261127-064929-jfo0 |

## Coverage: what RDKit answers

`RDKit patterns` are evaluated by RDKit on every molecule; `RDKit molecules` (> 256 atoms, isotope > 255 or no atoms) get every pattern from RDKit;
`escapes` are (molecule, pattern) pairs over the step budget. `RDKit pair share` = pairs answered by RDKit (escapes included) / (molecules x patterns).

| workload | corpus | arm | patterns | RDKit patterns | sub-catalogs | RDKit molecules | invalid | escapes | RDKit pair share | re-launches (hits, escapes) |
|---|---|---|---|---|---|---|---|---|---|---|
| w1a | edge | G | 2458 | 28 | 3 | 1862 | 1 | 12110 | 2.98e-02 | 0, 0 |
| w1a | edge | CE-d2 | 2458 | 28 | - | 1862 | 1 | 14 | 2.98e-02 | 0, 0 |
| w1a | edge | CE-c2 | 2458 | 28 | - | 1862 | 1 | 0 | 2.98e-02 | 0, 0 |
| w1a | chembl | G | 2458 | 28 | 3 | 3299 | 0 | 16663 | 1.25e-02 | 0, 0 |
| w1a | chembl | CE-d2 | 2458 | 28 | - | 3299 | 0 | 0 | 1.25e-02 | 0, 0 |
| w1a | chembl | CE-c2 | 2458 | 28 | - | 3299 | 0 | 0 | 1.25e-02 | 0, 0 |
| w1b | edge | G | 1251 | 25 | 1 | 1862 | 1 | 6714 | 3.83e-02 | 0, 0 |
| w1b | edge | CE-d2 | 1251 | 25 | - | 1862 | 1 | 0 | 3.82e-02 | 0, 0 |
| w1b | edge | CE-c2 | 1251 | 25 | - | 1862 | 1 | 0 | 3.82e-02 | 0, 0 |
| w1b | chembl | G | 1251 | 25 | 1 | 3299 | 0 | 15163 | 2.11e-02 | 0, 0 |
| w1b | chembl | CE-d2 | 1251 | 25 | - | 3299 | 0 | 0 | 2.11e-02 | 0, 0 |
| w1b | chembl | CE-c2 | 1251 | 25 | - | 3299 | 0 | 0 | 2.11e-02 | 0, 0 |
| w1b_default | edge | G | 91 | 0 | 1 | 1862 | 1 | 0 | 1.86e-02 | 0, 0 |
| w1b_default | edge | CE-d2 | 91 | 0 | - | 1862 | 1 | 0 | 1.86e-02 | 0, 0 |
| w1b_default | edge | CE-c2 | 91 | 0 | - | 1862 | 1 | 0 | 1.86e-02 | 0, 0 |
| w1b_default | chembl | G | 91 | 0 | 1 | 3299 | 0 | 0 | 1.16e-03 | 0, 0 |
| w1b_default | chembl | CE-d2 | 91 | 0 | - | 3299 | 0 | 0 | 1.16e-03 | 0, 0 |
| w1b_default | chembl | CE-c2 | 91 | 0 | - | 3299 | 0 | 0 | 1.16e-03 | 0, 0 |
| w2 | edge | G | 4860 | 2 | 4 | 1862 | 0 | 0 | 1.90e-02 | 2, 0 |
| w2 | edge | CE-d2 | 4860 | 2 | - | 1862 | 0 | 0 | 1.90e-02 | 0, 0 |
| w2 | edge | CE-c2 | 4860 | 2 | - | 1862 | 0 | 0 | 1.90e-02 | 0, 0 |
| w2 | chembl | G | 4860 | 2 | 4 | 3299 | 0 | 0 | 1.57e-03 | 26, 0 |
| w2 | chembl | CE-d2 | 4860 | 2 | - | 3299 | 0 | 0 | 1.57e-03 | 0, 0 |
| w2 | chembl | CE-c2 | 4860 | 2 | - | 3299 | 0 | 0 | 1.57e-03 | 0, 0 |
| nc | edge | G | 85 | 0 | 1 | 1862 | 0 | 0 | 1.86e-02 | 0, 0 |
| nc | edge | CE-d2 | 85 | 0 | - | 1862 | 0 | 0 | 1.86e-02 | 0, 0 |
| nc | edge | CE-c2 | 85 | 0 | - | 1862 | 0 | 0 | 1.86e-02 | 0, 0 |
| nc | chembl | G | 85 | 0 | 1 | 3299 | 0 | 0 | 1.16e-03 | 0, 0 |
| nc | chembl | CE-d2 | 85 | 0 | - | 3299 | 0 | 0 | 1.16e-03 | 0, 0 |
| nc | chembl | CE-c2 | 85 | 0 | - | 3299 | 0 | 0 | 1.16e-03 | 0, 0 |
| pol1 | chembl | G | 91 | 0 | 1 | 3299 | 0 | 0 | 1.16e-03 | 0, 0 |
| pol1 | chembl | Gw | 91 | 0 | 1 | 3299 | 0 | 0 | 1.16e-03 | 0, 0 |
| pol2 | chembl | G | 481 | 25 | 1 | 3299 | 0 | 3648 | 5.31e-02 | 0, 0 |
| pol2 | chembl | Gw | 481 | 25 | 1 | 3299 | 0 | 3648 | 5.31e-02 | 0, 0 |
| pol3 | chembl | G | 340 | 0 | 1 | 3299 | 0 | 5348 | 1.16e-03 | 0, 0 |
| pol3 | chembl | Gw | 340 | 0 | 1 | 3299 | 0 | 5348 | 1.16e-03 | 0, 0 |
| pol4 | chembl | G | 180 | 0 | 1 | 3299 | 0 | 5340 | 1.17e-03 | 0, 0 |
| pol4 | chembl | Gw | 180 | 0 | 1 | 3299 | 0 | 5340 | 1.17e-03 | 0, 0 |
| pol5 | chembl | G | 105 | 0 | 1 | 3299 | 0 | 0 | 1.16e-03 | 0, 0 |
| pol5 | chembl | Gw | 105 | 0 | 1 | 3299 | 0 | 0 | 1.16e-03 | 0, 0 |
| pol6 | chembl | G | 55 | 0 | 1 | 3299 | 0 | 8 | 1.16e-03 | 0, 0 |
| pol6 | chembl | Gw | 55 | 0 | 1 | 3299 | 0 | 8 | 1.16e-03 | 0, 0 |
| pol7 | chembl | G | 166 | 0 | 1 | 3299 | 0 | 0 | 1.16e-03 | 0, 0 |
| pol7 | chembl | Gw | 166 | 0 | 1 | 3299 | 0 | 0 | 1.16e-03 | 0, 0 |
| pol8 | chembl | G | 116 | 0 | 1 | 3299 | 0 | 8 | 1.16e-03 | 0, 0 |
| pol8 | chembl | Gw | 116 | 0 | 1 | 3299 | 0 | 8 | 1.16e-03 | 0, 0 |
| pol9 | chembl | G | 629 | 25 | 1 | 3299 | 0 | 4832 | 4.09e-02 | 0, 0 |
| pol9 | chembl | Gw | 629 | 25 | 1 | 3299 | 0 | 4832 | 4.09e-02 | 0, 0 |
| pol10 | chembl | G | 1251 | 25 | 1 | 3299 | 0 | 15163 | 2.11e-02 | 0, 0 |
| pol10 | chembl | Gw | 1251 | 25 | 1 | 3299 | 0 | 15163 | 2.11e-02 | 0, 0 |
| pol1 | edge | G | 91 | 0 | 1 | 1862 | 1 | 0 | 1.86e-02 | 0, 0 |
| pol1 | edge | Gw | 91 | 0 | 1 | 1862 | 1 | 0 | 1.86e-02 | 0, 0 |
| pol2 | edge | G | 481 | 25 | 1 | 1862 | 1 | 1824 | 6.97e-02 | 0, 0 |
| pol2 | edge | Gw | 481 | 25 | 1 | 1862 | 1 | 1824 | 6.97e-02 | 0, 0 |
| pol3 | edge | G | 340 | 0 | 1 | 1862 | 1 | 1810 | 1.87e-02 | 0, 0 |
| pol3 | edge | Gw | 340 | 0 | 1 | 1862 | 1 | 1810 | 1.87e-02 | 0, 0 |
| pol4 | edge | G | 180 | 0 | 1 | 1862 | 1 | 1812 | 1.87e-02 | 0, 0 |
| pol4 | edge | Gw | 180 | 0 | 1 | 1862 | 1 | 1812 | 1.87e-02 | 0, 0 |
| pol5 | edge | G | 105 | 0 | 1 | 1862 | 1 | 0 | 1.86e-02 | 0, 0 |
| pol5 | edge | Gw | 105 | 0 | 1 | 1862 | 1 | 0 | 1.86e-02 | 0, 0 |
| pol6 | edge | G | 55 | 0 | 1 | 1862 | 1 | 0 | 1.86e-02 | 0, 0 |
| pol6 | edge | Gw | 55 | 0 | 1 | 1862 | 1 | 0 | 1.86e-02 | 0, 0 |
| pol7 | edge | G | 166 | 0 | 1 | 1862 | 1 | 0 | 1.86e-02 | 0, 0 |
| pol7 | edge | Gw | 166 | 0 | 1 | 1862 | 1 | 0 | 1.86e-02 | 0, 0 |
| pol8 | edge | G | 116 | 0 | 1 | 1862 | 1 | 0 | 1.86e-02 | 0, 0 |
| pol8 | edge | Gw | 116 | 0 | 1 | 1862 | 1 | 0 | 1.86e-02 | 0, 0 |
| pol9 | edge | G | 629 | 25 | 1 | 1862 | 1 | 2416 | 5.77e-02 | 0, 0 |
| pol9 | edge | Gw | 629 | 25 | 1 | 1862 | 1 | 2416 | 5.77e-02 | 0, 0 |
| pol10 | edge | G | 1251 | 25 | 1 | 1862 | 1 | 6714 | 3.83e-02 | 0, 0 |
| pol10 | edge | Gw | 1251 | 25 | 1 | 1862 | 1 | 6714 | 3.83e-02 | 0, 0 |

## Patterns routed to RDKit

- **w1a** (2458 patterns): 28 patterns answered by RDKit (GPU and CPU engine): bond stereo: 2; more than 32 pattern atoms (match steps) or too deeply nested atom expression: 26
  - medchem reference check: default batching vs `batch_size` on 300 molecules: 0 differences
- **w1b** (1251 patterns): 25 patterns answered by RDKit (GPU and CPU engine): no compiler rejections; more than 32 pattern atoms (match steps) or too deeply nested atom expression: 25
- **w1b_default** (91 patterns): 0 patterns answered by RDKit (GPU and CPU engine): no compiler rejections
- **w2** (4860 patterns): 2 patterns answered by RDKit (GPU and CPU engine): no compiler rejections; more than 32 pattern atoms (match steps) or too deeply nested atom expression: 2
- **nc** (85 patterns): 0 patterns answered by RDKit (GPU and CPU engine): no compiler rejections
- **pol1** (91 patterns): 0 patterns answered by RDKit (GPU and CPU engine): no compiler rejections
- **pol2** (481 patterns): 25 patterns answered by RDKit (GPU and CPU engine): no compiler rejections; more than 32 pattern atoms (match steps) or too deeply nested atom expression: 25
- **pol3** (340 patterns): 0 patterns answered by RDKit (GPU and CPU engine): no compiler rejections
- **pol4** (180 patterns): 0 patterns answered by RDKit (GPU and CPU engine): no compiler rejections
- **pol5** (105 patterns): 0 patterns answered by RDKit (GPU and CPU engine): no compiler rejections
- **pol6** (55 patterns): 0 patterns answered by RDKit (GPU and CPU engine): no compiler rejections
- **pol7** (166 patterns): 0 patterns answered by RDKit (GPU and CPU engine): no compiler rejections
- **pol8** (116 patterns): 0 patterns answered by RDKit (GPU and CPU engine): no compiler rejections
- **pol9** (629 patterns): 25 patterns answered by RDKit (GPU and CPU engine): no compiler rejections; more than 32 pattern atoms (match steps) or too deeply nested atom expression: 25
- **pol10** (1251 patterns): 25 patterns answered by RDKit (GPU and CPU engine): no compiler rejections; more than 32 pattern atoms (match steps) or too deeply nested atom expression: 25
