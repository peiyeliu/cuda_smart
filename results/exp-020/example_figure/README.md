# Example for the paper's figure: one recursive SMARTS, compiled

Made by `python research/results/exp-020/example_figure/example_figure.py` (repository root, conda env `cs_v5`, RDKit 2026.03.6, CPU, a few seconds). Output: `example_figure.json`, whose `commit` field is the code commit it ran on (`dev`; `csrc/` and `python/` are the same as the pinned rc4 `d7b4bb70`, the compiler files are unchanged since). The catalog is `experiments/exp-001/catalogs/union.csv` (1,155 patterns) compiled with `compile_v2` and an empty predicate-frequency table (as `tests/cpu/conftest.py`), so predicate ids are those of this compile (552 distinct atom predicates, 366 distinct environments).

**Pattern** (id 619 of the union, families CHEMBL_BMS and NIH): `C(=O)[C&H1,C&H2][Cl,Br,I,$(OS(=O)=O)]`, 4 atoms, one recursive environment `OS(=O)=O` inside atom 3.
**Second pattern sharing predicates** (id 672): `C(=[#7])[Cl,Br,I,$(OS(=O)=O)]`; shared with 619: atom predicates 125 (`C`) and 207 (`[Cl,Br,I,$(OS(=O)=O)]`), hence also environment 138. Predicate 207 is used by 5 patterns (617, 619, 621, 672, 673), 125 by 280.

What the JSON holds:
- `predicates`: the four distinct atom predicates of 619 (ids 125 `C`, 126 `O`, 206 `[C&H1,C&H2]`, 207 the halogen-or-sulfonate atom), each as its bytecode (stack machine: `PRIM` primitive with lo..hi range, `AND`, `OR`, `NOT`, `REC` environment id, `END`), and the other patterns using it.
- `environments`: environment 138 (`OS(=O)=O`) as its own match steps (O, S, =O, =O; step predicates 126, 143, 126, 126) and the predicates that reference it (207, 208).
- `schedule_for_this_pattern`: evaluation order of the shared schedule restricted to what 619 needs (125, 143, 126, env 138, 206, 207).
- `pattern_rows`: the pattern as the kernel's step rows (predicate id, parent step, bond mask decoded to classes, back edges for ring closures; none here). Step order equals the SMARTS atom order for this pattern.
- `molecule`: CHEMBL1989735 `CCOC(=O)COS(=O)(=O)C(F)(F)F` (ethyl triflyloxyacetate, 14 heavy atoms); environment 138 holds on atom 6 (the oxygen between the CH2 and the sulfur).
- `matches`: RDKit `GetSubstructMatches(uniquify=False)` = one match, atoms (3, 4, 5, 6) (pattern atoms C, O, CH2, O-S); the Python reference matcher over the compiled steps finds exactly the same single embedding (3, 4, 5, 6); the CPU engine (`cuda_smarts.match`, backend cpu) and `HasSubstructMatch` agree: pattern 619 true, pattern 672 false. The engine returns one bit per molecule and pattern, not atom indices, so the indices come from RDKit and the reference matcher over the same compiled rows.
Bond mask classes: bit c = bond type (c mod 5: single, double, triple, aromatic, other) and ring flag (c >= 5); a SMARTS bond with no symbol means single or aromatic.
No absolute paths; no raw data is stored (the molecule is one SMILES from ChEMBL 36, release `chembl_36_chemreps.txt.gz`, sha256 in `research/results/exp-020/pod0_cpu/data-manifest.json`).
