# nvMolKit 0.7.0 reproducers (nothing is filed or posted)
Each `*.py` is a standalone script (run with `python -I file.py`; needs RDKit 2026.03.6, nvMolKit 0.7.0 — the latest release as of 2026-11-22 — and a CUDA GPU) that prints RDKit's `HasSubstructMatch` next to nvMolKit's answer for a minimal (molecule, SMARTS) pair. `run_all.py` runs all of them in fresh interpreters and compares with `expected/`. Unposted issue texts are not part of this repository.
| files | finding (raw `hasSubstructMatch` unless noted) |
|---|---|
| `h_primitive_*.py` | SMARTS `h` ignores hydrogens written inside atom brackets (`[CH](F)(Cl)Br` vs `[C;h1]`; isotope-labelled atoms) |
| `element_conjunction.py` | AND of two element primitives behaves like one of them (`[#35;C]` matches methane) |
| `numeric_wraparound.py` | numeric query values >255 wrap modulo 256 (`[D257]` ≡ `[D1]`) |
| `library_prescreen.py` | `SubstructLibrary` returns no match for `[A&#6]` where the raw API and RDKit match |
| `er_pattern_*.py` | queries of the Ehrlich & Rarey benchmark (SIGMo copy): `-!:` aromatic chains give false positives (083, 222, 431, 542, 615), recursive SMARTS with ring bonds give false negatives (255, 273, 312, 543); root causes not isolated |
Found with our exactness harness (RDKit as ground truth) on ChEMBL, ZINC, a SMARTS fuzzer and the E&R set; see the paper's section on the differential audit for rates. `../rdkit_reparse/` holds the RDKit-only reproducer for the SMILES re-parse sensitivity (E4).
