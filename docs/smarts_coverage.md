# SMARTS coverage

Every result equals RDKit's `Mol.HasSubstructMatch(query)` with default parameters. What the compiled engines (CPU engine and CUDA kernels) answer
themselves, and what is answered by RDKit inside the same call, is listed here. Each line below has a test in `tests/cpu/test_smarts_coverage.py`, which
reads this behaviour from the compiler (`Matcher.rdkit_patterns`, `Matcher.stats`) and compares the result with RDKit.

## Patterns

A pattern is **compiled** unless it appears in the next table. Compiled patterns include:

| Feature | Example |
|---|---|
| Element, aromatic and aliphatic atoms, `*`, `A`, `a`, `#n` | `[#6]`, `c`, `[A]` |
| Charge, isotope, explicit and total hydrogens, degree, valence, connectivity | `[N+]`, `[13C]`, `[CH3]`, `[D3]`, `[v4]`, `[X4]` |
| Ring membership and size, ring connectivity, ring bonds | `[R]`, `[r5]`, `[R2]`, `[x2]` |
| Heteroatom neighbours, hybridisation, `h` (implicit hydrogens) | `[z2]`, `[Z1]`, `[^2]`, `[h1]` |
| Boolean logic on atoms and bonds: `!`, `&`, `,`, `;` | `[C,N;!R]`, `[#6]=,#[#8]` |
| Bond types and `~`, ring and non-ring bond primitives | `C-,=C`, `C!@C`, `C@C` |
| Recursive SMARTS `$()`, also nested and inside Boolean expressions | `[$([OX2H])]`, `[C;!$(C=O)]` |
| Disconnected patterns | `C.C` |
| Numeric values up to 32,767 | `[D257]` |

## Patterns answered by RDKit

| Reason | Example | Notes |
|---|---|---|
| Atom chirality (`@`, `@@`) | `[C@H](F)(Cl)Br`, `[C;@]` | RDKit's default substructure match ignores chirality; the pattern is routed anyway so that no behaviour depends on our reading of it |
| Bond stereo (`/`, `\`) | `C/C=C/C` | same |
| More than 32 pattern atoms | a 33-atom chain | the match order has one step per pattern atom and the kernels' step arrays hold 32 steps; the compiler itself already marks a pattern with more than 64 atoms as unsupported. In both cases the pattern is answered by RDKit and no error is raised (`Matcher.rdkit_patterns`) |
| A numeric value above 32,767 | `[D40000]` | |
| SMARTS that RDKit cannot parse | `[C;i]` | `Matcher` raises `ValueError` for these before compiling |

`Matcher.rdkit_patterns` lists the routed patterns of a catalog. Their results are exact because RDKit answers them.

## Molecules

| Molecule | Handling |
|---|---|
| Up to `max_atoms` atoms (default 256, option 128), any element and charge, isotopes up to 255 | compiled path (packed with 1, 2 or 4 words per adjacency row) |
| More than `max_atoms` atoms | every pattern answered by RDKit (`stats["rdkit_mols"]`); with `oversized="gpu"` (CUDA backend, mode 13, tile in global memory) molecules of up to 1,024 atoms are answered on the GPU; above 1,024 atoms always RDKit |
| An isotope label above 255 | RDKit |
| No atoms (empty SMILES) | RDKit |
| Unparsable input | `ValueError`, or an all-`False` row with `invalid="false"` |

## Pairs

A (molecule, pattern) pair whose search exceeds the step budget is **escaped** and answered by RDKit (`stats["escaped_pairs"]`). When the search of a nested
environment (`$()`) overflows, the arms with a shared matrix (`SharedPred`, `+CountFilter`, `+Trie`, trie only and the controls) escape every supported pattern of that
molecule in the sub-catalog being matched, and the per-pair arm escapes the patterns that use that environment, so a budget never causes a silent miss. Before v0.2.0 the
count-filter arms could reject a pattern from incomplete counts.
