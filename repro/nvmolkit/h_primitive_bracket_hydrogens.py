"""DRAFT reproducer (not filed). nvMolKit 0.7.0, raw API: the SMARTS `h` (implicit-H count) primitive disagrees with RDKit when the hydrogens are written inside the atom bracket (including isotope-labelled atoms).
RDKit counts them (GetTotalNumHs(includeNeighbors=False)); nvMolKit's implicit-H field is 0 for them: false negatives for h1/h2/h3 and false positives for h0 / !h. `H` (total H) is unaffected."""
import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
for smi, sma in [("[CH](F)(Cl)Br", "[C;h1]"), ("[15OH2]", "[h2]"), ("[15OH2]", "[h0]"), ("[15OH2]", "[!h]"), ("[11CH3]O", "[h3]"), ("[11CH3]O", "[h0]"), ("C(F)(Cl)Br", "[C;h1]"), ("[CH](F)(Cl)Br", "[C;H1]")]:
    m = Chem.MolFromSmiles(smi); q = Chem.MolFromSmarts(sma); rd = m.HasSubstructMatch(q); nv = bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0])
    print(f"{smi:16s} {sma:9s} RDKit={rd!s:5} nvMolKit={nv!s:5} {'<-- MISMATCH' if rd != nv else ''}")
