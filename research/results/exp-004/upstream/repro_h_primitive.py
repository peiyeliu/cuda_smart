"""Standalone reproducer (DRAFT, not filed): nvMolKit hasSubstructMatch disagrees with RDKit for the SMARTS `h` (implicit-H count) primitive on atoms whose hydrogens are written inside brackets.
Run: python repro_h_primitive.py   (needs rdkit + nvmolkit, one GPU)"""
import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
cases = [("[CH](F)(Cl)Br", "[C;h1]"), ("[C@H](F)(Cl)Br", "[C;h1]"), ("C(F)(Cl)Br", "[C;h1]"), ("[CH](F)(Cl)Br", "[C;H1]"),
         ("[SeH2]", "[Se;h2]"), ("[SeH2]", "[Se;H2]"), ("O=C[C@H](Br)CBr", "[C;h1][Br]")]
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
print(f"{'molecule':18s} {'SMARTS':14s} RDKit  nvMolKit  atom0: GetNumImplicitHs / GetTotalNumHs()")
for smi, sma in cases:
    m = Chem.MolFromSmiles(smi); q = Chem.MolFromSmarts(sma); rd = m.HasSubstructMatch(q)
    for algo in ("dfs", "gsi"):
        nv = bool(hasSubstructMatch([m], [q], SubstructSearchConfig(algorithm=algo))[0, 0])
        if algo == "dfs": res = nv
    a = m.GetAtomWithIdx(0)
    print(f"{smi:18s} {sma:14s} {rd!s:6} {res!s:8} {a.GetNumImplicitHs()} / {a.GetTotalNumHs()}   {'<-- MISMATCH' if rd != res else ''}")
