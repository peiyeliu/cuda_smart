"""DRAFT reproducer (not filed). nvMolKit 0.7.0: the SubstructLibrary path silently drops matches that the raw hasSubstructMatch API (and RDKit) find.
`[A&#6]` / `[A;#6]` (aliphatic AND atomic number 6) on plain methane: RDKit True, raw API True, SubstructLibrary.getMatches returns nothing. Library and raw API are compared on identical input; `[#6]`, `[C]`, `[A]` agree."""
import numpy as np, rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
from nvmolkit.substruct_library import SubstructLibrary
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
def lib_has(m, q):
    lib = SubstructLibrary(SubstructSearchConfig(batchSize=1024, algorithm="dfs"), True); lib.addMols([m]); lib.finalize(); return len(np.asarray(lib.getMatches(q).result())) > 0
for smi, sma in [("C", "[A&#6]"), ("C", "[A;#6]"), ("CCO", "[A&#6]"), ("C", "[#6]"), ("C", "[C]"), ("C", "[A]")]:
    m = Chem.MolFromSmiles(smi); q = Chem.MolFromSmarts(sma)
    print(f"{smi:4s} {sma:8s} RDKit={m.HasSubstructMatch(q)!s:5} raw API={bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0])!s:5} SubstructLibrary={lib_has(m, q)!s:5}")
