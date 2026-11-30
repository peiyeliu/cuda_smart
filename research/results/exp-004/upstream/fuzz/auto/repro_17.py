import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
m = Chem.MolFromSmiles('O[C@H]1c2nccnc2CN1c1ccccn1'); q = Chem.MolFromSmarts('a-;@[h1&!R6](@[#7])~O')
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
print("molecule", 'O[C@H]1c2nccnc2CN1c1ccccn1', "SMARTS", 'a-;@[h1&!R6](@[#7])~O')
print("RDKit HasSubstructMatch:", m.HasSubstructMatch(q))
print("nvMolKit hasSubstructMatch (raw API):", bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0]))
