import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
m = Chem.MolFromSmiles('CC(C)O'); q = Chem.MolFromSmarts('[H1&h0;!$([h2])]')
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
print("molecule", 'CC(C)O', "SMARTS", '[H1&h0;!$([h2])]')
print("RDKit HasSubstructMatch:", m.HasSubstructMatch(q))
print("nvMolKit hasSubstructMatch (raw API):", bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0]))
