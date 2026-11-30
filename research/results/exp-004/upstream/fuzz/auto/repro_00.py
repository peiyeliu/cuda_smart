import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
m = Chem.MolFromSmiles('Cc1ccccc1.c1ccncc1'); q = Chem.MolFromSmarts('[#35;C]')
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
print("molecule", 'Cc1ccccc1.c1ccncc1', "SMARTS", '[#35;C]')
print("RDKit HasSubstructMatch:", m.HasSubstructMatch(q))
print("nvMolKit hasSubstructMatch (raw API):", bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0]))
