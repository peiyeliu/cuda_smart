import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
m = Chem.MolFromSmiles('Cc1c(Br)[nH]c2ccccc12.c1ccccc1'); q = Chem.MolFromSmarts('[!h]([h1,A2H])!@[x0,H4;#35]')
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
print("molecule", 'Cc1c(Br)[nH]c2ccccc12.c1ccccc1', "SMARTS", '[!h]([h1,A2H])!@[x0,H4;#35]')
print("RDKit HasSubstructMatch:", m.HasSubstructMatch(q))
print("nvMolKit hasSubstructMatch (raw API):", bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0]))
