import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
m = Chem.MolFromSmiles('[14CH2]c1cccc(-c2ccccc2)c1.c1ccccc1'); q = Chem.MolFromSmarts('[#5,a](-[h2]):c')
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
print("molecule", '[14CH2]c1cccc(-c2ccccc2)c1.c1ccccc1', "SMARTS", '[#5,a](-[h2]):c')
print("RDKit HasSubstructMatch:", m.HasSubstructMatch(q))
print("nvMolKit hasSubstructMatch (raw API):", bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0]))
