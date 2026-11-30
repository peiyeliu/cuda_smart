import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
m = Chem.MolFromSmiles('[CH]n1ccc(=[NH2+])nc1.c1ccccc1.c1ccccc1'); q = Chem.MolFromSmarts('[!H]=[hh2]')
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
print("molecule", '[CH]n1ccc(=[NH2+])nc1.c1ccccc1.c1ccccc1', "SMARTS", '[!H]=[hh2]')
print("RDKit HasSubstructMatch:", m.HasSubstructMatch(q))
print("nvMolKit hasSubstructMatch (raw API):", bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0]))
