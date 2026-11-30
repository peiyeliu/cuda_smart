import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
m = Chem.MolFromSmiles('C[C@@H]1O[C@@H](O)[C@@H](O)[C@H](O)[C@@H]1O'); q = Chem.MolFromSmarts('[r6&h1]')
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
print("molecule", 'C[C@@H]1O[C@@H](O)[C@@H](O)[C@H](O)[C@@H]1O', "SMARTS", '[r6&h1]')
print("RDKit HasSubstructMatch:", m.HasSubstructMatch(q))
print("nvMolKit hasSubstructMatch (raw API):", bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0]))
