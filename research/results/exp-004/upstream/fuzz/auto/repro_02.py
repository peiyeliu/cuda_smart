import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
m = Chem.MolFromSmiles('Oc1ccccc1.c1ccncc1'); q = Chem.MolFromSmarts('[*&P&O]:,-[*]')
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
print("molecule", 'Oc1ccccc1.c1ccncc1', "SMARTS", '[*&P&O]:,-[*]')
print("RDKit HasSubstructMatch:", m.HasSubstructMatch(q))
print("nvMolKit hasSubstructMatch (raw API):", bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0]))
