import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
m = Chem.MolFromSmiles('C[NH2+][C@H](C)Cc1ccccc1.c1ccccc1'); q = Chem.MolFromSmarts('[!h,x6]-[!H3;!+0&h]')
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
print("molecule", 'C[NH2+][C@H](C)Cc1ccccc1.c1ccccc1', "SMARTS", '[!h,x6]-[!H3;!+0&h]')
print("RDKit HasSubstructMatch:", m.HasSubstructMatch(q))
print("nvMolKit hasSubstructMatch (raw API):", bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0]))
