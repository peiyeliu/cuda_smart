import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
m = Chem.MolFromSmiles('C[C@H](O)CC(=O)O'); q = Chem.MolFromSmarts('[!o!H3](-[h2]-;!@[!R6,!h3;h0])(!:*)=[D]')
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
print("molecule", 'C[C@H](O)CC(=O)O', "SMARTS", '[!o!H3](-[h2]-;!@[!R6,!h3;h0])(!:*)=[D]')
print("RDKit HasSubstructMatch:", m.HasSubstructMatch(q))
print("nvMolKit hasSubstructMatch (raw API):", bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0]))
