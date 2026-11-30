import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
m = Chem.MolFromSmiles('C[C@H]1CCCCO1'); q = Chem.MolFromSmarts('[H3&*]-,=[h&$([r])]-C')
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
print("molecule", 'C[C@H]1CCCCO1', "SMARTS", '[H3&*]-,=[h&$([r])]-C')
print("RDKit HasSubstructMatch:", m.HasSubstructMatch(q))
print("nvMolKit hasSubstructMatch (raw API):", bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0]))
