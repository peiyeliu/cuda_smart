import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
m = Chem.MolFromSmiles('Cn1cnc2c1c(=O)[nH]c(=O)n2C'); q = Chem.MolFromSmarts('*-!:[a]:*:[a]-!:*')
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
print("RDKit HasSubstructMatch:", m.HasSubstructMatch(q))
print("nvMolKit hasSubstructMatch (raw API):", bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0]))
