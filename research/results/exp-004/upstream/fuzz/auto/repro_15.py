import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
m = Chem.MolFromSmiles('O=C([O-])c1nc2[nH]c(=O)[nH]c(=O)c2[nH]1'); q = Chem.MolFromSmarts('[h&!$([!v0&18H](#[!a;!$([*&-2](:[R6]~[r8])=;@[F;h0&!H1])]=,#[X6;h1&H2])-;!@[h1,h0])]')
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
print("molecule", 'O=C([O-])c1nc2[nH]c(=O)[nH]c(=O)c2[nH]1', "SMARTS", '[h&!$([!v0&18H](#[!a;!$([*&-2](:[R6]~[r8])=;@[F;h0&!H1])]=,#[X6;h1&H2])-;!@[h1,h0])]')
print("RDKit HasSubstructMatch:", m.HasSubstructMatch(q))
print("nvMolKit hasSubstructMatch (raw API):", bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0]))
