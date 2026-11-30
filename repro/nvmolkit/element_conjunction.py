"""DRAFT reproducer (not filed). nvMolKit 0.7.0, raw hasSubstructMatch API: an AND of two element primitives is evaluated as if one of them were absent.
`[#35;C]` (bromine AND aliphatic carbon) can never match, RDKit says False everywhere; nvMolKit answers True for every aliphatic carbon (the atomic-number primitive is ignored). Same for `[s;c]`, `[#34&c]` on benzene and `[#7;C]` on ethanol."""
import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
for smi, sma in [("C", "[#35;C]"), ("CCO", "[#7;C]"), ("c1ccccc1", "[s;c]"), ("c1ccccc1", "[#34&c]")]:
    m = Chem.MolFromSmiles(smi); q = Chem.MolFromSmarts(sma)
    print(f"{smi:10s} {sma:9s} RDKit={m.HasSubstructMatch(q)!s:5} nvMolKit={bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0])!s:5}")
