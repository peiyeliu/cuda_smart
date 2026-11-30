"""DRAFT reproducer (not filed). nvMolKit 0.7.0, raw API: numeric SMARTS query values above 255 wrap modulo 256 (8-bit storage) silently for D, R, H, charge and atomic number, while h and ring-bond counts above the range raise a clear error.
RDKit: `[D257]` never matches ethanol; nvMolKit treats it as `[D1]`."""
import rdkit, nvmolkit
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))
for smi, sma in [("CCO", "[D257]"), ("CCO", "[D258]"), ("CCO", "[D513]"), ("CCO", "[D256]"), ("c1ccccc1", "[R257]"), ("CCO", "[H257]"), ("[Na+]", "[+257]"), ("CCO", "[#262]")]:
    m = Chem.MolFromSmiles(smi); q = Chem.MolFromSmarts(sma)
    try: nv = bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0])
    except Exception as e: nv = "raised: " + str(e)[:50]
    print(f"{smi:9s} {sma:8s} RDKit={m.HasSubstructMatch(q)!s:5} nvMolKit={nv!s:5}")
