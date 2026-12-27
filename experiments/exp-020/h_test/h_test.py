"""Tiny direct test: does nvMolKit differ from RDKit on the SMARTS primitive h (implicit hydrogen count) but not on H?
Per molecule and pattern: RDKit hasSubstructMatch, nvMolKit library (SubstructLibrary), nvMolKit raw (hasSubstructMatch). Output: one json."""
import argparse, json, sys
from rdkit import Chem
import numpy as np
MOLS = ["CC", "c1ccccc1N", "[2H]CC"]
PATS = ["[h3C]", "[#7;h2]", "[h0c]", "[CH3]", "[#7;h2&C]", "[H1;h0]", "[h1;c]"]

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); a = ap.parse_args()
    import nvmolkit
    from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
    from nvmolkit.substruct_library import SubstructLibrary
    mols = [Chem.MolFromSmiles(s) for s in MOLS]; cfg = SubstructSearchConfig()
    res = dict(nvmolkit=getattr(nvmolkit, "__version__", "?"), rdkit=Chem.rdBase.rdkitVersion, molecules=MOLS, patterns=PATS, cells=[])
    lib = SubstructLibrary(cfg, False); lib.addMols(mols); lib.finalize()
    for p in PATS:
        q = Chem.MolFromSmarts(p); row = dict(pattern=p, rdkit=[bool(m.HasSubstructMatch(q)) for m in mols])
        try: row["lib"] = [False] * len(mols); idx = np.asarray(lib.getMatches(q).result()).tolist(); row["lib"] = [i in idx for i in range(len(mols))]
        except Exception as e: row["lib"] = "error: %s" % str(e)[:200]
        try: row["raw"] = [bool(x) for x in np.asarray(hasSubstructMatch(mols, [q], cfg))[:, 0]]
        except Exception as e: row["raw"] = "error: %s" % str(e)[:200]
        row["differs"] = [k for k in ("lib", "raw") if row[k] != row["rdkit"]]
        res["cells"].append(row); print(p, row)
    json.dump(res, open(a.out, "w"), indent=1)
main()
