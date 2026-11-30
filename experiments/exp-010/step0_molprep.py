#!/usr/bin/env python
"""exp-010 Step 0.5: do the libraries' own Mol constructions give the molecules our pack path sees? 100k ChEMBL (data/exp010/corpus/perm1_100k.smi).
Reference = Chem.MolFromSmiles (default of cuda_smarts.Matcher). Compared per library: validity, canonical isomeric SMILES, atom count, and the packed atom/bond arrays."""
import json, multiprocessing as mp, sys, warnings; warnings.filterwarnings("ignore")
sys.path[:0] = ["python", "experiments/exp-010"]
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")

def one(smiles):
    from adapters import medchem, rdfilters, skfp_kr, fr
    from skfp.utils import ensure_mols
    from cuda_smarts.pack import pack_mols, size_class
    def sig(m):
        if m is None: return None
        c = size_class(m); p = pack_mols([m], c) if c else None
        return (Chem.MolToSmiles(m), m.GetNumAtoms(), c, None if p is None else (p["atoms"].tobytes(), p["adj"].tobytes()))
    ref = sig(Chem.MolFromSmiles(smiles))
    got = dict(medchem=medchem.to_mol(smiles), rdfilters=rdfilters.to_mol(smiles), skfp=ensure_mols([smiles])[0], fr=fr.to_mol(smiles))
    return {k: sig(v) != ref for k, v in got.items()}, ref is None

if __name__ == "__main__":
    s = [l.split()[0] for l in open("data/exp010/corpus/perm1_100k.smi")]
    with mp.Pool(22) as p: r = p.map(one, s, chunksize=200)
    out = dict(n=len(s), reference_invalid=sum(x[1] for x in r), differences={k: sum(x[0][k] for x in r) for k in r[0][0]})
    print(out); json.dump(out, open("research/results/exp-010/step0_molprep.json", "w"), indent=1)
