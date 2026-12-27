"""h test on real molecules: first N molecules of the edge-case set, six patterns; per pattern RDKit hits, nvMolKit library hits, raw hits, FN and FP counts,
up to five example SMILES per kind of disagreement, and how often simple molecule features occur among the missed molecules versus all RDKit hits (for a reading)."""
import argparse, json
from rdkit import Chem
import numpy as np
PATS = ["[h3C]", "[h0c]", "[h1;c]", "[#7;h2&C]", "[H1;h0]", "[CH3]"]

def feats(m):
    a = list(m.GetAtoms())
    return dict(explicit_H_atom=any(x.GetAtomicNum() == 1 for x in a), isotope=any(x.GetIsotope() > 0 for x in a), charged=any(x.GetFormalCharge() != 0 for x in a),
                radical=any(x.GetNumRadicalElectrons() > 0 for x in a), aromatic_N=any(x.GetIsAromatic() and x.GetAtomicNum() == 7 for x in a),
                explicit_Hs_on_atoms=any(x.GetNumExplicitHs() > 0 for x in a), no_implicit_flag=any(x.GetNoImplicit() for x in a), stereo=any(str(x.GetChiralTag()) != "CHI_UNSPECIFIED" for x in a),
                aromatic=any(x.GetIsAromatic() for x in a), n_atoms_ge_50=len(a) >= 50)

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--smi", required=True); ap.add_argument("--n", type=int, default=10000); ap.add_argument("--out", required=True); a = ap.parse_args()
    import nvmolkit
    from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
    from nvmolkit.substruct_library import SubstructLibrary
    smi = [l.split("\t")[0] for l in open(a.smi) if l.strip() and not l.startswith("#")][: a.n]
    mols = []; keep = []
    for s in smi:
        m = Chem.MolFromSmiles(s)
        if m is not None: mols.append(m); keep.append(s)
    cfg = SubstructSearchConfig(); lib = SubstructLibrary(cfg, False); lib.addMols(mols); lib.finalize()
    F = [feats(m) for m in mols]
    res = dict(nvmolkit=getattr(nvmolkit, "__version__", "?"), rdkit=Chem.rdBase.rdkitVersion, molecules_requested=a.n, molecules_parsed=len(mols), patterns={})
    for p in PATS:
        q = Chem.MolFromSmarts(p); rd = np.array([m.HasSubstructMatch(q) for m in mols]); out = dict(rdkit_hits=int(rd.sum()))
        for name in ("lib", "raw"):
            try:
                if name == "lib": idx = np.asarray(lib.getMatches(q).result(), np.int64); nv = np.zeros(len(mols), bool); nv[idx] = True
                else: nv = np.asarray(hasSubstructMatch(mols, [q], cfg))[:, 0].astype(bool)
            except Exception as e: out[name] = "error: %s" % str(e)[:200]; continue
            fn = np.nonzero(rd & ~nv)[0]; fp = np.nonzero(~rd & nv)[0]
            d = dict(hits=int(nv.sum()), fn=len(fn), fp=len(fp), fn_per_10k_block=np.bincount(fn // 10000, minlength=(len(mols) + 9999) // 10000).tolist(), fn_examples=[keep[i] for i in fn[:5]], fp_examples=[keep[i] for i in fp[:5]])
            if len(fn):
                d["fn_features_share"] = {k: round(float(np.mean([F[i][k] for i in fn])), 3) for k in F[0]}
                d["all_rdkit_hits_features_share"] = {k: round(float(np.mean([F[i][k] for i in np.nonzero(rd)[0]])), 3) for k in F[0]}
            out[name] = d
        res["patterns"][p] = out; print(p, {k: (v if not isinstance(v, dict) else (v["hits"], v["fn"], v["fp"])) for k, v in out.items()})
    json.dump(res, open(a.out, "w"), indent=1)
main()
