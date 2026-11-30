"""Compiler+packer end-to-end check with the python reference matcher vs RDKit GT. usage: test_compile_ref.py [n_mols] [procs]"""
import sys, csv, pickle, glob, json, time, numpy as np, multiprocessing as mp
sys.path.insert(0, "src")
from rdkit import Chem
from cspk.compile import compile_catalog, serialize
from cspk.pack import pack_mols
from cspk.refmatch import Catalog, MolView, match_mol
NM = int(sys.argv[1]) if len(sys.argv) > 1 else 300; NP = int(sys.argv[2]) if len(sys.argv) > 2 else 8
pats = list(csv.DictReader(open("experiments/exp-001/catalogs/union.csv")))
freq = {r["predicate"]: float(r["frac_atoms_100k"]) for r in csv.DictReader(open("research/results/exp-001/e7_predicates.csv"))}
C, cp, reasons = compile_catalog([p["smarts"] for p in pats], freq); Z = serialize(C, cp, reasons, len(pats))
print("supported", int(Z["supported"].sum()), "/", len(pats), "preds", len(C.preds), "recs", len(C.rec_ids), "reasons", json.dumps(reasons)[:600])
cat = Catalog(Z)
sel = np.load("data/chembl36/chunks/subsample100k_idx.npy")[:NM]
gt = np.load("data/chembl36/gt/R3_full.npz"); gtset = set(zip(gt["row"].tolist(), gt["col"].tolist()))
blobs = {}
for c in sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl")):
    pass
off, ci = 0, 0; need = set(sel.tolist()); mols = {}
for c in sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl")):
    ids, bl = pickle.load(open(c, "rb"))
    for g in need:
        if off <= g < off + len(ids): mols[g] = bl[g - off]
    off += len(ids)
def work(g):
    m = Chem.Mol(mols[g])
    if m.GetNumAtoms() > 64: return g, None
    p = pack_mols([m], 1); mv = MolView(p["atoms"], p["adj"]); return g, match_mol(cat, mv)
if __name__ == "__main__":
    t = time.time()
    with mp.get_context("fork").Pool(NP) as pool: res = pool.map(work, [int(g) for g in sel], chunksize=4)
    fp = fn = 0; bad = []; nm = 0
    for g, h in res:
        if h is None: continue
        nm += 1; hs = set(h)
        exp = {c for c in range(len(pats)) if (g, c) in gtset and Z["supported"][c]}
        for c in hs - exp: fp += 1; bad.append(("FP", g, c))
        for c in exp - hs: fn += 1; bad.append(("FN", g, c))
    print(f"mols {nm} FP {fp} FN {fn} time {time.time()-t:.0f}s"); 
    import collections; print(collections.Counter(c for _, _, c in bad).most_common(10)); print(bad[:5])
