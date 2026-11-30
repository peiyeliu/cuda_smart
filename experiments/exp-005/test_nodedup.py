"""S0 unit test: python CPU reference (refmatch2.match_b, shared bitmatrix over the NO-DEDUP catalog) vs RDKit GT R3_full on the first N seed-0 molecules x 1155. usage: test_nodedup.py N procs"""
import sys, pickle, glob, json, time, collections, numpy as np, multiprocessing as mp
sys.path.insert(0, "src")
from rdkit import Chem
from cspk.pack import pack_mols, size_class
from cspk.refmatch import MolView
from cspk.refmatch2 import Catalog2, compute_P, match_b
NM = int(sys.argv[1]); NP = int(sys.argv[2]); Z = dict(np.load("experiments/exp-005/catalog_v2_nodedup.npz")); cat = Catalog2(Z)
sel = np.load("data/chembl36/chunks/subsample100k_idx.npy")[:NM]; gt = np.load("data/chembl36/gt/R3_full.npz"); gtd = collections.defaultdict(set)
for r, c in zip(gt["row"].tolist(), gt["col"].tolist()): gtd[r].add(c)
off, need, mols = 0, set(sel.tolist()), {}
for c in sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl")):
    ids, bl = pickle.load(open(c, "rb"))
    for g in need:
        if off <= g < off + len(ids): mols[g] = bl[g - off]
    off += len(ids)
def work(g):
    m = Chem.Mol(mols[g]); W = size_class(m)
    if W == 0: return g, None
    p = pack_mols([m], W); mv = MolView(p["atoms"], p["adj"]); return g, match_b(cat, mv)
if __name__ == "__main__":
    t = time.time()
    with mp.get_context("fork").Pool(NP) as pool: res = pool.map(work, [int(g) for g in sel], chunksize=2)
    fp = fn = nm = 0
    for g, h in res:
        if h is None: continue
        nm += 1; hs = set(h); fp += len(hs - gtd[g]); fn += len(gtd[g] - hs)
    out = dict(mols=nm, FP=fp, FN=fn, K=int(Z["n_pred"]), R=int(Z["n_env"]), wall_s=time.time() - t); print(json.dumps(out)); json.dump(out, open("research/results/exp-005/s0_unit_test.json", "w"))
