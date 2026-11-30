"""X4 metamorphic test: hit sets must be invariant under random SMILES re-parse and random atom renumbering.
  make     : write variant mol blobs for the 10k subsample (seed 0) -> data/chembl36/x4/variants.pkl  (list of 4 lists of blobs: [orig, v1, v2, v3]; same molecule order)
  rdkit    : RDKit has-match hit sets for orig and variants (22 procs) -> data/chembl36/x4/hits_rdkit_v{0..3}.npz and the invariance report
  compare  : compare two hit files (row = index in the 10k list): x4_metamorphic.py compare A.npz B.npz
Any tool (our GPU matcher, nvMolKit) is checked the same way: hits(variant k) == hits(orig)."""
import sys, os, glob, pickle, json, csv, time, numpy as np, multiprocessing as mp
sys.path.insert(0, "src")
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
D = "data/chembl36/x4"; N = 10000
def mols10k():
    sel = np.load("data/chembl36/chunks/subsample100k_idx.npy")[:N]; need = {int(g): i for i, g in enumerate(sel)}; out = [None] * N; off = 0
    for c in sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl")):
        ids, bl = pickle.load(open(c, "rb"))
        for g, i in need.items():
            if off <= g < off + len(ids): out[i] = bl[g - off]
        off += len(ids)
    return sel, out
def make():
    os.makedirs(D, exist_ok=True); sel, blobs = mols10k(); rng = np.random.default_rng(0); V = [blobs]; bad = 0
    for v in range(3):
        out = []
        for b in blobs:
            m = Chem.Mol(b)
            if v < 2:    # random SMILES -> re-parse (also re-perceives aromaticity / H counts from scratch)
                m2 = Chem.MolFromSmiles(Chem.MolToSmiles(m, doRandom=True, canonical=False))
                if m2 is None or m2.GetNumAtoms() != m.GetNumAtoms(): m2 = m; bad += 1
            else:        # random atom renumbering of the same object
                perm = rng.permutation(m.GetNumAtoms()).tolist(); m2 = Chem.RenumberAtoms(m, perm)
            out.append(m2.ToBinary())
        V.append(out)
    pickle.dump(dict(sel=sel, variants=V), open(f"{D}/variants.pkl", "wb")); print("variants written; reparse failures kept as original:", bad)
_Q = None
def init():
    global _Q; _Q = [Chem.MolFromSmarts(r["smarts"]) for r in csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))]
def work(blobs):
    out = []
    for i, b in blobs:
        m = Chem.Mol(b); out += [(i, k) for k, q in enumerate(_Q) if m.HasSubstructMatch(q)]
    return out
def rdkit_hits():
    V = pickle.load(open(f"{D}/variants.pkl", "rb"))["variants"]; sets = []
    for v, blobs in enumerate(V):
        ch = [list(enumerate(blobs))[k:k + 200] for k in range(0, len(blobs), 200)]
        with mp.get_context("fork").Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 22, initializer=init) as pool: res = pool.map(work, ch)
        r = np.array([x for part in res for x in part], np.int64); np.savez(f"{D}/hits_rdkit_v{v}.npz", row=r[:, 0], col=r[:, 1]); sets.append(set(map(tuple, r.tolist())))
    rep = {f"v{v}_vs_orig": dict(only_orig=len(sets[0] - sets[v]), only_variant=len(sets[v] - sets[0])) for v in (1, 2, 3)}
    rep["hits_orig"] = len(sets[0]); json.dump(rep, open("research/results/exp-002/x4_rdkit_invariance.json", "w"), indent=1); print(rep)
def compare(a, b):
    A, B = np.load(a), np.load(b); sa, sb = set(zip(A["row"].tolist(), A["col"].tolist())), set(zip(B["row"].tolist(), B["col"].tolist()))
    r = dict(only_a=len(sa - sb), only_b=len(sb - sa), hits_a=len(sa)); print(json.dumps(r)); return r
if __name__ == "__main__":
    {"make": make, "rdkit": rdkit_hits}.get(sys.argv[1], lambda: compare(sys.argv[2], sys.argv[3]))()
