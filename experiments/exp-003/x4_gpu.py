"""T0: X4 metamorphic invariance on the GPU arms (a0, d, c2, d2) with the v2 catalog. 4 variant sets (orig + 2 random-SMILES reparse + 1 atom permutation) of the
10k seed-0 sub-sample; hits(variant) must equal hits(orig), and orig must equal RDKit (hits_rdkit_v0.npz). Escapes and >256-atom molecules go to RDKit.
usage: x4_gpu.py [arms=a0,d,c2,d2] -> research/results/exp-003/T0/x4_gpu_invariance.json"""
import sys, pickle, json, csv, os, numpy as np
sys.path.insert(0, "src")
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
from cspk import gpu
from cspk.pack import pack_mols, size_class
D = "data/chembl36/x4"; V = pickle.load(open(f"{D}/variants.pkl", "rb"))["variants"]
arms = (sys.argv[1] if len(sys.argv) > 1 else "a0,d,c2,d2").split(",")
MODE = dict(a0=0, a1=1, b=2, c=3, d=4, d_nofilter=5, d2=6, d2_nofilter=7, b2=8, c2=9, a0p=10)
Q = [Chem.MolFromSmarts(r["smarts"]) for r in csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))]
cat = np.load("experiments/exp-003/catalog/catalog_v2.npz"); G = gpu.GpuCatalog(cat); M = G.M
G.set_sched(); G.set_filter(cat); G.set_trie(cat); G.set_rq(cat)
G0 = np.load(f"{D}/hits_rdkit_v0.npz"); gt = set(zip(G0["row"].tolist(), G0["col"].tolist()))
OUT = "research/results/exp-003/T0"; os.makedirs(OUT, exist_ok=True); rep = {}
for arm in arms:
    gpu.lib().cs_set_mode(MODE[arm]); gpu.lib().cs_set_warps(8); sets = []; nesc = 0; nfb = 0
    for v, blobs in enumerate(V):
        mols = [Chem.Mol(b) for b in blobs]; cls = np.array([size_class(m) for m in mols]); R, C = [], []
        for W in (1, 2, 4):
            idx = np.where(cls == W)[0]
            if not len(idx): continue
            p = pack_mols([mols[i] for i in idx], W); p.update(W=W, n_mols=len(idx), n_atoms=len(p["atoms"]))
            h, esc, tm, k = gpu.match(G, gpu.GpuChunk(p), budget=100000); nesc += k
            bits = np.unpackbits(h.view(np.uint8), axis=1, bitorder="little")[:, :M]; r, c = np.nonzero(bits); R += list(idx[r]); C += list(c)
            for li, pt in esc:
                if mols[idx[li]].HasSubstructMatch(Q[pt]): R.append(idx[li]); C.append(pt)
        for i in np.where(cls == 0)[0]:
            nfb += 1
            for pt, q in enumerate(Q):
                if mols[i].HasSubstructMatch(q): R.append(i); C.append(pt)
        sets.append(set(zip(map(int, R), map(int, C))))
    rep[arm] = dict(hits_orig=len(sets[0]), escapes_total=nesc, fallback_mol_instances=nfb, orig_vs_rdkit=dict(FP=len(sets[0] - gt), FN=len(gt - sets[0])),
                    **{f"v{v}": dict(only_orig=len(sets[0] - sets[v]), only_variant=len(sets[v] - sets[0])) for v in (1, 2, 3)})
    print(arm, json.dumps(rep[arm]), flush=True)
json.dump(rep, open(f"{OUT}/x4_gpu_invariance.json", "w"), indent=1)
