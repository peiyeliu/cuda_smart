"""X4 on tools: run our a0 matcher (+RDKit fallback for class-0 mols/escapes) and nvMolKit lib DFS on the 4 variant sets (data/chembl36/x4/variants.pkl),
write hits_{tool}_v{k}.npz (row = index in the 10k list) and compare variant vs orig. usage: x4_tools.py ours|nv"""
import sys, pickle, json, csv, numpy as np
sys.path.insert(0, "src")
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
D = "data/chembl36/x4"; V = pickle.load(open(f"{D}/variants.pkl", "rb"))["variants"]; tool = sys.argv[1]
def save(v, r, c): np.savez(f"{D}/hits_{tool}_v{v}.npz", row=np.asarray(r, np.int64), col=np.asarray(c, np.int64))
if tool == "ours":
    from cspk import gpu
    from cspk.pack import pack_mols, size_class
    Q = [Chem.MolFromSmarts(r["smarts"]) for r in csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))]
    G = gpu.GpuCatalog(np.load("experiments/exp-002/catalog/catalog.npz")); M = G.M
    gpu.lib().cs_set_mode(0); gpu.lib().cs_set_warps(8); G.set_perm(G.cost_perm())
    for v, blobs in enumerate(V):
        mols = [Chem.Mol(b) for b in blobs]; cls = np.array([size_class(m) for m in mols]); R, C = [], []; ne = 0
        for W in (1, 2):
            idx = np.where(cls == W)[0]
            if not len(idx): continue
            p = pack_mols([mols[i] for i in idx], W); p.update(W=W, n_mols=len(idx), n_atoms=len(p["atoms"]))
            ch = gpu.GpuChunk(p); h, esc, tm, k = gpu.match(G, ch, budget=10000); ne += k
            bits = np.unpackbits(h.view(np.uint8), axis=1, bitorder="little")[:, :M]; r, c = np.nonzero(bits); R += list(idx[r]); C += list(c)
            for li, pt in esc: 
                if Q[pt] and mols[idx[li]].HasSubstructMatch(Q[pt]): R.append(idx[li]); C.append(pt)
        for i in np.where(cls == 0)[0]:
            for pt, q in enumerate(Q):
                if mols[i].HasSubstructMatch(q): R.append(i); C.append(pt)
        save(v, R, C); print("ours variant", v, "hits", len(R), "escapes", ne, "fallback mols", int((cls == 0).sum()), flush=True)
else:
    from nvmolkit.substructure import SubstructSearchConfig
    from nvmolkit.substruct_library import SubstructLibrary
    sup = np.load("data/chembl36/gt/supported_ids.npy"); rows = list(csv.DictReader(open("experiments/exp-001/catalogs/union.csv")))
    Q = [Chem.MolFromSmarts(rows[i]["smarts"]) for i in sup]
    for v, blobs in enumerate(V):
        mols = [Chem.Mol(b) for b in blobs]
        for m in mols: Chem.GetSymmSSSR(m)
        lib = SubstructLibrary(SubstructSearchConfig(batchSize=2048, algorithm="dfs"), True); lib.addMols(mols); lib.finalize()
        futs = [lib.getMatches(q) for q in Q]; R, C = [], []
        for j, f in enumerate(futs):
            ix = np.asarray(f.result(), np.int64); R += list(ix); C += [int(sup[j])] * len(ix)
        save(v, R, C); print("nv variant", v, "hits", len(R), flush=True)
rep = {}
A = np.load(f"{D}/hits_{tool}_v0.npz"); sa = set(zip(A["row"].tolist(), A["col"].tolist()))
for v in (1, 2, 3):
    B = np.load(f"{D}/hits_{tool}_v{v}.npz"); sb = set(zip(B["row"].tolist(), B["col"].tolist())); rep[f"v{v}"] = dict(only_orig=len(sa - sb), only_variant=len(sb - sa))
G0 = np.load(f"{D}/hits_rdkit_v0.npz"); sg = set(zip(G0["row"].tolist(), G0["col"].tolist()))
if tool == "nv": sg = {x for x in sg if x[1] in set(sup.tolist())}
rep["orig_vs_rdkit"] = dict(FP=len(sa - sg), FN=len(sg - sa)); rep["hits_orig"] = len(sa)
json.dump(rep, open(f"research/results/exp-002/x4_{tool}_invariance.json", "w"), indent=1); print(rep)
