"""E4 step 3: hit-set invariance (variant vs original) per arm, and original vs RDKit GT (R3_full, rows mapped through sel_idx)."""
import json, numpy as np
R = "data/chembl36/e4"; sel = np.load(f"{R}/sel_idx.npy"); gt = np.load("data/chembl36/gt/R3_full.npz"); gr, gc = gt["row"].astype(np.int64), gt["col"].astype(np.int64)
pos = np.full(int(gt["n_mols"]), -1, np.int64); pos[sel] = np.arange(len(sel)); k = pos[gr] >= 0; gkey = np.sort(pos[gr[k]] * 2048 + gc[k])
out = {}
for arm in ("c2", "d2"):
    H = {}
    for v in range(4):
        d = np.load(f"{R}/hits_v{v}_{arm}.npz"); H[v] = np.sort(d["row"].astype(np.int64) * 2048 + d["col"].astype(np.int64))
    o = {f"v{v}_vs_v0": dict(only_v0=int(len(np.setdiff1d(H[0], H[v]))), only_variant=int(len(np.setdiff1d(H[v], H[0])))) for v in (1, 2, 3)}
    o["v0_hits"] = int(len(H[0])); o["v0_vs_RDKit_GT"] = dict(FP=int(len(np.setdiff1d(H[0], gkey))), FN=int(len(np.setdiff1d(gkey, H[0]))), gt_hits=int(len(gkey)))
    out[arm] = o; print(arm, json.dumps(o))
json.dump(out, open("research/results/exp-004/metamorphic/e4_invariance.json", "w"), indent=1)
