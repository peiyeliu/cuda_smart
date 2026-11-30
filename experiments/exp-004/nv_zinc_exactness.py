"""nvMolKit ZINC hits vs RDKit GT (R3_union restricted to the patterns nvMolKit answered): FP/FN per pattern. usage: nv_zinc_exactness.py"""
import json, numpy as np
gt = np.load("data/zinc/gt/R3_union.npz"); gr, gc = gt["row"].astype(np.int64), gt["col"].astype(np.int64); out = {}
for tag, pats in (("zinc_lib_dfs_pains", np.load("experiments/exp-003/catalog/pains_ids.npy")), ("zinc_lib_dfs_1127", np.load("data/chembl36/gt/supported_ids.npy"))):
    d = np.load(f"data/zinc/nv_hits/{tag}.npz"); nr, nc = d["mol"].astype(np.int64), d["pat"].astype(np.int64)
    m = np.zeros(2048, bool); m[pats] = True; k = m[gc]; g = np.sort(gr[k] * 2048 + gc[k]); x = np.sort(nr * 2048 + nc)
    fp = np.setdiff1d(x, g); fn = np.setdiff1d(g, x); pp = {}
    for key in fn: pp.setdefault(int(key % 2048), [0, 0])[1] += 1
    for key in fp: pp.setdefault(int(key % 2048), [0, 0])[0] += 1
    out[tag] = dict(patterns=int(m.sum()), gt_hits=int(len(g)), nvmolkit_hits=int(len(x)), FP=int(len(fp)), FN=int(len(fn)), per_pattern_FP_FN={str(k): v for k, v in sorted(pp.items())}, pairs=int(m.sum()) * 10_000_000)
    print(tag, {k: v for k, v in out[tag].items() if k != "per_pattern_FP_FN"}, "patterns with disagreements:", {k: v for k, v in list(pp.items())[:8]})
json.dump(out, open("research/results/exp-004/Zg/nvmolkit_zinc_exactness.json", "w"), indent=1)
