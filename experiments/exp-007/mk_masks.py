"""exp-007 B: per-K pattern masks for the exactness comparison = pool ids < K that the GPU catalogs answer (supported by the compiler, <= 32 steps; union over the sub-catalogs of
data/exp007/cat/K<k>_grouped) minus GT-flagged patterns. Patterns outside the mask are answered by RDKit and are not part of the timed GPU scope (count printed).
usage: mk_masks.py GT.npz OUTDIR [K ...]"""
import sys, glob, numpy as np
gt = np.load(sys.argv[1]); fl = set(gt["flagged"].tolist()) if "flagged" in gt.files else set()
for K in [int(x) for x in sys.argv[3:]] or [1155, 2000, 3000, 5000, 7605]:
    sup = np.zeros(K, bool)
    for f in glob.glob(f"data/exp007/cat/K{K}_grouped/part_*.npz"): sup |= np.asarray(np.load(f)["supported"]).astype(bool)[:K]
    ids = np.array([i for i in range(K) if sup[i] and i not in fl], np.int32); np.save(f"{sys.argv[2]}/mask_K{K}.npy", ids)
    print(K, "GPU scope", len(ids), "RDKit-answered (unsupported or >32 steps)", K - len(ids), "flagged", len(fl & set(range(K))))
