"""exp-007 B: per-K full-ChEMBL ground-truth files from R3_full (cols < 1155) + gt_full.npz (cols >= 1155, pool ids), K in {1155, 3000, 7605}.
Written to data/exp007/gt/gt_full_K<k>.npz (row int64, col int32, n_mols) containing only cols < K. Run once (needs ~6 GB RAM); gitignored."""
import numpy as np, sys
a = np.load("data/chembl36/gt/R3_full.npz"); ar, ac = a["row"].astype(np.int64), a["col"].astype(np.int32); n = int(a["n_mols"])
b = np.load("data/exp007/gt/gt_full.npz"); br, bc = b["row"], b["col"]
for K in (1155, 3000, 7605):
    k = bc < K
    r = np.concatenate([ar, br[k].astype(np.int64)]); c = np.concatenate([ac, bc[k].astype(np.int32)])
    np.savez(f"data/exp007/gt/gt_full_K{K}.npz", row=r, col=c, n_mols=n, flagged=np.zeros(0, np.int32)); print(K, len(r), flush=True)
