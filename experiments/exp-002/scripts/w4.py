"""W=4 kernel path: widen W1/W2 packed chunks to W=4 (zero-padded adjacency) -> hits must equal the native-W result; a0 and a1."""
import sys, glob, numpy as np
sys.path.insert(0, "python")
from cuda_smarts import gpu
from cuda_smarts.pack import read_cspk
G = gpu.GpuCatalog(np.load("experiments/exp-002/catalog/catalog.npz")); G.set_perm(G.cost_perm())
for f in sorted(glob.glob("data/chembl36/packed_100k/chunk_001_W*.cspk")):
    p = read_cspk(f); W = p["W"]; ch = gpu.GpuChunk(p); q = dict(p); a = np.zeros((p["n_atoms"], 6, 4), np.uint64); a[:, :, :W] = p["adj"]; q.update(W=4, adj=a)
    c4 = gpu.GpuChunk(q)
    for mode, w in ((0, 8), (1, 4)):
        gpu.lib().cs_set_mode(mode); gpu.lib().cs_set_warps(w)
        h1, _, t1, _ = gpu.match(G, ch, budget=100000); h4, _, t4, _ = gpu.match(G, c4, budget=100000)
        print(f.split("/")[-1], "mode", mode, "equal", np.array_equal(h1, h4), "ms W%d %.0f  W4 %.0f" % (W, t1[0], t4[0]))
