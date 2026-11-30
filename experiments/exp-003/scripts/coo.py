import sys, glob, numpy as np
sys.path.insert(0, "python")
from cuda_smarts import gpu
from cuda_smarts.pack import read_cspk
v = np.load("experiments/exp-003/catalog/catalog_v2.npz")
G = gpu.GpuCatalog(v); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(v); G.set_trie(v); G.set_rq(v); M = G.M
chs = [gpu.GpuChunk(read_cspk(f)) for f in sorted(glob.glob("data/chembl36/packed256_100k/chunk_00[0-3]_W*.cspk"))]
for mode in (0, 8, 6):
    gpu.lib().cs_set_mode(mode); gpu.lib().cs_set_warps(8); ok = True
    for ch in chs:
        h, e, tm, k = gpu.match(G, ch, budget=100000); bits = np.unpackbits(h.view(np.uint8), axis=1, bitorder="little")[:, :M]; r, c = np.nonzero(bits); a = set(zip(r.tolist(), c.tolist()))
        cm, cp, e2, tm2, k2 = gpu.match_coo(G, ch, budget=100000); b = set(zip(cm.tolist(), cp.tolist())); ok &= (a == b) and k == k2
    print("mode", mode, "dense vs coo identical:", ok)
