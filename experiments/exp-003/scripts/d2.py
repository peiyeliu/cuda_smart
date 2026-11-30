import sys, os, glob, numpy as np
sys.path.insert(0, "python")
from cuda_smarts import gpu
v = np.load("experiments/exp-003/catalog/catalog_v2.npz")
G = gpu.GpuCatalog(v); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(v); G.set_trie(v); G.set_rq(v); print("n_rq", G.n_rq)
from cuda_smarts.pack import read_cspk
chs = [gpu.GpuChunk(read_cspk(f)) for f in sorted(glob.glob("data/chembl36/packed256_100k/chunk_00[0-3]_W*.cspk"))]
def run(mode, w, bud):
    gpu.lib().cs_set_mode(mode); gpu.lib().cs_set_warps(w); out = []; k = 0
    for ch in chs: h, e, tm, kk = gpu.match(G, ch, budget=bud); out.append(h); k += tm[0]
    return out, k
ref, _ = run(2, 8, 1000000)
for mode, name in ((0, "a0"), (10, "a0p"), (8, "b v2"), (6, "d v2")):
    for w in (8, 16):
        [run(mode, w, 1000000) for _ in range(3)]; o, k = run(mode, w, 1000000); k = min(k, min(run(mode, w, 1000000)[1] for _ in range(4))); print(name, "warps", w, "kernel_ms %.0f" % k, "equal", all(np.array_equal(a, b) for a, b in zip(o, ref)))
