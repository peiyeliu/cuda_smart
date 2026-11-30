"""no false positives under tiny budgets (environment overflow must not yield hits); hits subset of reference."""
import sys, glob, numpy as np
sys.path.insert(0, "python")
from cuda_smarts import gpu
v = np.load("experiments/exp-003/catalog/catalog_v2.npz")
G = gpu.GpuCatalog(v); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(v); G.set_trie(v); G.set_rq(v)
from cuda_smarts.pack import read_cspk
chs = [gpu.GpuChunk(read_cspk(f)) for f in sorted(glob.glob("data/chembl36/packed256_100k/chunk_00[0-3]_W*.cspk"))]
def run(mode, w, bud):
    gpu.lib().cs_set_mode(mode); gpu.lib().cs_set_warps(w); return [gpu.match(G, ch, budget=bud)[0] for ch in chs]
ref = run(2, 8, 10**7)
for mode, name in ((0, "a0"), (1, "a1"), (2, "b"), (3, "c"), (4, "d"), (6, "d2"), (7, "d2nf"), (8, "b2"), (9, "c2"), (10, "a0p")):
    for bud in (30, 100, 300):
        o = run(mode, 8, bud); fp = sum(int(np.count_nonzero(a & ~b)) for a, b in zip(o, ref)); print(name, bud, "FP words", fp)
