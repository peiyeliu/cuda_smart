"""kernel tuning sweep on 100k chunks (W1 files 0-3 + W2 0-3): warps/block, pattern order; hits must equal baseline (verified vs GT)."""
import sys, glob, itertools, hashlib, numpy as np
sys.path.insert(0, "src")
from cspk import gpu
from cspk.pack import read_cspk
G = gpu.GpuCatalog(np.load("experiments/exp-002/catalog/catalog.npz"))
fs = sorted(glob.glob("data/chembl36/packed_100k/chunk_00[0-3]_W*.cspk")); chs = [gpu.GpuChunk(read_cspk(f)) for f in fs]
perms = dict(id=np.arange(G.M), cost=G.cost_perm())
ref = None
for pm, w, bud in itertools.product(["id", "cost"], [1, 2, 4, 8], [100000]):
    G.set_perm(perms[pm]); gpu.lib().cs_set_warps(w); ks = []; hs = hashlib.md5(); ne = 0
    for rep in range(2):
        ks.append(0); hs = hashlib.md5(); ne = 0
        for ch in chs:
            h, e, tm, k = gpu.match(G, ch, budget=bud); ks[-1] += tm[0]; hs.update(h.tobytes()); ne += k
    d = hs.hexdigest(); ref = ref or d
    print(f"perm={pm} warps={w} budget={bud} kernel_ms={ks[-1]:.0f} esc={ne} same_hits={d==ref}", flush=True)
