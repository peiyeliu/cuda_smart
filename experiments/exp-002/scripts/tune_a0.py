import sys, glob, hashlib, numpy as np
sys.path.insert(0, "src")
from cspk import gpu
from cspk.pack import read_cspk
G = gpu.GpuCatalog(np.load("experiments/exp-002/catalog/catalog.npz"))
fs = sorted(glob.glob("data/chembl36/packed_100k/chunk_00[0-3]_W*.cspk")); chs = [gpu.GpuChunk(read_cspk(f)) for f in fs]
perms = dict(id=np.arange(G.M), cost=G.cost_perm()); G.set_perm(perms["cost"])
def run(mode, w):
    gpu.lib().cs_set_mode(mode); gpu.lib().cs_set_warps(w); k = 0; hs = hashlib.md5(); ne = 0
    for ch in chs:
        h, e, tm, kk = gpu.match(G, ch); k += tm[0]; hs.update(h.tobytes()); ne += kk
    return k, hs.hexdigest(), ne
_, ref, _ = run(1, 8)
for mode, w in [(1, 8), (0, 4), (0, 8), (0, 16)]:
    run(mode, w); k, d, ne = run(mode, w); print(f"mode={'a1' if mode else 'a0'} warps={w} kernel_ms={k:.0f} esc={ne} same_hits={d == ref}", flush=True)
print("-- a0 perm/budget sweep")
for pm in ("id", "cost"):
    G.set_perm(perms[pm])
    for bud in (1000, 10000, 100000, 1000000):
        gpu.lib().cs_set_mode(0); gpu.lib().cs_set_warps(8); k = 0; ne = 0; hs = hashlib.md5()
        for rep in range(2):
            k = 0; ne = 0; hs = hashlib.md5()
            for ch in chs: h, e, tm, kk = gpu.match(G, ch, budget=bud); k += tm[0]; ne += kk; hs.update(h.tobytes())
        print(f"a0 perm={pm} budget={bud} kernel_ms={k:.0f} esc={ne} hits_equal_ref={hs.hexdigest()==ref}", flush=True)
