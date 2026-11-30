import sys, glob, numpy as np
sys.path.insert(0, "python")
from cuda_smarts import gpu
v = np.load("experiments/exp-003/catalog/catalog_v2.npz")
G = gpu.GpuCatalog(v); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(v); G.set_trie(v)
from cuda_smarts.pack import read_cspk
fs = sorted(glob.glob("data/chembl36/packed_100k/chunk_00[0-1]_W*.cspk")); chs = [gpu.GpuChunk(read_cspk(f)) for f in fs]
def run(mode, w):
    gpu.lib().cs_set_mode(mode); gpu.lib().cs_set_warps(w); out = []; k = 0
    for ch in chs: h, e, tm, kk = gpu.match(G, ch, budget=int(__import__("os").environ.get("BUD", 10000))); out.append((h, kk)); k += tm[0]
    return out, k
run(0, 8); ref, kr = run(0, 8)
for mode, name in ((3, "c"), (4, "d"), (5, "d-filter")):
    for w in (8, 16):
        run(mode, w); o, k = run(mode, w)
        print(name, "warps", w, "kernel_ms %.0f (a0 %.0f)" % (k, kr), "equal", all(np.array_equal(a[0], b[0]) for a, b in zip(o, ref)), "esc", [x[1] for x in o])
gpu.lib().cs_set_mode(5); gpu.lib().cs_set_warps(8)
for ch, (hr, _) in zip(chs[:2], ref[:2]):
    h, e, tm, kk = gpu.match(G, ch, budget=int(__import__("os").environ.get("BUD", 10000)))
    hb = np.unpackbits(h.view(np.uint8), axis=1, bitorder="little")[:, :1155]; rb = np.unpackbits(hr.view(np.uint8), axis=1, bitorder="little")[:, :1155]
    fn = np.argwhere(rb & ~hb); fp = np.argwhere(hb & ~rb)
    print("n", ch.n, "FN", len(fn), "FP", len(fp), "pats FN", np.unique(fn[:, 1])[:20], "FP", np.unique(fp[:, 1])[:20])
