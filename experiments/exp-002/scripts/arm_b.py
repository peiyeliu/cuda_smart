import sys, glob, time, numpy as np
sys.path.insert(0, "python")
from cuda_smarts import gpu
from cuda_smarts.pack import read_cspk
G = gpu.GpuCatalog(np.load("experiments/exp-002/catalog/catalog.npz")); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(); print("levels", G.n_levels, "K", G.K, "R", G.R)
fs = sorted(glob.glob("data/chembl36/packed_100k/chunk_00[0-1]_W*.cspk")); chs = [gpu.GpuChunk(read_cspk(f)) for f in fs]
def run(mode, w):
    gpu.lib().cs_set_mode(mode); gpu.lib().cs_set_warps(w); out = []; k = 0
    for ch in chs: h, e, tm, kk = gpu.match(G, ch, budget=10000); out.append((h, kk)); k += tm[0]
    return out, k
ref, kr = run(0, 8); ref, kr = run(0, 8)
for mode, w in ((2, 8), (3, 8), (3, 16)):
    run(mode, w); o, k = run(mode, w)
    print("arm mode", mode, "warps", w, "kernel_ms %.0f (a0 %.0f)" % (k, kr), "equal", all(np.array_equal(a[0], b[0]) for a, b in zip(o, ref)), "esc", [x[1] for x in o], [x[1] for x in ref])
