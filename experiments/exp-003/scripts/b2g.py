import sys, glob, numpy as np
sys.path.insert(0, "python")
from cuda_smarts import gpu
from cuda_smarts.pack import read_cspk
v = np.load("experiments/exp-003/catalog/catalog_v2.npz")
G = gpu.GpuCatalog(v); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(v); G.set_trie(v); G.set_rq(v)
chs = [gpu.GpuChunk(read_cspk(f)) for f in sorted(glob.glob("data/chembl36/packed256_100k/chunk_00[0-3]_W*.cspk"))]
def run(mode, w, bud=300):
    gpu.lib().cs_set_mode(mode); gpu.lib().cs_set_warps(w); out = []; k = 0
    for ch in chs: cm, cp, e, tm, kk = gpu.match_coo(G, ch, budget=bud); out.append((set(zip(cm.tolist(), cp.tolist())), kk)); k += tm[0]
    return out, k
ref, kr = run(8, 8); ref, kr = run(8, 8)
for w in (4, 8):
    run(11, w); o, k = run(11, w); print("b2-global warps", w, "kernel_ms %.0f (b2 shared %.0f)" % (k, kr), "same hits+escapes", all(a[0] == b[0] and a[1] == b[1] for a, b in zip(o, ref)))
nd = np.load("experiments/exp-005/catalog/catalog_v2_nodedup.npz") if False else np.load("experiments/exp-005/catalog_v2_nodedup.npz")
print("nodedup K", int(nd["n_pred"]), "R", int(nd["n_env"]), "n_pat", int(nd["n_patterns"]), "supported", int(np.asarray(nd["supported"]).sum()))
Gn = gpu.GpuCatalog(nd, limit_envs=False); Gn.set_perm(Gn.cost_perm()); Gn.set_sched(); print("levels", Gn.n_levels)
gpu.lib().cs_set_mode(11); gpu.lib().cs_set_warps(8)
for rep in range(2):
    out = []; k = 0
    for ch in chs: cm, cp, e, tm, kk = gpu.match_coo(Gn, ch, budget=300); out.append((set(zip(cm.tolist(), cp.tolist())), kk)); k += tm[0]
print("b2-nodedup kernel_ms %.0f" % k, "hits equal to b2:", all(a[0] == b[0] for a, b in zip(out, ref)), "escapes", [o[1] for o in out], [r[1] for r in ref])
