import sys, glob, numpy as np
sys.path.insert(0, "src")
from cspk import gpu
from cspk.pack import read_cspk
v = np.load("experiments/exp-003/catalog/catalog_v2.npz"); nd = np.load("experiments/exp-005/catalog_v2_nodedup.npz")
G = gpu.GpuCatalog(v); G.set_perm(G.cost_perm()); G.set_sched(); Gn = gpu.GpuCatalog(nd, limit_envs=False); Gn.set_perm(Gn.cost_perm()); Gn.set_sched()
files = sorted(glob.glob("data/chembl36/packed256/chunk_*.cspk")); bad = []
for f in files:
    p = read_cspk(f); ch = gpu.GpuChunk(p)
    for mode, GG, tag in ((8, G, "b2"), (11, Gn, "nd")):
        gpu.lib().cs_set_mode(mode); gpu.lib().cs_set_warps(8); cm, cp, e, tm, k = gpu.match_coo(GG, ch, budget=300)
        s = set(p["mol_gid"][cm[cp == 758]].tolist()); esc = set(p["mol_gid"][e[e[:, 1] == 758][:, 0]].tolist()) if len(e) else set()
        if tag == "b2": ref, refesc = s, esc
        else:
            miss = sorted(ref - s - esc)
            if miss: bad.append((f.split("/")[-1], miss, [int(p["atom_off"][int(np.nonzero(p["mol_gid"] == g)[0][0]) + 1] - p["atom_off"][int(np.nonzero(p["mol_gid"] == g)[0][0])]) for g in miss]))
            print(f.split("/")[-1], "n", ch.n, "W", p["W"], "b2 hits758", len(ref), "nd hits758", len(s), "missed-not-escaped", len(miss), flush=True) if miss else None
print("done", bad[:5])
