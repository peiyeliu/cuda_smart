import sys, numpy as np
sys.path.insert(0, "src")
from cspk import gpu
from cspk.pack import read_cspk
import glob
v = np.load("data/er/catalog_v2_er.npz"); G = gpu.GpuCatalog(v); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(v); G.set_trie(v); G.set_rq(v)
gt = np.load("data/er/gt/R3_er.npz"); mol = gt["row"][gt["col"] == 360]; gts = set(mol.tolist()); print("GT hits for pattern 360:", len(gts))
p = read_cspk(sorted(glob.glob("data/er/packed256/chunk_*.cspk"))[0]); ch = gpu.GpuChunk(p)
for mode, name, bud in ((8, "b2", 300), (8, "b2", 1000000), (0, "a0", 1000), (6, "d2", 1000), (9, "c2", 300), (9, "c2", 1000000)):
    gpu.lib().cs_set_mode(mode); gpu.lib().cs_set_warps(8); cm, cp, e, tm, k = gpu.match_coo(G, ch, budget=bud)
    got = sorted(p["mol_gid"][cm[cp == 360]].tolist()); esc = sorted(p["mol_gid"][e[e[:, 1] == 360][:, 0]].tolist()) if len(e) else []
    print(name, bud, "n hits", len(got), "missing vs GT (not escaped):", sorted(gts - set(got) - set(esc)), "extra:", sorted(set(got) - gts), "escaped:", esc, "n_escapes_total", k)
