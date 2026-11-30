"""D1-D3 diagnostics on seed-0 100k (packed256_100k). usage: diag.py OUTDIR
D1: filter prune fraction + DFS steps per arm (budget 1e6, no escapes); D2: time split (phase 1 = P only, 2 = +filter, full) kernel-only; D3: escape-set Jaccard of a0,b,c,d at chosen budgets + fallback CPU-s."""
import sys, glob, json, time, numpy as np
sys.path.insert(0, "src")
from cspk import gpu
from cspk.pack import read_cspk
out = sys.argv[1]; v = np.load("experiments/exp-003/catalog/catalog_v2.npz")
G = gpu.GpuCatalog(v); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(v); G.set_trie(v)
files = sorted(glob.glob("data/chembl36/packed256_100k/chunk_*.cspk")); P = [read_cspk(f) for f in files]; chs = [gpu.GpuChunk(p) for p in P]
MODE = dict(a0=0, a1=1, b=2, c=3, d=4, d_nofilter=5); R = {}
def run(arm, bud, w, phase=0, stats=False, f1=1, esc=False):
    gpu.lib().cs_set_mode(MODE[arm]); gpu.lib().cs_set_warps(w); G.set_debug(phase, f1, stats); k = 0; E = []; ne = 0
    for p, ch in zip(P, chs):
        h, e, tm, kk = gpu.match(G, ch, budget=bud); k += tm[0]; ne += kk
        if esc and kk: E += list(zip(p["mol_gid"][e[:, 0]].tolist(), e[:, 1].tolist()))
    return k, ne, E
# D1 steps (stats), budget 1e6 so no escapes
R["D1"] = {}
for arm in ("a0", "a1", "b", "c", "d", "d_nofilter"):
    run(arm, 1000000, 8, stats=True); k, ne, _ = run(arm, 1000000, 8, stats=True); s = G.get_stats(); s.update(kernel_ms=k, escapes=ne)
    s["prune_frac"] = s["pairs_pruned"] / s["pairs_considered"] if s["pairs_considered"] else None; R["D1"][arm] = s; print("D1", arm, s, flush=True)
# D2 time split (kernel ms, best of 3) for b, c, d at budget 1e5, 8 warps
R["D2"] = {}
for arm in ("b", "c", "d"):
    r = {}
    for ph in (1, 2, 0):
        r[f"phase{ph}"] = min(run(arm, 100000, 8, phase=ph)[0] for _ in range(3))
    R["D2"][arm] = r; print("D2", arm, r, flush=True)
G.set_debug(0, 1, False)
# D3 escape sets at chosen budgets (b=1e3, c=1e3, a0=1e3, d=1e3 under F1) and at 1e4
R["D3"] = {}
for bud in (1000, 10000):
    sets = {}
    for arm in ("a0", "b", "c", "d"):
        k, ne, E = run(arm, bud, 8, esc=True); sets[arm] = set(E)
    names = list(sets); J = {f"{a}-{b}": (len(sets[a] & sets[b]) / max(1, len(sets[a] | sets[b]))) for i, a in enumerate(names) for b in names[i + 1:]}
    R["D3"][str(bud)] = dict(sizes={a: len(s) for a, s in sets.items()}, jaccard=J); print("D3", bud, R["D3"][str(bud)], flush=True)
json.dump(R, open(f"{out}/diag.json", "w"), indent=1)
