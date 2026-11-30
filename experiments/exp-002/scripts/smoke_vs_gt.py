"""Arm (a) on packed .cspk files vs RDKit ground truth (R3_full). usage: smoke_vs_gt.py DIR [maxfiles]"""
import sys, glob, time, numpy as np
sys.path.insert(0, "src")
from cspk import gpu
from cspk.pack import read_cspk
d = sys.argv[1]; maxf = int(sys.argv[2]) if len(sys.argv) > 2 else 99
cat = np.load("experiments/exp-002/catalog/catalog.npz"); G = gpu.GpuCatalog(cat); M = G.M
gt = np.load("data/chembl36/gt/R3_full.npz"); grow, gcol = gt["row"].astype(np.int64), gt["col"].astype(np.int64)
order = np.argsort(grow, kind="stable"); grow, gcol = grow[order], gcol[order]
tot_fp = tot_fn = tot_hits = nm = 0; tk = 0
for f in sorted(glob.glob(f"{d}/chunk_*.cspk"))[:maxf]:
    p = read_cspk(f); ch = gpu.GpuChunk(p)
    t = time.time(); hits, esc, tm, k = gpu.match(G, ch); w = time.time() - t
    bits = np.unpackbits(hits.view(np.uint8), axis=1, bitorder="little")[:, :M]
    r, c = np.nonzero(bits); keys = np.sort(p["mol_gid"][r].astype(np.int64) * 2000 + c)
    gids = np.sort(p["mol_gid"].astype(np.int64)); lo, hi = np.searchsorted(grow, gids[0]), np.searchsorted(grow, gids[-1], "right")
    sel = np.isin(grow[lo:hi], gids); gk = np.sort(grow[lo:hi][sel] * 2000 + gcol[lo:hi][sel])
    fp = np.setdiff1d(keys, gk); fn = np.setdiff1d(gk, keys)
    print(f.split("/")[-1], "n", ch.n, "kernel_ms %.1f" % tm[0], "esc", k, "hits", len(keys), "FP", len(fp), "FN", len(fn), "wall %.2f" % w, flush=True)
    for x in (list(fp[:3]) + list(fn[:3])): print("   ex gid", x // 2000, "pat", x % 2000, "FP" if x in fp else "FN")
    tot_fp += len(fp); tot_fn += len(fn); tot_hits += len(keys); nm += ch.n; tk += tm[0]
print("TOTAL mols", nm, "hits", tot_hits, "FP", tot_fp, "FN", tot_fn, "kernel_ms", tk, "unsupported/too_many_env", len(G.too_many_envs))
