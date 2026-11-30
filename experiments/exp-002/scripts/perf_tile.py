import sys, glob, time, numpy as np
sys.path.insert(0, "src")
from cspk import gpu
from cspk.pack import read_cspk
cat = np.load("experiments/exp-002/catalog/catalog.npz"); G = gpu.GpuCatalog(cat)
ps = [read_cspk(f) for f in sorted(glob.glob("data/chembl36/packed_1k/chunk_*_W1.cspk"))]
reps = int(sys.argv[1]) if len(sys.argv) > 1 else 8; bud = int(float(sys.argv[2])) if len(sys.argv) > 2 else 100000
cnt = np.concatenate([np.diff(p["atom_off"].astype(np.int64)) for p in ps]); cnt = np.tile(cnt, reps)
off = np.zeros(len(cnt) + 1, np.uint32); off[1:] = np.cumsum(cnt)
atoms = np.tile(np.concatenate([p["atoms"] for p in ps]), reps); adj = np.tile(np.concatenate([np.asarray(p["adj"]) for p in ps]), (reps, 1, 1))
pk = dict(W=1, n_mols=len(cnt), n_atoms=len(atoms), atom_off=off, atoms=atoms, adj=adj)
ch = gpu.GpuChunk(pk); print("mols", ch.n, "h2d_ms", ch.h2d_ms)
for i in range(4):
    h, e, tm, k = gpu.match(G, ch, budget=bud); print("kernel_ms %.1f d2h_ms %.1f esc %d  -> %.2f s/100k" % (tm[0], tm[1], k, tm[0] / 1e3 * 1e5 / ch.n))
