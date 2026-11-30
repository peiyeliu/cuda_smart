"""X1/X7 driver: pack ChEMBL chunks -> data/chembl36/packed/. usage: pack_all.py [--limit N] [--procs P] [--out DIR]"""
import argparse, glob, os, pickle, time, json, numpy as np, multiprocessing as mp, sys
sys.path.insert(0, "src")
from rdkit import Chem
from cspk.pack import pack_mols, write_cspk, size_class
ap = argparse.ArgumentParser(); ap.add_argument("--limit", type=int, default=0); ap.add_argument("--procs", type=int, default=22)
ap.add_argument("--out", default="data/chembl36/packed"); ap.add_argument("--sub100k", action="store_true"); a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
SEL = set(np.load('data/chembl36/chunks/subsample100k_idx.npy').tolist()) if a.sub100k else None

def work(args):
    gids, blobs, W = args
    mols = [Chem.Mol(b) for b in blobs]
    return gids, pack_mols(mols, W)

if __name__ == "__main__":
    t0 = time.time(); fallback = []; stats = {1: 0, 2: 0}; gbase = 0; nf = 0
    for ci, c in enumerate(sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl"))):
        ids, blobs = pickle.load(open(c, "rb"))
        nchunk = len(ids)
        if a.sub100k:
            keep = [i for i in range(len(ids)) if gbase + i in SEL]; ids, blobs = [ids[i] for i in keep], [blobs[i] for i in keep]; GID = [gbase + i for i in keep]
        else: GID = [gbase + i for i in range(len(ids))]
        if a.limit: ids, blobs = ids[:a.limit], blobs[:a.limit]
        cls = [size_class(Chem.Mol(b)) for b in blobs]
        for W in (1, 2):
            sel = [i for i in range(len(blobs)) if cls[i] == W]
            ch = [([GID[i] for i in sel[k:k+2000]], [blobs[i] for i in sel[k:k+2000]], W) for k in range(0, len(sel), 2000)]
            with mp.get_context("fork").Pool(a.procs) as pool: res = pool.map(work, ch)
            if not res: continue
            gid = np.concatenate([np.array(r[0], np.uint32) for r in res])
            p = dict(atom_off=None); offs = [r[1]["atom_off"] for r in res]
            tot = np.concatenate([[0]] + [np.diff(o) for o in offs]).cumsum().astype(np.uint32)
            p = dict(atom_off=tot, atoms=np.concatenate([r[1]["atoms"] for r in res]), adj=np.concatenate([r[1]["adj"] for r in res]))
            write_cspk(f"{a.out}/chunk_{ci:03d}_W{W}.cspk", W, gid, p); stats[W] += len(gid)
        fb = [GID[i] for i in range(len(blobs)) if cls[i] == 0]; fallback += fb
        gbase += nchunk
        print(ci, stats, len(fallback), f"{time.time()-t0:.0f}s", flush=True)
    np.save(f"{a.out}/fallback_idx.npy", np.array(fallback, np.int64))
    json.dump(dict(stats=stats, fallback=len(fallback), wall_s=time.time() - t0, procs=a.procs), open(f"{a.out}/pack_stats.json", "w"))
