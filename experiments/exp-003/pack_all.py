"""Chunk-parallel packer (exp-003 / T8): ChEMBL chunks -> .cspk per chunk x size class W in {1,2,4}; each worker reads its own chunk, packs, writes.
No serial parent-side concatenation. usage: pack_all.py [--procs P] [--out DIR] [--sel idx.npy] [--batch 2000]
Peak memory ~ procs x (chunk pickle + packed arrays) ~ 0.8 GB/proc for full chunks."""
import argparse, glob, os, pickle, time, json, sys, numpy as np, multiprocessing as mp
sys.path.insert(0, "src")
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
from cspk.pack import pack_mols, write_cspk, size_class
CHDIR = os.environ.get("PACK_CHUNKS", "data/chembl36/chunks")   # exp-004: PACK_CHUNKS=data/zinc/chunks packs ZINC with the same code
CH = sorted(glob.glob(CHDIR + "/chunk_*.pkl")); IDX = CHDIR + "/chunks_index.json"

def chunk_bases():
    if os.path.exists(IDX): return json.load(open(IDX))
    n = [len(pickle.load(open(c, "rb"))[0]) for c in CH]; json.dump(n, open(IDX, "w")); return n

def work(t):
    ci, base, out, sel, batch = t
    ids, blobs = pickle.load(open(CH[ci], "rb")); del ids
    gids = np.arange(base, base + len(blobs))
    if sel is not None:
        keep = np.nonzero(np.isin(gids, sel))[0]; gids = gids[keep]; blobs = [blobs[i] for i in keep]
    acc = {1: [], 2: [], 4: []}; fb = []
    for k in range(0, len(blobs), batch):
        mols = [Chem.Mol(b) for b in blobs[k:k + batch]]; g = gids[k:k + batch]; cls = np.array([size_class(m) for m in mols])
        fb += g[cls == 0].tolist()
        for W in (1, 2, 4):
            s = np.nonzero(cls == W)[0]
            if len(s): acc[W].append((g[s], pack_mols([mols[i] for i in s], W)))
    n = {}
    for W, parts in acc.items():
        n[W] = sum(len(p[0]) for p in parts)
        if not parts: continue
        off = np.concatenate([[0]] + [np.diff(p[1]["atom_off"]) for p in parts]).cumsum().astype(np.uint32)
        p = dict(atom_off=off, atoms=np.concatenate([q[1]["atoms"] for q in parts]), adj=np.concatenate([q[1]["adj"] for q in parts]))
        write_cspk(f"{out}/chunk_{ci:03d}_W{W}.cspk", W, np.concatenate([q[0] for q in parts]).astype(np.uint32), p)
    return ci, n, fb

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--procs", type=int, default=22); ap.add_argument("--out", default="data/chembl36/packed256")
    ap.add_argument("--sel", default=None); ap.add_argument("--batch", type=int, default=2000); a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True); sel = np.load(a.sel) if a.sel else None
    n = chunk_bases(); bases = np.concatenate([[0], np.cumsum(n)[:-1]]); t0 = time.time()
    tasks = [(i, int(bases[i]), a.out, sel, a.batch) for i in range(len(CH))]
    with mp.get_context("fork").Pool(min(a.procs, len(CH))) as pool: res = pool.map(work, tasks, chunksize=1)
    stats = {W: sum(r[1][W] for r in res) for W in (1, 2, 4)}; fb = sorted(sum((r[2] for r in res), []))
    np.save(f"{a.out}/fallback_idx.npy", np.array(fb, np.int64))
    json.dump(dict(stats=stats, fallback=len(fb), wall_s=time.time() - t0, procs=a.procs, sel=a.sel), open(f"{a.out}/pack_stats.json", "w"))
    print(stats, len(fb), time.time() - t0)
