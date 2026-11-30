"""E4 step 1: 1M random ChEMBL molecules (seed 3) x 3 variants (v1, v2 = random-SMILES reparse; v3 = atom renumbering); v0 = original.
Writes per variant: data/chembl36/e4/v{k}/chunks/chunk_XXX.pkl (250k mols), then packs (PACK_CHUNKS env + experiments/exp-003/pack_all.py) and builds the blob store.
usage: e4_make.py [procs=12]"""
import os, sys, glob, pickle, subprocess, json, numpy as np, multiprocessing as mp
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
ROOT = "data/chembl36/e4"; N = 1_000_000; CH = 250_000
sel = np.sort(np.random.default_rng(3).choice(2_854_800, N, replace=False)); os.makedirs(ROOT, exist_ok=True); np.save(f"{ROOT}/sel_idx.npy", sel)
base = np.concatenate([[0], np.cumsum([len(pickle.load(open(c, "rb"))[0]) for c in sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl"))])]) if not os.path.exists("data/chembl36/chunks/chunks_index.json") else None
n = json.load(open("data/chembl36/chunks/chunks_index.json")); base = np.concatenate([[0], np.cumsum(n)])
def orig_blobs():
    out = []; files = sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl")); si = 0
    for ci, c in enumerate(files):
        lo, hi = base[ci], base[ci + 1]; j0 = np.searchsorted(sel, lo); j1 = np.searchsorted(sel, hi)
        if j1 > j0:
            blobs = pickle.load(open(c, "rb"))[1]; out += [blobs[g - lo] for g in sel[j0:j1]]
    return out
def variant(args):
    v, lo, blobs = args; rng = np.random.default_rng(1000 * v + lo); out = []; bad = 0
    for b in blobs:
        m = Chem.Mol(b)
        if v in (1, 2):
            m2 = Chem.MolFromSmiles(Chem.MolToSmiles(m, doRandom=True, canonical=False))
            if m2 is None or m2.GetNumAtoms() != m.GetNumAtoms(): m2 = m; bad += 1
        elif v == 3: m2 = Chem.RenumberAtoms(m, rng.permutation(m.GetNumAtoms()).tolist())
        else: m2 = m
        out.append(m2.ToBinary())
    return out, bad
if __name__ == "__main__":
    procs = int(sys.argv[1]) if len(sys.argv) > 1 else 12; ob = orig_blobs(); assert len(ob) == N; stats = {}
    for v in range(4):
        d = f"{ROOT}/v{v}"; os.makedirs(d + "/chunks", exist_ok=True)
        tasks = [(v, lo, ob[lo:lo + CH]) for lo in range(0, N, CH)]
        with mp.get_context("fork").Pool(min(procs, len(tasks))) as pool: res = pool.map(variant, tasks)
        for i, (blobs, bad) in enumerate(res): pickle.dump(([0] * len(blobs), blobs), open(f"{d}/chunks/chunk_{i:03d}.pkl", "wb"), protocol=4)
        stats[v] = dict(reparse_failures_kept_original=sum(b for _, b in res))
        env = dict(os.environ, PACK_CHUNKS=d + "/chunks")
        subprocess.run([sys.executable, "experiments/exp-003/pack_all.py", "--procs", str(procs), "--out", d + "/packed"], env=env, check=True, stdout=subprocess.DEVNULL)
        subprocess.run([sys.executable, "data/build_blobstore.py", d + "/chunks", d + "/blobs"], check=True, stdout=subprocess.DEVNULL); print("variant", v, stats[v], flush=True)
    json.dump(stats, open(f"{ROOT}/make_stats.json", "w"))
