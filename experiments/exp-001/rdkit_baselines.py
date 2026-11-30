"""E2: RDKit baselines R1..R5 + R-sweep. Matching stage only (mols pre-parsed to binary blobs).
usage: rdkit_baselines.py --mode R1|R2|R3|R4|R5 --data sub100k|full [--repeats 6] [--procs 24] [--chunk 1000] [--M 100 --draw 0] [--limit N] --tag name
Run 0 is warm-up (reported separately). Output: runs.jsonl line per run, hit COO npz for the last run (--save-hits)."""
import argparse, csv, glob, json, os, pickle, subprocess, sys, time, multiprocessing as mp
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import FilterCatalog as F, rdSubstructLibrary as SL
RDLogger.DisableLog("rdApp.*")
RES = "research/results/exp-001"; CAT = "experiments/exp-001/catalogs"
ap = argparse.ArgumentParser()
ap.add_argument("--mode", required=True); ap.add_argument("--data", default="sub100k"); ap.add_argument("--repeats", type=int, default=6)
ap.add_argument("--procs", type=int, default=24); ap.add_argument("--chunk", type=int, default=1000)
ap.add_argument("--M", type=int, default=0); ap.add_argument("--draw", type=int, default=0)
ap.add_argument("--limit", type=int, default=0); ap.add_argument("--tag", default=""); ap.add_argument("--save-hits", default="")
ap.add_argument("--subset-file", default="", help="npy of pattern ids to restrict to")
a = ap.parse_args()

pats = list(csv.DictReader(open(f"{CAT}/union.csv")))
pid = np.arange(len(pats))
if a.M:
    pid = np.sort(np.random.default_rng(a.draw).permutation(len(pats))[:a.M])
if a.subset_file: pid = np.load(a.subset_file)
SMA = [pats[i]["smarts"] for i in pid]

def load_blobs():
    chunks = sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl"))
    ids, blobs = [], []
    if a.data == "sub100k":
        sel = set(np.load("data/chembl36/chunks/subsample100k_idx.npy").tolist()); off = 0
        for c in chunks:
            i, b = pickle.load(open(c, "rb"))
            for j in range(len(i)):
                if off + j in sel: ids.append(i[j]); blobs.append(b[j])
            off += len(i)
    else:
        for c in chunks:
            i, b = pickle.load(open(c, "rb")); ids += i; blobs += b
    if a.limit: ids, blobs = ids[:a.limit], blobs[:a.limit]
    return ids, blobs

_Q = None; _CAT = None
def init_worker(mode):
    global _Q, _CAT
    if mode in ("R1", "R3"): _Q = [Chem.MolFromSmarts(s) for s in SMA]
    else: _CAT = build_catalog()

def build_catalog():
    P = F.FilterCatalogParams.FilterCatalogs
    p = F.FilterCatalogParams()
    for fam in ["PAINS_A","PAINS_B","PAINS_C","BRENK","NIH","ZINC","CHEMBL_BMS","CHEMBL_Dundee","CHEMBL_Glaxo","CHEMBL_Inpharmatica","CHEMBL_LINT","CHEMBL_MLSMR","CHEMBL_SureChEMBL"]:
        p.AddCatalog(getattr(P, fam))
    c = F.FilterCatalog(p)
    for i in range(c.GetNumEntries()): c.GetEntryWithIdx(i).SetProp('eidx', str(i))
    return c

def fset(e):
    return e.GetProp("FilterSet") if "FilterSet" in list(e.GetPropList()) else ""

def entry_to_pattern():
    """catalog entry order == family order of union build -> family_map gives pattern id per entry"""
    fm = list(csv.DictReader(open(f"{CAT}/family_map.csv"))); return np.array([int(r["pattern_id"]) for r in fm])

def match_chunk(blobs, mode, Q=None, cat=None, e2p=None):
    out = []
    Q = Q or _Q; cat = cat or _CAT
    for b in blobs:
        m = Chem.Mol(b)
        if mode in ("R1", "R3"):
            out.append(np.fromiter((k for k, q in enumerate(Q) if m.HasSubstructMatch(q)), dtype=np.int32))
        else:
            ms = cat.GetMatches(m); out.append(np.unique(E2P[[int(e.GetProp('eidx')) for e in ms]]).astype(np.int32) if ms else np.zeros(0, np.int32))
    return out

def chunk_job(args):
    blobs, mode = args
    return match_chunk(blobs, mode)

E2P = entry_to_pattern() if a.mode in ('R2', 'R4') else None

def run_once(blobs):
    t = time.perf_counter()
    if a.mode == "R1" or a.mode == "R2":
        init_worker("R1" if a.mode == "R1" else "R2")
        res = match_chunk(blobs, a.mode)
    elif a.mode in ("R3", "R4"):
        ch = [(blobs[i:i+a.chunk], a.mode) for i in range(0, len(blobs), a.chunk)]
        with mp.get_context("fork").Pool(a.procs, initializer=init_worker, initargs=(a.mode,)) as pool:
            t = time.perf_counter()  # exclude pool startup/query parse? no: include query parse per worker is tiny; measure startup separately
            res = [r for part in pool.imap(chunk_job, ch) for r in part]
    elif a.mode == "R5":
        t0 = time.perf_counter(); holder = SL.MolHolder(); pat = SL.PatternHolder()
        lib = SL.SubstructLibrary(holder, pat)
        for b in blobs:
            m = Chem.Mol(b); lib.AddMol(m)
        build = time.perf_counter() - t0
        qs = [Chem.MolFromSmarts(s) for s in SMA]
        t = time.perf_counter()
        res = [[] for _ in blobs]
        hits = {}
        for k, q in enumerate(qs):
            for i in lib.GetMatches(q, numThreads=a.procs, maxResults=-1): hits.setdefault(i, []).append(k)
        res = [np.array(hits.get(i, []), dtype=np.int32) for i in range(len(blobs))]
        return time.perf_counter() - t, res, dict(build_s=build)
    return time.perf_counter() - t, res, {}

def to_coo(res):
    r = np.concatenate([np.full(len(x), i, np.int64) for i, x in enumerate(res)]); c = np.concatenate([x for x in res]).astype(np.int32)
    return r, pid[c] if a.mode in ("R1","R3","R5") else c   # return global pattern ids

if __name__ == "__main__":
    ids, blobs = load_blobs()
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    others = subprocess.run(["jobrunner", "jobs"], capture_output=True, text=True).stdout.strip()
    print(f"mode={a.mode} data={a.data} mols={len(blobs)} patterns={len(SMA)} procs={a.procs}", flush=True)
    for rep in range(a.repeats):
        dt, res, extra = run_once(blobs)
        r, c = to_coo(res); npairs = len(r)
        rec = dict(exp="exp-001", mode=a.mode, data=a.data, tag=a.tag, mols=len(blobs), patterns=len(SMA), M=a.M, draw=a.draw,
                   repeat=rep, warmup=(rep == 0 and a.repeats > 1), wall_s=dt, mols_per_s=len(blobs)/dt, pairs_per_s=len(blobs)*len(SMA)/dt,
                   hits=int(npairs), procs=a.procs if a.mode not in ("R1","R2") else 1, chunk=a.chunk, commit=commit, ts=time.time(), jobs_snapshot=others[:2000], **extra)
        open(f"{RES}/runs.jsonl", "a").write(json.dumps(rec) + "\n"); print(json.dumps({k: v for k, v in rec.items() if k != "jobs_snapshot"}), flush=True)
    if a.save_hits:
        os.makedirs(os.path.dirname(a.save_hits), exist_ok=True)
        np.savez_compressed(a.save_hits, row=r.astype(np.int32), col=c.astype(np.int16), n_mols=len(blobs), n_pat=len(pats), mol_ids=np.array(ids))
