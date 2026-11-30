"""Z1: RDKit ground truth / baselines on ZINC-10M (data/zinc/chunks/chunk_*.pkl = (ids, Mol blobs); global molecule index = position in chunk order).
usage: z1_baseline.py --mode R3|R1 --catalog union|pains --procs 22 [--limit-chunks N] --tag NAME
R3 = HasSubstructMatch per (mol, pattern), pool over molecules; R1 = same with --procs 1. Streams chunks (RAM-safe); timing = pool matching stage incl. result collection, chunk pickle
load time reported separately. Output: research/results/exp-004/zinc/gt_{tag}.npz (row=global mol idx u32, col=pattern id in union.csv numbering u16, n_mols, n_pat) + timing json line in z1_runs.jsonl."""
import argparse, csv, glob, json, os, pickle, subprocess, sys, time, multiprocessing as mp, numpy as np
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
ap = argparse.ArgumentParser(); ap.add_argument("--mode", default="R3"); ap.add_argument("--catalog", default="union"); ap.add_argument("--procs", type=int, default=22)
ap.add_argument("--limit-chunks", type=int, default=0); ap.add_argument("--tag", required=True); ap.add_argument("--task", type=int, default=1000); ap.add_argument("--out", default="research/results/exp-004/zinc"); ap.add_argument("--zdir", default="data/zinc/chunks")
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
rows = list(csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))); n_pat = len(rows)
pid = np.array([i for i, r in enumerate(rows) if any(f.startswith("PAINS") for f in r["families"].split("|"))]) if a.catalog == "pains" else np.arange(n_pat)
Q = None
def init():
    global Q; Q = [Chem.MolFromSmarts(rows[i]["smarts"]) for i in pid]
def task(blobs):
    out = []
    for j, b in enumerate(blobs):
        m = Chem.Mol(b)
        for k, q in enumerate(Q):
            if m.HasSubstructMatch(q): out.append((j, int(pid[k])))
    return out
def commit(): return subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
if __name__ == "__main__":
    files = sorted(glob.glob(f"{a.zdir}/chunk_*.pkl")); files = files[:a.limit_chunks] if a.limit_chunks else files
    R, C = [], []; base = 0; t_load = 0.0; t_match = 0.0; nm = 0
    pool = mp.get_context("fork").Pool(a.procs, initializer=init)
    for f in files:
        t0 = time.perf_counter(); ids, blobs = pickle.load(open(f, "rb")); t_load += time.perf_counter() - t0
        tasks = [blobs[k:k + a.task] for k in range(0, len(blobs), a.task)]
        t0 = time.perf_counter()
        for k, o in enumerate(pool.imap(task, tasks, chunksize=1)):
            for j, p in o: R.append(base + k * a.task + j); C.append(p)
        t_match += time.perf_counter() - t0; base += len(blobs); nm += len(blobs); print(os.path.basename(f), round(t_match), flush=True)
    np.savez(f"{a.out}/gt_{a.tag}.npz", row=np.array(R, np.uint32), col=np.array(C, np.uint16), n_mols=nm, n_pat=n_pat, pattern_ids=pid)
    d = dict(exp="exp-004", step="Z1", mode=a.mode, catalog=a.catalog, n_patterns=len(pid), n_mols=nm, procs=a.procs, match_wall_s=t_match, chunk_load_s=t_load, hits=len(R), tag=a.tag, commit=commit(), ts=time.time(), loadavg=os.getloadavg()[0])
    open(f"{a.out}/z1_runs.jsonl", "a").write(json.dumps(d) + "\n"); print(json.dumps(d))
