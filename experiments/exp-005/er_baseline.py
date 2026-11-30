"""E1: RDKit baselines + GT on the Ehrlich&Rarey reduced set (data/er: chunks/chunk_000.pkl = (ids, blobs), query.smarts: one SMARTS per non-empty line, pattern id = order).
usage: er_baseline.py --mode R3|R1 --procs 22 --reps 1+3 --tag NAME [--save-gt data/er/gt/R3_er.npz]. Timing = pool matching stage over all molecules (blobs resident), per repetition; GT saved from the last repetition (row=mol idx, col=pattern id, n_mols, n_pat)."""
import argparse, json, os, pickle, subprocess, time, multiprocessing as mp, numpy as np
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
ap = argparse.ArgumentParser(); ap.add_argument("--mode", default="R3"); ap.add_argument("--procs", type=int, default=22); ap.add_argument("--reps", default="1+3"); ap.add_argument("--tag", required=True)
ap.add_argument("--save-gt", default=""); ap.add_argument("--task", type=int, default=500); ap.add_argument("--out", default="research/results/exp-005"); a = ap.parse_args()
SM = [l.strip() for l in open("data/er/query.smarts") if l.strip()]; ids, BL = pickle.load(open("data/er/chunks/chunk_000.pkl", "rb")); N = len(BL); Q = None
def init():
    global Q; Q = [Chem.MolFromSmarts(s) for s in SM]
def task(rng):
    lo, hi = rng; out = []
    for i in range(lo, hi):
        m = Chem.Mol(BL[i])
        for p, q in enumerate(Q):
            if q is not None and m.HasSubstructMatch(q): out.append((i, p))
    return out
if __name__ == "__main__":
    warm, reps = map(int, a.reps.split("+")); bad = sum(Chem.MolFromSmarts(s) is None for s in SM); os.makedirs(a.out, exist_ok=True)
    pool = mp.get_context("fork").Pool(a.procs, initializer=init); commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    for rep in range(warm + reps):
        t = time.perf_counter(); res = pool.map(task, [(k, min(k + a.task, N)) for k in range(0, N, a.task)], chunksize=1); wall = time.perf_counter() - t
        hits = [x for r in res for x in r]
        d = dict(exp="exp-005", step="E1", mode=a.mode, procs=a.procs, n_mols=N, n_patterns=len(SM), unparsable_patterns=int(bad), wall_s=wall, hits=len(hits), repeat=rep, warmup=rep < warm, tag=a.tag, commit=commit, loadavg=os.getloadavg()[0], ts=time.time())
        open(f"{a.out}/er_runs.jsonl", "a").write(json.dumps(d) + "\n"); print(json.dumps(d), flush=True)
    if a.save_gt:
        os.makedirs(os.path.dirname(a.save_gt), exist_ok=True); h = np.array(hits, np.int64).reshape(-1, 2)
        np.savez(a.save_gt, row=h[:, 0].astype(np.int64), col=h[:, 1].astype(np.int64), n_mols=N, n_pat=len(SM))
