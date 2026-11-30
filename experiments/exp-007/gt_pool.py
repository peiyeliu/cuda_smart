"""exp-007 B ground truth: RDKit has-match GT (22-proc pool with the exp-004 watchdog) of the pool catalog (research/results/exp-007/catalogs/pool.tsv, ids = pool_id)
on ChEMBL 36 seed-0 100k ("100k") or the full set ("full"; columns >= 1155 only, the first 1155 columns are R3_full.npz of exp-001).
usage: gt_pool.py {100k|full} [procs]; output $JOB_OUT/gt_{scope}.npz: row (global ChEMBL molecule index), col (pool id), flagged (pool ids whose GT timed out: excluded for every tool)."""
import os, sys, glob, pickle, time, json, numpy as np
sys.path.insert(0, "experiments/exp-004")
from gt_supervised import gt_all
scope = sys.argv[1]; procs = int(sys.argv[2]) if len(sys.argv) > 2 else 22
pool = [l.rstrip("\n").split("\t")[4] for l in list(open("research/results/exp-007/catalogs/pool.tsv"))[1:]]
c0 = 1155 if scope == "full" else 0; smarts = pool[c0:]; out = os.environ.get("JOB_OUT", "."); flagged, slow, nh = set(), 0, 0; SH = os.path.join(out, "shards"); os.makedirs(SH, exist_ok=True)   # per-batch shards: RAM stays small (the full set has ~9e8 hits)
chunks = sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl")); sel = np.load("data/chembl36/chunks/subsample100k_idx.npy") if scope == "100k" else None
off, t0 = 0, time.time()
for c in chunks:
    ids, bl = pickle.load(open(c, "rb")); n = len(ids)
    if sel is not None:
        loc = sel[(sel >= off) & (sel < off + n)] - off; gl = loc + off; bl = [bl[i] for i in loc]
    else: gl = np.arange(off, off + n)
    off += n
    for b in range(0, len(bl), 25000):
        gt, fl, st = gt_all(bl[b:b + 25000], smarts, procs); r, p = np.nonzero(gt.T)   # gt[P, N]
        np.savez(os.path.join(SH, "s%05d.npz" % nh), row=gl[b:b + 25000][r].astype(np.int32), col=(p + c0).astype(np.uint16)); nh += 1; flagged |= {int(x) + c0 for x in fl}; slow += len(st)
        print("chunk", c[-7:-4], "batch", b, "hits", len(r), "elapsed %.0f s" % (time.time() - t0), "flagged", len(flagged), flush=True)
import glob   # merge shards into int32 row / uint16 col (6 bytes per hit); the pool has < 65536 patterns
fs = sorted(glob.glob(SH + "/s*.npz")); tot = 0
for q in fs: tot += len(np.load(q)["row"])
row = np.empty(tot, np.int32); col = np.empty(tot, np.uint16); k = 0
for q in fs:
    z = np.load(q); n = len(z["row"]); row[k:k + n] = z["row"]; col[k:k + n] = z["col"]; k += n
np.savez(os.path.join(out, "gt_%s.npz" % scope), row=row, col=col, flagged=np.array(sorted(flagged), np.int32))
import shutil; shutil.rmtree(SH)
json.dump(dict(scope=scope, hits=int(tot), patterns=len(smarts), first_col=c0, flagged=sorted(flagged), slow_tasks=slow, wall_s=time.time() - t0), open(os.path.join(out, "gt_%s.json" % scope), "w"))
