#!/usr/bin/env python
"""exp-008 v2 S3 / S4: matching-stage gate and timed session on one corpus: GPU arms a0', b2, c2, d2 and the CPU engine cpu-d2, packed inputs.
The GPU path, the exactness checksum and the RDKit fallback are the functions of experiments/exp-007/t_pipeline.py (imported unchanged);
the cpu-d2 path is that of experiments/exp-004/cpu_pipeline.py on the package's CPU engine. Launch configurations as on sm_120
(a0'/b2/c2 budget 300, 8 warps; d2 1000, 8; cpu-d2 100000); if the shared-memory guard rejects one, warps 4 is used and recorded.
usage (bundle root): match_stage.py gate|timed 100k|full --out DIR"""
import argparse, json, multiprocessing as mp, os, statistics, sys, time
ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=["gate", "timed"]); ap.add_argument("scope", choices=["100k", "full"]); ap.add_argument("--out", required=True)
ap.add_argument("--threads", type=int, required=True); ap.add_argument("--procs", type=int, required=True)
ap.add_argument("--no-cpu-arm", action="store_true", help="timed session without cpu-d2 (calibration failed)")
a = ap.parse_args()
P = "data/chembl36/packed256_100k" if a.scope == "100k" else "data/chembl36/packed256"
argv = ["t_pipeline.py", "--packed", P, "--label", a.scope, "--coo", "--blobs", "data/chembl36/blobs", "--perm", "cost"]
if a.scope == "100k":
    argv += ["--sub100k", "--merge", "100000"]
sys.argv = argv; sys.path[:0] = ["experiments/exp-007", "python"]
import glob
import numpy as np
import psutil
import t_pipeline as tp
from cuda_smarts import cpu, gpu, pipeline

ARMS = [("a0p", 10, 300), ("b2", 8, 300), ("c2", 9, 300), ("d2", 6, 1000), ("cpu-d2", None, 100000)]
if a.no_cpu_arm:
    ARMS = ARMS[:-1]


def cpu_seconds():
    """user + system CPU seconds of this process and its (persistent) pool workers"""
    total = 0.0
    for p in [psutil.Process()] + psutil.Process().children(recursive=True):
        try:
            t = p.cpu_times(); total += t.user + t.system
        except psutil.Error:
            pass
    return total
os.makedirs(a.out, exist_ok=True)
pool = mp.get_context("fork").Pool(a.procs, initializer=tp._init)          # before the CUDA context exists
chunks = pipeline.load_host(sorted(glob.glob(P + "/chunk_*.cspk"))); fb_idx = np.load(P + "/fallback_idx.npy")
if a.scope == "100k":
    chunks = pipeline.merge_chunks(chunks, 100000)
cat = np.load(tp.A.catalog); G = gpu.GpuCatalog(cat); M = G.M
SEL = sorted(set(np.nonzero(np.asarray(cat["supported"]))[0].tolist()) - set(G.gpu_unsupported))
G.set_sched(); G.set_filter(cat); G.set_trie(cat); G.set_rq(cat); G.set_perm(G.cost_perm())
tp.FBPATS = SEL if len(SEL) < M else None; tp.Q_ALL = list(range(M))
CC = cpu.CpuCatalog(cat)
ones = np.ones(16384, bool)
rm = None
if a.scope == "100k":
    rm = np.zeros(2854800, bool); rm[np.load(tp.A.sub_idx)] = True
GT = tp.gt_checksum("data/chembl36/gt/R3_full.npz", ones, rm)
print("ground truth:", GT.n, "hits; patterns", M, "GPU-supported", len(SEL), "fallback molecules", len(fb_idx), flush=True)
warps = {arm: 8 for arm, _, _ in ARMS}; notes = []


def run_cpu(sink, budget):
    t_all = time.perf_counter(); esc_by = {}; t_eng = t_dec = 0.0
    for ch in chunks:
        t0 = time.perf_counter(); h, esc, _ = cpu.match(CC, ch, "cpu-d2", budget, a.threads); t_eng += time.perf_counter() - t0
        t0 = time.perf_counter(); gid = np.asarray(ch["mol_gid"], np.int64)
        for s in range(0, len(gid), 50000):
            r, c = np.nonzero(np.unpackbits(h[s:s + 50000].view(np.uint8), axis=1, bitorder="little")[:, :M]); sink.add(gid[s + r], c.astype(np.int64))
        for i, p in esc:
            esc_by.setdefault(int(gid[i]), []).append(int(p))
        t_dec += time.perf_counter() - t0
    t_loop = time.perf_counter() - t_all
    fb = {int(g): tp.FBPATS for g in fb_idx}
    for g, pats in esc_by.items():
        if g not in fb:
            fb[g] = pats
    res = [pool.apply_async(tp._task, (t,)) for t in tp.split_by_chunk(fb)]; hits = []; cpu_s = 0.0
    for r in res:
        o, c = r.get(); hits += o; cpu_s += c
    t_end = time.perf_counter()
    return dict(engine_s=t_eng, decode_s=t_dec, engine_loop_wall_s=t_loop, total_wall_s=t_end - t_all, fallback_cpu_s=cpu_s, fb_pairs_hits=len(hits),
                n_escapes=sum(len(v) for v in esc_by.values()), threads=a.threads), hits


def one(arm, mode, budget, rep):
    check = rep == 0
    sk = tp.Sink(ones, check)
    c0 = cpu_seconds()
    if mode is None:
        d, fh = run_cpu(sk, budget)
    else:
        gpu.lib().cs_set_mode(mode); tp.A.budget = budget
        while True:
            gpu.lib().cs_set_warps(warps[arm]); sk = tp.Sink(ones, check)
            try:
                d, (_, _, fh) = tp.run_once(pool, G, chunks, fb_idx, M, collect=False, sink=sk); break
            except RuntimeError as e:
                if warps[arm] == 4:
                    raise
                notes.append("%s %s: warps 8 rejected (%s); using 4" % (a.scope, arm, e)); warps[arm] = 4
    used = cpu_seconds() - c0
    for g, p in fh:
        sk.add(np.array([g], np.int64), np.array([p], np.int64))
    d["cpu_s"] = used; d["cores_used"] = used / d["total_wall_s"]; d["threads"] = a.threads if mode is None else None; d["fallback_procs"] = a.procs
    d.update(session=a.mode, data=a.scope, arm=arm, repeat=rep, warmup=rep == 0, budget=budget, warps=None if mode is None else warps[arm], tool_hits=sk.n, ts=time.time())
    if check:
        d["exact"] = bool((sk.n, sk.s1, sk.s2) == (GT.n, GT.s1, GT.s2))
    else:
        d["count_ok"] = bool(sk.n == GT.n)
    with open(os.path.join(a.out, "runs.jsonl"), "a") as f:
        f.write(json.dumps(d) + "\n")
    print(a.mode, a.scope, arm, "rep", rep, "wall %.3f s" % d["total_wall_s"], "hits", sk.n, {k: d[k] for k in ("exact", "count_ok") if k in d}, flush=True)
    return d


def rep_all(rep, rows):
    for arm, mode, budget in ARMS[rep % len(ARMS):] + ARMS[:rep % len(ARMS)]:
        rows.append(one(arm, mode, budget, rep))


rows = []
timed = 0 if a.mode == "gate" else 3
for rep in range(timed + 1):
    rep_all(rep, rows)
if timed:       # the > 6 % rule: two more repeats if any arm / d2 ratio moves more than 6 % from its median
    w = {(r["arm"], r["repeat"]): r["total_wall_s"] for r in rows if not r["warmup"]}
    q = {arm: [w[(arm, i)] / w[("d2", i)] for i in range(1, timed + 1)] for arm, _, _ in ARMS if arm != "d2"}
    if any(abs(v / statistics.median(x) - 1) > 0.06 for x in q.values() for v in x):
        for rep in (4, 5):
            rep_all(rep, rows)
    med = {arm: statistics.median(r["total_wall_s"] for r in rows if r["arm"] == arm and not r["warmup"]) for arm, _, _ in ARMS}
    summary = dict(scope=a.scope, median_wall_s=med, over_d2={k: v / med["d2"] for k, v in med.items()}, notes=notes)
    json.dump(summary, open(os.path.join(a.out, "summary_%s.json" % a.scope), "w"), indent=1); print(json.dumps(summary))
bad = [(r["arm"], r["repeat"]) for r in rows if r.get("exact") is False or r.get("count_ok") is False]
json.dump(dict(scope=a.scope, mode=a.mode, failed=bad, notes=notes), open(os.path.join(a.out, "verdict_%s.json" % a.scope), "w"), indent=1)
pool.close(); pool.join()
sys.exit("EXACTNESS FAILED: %s" % bad if bad else 0)
