"""[exp-003 copy of x3_arm_a.py with the hardened pipeline] X3/X5/X6 driver: arm (a) GPU matcher + concurrent RDKit fallback (escapes, >128-atom mols) vs GT, with timing breakdown.
usage: x3_arm_a.py --packed data/chembl36/packed_100k --label sub100k --reps 1+5 [--procs 16] [--budget 100000] [--fallback-only]
Hit sets are COO (row=global mol idx, col=pattern id). Exactness is checked on repeat 0 (warm-up) against data/chembl36/gt/R3_full.npz."""
import argparse, glob, json, os, pickle, subprocess, sys, time, multiprocessing as mp, numpy as np
sys.path.insert(0, "python")
ap = argparse.ArgumentParser()
ap.add_argument("--packed", required=True); ap.add_argument("--label", required=True); ap.add_argument("--reps", default="1+5")
ap.add_argument("--procs", type=int, default=16); ap.add_argument("--budget", type=int, default=100000); ap.add_argument("--fallback-only", action="store_true")
ap.add_argument("--mode", default="a0", choices=["a0", "a1", "b", "c", "d", "d_nofilter", "b2", "c2", "d2", "d2_nofilter", "a0p", "b2g", "b2nd", "b2ndsl"]); ap.add_argument("--warps", type=int, default=4); ap.add_argument("--perm", default="id", choices=["id", "cost"]); ap.add_argument("--tag", default="")
ap.add_argument("--tune", action="store_true", help="T3 grid: arms x budget x warps in one process; same rule for every arm"); ap.add_argument("--arms", default="a0,a1,b,c,d,d_nofilter")
ap.add_argument("--budgets", default="1000,10000,100000,1000000"); ap.add_argument("--warps-grid", default="4,8,16")
ap.add_argument("--t4", default="", help="arm:budget:warps,... interleaved rep-major timing (T4); order rotated each repetition")
ap.add_argument("--split-dir", default="", help="exp-007 B: directory of sub-catalog npz files part_*.npz (full pattern-id space each)")
ap.add_argument("--stream", action="store_true", help="exp-007: do not store hits (count; rep 0 also checksums them against the GT)")
ap.add_argument("--catalog", default="experiments/exp-003/catalog/catalog_v2.npz"); ap.add_argument("--pat-mask", default="", help="npy of pattern ids the tool answers (exactness compared on these only)")
ap.add_argument("--max-mols", type=int, default=0, help="size scan: first N molecules of the packed chunks")
ap.add_argument("--coo", action="store_true", help="H0: device-side hit compaction + pooled device buffers path")
ap.add_argument("--merge", type=int, default=0, help="H0: merge consecutive same-W chunks to >= N molecules")
ap.add_argument("--blobs", default="", help="H0: blob store prefix (data/build_blobstore.py); fallback workers mmap molecules instead of loading chunk pickles")
ap.add_argument("--save-hits", default="", help="save the hit COO of repetition 0 (row=global id, col=pattern) to PATH_{arm}.npz")
ap.add_argument("--lazy", action="store_true", help="stream .cspk files (memmap) instead of preloading them (ZINC)")
ap.add_argument("--gt", default="data/chembl36/gt/R3_full.npz", help="ground-truth COO npz (row,col,n_mols)")
ap.add_argument("--packed128", default="", help="second packed dir (<=128-atom path) for arms written arm@128 in --t4")
ap.add_argument("--e2e", default="", help="end-to-end: chunk pickle dir; pack (16 procs) streams into the GPU pipeline with overlap (H1 end to end)")
ap.add_argument("--pack-procs", type=int, default=16)
ap.add_argument("--sub-idx", default="data/chembl36/chunks/subsample100k_idx.npy", help="molecule ids of the --sub100k sample (exactness mask)")
ap.add_argument("--nodedup-catalog", default="experiments/exp-005/catalog_v2_nodedup.npz")
ap.add_argument("--queries", default="experiments/exp-001/catalogs/union.csv", help="SMARTS source for the RDKit fallback workers: union.csv (column smarts) or a .smarts file (one per line, id = non-empty line order)")
ap.add_argument("--out", default="research/results/exp-003"); ap.add_argument("--sub100k", action="store_true"); ap.add_argument("--no-compare", action="store_true")
A = ap.parse_args()
CH = sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl")); SMA = None; Q = None

def sizes():
    f = "data/chembl36/chunks/chunk_sizes.npy"
    if not os.path.exists(f): np.save(f, np.array([len(pickle.load(open(c, "rb"))[0]) for c in CH]))
    return np.load(f)
SZ = sizes(); START = np.concatenate([[0], np.cumsum(SZ)])

def _init():
    global SMA, Q, _cache
    import csv
    from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
    SMA = [l.rstrip("\n") for l in open(A.queries) if l.strip()] if A.queries.endswith(".smarts") else [r["smarts"] for r in csv.DictReader(open(A.queries))]
    Q = [Chem.MolFromSmarts(s) for s in SMA]; _cache = (None, None)
    global BL, BO
    if A.blobs: BO = np.load(A.blobs + ".off.npy", mmap_mode="r"); BL = np.memmap(A.blobs + ".bin", np.uint8, "r"); BL[:1].sum(); BO[:1].sum()

def _task(args):
    """(chunk idx, [(local mol idx, pats|None)]) -> (hits [(gid, pat)], cpu_s)"""
    global _cache
    from rdkit import Chem
    t0 = time.process_time(); ci, items = args
    if A.blobs:
        out = []
        for g, pats in items:
            m = Chem.Mol(bytes(BL[BO[g]:BO[g + 1]]))
            for p in (range(len(Q)) if pats is None else pats):
                if m.HasSubstructMatch(Q[p]): out.append((int(g), int(p)))
        return out, time.process_time() - t0
    if _cache[0] != ci: _cache = (ci, pickle.load(open(CH[ci], "rb"))[1])
    blobs = _cache[1]; out = []
    for li, pats in items:
        m = Chem.Mol(blobs[li])
        for p in (range(len(Q)) if pats is None else pats):
            if m.HasSubstructMatch(Q[p]): out.append((int(START[ci] + li), int(p)))
    return out, time.process_time() - t0

_BO = None
Q_ALL = list(range(1155))   # overwritten from --queries in main (E&R: 619)
def split_by_chunk(gid_pats):
    """{gid: pats|None} -> list of tasks (<=~200 mols each)"""
    if A.blobs:
        # F-sched (H0): (molecule, pattern-block) units, cost ~ blob bytes x patterns, longest first; small units are packed into tasks of cost >= T (same code for every arm)
        global _BO
        if _BO is None: _BO = np.load(A.blobs + ".off.npy", mmap_mode="r")
        T = 1_000_000; units = []
        for g, p in gid_pats.items():
            size = int(_BO[g + 1] - _BO[g]); pats = list(range(len(Q_ALL))) if p is None else p
            for k in range(0, len(pats), 128): blk = pats[k:k + 128]; units.append((size * len(blk), g, blk))
        units.sort(key=lambda u: -u[0]); tasks, cur, w = [], [], 0
        for c, g, blk in units:
            cur.append((g, blk)); w += c
            if w >= T: tasks.append((0, cur)); cur, w = [], 0
        if cur: tasks.append((0, cur))
        return tasks
    by = {}
    for g, p in sorted(gid_pats.items()):
        ci = int(np.searchsorted(START, g, "right") - 1); by.setdefault(ci, []).append((g - int(START[ci]), p))
    return [(ci, it[k:k + 200]) for ci, it in by.items() for k in range(0, len(it), 200)]

class Sink:
    """--stream: count hits (timed repetitions) or count + 128-bit multiset checksum of (row, col) over masked patterns (gate repetition). Same checksum of the ground truth => identical hit sets (w.h.p.)."""
    M64 = (1 << 64) - 1
    def __init__(self, pm, check): self.pm, self.check, self.n, self.s1, self.s2 = pm, check, 0, 0, 0
    @staticmethod
    def mix(x, c):
        x = (x + np.uint64(c)) * np.uint64(0x9E3779B97F4A7C15); x ^= x >> np.uint64(30); x *= np.uint64(0xBF58476D1CE4E5B9); x ^= x >> np.uint64(27); x *= np.uint64(0x94D049BB133111EB); x ^= x >> np.uint64(31); return x
    def add(self, r, c):
        k = self.pm[c]; r, c = r[k], c[k]; self.n += len(r)
        if self.check and len(r):
            key = (r.astype(np.uint64) << np.uint64(14)) | c.astype(np.uint64)
            self.s1 = (self.s1 + int(self.mix(key, 1).sum(dtype=np.uint64))) & self.M64; self.s2 = (self.s2 + int(self.mix(key, 7).sum(dtype=np.uint64))) & self.M64
    __call__ = add
def gt_checksum(path, pm, row_mask=None):
    g = np.load(path); r, c = g["row"], g["col"]; S = Sink(pm, True)
    for a in range(0, len(r), 50_000_000):
        rr, cc = r[a:a + 50_000_000].astype(np.int64), c[a:a + 50_000_000].astype(np.int64)
        if row_mask is not None: k = row_mask[rr]; rr, cc = rr[k], cc[k]
        S.add(rr, cc)
    return S

FBPATS = None
def run_once(pool, G, chunks, fb_idx, M, collect, sink=None):
    from cuda_smarts import pipeline
    t_all = time.perf_counter(); res = []
    if len(fb_idx): res += [pool.apply_async(_task, (t,)) for t in split_by_chunk({int(g): FBPATS for g in fb_idx})]
    sub = lambda d: [pool.apply_async(_task, (t,)) for t in split_by_chunk(d)]
    T, R, C, asy = pipeline.run(G, chunks, M, A.budget, sub, collect=collect, coo=A.coo, sink=sink); t_gpu = time.perf_counter() - t_all
    fb_hits = []; cpu_s = 0.0
    for r in res + asy: o, c = r.get(); fb_hits += o; cpu_s += c
    t_end = time.perf_counter()
    T.update(gpu_loop_wall_s=t_gpu, total_wall_s=t_end - t_all, fallback_tail_s=t_end - t_all - t_gpu, fallback_cpu_s=cpu_s, fb_pairs_hits=len(fb_hits), n_gpu_mols=T["n_mols"])
    return T, (R, C, fb_hits)

def run_once_e2e(pool, packpool, G, M, tasks, sub):
    """pack->match streaming: packed chunks arrive from the pack pool in order; class-0 molecules found by the packer go to the fallback pool immediately."""
    from cuda_smarts import pipeline, streampack
    t_all = time.perf_counter(); fbres = []
    def gen():
        for out, fb in packpool.imap(streampack.pack_task, tasks):
            if fb: fbres.extend(pool.apply_async(_task, (t,)) for t in split_by_chunk({int(g): FBPATS for g in fb}))
            for p in out: yield p
    T, R, C, asy = pipeline.run(G, gen(), M, A.budget, sub, collect=True, coo=A.coo)
    t_gpu = time.perf_counter() - t_all; fh = []; cpu_s = 0.0
    for r in fbres + asy: o, c = r.get(); fh += o; cpu_s += c
    t_end = time.perf_counter()
    T.update(gpu_loop_wall_s=t_gpu, total_wall_s=t_end - t_all, fallback_tail_s=t_end - t_all - t_gpu, fallback_cpu_s=cpu_s, fb_pairs_hits=len(fh), n_gpu_mols=T["n_mols"])
    return T, (R, C, fh)

def commit(): return subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()

def main():
    from cuda_smarts import gpu, pipeline
    warm, reps = map(int, A.reps.split("+")); pool = mp.get_context("fork").Pool(A.procs, initializer=_init)
    packpool = mp.get_context("fork").Pool(A.pack_procs) if A.e2e else None
    files = sorted(glob.glob(f"{A.packed}/chunk_*.cspk")); fb_idx = np.load(f"{A.packed}/fallback_idx.npy")
    os.makedirs(A.out, exist_ok=True); runs = open(f"{A.out}/runs.jsonl", "a")
    t0 = time.perf_counter(); chunks = files if A.lazy else pipeline.load_host(files); load_s = time.perf_counter() - t0
    if A.merge: chunks = pipeline.merge_chunks(chunks, A.merge)
    chunks128 = fb128 = None
    if A.packed128:
        chunks128 = pipeline.load_host(sorted(glob.glob(f"{A.packed128}/chunk_*.cspk"))); fb128 = np.load(f"{A.packed128}/fallback_idx.npy")
        if A.merge: chunks128 = pipeline.merge_chunks(chunks128, A.merge)
    print("disk->host load_s", load_s, flush=True)
    if A.max_mols:
        keep, left = [], A.max_mols
        for p in chunks:
            if left <= 0: break
            nn = min(left, p["n_mols"]); ao = p["atom_off"]; na = int(ao[nn])
            q = dict(p); q.update(n_mols=nn, n_atoms=na, mol_gid=p["mol_gid"][:nn], atom_off=ao[:nn + 1], atoms=p["atoms"][:na], adj=p["adj"][:na]); keep.append(q); left -= nn
        chunks = keep; mx = max(int(c["mol_gid"].max()) for c in chunks); fb_idx = fb_idx[fb_idx <= mx]; A.no_compare = True
    if A.split_dir:   # exp-007 B: sub-catalogs part_*.npz; --split-dir DIR or pol=DIR,pol=DIR (arms then written d2+pol so policies interleave in one session)
        def conf(g, Z):
            g.set_perm(g.cost_perm()); g.set_sched(); g.set_filter(Z); g.set_trie(Z); g.set_rq(Z)
        GPOL = {}
        for item in A.split_dir.split(","):
            nm, _, d = item.rpartition("=") if "=" in item else ("", "", item)
            zs = [dict(np.load(f)) for f in sorted(glob.glob(f"{d}/part_*.npz"))]; g = gpu.SplitGpuCatalog(zs, conf); GPOL[nm] = g
            print("split catalog %r: %d parts" % (nm, len(zs)), flush=True)
        G = next(iter(GPOL.values())); M = G.M; SEL = np.nonzero(np.any([np.asarray(z["supported"]) for z in zs], axis=0))[0].tolist()
        SEL = sorted(set(SEL) - set(G.gpu_unsupported)); print("GPU-unsupported (RDKit path): %d patterns" % (len(set(range(M)) - set(SEL))), flush=True)
    else:
        cat = np.load(A.catalog); G = gpu.GpuCatalog(cat); M = G.M; SEL = sorted(set(np.nonzero(np.asarray(cat["supported"]))[0].tolist()) - set(G.gpu_unsupported))
        G.set_sched(); G.set_filter(cat); G.set_trie(cat); G.set_rq(cat)
    PM = None
    if A.pat_mask: PM = np.zeros(16384, bool); PM[np.load(A.pat_mask)] = True
    global FBPATS, Q_ALL; FBPATS = SEL if len(SEL) < M else None; Q_ALL = list(range(M))
    if A.perm == "cost" and not A.split_dir: G.set_perm(G.cost_perm())
    MODE = dict(a0=0, a1=1, b=2, c=3, d=4, d_nofilter=5, d2=6, d2_nofilter=7, b2=8, c2=9, a0p=10, b2g=11, b2nd=11, b2ndsl=12)
    GND = {}
    def GSEL(arm):
        if arm not in ("b2nd", "b2ndsl"): return G
        if arm not in GND:   # exp-007 A: b2nd = per-occurrence predicates AND leaf scans; b2ndsl = same catalog, leaf scans shared (mode 12)
            nd = np.load(A.nodedup_catalog); g2 = gpu.GpuCatalog(nd, limit_envs=False, leaf=(arm == "b2ndsl")); g2.set_perm(g2.cost_perm()); g2.set_sched(); GND[arm] = g2
        return GND[arm]
    if A.tune: grid = [(a, int(float(b)), int(w)) for a in A.arms.split(",") for b in A.budgets.split(",") for w in A.warps_grid.split(",") if not (a.startswith("a1") and int(w) == 16) and not (a.startswith("a0p") and int(w) == 16)]
    elif A.t4: grid = [(c.split(":")[0], int(float(c.split(":")[1])), int(c.split(":")[2])) for c in A.t4.split(",")]
    else: grid = [(A.mode, A.budget, A.warps)]
    if A.t4:
        for rep in range(warm + reps):
            order = grid[rep % len(grid):] + grid[:rep % len(grid)]
            for (arm_, bud, wp) in order:
                arm, _, path = arm_.partition("@"); arm, _, pol = arm.partition("+")
                gpu.lib().cs_set_mode(MODE[arm]); gpu.lib().cs_set_warps(wp); A.budget = bud
                if A.e2e:
                    from cuda_smarts import streampack
                    bases = streampack.chunk_bases(A.e2e); sel = np.load(A.sub_idx) if A.sub100k else None
                    tasks = [(A.e2e, i, int(b), sel, 2000) for i, b in enumerate(bases)]
                    sub = lambda dd: [pool.apply_async(_task, (t,)) for t in split_by_chunk(dd)]
                    d, (cr, cc, fh) = run_once_e2e(pool, packpool, G, M, tasks, sub)
                elif A.stream:
                    sk = Sink(PM if PM is not None else np.ones(16384, bool), rep == 0 and not A.no_compare)
                    d, (cr, cc, fh) = run_once(pool, (GPOL[pol] if A.split_dir else GSEL(arm)), chunks128 if path == "128" else chunks, fb128 if path == "128" else fb_idx, M, collect=False, sink=sk)
                    for g_, p_ in fh: sk.add(np.array([g_], np.int64), np.array([p_], np.int64))
                    d["tool_hits_stream"] = sk.n
                    if rep == 0 and not A.no_compare:
                        if "GTSUM" not in globals():
                            rm = None
                            if A.sub100k:
                                rm = np.zeros(2854800, bool); rm[np.load(A.sub_idx)] = True
                            globals()["GTSUM"] = gt_checksum(A.gt, PM if PM is not None else np.ones(16384, bool), rm)
                        ok = (sk.n, sk.s1, sk.s2) == (GTSUM.n, GTSUM.s1, GTSUM.s2)
                        d["exactness"] = dict(tool_hits=sk.n, gt_hits=GTSUM.n, checksum_match=bool(ok), FP=0 if ok else -1, FN=0 if ok else -1)
                else: d, (cr, cc, fh) = run_once(pool, (GPOL[pol] if A.split_dir else GSEL(arm)), chunks128 if path == "128" else chunks, fb128 if path == "128" else fb_idx, M, collect=True)
                d.update(exp="exp-003", mode="pipeline_" + arm_, data=A.label, patterns=M, budget=bud, kmode=arm_, warps=wp, perm=A.perm, tag="T4", disk_load_s=load_s, procs=A.procs, repeat=rep, warmup=rep < warm, commit=commit(), ts=time.time())
                if rep == 0 and not A.stream and (A.save_hits or not A.no_compare):
                    r = np.concatenate(cr + [np.array([x[0] for x in fh], np.int64)]); c = np.concatenate(cc + [np.array([x[1] for x in fh], np.int64)])
                    key = np.unique(r * 16384 + c); r, c = key // 16384, key % 16384
                    if A.save_hits: np.savez(f"{A.save_hits}_{arm}.npz", row=r, col=c)
                if rep == 0 and not A.no_compare and not A.stream:
                    from cuda_smarts import exactness
                    if "GT" not in globals():
                        globals()["GT"] = np.load(A.gt); n = int(GT["n_mols"]) if "n_mols" in GT.files else 2854800; rm = np.zeros(n, bool)
                        rm[np.load(A.sub_idx) if A.sub100k else np.arange(n)] = True; globals()["RM"] = rm
                    res, pp, fp, fn = exactness.compare((r, c), (GT["row"].astype(np.int64), GT["col"].astype(np.int64)), n, M, PM, RM)
                    d["exactness"] = res; d["per_pattern_disagreements"] = {str(k): v for k, v in pp.items()}
                print(json.dumps({k: v for k, v in d.items() if k in ("mode", "budget", "warps", "repeat", "total_wall_s", "kernel_ms", "n_escapes", "fallback_tail_s", "exactness")}), flush=True)
                runs.write(json.dumps(d) + "\n"); runs.flush()
        return
    for (arm_, bud, wp) in grid:
        arm, _, path = arm_.partition("@")
        gpu.lib().cs_set_mode(MODE[arm]); gpu.lib().cs_set_warps(wp); A.budget = bud; A.mode, A.warps = arm, wp
        for rep in range(warm + reps):
            d, (cr, cc, fh) = run_once(pool, GSEL(arm), chunks128 if path == "128" else chunks, fb128 if path == "128" else fb_idx, M, collect=True)
            d.update(exp="exp-003", mode="pipeline_" + arm_, data=A.label, patterns=M, budget=bud, kmode=arm_, warps=wp, perm=A.perm, tag=A.tag + ("T3" if A.tune else ""), disk_load_s=load_s,
                     procs=A.procs, repeat=rep, warmup=rep < warm, commit=commit(), ts=time.time())
            if rep == 0 and not A.no_compare:
                from cuda_smarts import exactness
                r = np.concatenate(cr + [np.array([x[0] for x in fh], np.int64)]); c = np.concatenate(cc + [np.array([x[1] for x in fh], np.int64)])
                key = np.unique(r * 16384 + c); r, c = key // 16384, key % 16384
                if "GT" not in globals():
                    globals()["GT"] = np.load(A.gt); gt = GT; n = int(gt["n_mols"]) if "n_mols" in gt.files else 2854800; rm = np.zeros(n, bool)
                    rm[np.load(A.sub_idx) if A.sub100k else np.arange(n)] = True; globals()["RM"] = rm
                gt = GT; res, pp, fp, fn = exactness.compare((r, c), (gt["row"].astype(np.int64), gt["col"].astype(np.int64)), n, M, PM, RM)
                d["exactness"] = res; d["per_pattern_disagreements"] = {str(k): v for k, v in pp.items()}
            print(json.dumps({k: v for k, v in d.items() if k in ("mode", "budget", "warps", "repeat", "total_wall_s", "kernel_ms", "n_escapes", "fallback_tail_s", "exactness")}), flush=True)
            runs.write(json.dumps(d) + "\n"); runs.flush()

if __name__ == "__main__": main()
