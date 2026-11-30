"""X3/X5/X6 driver: arm (a) GPU matcher + concurrent RDKit fallback (escapes, >128-atom mols) vs GT, with timing breakdown.
usage: x3_arm_a.py --packed data/chembl36/packed_100k --label sub100k --reps 1+5 [--procs 16] [--budget 100000] [--fallback-only]
Hit sets are COO (row=global mol idx, col=pattern id). Exactness is checked on repeat 0 (warm-up) against data/chembl36/gt/R3_full.npz."""
import argparse, glob, json, os, pickle, subprocess, sys, time, multiprocessing as mp, numpy as np
sys.path.insert(0, "src")
ap = argparse.ArgumentParser()
ap.add_argument("--packed", required=True); ap.add_argument("--label", required=True); ap.add_argument("--reps", default="1+5")
ap.add_argument("--procs", type=int, default=16); ap.add_argument("--budget", type=int, default=100000); ap.add_argument("--fallback-only", action="store_true")
ap.add_argument("--mode", default="a1", choices=["a0", "a1"]); ap.add_argument("--warps", type=int, default=4); ap.add_argument("--perm", default="id", choices=["id", "cost"]); ap.add_argument("--tag", default="")
ap.add_argument("--out", default="research/results/exp-002"); ap.add_argument("--sub100k", action="store_true"); ap.add_argument("--no-compare", action="store_true")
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
    SMA = [r["smarts"] for r in csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))]
    Q = [Chem.MolFromSmarts(s) for s in SMA]; _cache = (None, None)

def _task(args):
    """(chunk idx, [(local mol idx, pats|None)]) -> (hits [(gid, pat)], cpu_s)"""
    global _cache
    from rdkit import Chem
    t0 = time.process_time(); ci, items = args
    if _cache[0] != ci: _cache = (ci, pickle.load(open(CH[ci], "rb"))[1])
    blobs = _cache[1]; out = []
    for li, pats in items:
        m = Chem.Mol(blobs[li])
        for p in (range(len(Q)) if pats is None else pats):
            if m.HasSubstructMatch(Q[p]): out.append((int(START[ci] + li), int(p)))
    return out, time.process_time() - t0

def split_by_chunk(gid_pats):
    """{gid: pats|None} -> list of tasks (<=~200 mols each)"""
    by = {}
    for g, p in sorted(gid_pats.items()):
        ci = int(np.searchsorted(START, g, "right") - 1); by.setdefault(ci, []).append((g - int(START[ci]), p))
    return [(ci, it[k:k + 200]) for ci, it in by.items() for k in range(0, len(it), 200)]

def run_once(pool, G, files, fb_idx, M, collect):
    from cspk import gpu
    from cspk.pack import read_cspk
    t_all = time.perf_counter(); res = []; esc_map = {}; h2d = ker = d2h = dec = 0.0; coo_r, coo_c = [], []; nesc = 0; nmol = 0
    tf0 = time.perf_counter()
    if len(fb_idx): res += [pool.apply_async(_task, (t,)) for t in split_by_chunk({int(g): None for g in fb_idx})]
    t_gpu0 = time.perf_counter()
    for f in files:
        p = read_cspk(f); ch = gpu.GpuChunk(p); h, esc, tm, k = gpu.match(G, ch, budget=A.budget)
        h2d += ch.h2d_ms; ker += tm[0]; d2h += tm[1]; nesc += k; nmol += ch.n
        if collect:
            td = time.perf_counter()
            for s in range(0, ch.n, 50000):
                bits = np.unpackbits(h[s:s + 50000].view(np.uint8), axis=1, bitorder="little")[:, :M]; r, c = np.nonzero(bits)
                coo_r.append(p["mol_gid"][s + r].astype(np.int64)); coo_c.append(c.astype(np.int64))
            dec += time.perf_counter() - td
        if k:
            gids = p["mol_gid"][esc[:, 0]]; d = {}
            for g, pt in zip(gids, esc[:, 1]): d.setdefault(int(g), []).append(int(pt))
            res += [pool.apply_async(_task, (t,)) for t in split_by_chunk(d)]
        del ch
    t_gpu = time.perf_counter() - t_gpu0
    fb_hits = []; cpu_s = 0.0
    for r in res: o, c = r.get(); fb_hits += o; cpu_s += c
    t_end = time.perf_counter()
    return dict(gpu_loop_wall_s=t_gpu, total_wall_s=t_end - t_all, fallback_tail_s=t_end - (t_gpu0 + t_gpu), fallback_cpu_s=cpu_s, n_escapes=nesc, n_gpu_mols=nmol,
                h2d_ms=h2d, kernel_ms=ker, d2h_ms=d2h, decode_s=dec, fb_pairs_hits=len(fb_hits)), (coo_r, coo_c, fb_hits)

def commit(): return subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()

def main():
    warm, reps = map(int, A.reps.split("+")); pool = mp.get_context("fork").Pool(A.procs, initializer=_init)
    files = sorted(glob.glob(f"{A.packed}/chunk_*.cspk")); fb_idx = np.load(f"{A.packed}/fallback_idx.npy")
    os.makedirs(A.out, exist_ok=True); runs = open(f"{A.out}/runs.jsonl", "a"); allres = []
    if A.fallback_only:
        for rep in range(warm + reps):
            t0 = time.perf_counter(); rs = [pool.apply_async(_task, (t,)) for t in split_by_chunk({int(g): None for g in fb_idx})]
            out = [r.get() for r in rs]; w = time.perf_counter() - t0
            d = dict(exp="exp-002", mode="X6_fallback_only", data=A.label, n_mols=len(fb_idx), wall_s=w, cpu_s=sum(o[1] for o in out), procs=A.procs, repeat=rep, warmup=rep < warm, commit=commit(), ts=time.time())
            print(d, flush=True); runs.write(json.dumps(d) + "\n"); runs.flush()
        return
    from cspk import gpu
    cat = np.load("experiments/exp-002/catalog/catalog.npz"); G = gpu.GpuCatalog(cat); M = G.M
    gpu.lib().cs_set_mode(0 if A.mode == "a0" else 1); gpu.lib().cs_set_warps(A.warps)
    if A.perm == "cost": G.set_perm(G.cost_perm())
    for rep in range(warm + reps):
        d, (cr, cc, fh) = run_once(pool, G, files, fb_idx, M, collect=True)
        d.update(exp="exp-002", mode="X5_arm_a", data=A.label, patterns=M, budget=A.budget, kmode=A.mode, warps=A.warps, perm=A.perm, tag=A.tag, procs=A.procs, repeat=rep, warmup=rep < warm, commit=commit(), ts=time.time())
        if rep == 0 and not A.no_compare:
            from cspk import exactness
            r = np.concatenate(cr + [np.array([x[0] for x in fh], np.int64)]); c = np.concatenate(cc + [np.array([x[1] for x in fh], np.int64)])
            key = np.unique(r * 2048 + c); r, c = key // 2048, key % 2048
            gt = np.load("data/chembl36/gt/R3_full.npz"); n = int(gt["n_mols"]); rm = np.zeros(n, bool)
            rm[np.load("data/chembl36/chunks/subsample100k_idx.npy") if A.sub100k else np.arange(n)] = True
            res, pp, fp, fn = exactness.compare((r, c), (gt["row"].astype(np.int64), gt["col"].astype(np.int64)), n, M, None, rm)
            d["exactness"] = res; d["per_pattern_disagreements"] = {str(k): v for k, v in pp.items()}
        print(json.dumps({k: v for k, v in d.items() if k != "per_pattern_disagreements"}), flush=True)
        runs.write(json.dumps(d) + "\n"); runs.flush()

if __name__ == "__main__": main()
