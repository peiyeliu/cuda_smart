"""exp-004 F2/F3: CPU engine (cpu-a/b2/c2/d2/d2-nofilter) pipeline: host-resident packed chunks -> OpenMP engine -> decode -> RDKit pool for escapes / oversize mols, vs GT.
usage: cpu_pipeline.py --packed data/chembl36/packed256_100k --label seed0_100k --sub100k --reps 1+5 --arms cpu-d2:22,cpu-c2:22 [--budget 100000] [--catalog ...]
Arms are interleaved rep-major (order rotated each repetition). Exactness (repeat 0) vs data/chembl36/gt/R3_full.npz. Wall = engine + decode + fallback tail (pool created beforehand)."""
import argparse, glob, json, os, pickle, subprocess, sys, time, multiprocessing as mp, numpy as np
sys.path.insert(0, "src")
ap = argparse.ArgumentParser()
ap.add_argument("--packed", required=True); ap.add_argument("--label", required=True); ap.add_argument("--reps", default="1+5"); ap.add_argument("--arms", default="cpu-d2:22")
ap.add_argument("--budget", type=int, default=100000); ap.add_argument("--procs", type=int, default=0, help="fallback pool size (default = max threads of arms)")
ap.add_argument("--catalog", default="experiments/exp-003/catalog/catalog_v2.npz"); ap.add_argument("--out", default="research/results/exp-004/cpu")
ap.add_argument("--sub100k", action="store_true"); ap.add_argument("--no-compare", action="store_true"); ap.add_argument("--pat-mask", default=""); ap.add_argument("--tag", default="F2")
ap.add_argument("--max-mols", type=int, default=0); ap.add_argument("--er", action="store_true", help="Ehrlich&Rarey set (exp-005): chunks/queries/GT from data/er; compiler-unsupported patterns run on RDKit for all molecules")
A = ap.parse_args()
CH = sorted(glob.glob("data/er/chunks/chunk_*.pkl")) if A.er else sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl")); SZ = np.array([len(pickle.load(open(CH[0], "rb"))[0])]) if A.er else np.load("data/chembl36/chunks/chunk_sizes.npy"); START = np.concatenate([[0], np.cumsum(SZ)])
SMA = Q = None; _cache = (None, None); FBPATS = None; UNSUP = []

def _init():
    global SMA, Q, _cache
    import csv
    from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
    SMA = [l.strip() for l in open("data/er/query.smarts") if l.strip()] if A.er else [r["smarts"] for r in csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))]; Q = [Chem.MolFromSmarts(s) for s in SMA]; _cache = (None, None)
def _task(args):
    global _cache
    from rdkit import Chem
    t0 = time.process_time(); ci, items = args
    if _cache[0] != ci: _cache = (ci, pickle.load(open(CH[ci], "rb"))[1])
    out = []
    for li, pats in items:
        m = Chem.Mol(_cache[1][li])
        for p in (range(len(Q)) if pats is None else pats):
            if m.HasSubstructMatch(Q[p]): out.append((int(START[ci] + li), int(p)))
    return out, time.process_time() - t0
def split_by_chunk(gp):
    by = {}
    for g, p in sorted(gp.items()):
        ci = int(np.searchsorted(START, g, "right") - 1); by.setdefault(ci, []).append((g - int(START[ci]), p))
    return [(ci, it[k:k + 200]) for ci, it in by.items() for k in range(0, len(it), 200)]
def commit(): return subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()

def run_once(pool, cat, chunks, fb_idx, mode, thr, M):
    from cspk import cpu
    mode = mode.replace('-nodedup-leaf', '').replace('-nodedup', '')
    t_all = time.perf_counter(); R, C = [], []; esc_by = {}; st = dict(nodes=0, mol_escapes=0, pair_escapes=0, alive_pairs=0); t_eng = 0.0; t_dec = 0.0
    for ch in chunks:
        t0 = time.perf_counter(); h, esc, s = cpu.match(cat, ch, mode, A.budget, thr); t_eng += time.perf_counter() - t0
        for k in st: st[k] += s[k]
        t0 = time.perf_counter(); bits = np.unpackbits(h.view(np.uint8), axis=1, bitorder="little")[:, :M]; r, c = np.nonzero(bits)
        R.append(ch["mol_gid"][r].astype(np.int64)); C.append(c.astype(np.int64))
        for a, b in esc: esc_by.setdefault(int(ch["mol_gid"][a]), []).append(int(b))
        t_dec += time.perf_counter() - t0
    t_gpu = time.perf_counter() - t_all; fb = {int(g): FBPATS for g in fb_idx}
    if UNSUP:
        for g in range(int(START[-1])): fb.setdefault(g, UNSUP)
    for g, pats in esc_by.items(): fb[g] = pats if g not in fb else fb[g]
    res = [pool.apply_async(_task, (t,)) for t in split_by_chunk(fb)]; hits = []; cpu_s = 0.0
    for r in res: o, c = r.get(); hits += o; cpu_s += c
    t_end = time.perf_counter()
    T = dict(engine_s=t_eng, decode_s=t_dec, engine_loop_wall_s=t_gpu, total_wall_s=t_end - t_all, fallback_tail_s=t_end - t_all - t_gpu, fallback_cpu_s=cpu_s, fb_pairs_hits=len(hits),
             n_escape_pairs=sum(len(v) for v in esc_by.values()), n_fallback_mols=len(fb_idx), **st)
    return T, (R, C, hits)

def main():
    from cspk import cpu, pipeline, exactness
    warm, reps = map(int, A.reps.split("+")); grid = [(a.split(":")[0], int(a.split(":")[1])) for a in A.arms.split(",")]
    pool = mp.get_context("fork").Pool(A.procs or max(t for _, t in grid), initializer=_init)
    files = sorted(glob.glob(f"{A.packed}/chunk_*.cspk")); fb_idx = np.load(f"{A.packed}/fallback_idx.npy")
    t0 = time.perf_counter(); chunks = pipeline.load_host(files); load_s = time.perf_counter() - t0
    cz = np.load(A.catalog); cat = cpu.CpuCatalog(cz); M = cat.P; global FBPATS, UNSUP; sup = np.nonzero(np.asarray(cz["supported"]))[0].tolist(); FBPATS = sup if len(sup) < M else None
    if A.er: UNSUP = [p for p in range(M) if p not in set(sup)]; FBPATS = None
    cat_nd = cpu.CpuCatalog(np.load("experiments/exp-005/catalog_v2_nodedup.npz")) if any(a.endswith("-nodedup") for a, _ in grid) else None
    cat_nl = None
    if any(a.endswith("-nodedup-leaf") for a, _ in grid): cat_nl = cpu.CpuCatalog(np.load("experiments/exp-005/catalog_v2_nodedup.npz")); cat_nl.leaves_per_occurrence()
    PM = None
    if A.pat_mask: PM = np.zeros(2048, bool); PM[np.load(A.pat_mask)] = True
    os.makedirs(A.out, exist_ok=True); runs = open(f"{A.out}/runs.jsonl", "a"); GT = None
    for rep in range(warm + reps):
        order = grid[rep % len(grid):] + grid[:rep % len(grid)]
        for (mode, thr) in order:
            d, (cr, cc, fh) = run_once(pool, cat_nl if mode.endswith("-nodedup-leaf") else (cat_nd if mode.endswith("-nodedup") else cat), chunks, fb_idx, mode, thr, M)
            d.update(exp="exp-004", mode="pipeline_" + mode, arm=mode, threads=thr, data=A.label, patterns=M, budget=A.budget, tag=A.tag, disk_load_s=load_s, repeat=rep, warmup=rep < warm,
                     commit=commit(), ts=time.time(), loadavg=os.getloadavg()[0], catalog=A.catalog)
            if rep == 0 and not A.no_compare:
                r = np.concatenate(cr + [np.array([x[0] for x in fh], np.int64)]); c = np.concatenate(cc + [np.array([x[1] for x in fh], np.int64)])
                key = np.unique(r * 2048 + c); r, c = key // 2048, key % 2048
                if GT is None:
                    GT = np.load("data/er/gt/R3_er.npz" if A.er else "data/chembl36/gt/R3_full.npz"); n = int(GT["n_mols"]); rm = np.zeros(n, bool); rm[np.load("data/chembl36/chunks/subsample100k_idx.npy") if (A.sub100k and not A.er) else np.arange(n)] = True
                res, pp, fp, fn = exactness.compare((r, c), (GT["row"].astype(np.int64), GT["col"].astype(np.int64)), int(GT["n_mols"]), M, PM, rm)
                d["exactness"] = res; d["per_pattern_disagreements"] = {str(k): v for k, v in pp.items()}
            print(json.dumps({k: d[k] for k in ("arm", "threads", "repeat", "total_wall_s", "engine_s", "fallback_tail_s", "n_escape_pairs") } | ({"exactness": d["exactness"]} if "exactness" in d else {})), flush=True)
            runs.write(json.dumps(d) + "\n"); runs.flush()
if __name__ == "__main__": main()
