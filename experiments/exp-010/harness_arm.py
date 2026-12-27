#!/usr/bin/env python
"""exp-010 WP-C: one arm of one workload in one fresh process (started by harness_session.py, which times the whole process).
arms: L library as shipped | P tuned RDKit pool | P-ee tuned pool with early exit (rd_filters only; plan C4) | F parse-only floor | CE_d2 / CE_c2 our CPU engine | G our GPU pipeline (cold)
workloads: w1a w1b w1b_default w2 nc (experiments/exp-010/adapters) | m<M> (has-match matrix of M patterns of the union of all sets; arms P, CE, G)
Input: --files *.smi (one chunk per file) or --file F --first N (chunks of --chunk molecules). Output: one JSON with stage timers and per-chunk digests."""
import time
T_START = time.perf_counter()
import argparse, json, math, os, sys, warnings; warnings.filterwarnings("ignore")
import multiprocessing as mp
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path[:0] = [os.path.join(ROOT, "python"), HERE]
import numpy as np
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")

M_SETS = ("medchem", "rdfilters_all", "klekota_roth", "laggner", "fr")

def union_subset(M):
    """nested random subsets (seed 0) of the union of all sets (first occurrence of each SMARTS string, sets in the order M_SETS)"""
    u = []
    for k in M_SETS: u += [r["smarts"] for r in json.load(open(os.path.join(ROOT, "data/exp010/patterns/%s.json" % k)))]
    u = list(dict.fromkeys(u))
    return [u[i] for i in np.random.default_rng(0).permutation(len(u))[:M]], len(u)

def adapter(w):
    from adapters import get
    if w[0] == "m" and w[1:].isdigit():
        from adapters.common import MatrixAdapter
        from adapters.fr import to_mol
        class Subset(MatrixAdapter):
            mol_fn = staticmethod(to_mol)
        A = Subset(); A.patterns, _ = union_subset(int(w[1:])); A.key = w
        assert len(A.patterns) == int(w[1:])
        return A
    if w.startswith("pol"):          # a warm policy of H6d (experiments/exp-010/policies.json)
        from adapters.rdfilters import policy
        sets = next(p["sets"] for p in json.load(open(os.path.join(HERE, "policies.json")))["policies"] if p["id"] == w)
        A = policy(sets); A.key = w; return A
    return get(w)

def chunks(a, A):
    """generator of item lists (reading the SMILES files is part of every arm)"""
    def items(lines):
        s = [l.split() for l in lines]
        return A.items([x[0] for x in s], [x[1] for x in s])
    if a.file:
        with open(a.file) as f:
            left = a.first or 10**12
            while left > 0:
                lines = [l for _, l in zip(range(min(a.chunk, left)), f)]
                if not lines: return
                left -= len(lines); yield items(lines)
    else:
        for fn in a.files: yield items(open(fn).readlines())

# ---- P and F workers
_A = _Q = None
def _init(workload, parse_patterns):
    global _A, _Q
    RDLogger.DisableLog("rdApp.*"); _A = adapter(workload)
    _Q = [Chem.MolFromSmarts(s) for s in _A.patterns] if parse_patterns else None

def _p_task(smiles):
    t0 = time.perf_counter(); mols = [_A.mol_fn(s) for s in smiles]; t1 = time.perf_counter()
    M = len(_Q); bits = np.zeros((len(mols), M), bool); extra = []
    for i, m in enumerate(mols):
        if m is None:
            if _A.invalid == "raise": raise ValueError("invalid SMILES")
            extra.append(None); continue
        bits[i] = [m.HasSubstructMatch(q) for q in _Q]
        extra.append(_A.extra_fn(m) if _A.extra_fn is not None else None)
    return np.packbits(bits, axis=1), extra, t1 - t0, time.perf_counter() - t1

def _f_task(smiles):
    t0 = time.perf_counter(); n = sum(_A.mol_fn(s) is not None for s in smiles)
    return n, time.perf_counter() - t0

def _t_task(smiles):
    """talus (W2 only): its shipped Klekota-Roth fingerprinter, 4860 bits as bytes (least significant bit first)"""
    import kr_filtered_atomtypes as talus
    t0 = time.perf_counter(); mols = [_A.mol_fn(s) for s in smiles]; t1 = time.perf_counter()
    b = b"".join(talus.compute_fingerprint(m) for m in mols)
    return np.frombuffer(b, np.uint8).reshape(len(mols), -1), t1 - t0, time.perf_counter() - t1

def _e_task(smiles):
    """arm P-ee (rd_filters): the tuned pool of arm P, but each molecule stops at the first rule that matches, in rd_filters' rule order. Returns that rule's index (-1: none)."""
    t0 = time.perf_counter(); mols = [_A.mol_fn(s) for s in smiles]; t1 = time.perf_counter()
    first = np.full(len(mols), -1, np.int32); extra = []
    for i, m in enumerate(mols):
        if m is None:
            extra.append(None); continue
        for j, q in enumerate(_Q):
            if m.HasSubstructMatch(q):
                first[i] = j; break
        extra.append(_A.extra_fn(m))
    return first, extra, t1 - t0, time.perf_counter() - t1

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--workload", required=True); ap.add_argument("--arm", required=True, choices=["L", "P", "P-ee", "F", "CE_d2", "CE_c2", "G", "T"])
    ap.add_argument("--files", nargs="*"); ap.add_argument("--file"); ap.add_argument("--first", type=int, default=0); ap.add_argument("--chunk", type=int, default=250000)
    ap.add_argument("--procs", type=int, default=22); ap.add_argument("--tasks", type=int, default=16, help="pack tasks per chunk (our arms; fixed in Step 0)")
    ap.add_argument("--l-batch", type=int, default=0, help="medchem batch_size of arm L (w1a)"); ap.add_argument("--l-jobs", type=int, default=-1, help="n_jobs of arm L (w1a): -1 as in exp-010, the RunPod suite passes the stage's thread count")
    ap.add_argument("--pool-chunk", type=int, default=500); ap.add_argument("--calls", type=int, default=1, help="in-process repeats of the whole input (X3)"); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    T = dict(consume_s=0.0, digest_s=0.0, worker_parse_s=0.0, worker_match_s=0.0)
    A = adapter(a.workload)
    consume0 = A.consume
    def consume(*x):
        t = time.perf_counter(); r = consume0(*x); T["consume_s"] += time.perf_counter() - t; return r
    A.consume = consume
    R = dict(workload=a.workload, arm=a.arm, M=len(A.patterns), procs=a.procs, l_batch=a.l_batch, l_jobs=a.l_jobs, tasks=a.tasks, calls=[], import_s=time.perf_counter() - T_START)
    pool = m = None; setup = time.perf_counter()
    if a.arm == "T":
        assert a.workload == "w2"; sys.path.append(os.path.join(ROOT, "data/exp010/talus")); import kr_filtered_atomtypes   # fetch_talus.py; imported once, inherited by fork
        pool = mp.get_context("fork").Pool(a.procs, _init, (a.workload, False))
    elif a.arm in ("P", "P-ee", "F"):
        assert a.arm != "P-ee" or a.workload.startswith(("w1b", "pol")), "arm E is defined for rd_filters only (first failing rule)"
        pool = mp.get_context("fork").Pool(a.procs, _init, (a.workload, a.arm != "F"))
    elif a.arm == "L":
        assert not a.workload.startswith("m"), "no library arm for pattern subsets"
        if a.workload.startswith(("w1b", "pol")) or a.workload == "nc": pool = mp.get_context("fork").Pool(a.procs)
    R["setup_s"] = time.perf_counter() - setup
    for call in range(a.calls):
        t0 = time.perf_counter(); before = dict(T); digests, n = [], 0
        def done(out, k):
            nonlocal n
            t = time.perf_counter(); digests.append(None if out is None else A.digest(out)); n += k; T["digest_s"] += time.perf_counter() - t
        if a.arm == "L":
            for c in chunks(a, A):
                if a.workload.startswith(("w1b", "pol")) or a.workload == "nc": out = A.library(c, pool=pool)
                elif a.workload == "w1a":       # plan C2: n_jobs=-1 and the library's own batch_size (0 = its default, None)
                    out = A.lib(c, n_jobs=a.l_jobs, batch_size=a.l_batch or None, progress=False)[["pass_filter", "status", "reasons"]].reset_index(drop=True)
                else: out = A.library(c, n_jobs=a.procs)
                done(out, len(c)); del out
        elif a.arm == "P":
            for c in chunks(a, A):
                s = A.smiles(c); matrix = np.zeros((len(s), len(A.patterns)), bool); extra = []; pos = 0
                step = max(1, min(a.pool_chunk, math.ceil(len(s) / (4 * a.procs))))
                for bits, ex, tp, tm in pool.imap(_p_task, (s[i:i + step] for i in range(0, len(s), step))):
                    k = len(bits); matrix[pos:pos + k] = np.unpackbits(bits, axis=1, count=len(A.patterns)); pos += k; extra += ex
                    T["worker_parse_s"] += tp; T["worker_match_s"] += tm
                done(A.consume(c, matrix, extra), len(c)); del matrix
        elif a.arm == "P-ee":
            for c in chunks(a, A):
                s = A.smiles(c); matrix = np.zeros((len(s), len(A.patterns)), bool); extra = []; pos = 0     # one bit per failing molecule: the shared consume step takes the first bit
                step = max(1, min(a.pool_chunk, math.ceil(len(s) / (4 * a.procs))))
                for first, ex, tp, tm in pool.imap(_e_task, (s[i:i + step] for i in range(0, len(s), step))):
                    hit = np.nonzero(first >= 0)[0]; matrix[pos + hit, first[hit]] = True; pos += len(first); extra += ex
                    T["worker_parse_s"] += tp; T["worker_match_s"] += tm
                done(A.consume(c, matrix, extra), len(c)); del matrix
        elif a.arm == "T":
            for c in chunks(a, A):
                s = A.smiles(c); step = max(1, min(a.pool_chunk, math.ceil(len(s) / (4 * a.procs)))); matrix = np.zeros((len(s), 4860), np.uint8); pos = 0
                for bits, tp, tm in pool.imap(_t_task, (s[i:i + step] for i in range(0, len(s), step))):
                    k = len(bits); matrix[pos:pos + k] = np.unpackbits(bits, axis=1, count=4860, bitorder="little"); pos += k
                    T["worker_parse_s"] += tp; T["worker_match_s"] += tm
                done(matrix, len(c)); del matrix
        elif a.arm == "F":
            for c in chunks(a, A):
                s = A.smiles(c); step = max(1, min(a.pool_chunk, math.ceil(len(s) / (4 * a.procs))))
                for k, tp in pool.imap(_f_task, (s[i:i + step] for i in range(0, len(s), step))): T["worker_parse_s"] += tp
                done(None, len(c))
        else:
            if m is None:
                t = time.perf_counter()
                kw = dict(procs=a.procs)
                if a.arm.startswith("CE"): kw["cpu_arm"] = "cpu-" + a.arm[3:]
                first_file = a.file or a.files[0]            # molecules in the first chunk (the inputs of a session are equal-sized chunks but the last)
                with open(first_file, "rb") as f: n_lines = sum(1 for _ in f)
                full = min(n_lines, a.chunk) if a.file else n_lines
                if a.first: full = min(full, a.first)
                kw["task_size"] = max(500, math.ceil(full / a.tasks))
                m = A.matcher("cuda" if a.arm == "G" else "cpu", **kw); m.__enter__(); R["setup_s"] += time.perf_counter() - t; R["info"] = m.info(); R["task_size"] = kw["task_size"]
            m.reset_stats()
            sizes = []
            def feed():
                for c in chunks(a, A):
                    sizes.append(len(c)); yield c
            for out in A.run(feed(), m):
                done(out, sizes[len(digests)]); del out
        row = dict(wall_s=time.perf_counter() - t0, n=n, digests=digests, **{k: T[k] - before[k] for k in T})
        if m is not None: row["stats"] = dict(m.stats)
        R["calls"].append(row)
    if m is not None: m.close()
    if pool is not None: pool.close(); pool.join()
    R["in_process_s"] = time.perf_counter() - T_START
    json.dump(R, open(a.out, "w"))

if __name__ == "__main__": main()
