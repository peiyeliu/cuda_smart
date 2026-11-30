#!/usr/bin/env python
"""exp-011: one arm of one workload in one fresh process (started by harness_session.py, which times the whole process). exp-010's
harness_arm.py with the arms of this plan:
  L library as shipped | P tuned RDKit pool (R3 for the matching benchmark) | P-ee early-exit pool (rd_filters)
  G_old / G_new    our GPU pipeline with the Python / native packer
  CE_old / CE_new  our CPU engine (--cpu-arm) with the Python / native packer
workloads: w1a w1b w1b_default w2 nc | u1155 (matching benchmark: has-match matrix of the 1155-pattern union) | pains
Input: --files *.smi (one chunk per file) or --file F --first N. Output: one JSON with stage timers, per-chunk digests and, for our arms,
the per-chunk timeline (monotonic start / end of read, parse, pack, hand-over, upload, kernel, read-back, RDKit, engine, decode, consume)."""
import time
T_START = time.perf_counter()
import argparse, json, math, os, sys, warnings; warnings.filterwarnings("ignore")
import multiprocessing as mp
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
X10 = os.path.join(ROOT, "experiments/exp-010")
sys.path[:0] = [os.path.join(ROOT, "python"), X10, HERE]
import numpy as np
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
import native_adapters as NA

OURS = ("G_old", "G_new", "CE_old", "CE_new")
ARMS = ("L", "P", "P-ee") + OURS


def chunks(a, A, ev):
    """generator of item lists (reading the SMILES files is part of every arm)"""
    def items(lines):
        s = [l.split() for l in lines]
        return A.items([x[0] for x in s], [x[1] for x in s])
    k = 0
    if a.file:
        with open(a.file) as f:
            left = a.first or 10**12
            while left > 0:
                t = time.monotonic()
                lines = [l for _, l in zip(range(min(a.chunk, left)), f)]
                if not lines: return
                left -= len(lines); c = items(lines); ev.append(dict(stage="read", chunk=k, start=0, who="main", t0=t, t1=time.monotonic())); k += 1; yield c
    else:
        for fn in a.files:
            t = time.monotonic(); c = items(open(fn).readlines()); ev.append(dict(stage="read", chunk=k, start=0, who="main", t0=t, t1=time.monotonic())); k += 1; yield c


# ---- pool workers (P, P-ee, L of rd_filters / nc), as in exp-010
_A = _Q = None
def _init(workload, parse_patterns):
    global _A, _Q
    RDLogger.DisableLog("rdApp.*"); _A = NA.get(workload)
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

def _e_task(smiles):
    """arm P-ee (rd_filters): each molecule stops at the first rule that matches, in rd_filters' rule order; returns that rule's index (-1: none)"""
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
    ap = argparse.ArgumentParser(); ap.add_argument("--workload", required=True); ap.add_argument("--arm", required=True, choices=ARMS)
    ap.add_argument("--files", nargs="*"); ap.add_argument("--file"); ap.add_argument("--first", type=int, default=0); ap.add_argument("--chunk", type=int, default=250000)
    ap.add_argument("--procs", type=int, default=22); ap.add_argument("--tasks", type=int, default=16, help="pack tasks per chunk, old-packer arms (exp-010 setting)")
    ap.add_argument("--native-tasks", type=int, default=16, help="tasks per chunk, native-packer arms (step0.md)")
    ap.add_argument("--threads", type=int, default=22, help="OpenMP threads of the native packer and of the CPU engine on the native path (step0.md)")
    ap.add_argument("--cpu-arm", default="cpu-c2", choices=["cpu-d2", "cpu-c2"])
    ap.add_argument("--l-batch", type=int, default=0, help="medchem batch_size of arm L (w1a)")
    ap.add_argument("--pool-chunk", type=int, default=500); ap.add_argument("--calls", type=int, default=1, help="in-process repeats of the whole input (X3)"); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    T = dict(consume_s=0.0, digest_s=0.0, worker_parse_s=0.0, worker_match_s=0.0)
    ev = []
    A = NA.get(a.workload)
    consume0 = A.consume
    def consume(*x):
        t = time.monotonic(); r = consume0(*x); t1 = time.monotonic(); T["consume_s"] += t1 - t
        ev.append(dict(stage="consume", chunk=-1, start=0, who="main", t0=t, t1=t1)); return r
    A.consume = consume
    R = dict(workload=a.workload, arm=a.arm, M=len(A.patterns), procs=a.procs, l_batch=a.l_batch, calls=[], import_s=time.perf_counter() - T_START)
    pool = m = None; setup = time.perf_counter()
    if a.arm in ("P", "P-ee"):
        assert a.arm != "P-ee" or a.workload.startswith("w1b"), "arm P-ee is defined for rd_filters only"
        pool = mp.get_context("fork").Pool(a.procs, _init, (a.workload, True))
    elif a.arm == "L":
        assert a.workload not in ("u1155", "pains"), "no library arm for the matching benchmark"
        if a.workload.startswith("w1b") or a.workload == "nc": pool = mp.get_context("fork").Pool(a.procs)
    R["setup_s"] = time.perf_counter() - setup
    for call in range(a.calls):
        ev.clear(); t_mono = time.monotonic(); t0 = time.perf_counter(); before = dict(T); digests, n = [], 0
        def done(out, k):
            nonlocal n
            t = time.monotonic(); digests.append(A.digest(out)); n += k; t1 = time.monotonic(); T["digest_s"] += t1 - t
            ev.append(dict(stage="digest", chunk=len(digests) - 1, start=0, who="main", t0=t, t1=t1))
        if a.arm == "L":
            for c in chunks(a, A, ev):
                if a.workload.startswith("w1b") or a.workload == "nc": out = A.library(c, pool=pool)
                elif a.workload == "w1a":       # exp-010 plan C2: n_jobs=-1 and the library's own batch_size
                    out = A.lib(c, n_jobs=-1, batch_size=a.l_batch or None, progress=False)[["pass_filter", "status", "reasons"]].reset_index(drop=True)
                else: out = A.library(c, n_jobs=a.procs)
                done(out, len(c)); del out
        elif a.arm in ("P", "P-ee"):
            for c in chunks(a, A, ev):
                s = A.smiles(c); matrix = np.zeros((len(s), len(A.patterns)), bool); extra = []; pos = 0
                step = max(1, min(a.pool_chunk, math.ceil(len(s) / (4 * a.procs))))
                tasks = (s[i:i + step] for i in range(0, len(s), step))
                if a.arm == "P":
                    for bits, ex, tp, tm in pool.imap(_p_task, tasks):
                        k = len(bits); matrix[pos:pos + k] = np.unpackbits(bits, axis=1, count=len(A.patterns)); pos += k; extra += ex
                        T["worker_parse_s"] += tp; T["worker_match_s"] += tm
                else:
                    for first, ex, tp, tm in pool.imap(_e_task, tasks):
                        hit = np.nonzero(first >= 0)[0]; matrix[pos + hit, first[hit]] = True; pos += len(first); extra += ex
                        T["worker_parse_s"] += tp; T["worker_match_s"] += tm
                done(A.consume(c, matrix, extra), len(c)); del matrix
        else:
            if m is None:
                t = time.perf_counter()
                packer = "native" if a.arm.endswith("new") else "python"
                kw = dict(procs=a.procs, trace=True)
                if a.arm.startswith("CE"): kw["cpu_arm"] = a.cpu_arm
                first_file = a.file or a.files[0]            # molecules in the first chunk (the inputs of a session are equal-sized chunks but the last)
                with open(first_file, "rb") as f: n_lines = sum(1 for _ in f)
                full = min(n_lines, a.chunk) if a.file else n_lines
                if a.first: full = min(full, a.first)
                tasks = a.native_tasks if packer == "native" else a.tasks
                kw["task_size"] = max(500, math.ceil(full / tasks))
                if packer == "native": kw.update(threads=a.threads, engine_threads=a.threads)
                m = NA.matcher(A, "cuda" if a.arm.startswith("G") else "cpu", packer, **kw); m.__enter__()
                R["setup_s"] += time.perf_counter() - t; R["info"] = m.info(); R["task_size"] = kw["task_size"]; R["tasks"] = tasks
                assert m.info()["packer"] == packer, m.info()
            m.reset_stats(); m.trace.clear()
            sizes = []
            def feed():
                for c in chunks(a, A, ev):
                    sizes.append(len(c)); yield c
            for out in A.run(feed(), m):
                done(out, sizes[len(digests)]); del out
        row = dict(wall_s=time.perf_counter() - t0, n=n, digests=digests, t_mono=t_mono, **{k: T[k] - before[k] for k in T})
        if m is not None:
            row["stats"] = dict(m.stats)
            k = 0
            for e in ev:        # consume events in chunk order
                if e["stage"] == "consume": e["chunk"] = k; k += 1
            row["timeline"] = sorted(ev + m.trace, key=lambda e: e["t0"])
        R["calls"].append(row)
    if m is not None: m.close()
    if pool is not None: pool.close(); pool.join()
    R["in_process_s"] = time.perf_counter() - T_START
    json.dump(R, open(a.out, "w"))

if __name__ == "__main__": main()
