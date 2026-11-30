#!/usr/bin/env python
"""exp-010 X2 (H6d): warm multi-policy runs, one fresh process per arm and repeat (started by harness_session.py).
Gw: pack the corpus once (one PackedCorpus per chunk), save, then for each policy: compile, load, match, consume.   Pw: CPU warm reference = tuned RDKit pool,
molecules parsed once and kept as RDKit binary per chunk (re-hydration counted). T[k] = seconds from process start to the end of policy k, digests excluded.
(G cold of one policy = harness_arm.py --arm G --workload pol1.)"""
import time
T_START = time.perf_counter()
import argparse, json, math, os, shutil, sys, warnings; warnings.filterwarnings("ignore")
import multiprocessing as mp
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path[:0] = [os.path.join(ROOT, "python"), HERE]
import numpy as np
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
from harness_arm import adapter, chunks

POL = json.load(open(os.path.join(HERE, "policies.json")))["policies"]
_A = {}; _Q = {}

def _parse(smiles):
    A = _A.setdefault("pol1", adapter("pol1")); t = time.perf_counter(); out = []
    for s in smiles:
        m = A.mol_fn(s); out.append((b"", None) if m is None else (m.ToBinary(), A.extra_fn(m)))
    return out, time.perf_counter() - t

def _match(args):
    pid, blobs = args
    if pid not in _Q: _Q[pid] = [Chem.MolFromSmarts(s) for s in adapter(pid).patterns]
    q = _Q[pid]; t = time.perf_counter(); bits = np.zeros((len(blobs), len(q)), bool)
    for i, b in enumerate(blobs):
        if b:
            m = Chem.Mol(b); bits[i] = [m.HasSubstructMatch(x) for x in q]
    return np.packbits(bits, axis=1), time.perf_counter() - t

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--arm", required=True, choices=["Gw", "Pw"]); ap.add_argument("--files", nargs="*"); ap.add_argument("--file"); ap.add_argument("--first", type=int, default=0)
    ap.add_argument("--chunk", type=int, default=250000); ap.add_argument("--procs", type=int, default=22); ap.add_argument("--tasks", type=int, default=16); ap.add_argument("--policies", type=int, default=10)
    ap.add_argument("--out", required=True); a = ap.parse_args()
    corpus_dir = a.out + ".corpus"; digest_s = 0.0; R = dict(workload="warm", arm=a.arm, policies=[], T=[]); P = POL[:a.policies]
    A1 = adapter("pol1")
    if a.arm == "Gw":
        import cuda_smarts as cs
        t = time.perf_counter(); n_chunks = 0
        first = a.file or a.files[0]
        with open(first, "rb") as f: n_first = min(sum(1 for _ in f), a.chunk)
        task = max(500, math.ceil(n_first / a.tasks))
        pack_stats = {}; ts = 0.0
        with A1.matcher("cuda", procs=a.procs, task_size=task) as m:
            for i, c in enumerate(chunks(a, A1)):
                corpus = m.pack(A1.smiles(c)); t0 = time.perf_counter(); corpus.save("%s/%03d" % (corpus_dir, i)); ts += time.perf_counter() - t0; n_chunks += 1; del corpus
            pack_stats = dict(m.stats)
        R.update(pack_s=time.perf_counter() - t, save_s=ts, pack_stats=pack_stats, corpus_gb=sum(os.path.getsize(os.path.join(d, f)) for d, _, fs in os.walk(corpus_dir) for f in fs) / 2**30)
        for pol in P:
            t0 = time.perf_counter(); A = adapter(pol["id"]); digests = []; load = dg = 0.0
            assert len(A.patterns) == pol["n"]
            with A.matcher("cuda", procs=a.procs, task_size=task) as m:
                for i, c in enumerate(chunks(a, A)):
                    t = time.perf_counter(); corpus = cs.load("%s/%03d" % (corpus_dir, i)); load += time.perf_counter() - t
                    out = A.run_corpus(c, corpus, m); t = time.perf_counter(); digests.append(A.digest(out)); dg += time.perf_counter() - t; del out, corpus
                st = dict(m.stats); info = m.info()
            digest_s += dg
            R["policies"].append(dict(id=pol["id"], wall_s=time.perf_counter() - t0 - dg, load_s=load, digests=digests, stats=st, info=info))
            R["T"].append(time.perf_counter() - T_START - digest_s)
        shutil.rmtree(corpus_dir)
    else:
        pool = mp.get_context("fork").Pool(a.procs); t = time.perf_counter(); store = []; parse = 0.0
        for c in chunks(a, A1):
            s = A1.smiles(c); step = max(1, min(500, math.ceil(len(s) / (4 * a.procs)))); blobs, extra = [], []
            for out, tp in pool.imap(_parse, (s[i:i + step] for i in range(0, len(s), step))):
                parse += tp; blobs += [x[0] for x in out]; extra += [x[1] for x in out]
            store.append((blobs, extra))
        R.update(pack_s=time.perf_counter() - t, worker_parse_s=parse)
        for pol in P:
            t0 = time.perf_counter(); A = adapter(pol["id"]); digests = []; dg = match = 0.0; M = len(A.patterns)
            for c, (blobs, extra) in zip(chunks(a, A), store):
                step = max(1, min(500, math.ceil(len(blobs) / (4 * a.procs)))); matrix = np.zeros((len(blobs), M), bool); pos = 0
                for bits, tm in pool.imap(_match, ((pol["id"], blobs[i:i + step]) for i in range(0, len(blobs), step))):
                    matrix[pos:pos + len(bits)] = np.unpackbits(bits, axis=1, count=M); pos += len(bits); match += tm
                out = A.consume(c, matrix, extra); t = time.perf_counter(); digests.append(A.digest(out)); dg += time.perf_counter() - t; del out, matrix
            digest_s += dg
            R["policies"].append(dict(id=pol["id"], wall_s=time.perf_counter() - t0 - dg, worker_match_s=match, digests=digests))
            R["T"].append(time.perf_counter() - T_START - digest_s)
        pool.close(); pool.join()
    R["calls"] = [dict(digests=[d for p in R["policies"] for d in p["digests"]], digest_s=digest_s, wall_s=time.perf_counter() - T_START)]
    R["in_process_s"] = time.perf_counter() - T_START
    json.dump(R, open(a.out, "w"))

if __name__ == "__main__": main()
