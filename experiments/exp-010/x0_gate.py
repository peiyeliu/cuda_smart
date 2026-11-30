"""exp-010 X0, exactness gate H6a: library as shipped (reference, untimed) vs our GPU (G) and CPU-engine (CE d2, c2) adapters, chunk by chunk.
usage (env cs_exp010, from the repo root / job snapshot):
  python experiments/exp-010/x0_gate.py [--workloads w1a,...] [--corpora edge,chembl] [--procs 22] [--limit N] [--out DIR]
Writes DIR/gate/runs.jsonl (one row per workload x file x arm), DIR/gate/refs.json (reference digest per workload and input file),
DIR/gate/info.json (patterns, RDKit patterns with reasons, sub-catalogs) DIR/gate/ref_<corpus>.json and DIR/gate/diffs_*.tsv (first differing molecules).
Reference for w1a: CommonAlertsFilters.__call__ with its own `batch_size` option (--w1a-batch): with the default batching the library pickles the
filter object with every task and runs ~20 molecules/s on 22 cores; equality of the two settings is checked on the first 300 molecules."""
import argparse, glob, hashlib, json, math, os, shutil, sys, tempfile, threading, time
import pandas as pd
import psutil
os.environ.setdefault("CUDA_SMARTS_NATIVE", "1")     # the same CPU-engine build as the timing sessions
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path[:0] = [os.path.join(ROOT, "python"), HERE]
from rdkit import Chem, RDLogger, rdBase
RDLogger.DisableLog("rdApp.*")
import cuda_smarts as cs
from adapters import get, rdfilters
from cuda_smarts.compile import compile_catalog

ARMS = [("G", "cuda", {}), ("CE-d2", "cpu", dict(cpu_arm="cpu-d2")), ("CE-c2", "cpu", dict(cpu_arm="cpu-c2"))]


def read(path):
    return [tuple(l.rstrip("\n").split(" ", 1)) for l in open(path)]


def check_input(path):
    want = json.load(open(os.path.join(HERE, "corpus.sha256.json")))[os.path.basename(path)]["sha256"]
    got = hashlib.sha256(open(path, "rb").read()).hexdigest()
    assert got == want, "input file %s differs from corpus.sha256.json" % path


REF_SUBCHUNK = 50000


class PeakMemory(threading.Thread):
    """peak of the summed PSS of this process and all its children (shared pages counted once), sampled every 2 s"""
    def __init__(self):
        super().__init__(daemon=True); self.peak = 0.0; self.halt = threading.Event(); self.start()

    def sample(self):
        total = 0
        root = psutil.Process()
        for p in [root] + root.children(recursive=True):
            try:
                with open("/proc/%d/smaps_rollup" % p.pid) as f:
                    total += next(int(l.split()[1]) for l in f if l.startswith("Pss:"))
            except (OSError, psutil.Error, StopIteration):
                pass
        self.peak = max(self.peak, total / 2**20)

    def run(self):
        while not self.halt.wait(2):
            self.sample()

    def take(self):
        """peak in GB since the last take()"""
        self.sample(); v, self.peak = self.peak, 0.0
        return round(v, 2)


def reference(A, key, items, procs, w1a_batch):
    if key == "w1a":
        # in sub-chunks: the library returns a Mol per molecule, which is dropped here before the next part (rows are independent)
        parts = [A.library(items[i:i + REF_SUBCHUNK], n_jobs=procs, batch_size=w1a_batch) for i in range(0, len(items), REF_SUBCHUNK)]
        return pd.concat(parts, ignore_index=True)
    return A.library(items, n_jobs=procs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workloads", default="w1a,w1b,w1b_default,w2,nc"); ap.add_argument("--corpora", default="edge,chembl")
    ap.add_argument("--procs", type=int, default=22); ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--w1a-batch", type=int, default=1000, help="medchem's batch_size for the reference (plan C2; does not change its output)")
    ap.add_argument("--tasks", type=int, default=16, help="pack tasks per full chunk for our arms (step0.md), as in the timing harness")
    ap.add_argument("--arms", default="G,CE-d2,CE-c2", help="engine arms to compare (the policy gate for X2 needs G only: X2 times G, Gw and Pw)")
    ap.add_argument("--policies", help="warm-mode policies (plan H6d): policies.json; gates them instead of --workloads, adding arm Gw "
                    "(each input file packed once, saved, loaded and matched by every policy)")
    ap.add_argument("--out", default=os.environ.get("JOB_OUT", "research/results/exp-010/x0_local"))
    a = ap.parse_args(); assert set(a.arms.split(",")) <= {x[0] for x in ARMS}, "unknown arm"
    assert not a.policies or a.arms.split(",")[0] == "G", "the warm arm Gw uses the G matcher"
    G = os.path.join(a.out, "gate"); os.makedirs(G, exist_ok=True)
    files = []
    for c in a.corpora.split(","):
        fs = sorted(glob.glob("data/exp010/corpus/%s" % ("edge.smi" if c == "edge" else c + "_*.smi")))
        assert fs, "no input files for corpus " + c
        files += [(c, f) for f in fs]
    for _, f in files:
        check_input(f)
    rows = open(os.path.join(G, "runs.jsonl"), "a"); refs, info, failed = {}, {}, []
    mem = PeakMemory(); peak_all = 0.0
    policies, corpus_dir = {}, None
    if a.policies:
        P = json.load(open(a.policies)); P = P.get("policies", P) if isinstance(P, dict) else P
        for i, x in enumerate(P):
            if isinstance(P, dict):
                x = dict(name=x, sets=P[x]) if not isinstance(P[x], dict) else dict(P[x], name=x)
            policies[x.get("name") or x.get("id") or "pol%d" % (i + 1)] = x.get("sets") or x.get("rule_sets")
        assert policies and all(policies.values()), "could not read the policy list"
        corpus_dir = tempfile.mkdtemp(prefix="exp010_x0_corpus_")
    for key in (list(policies) if policies else a.workloads.split(",")):
        A = rdfilters.policy(policies[key]) if policies else get(key); matchers = []
        _, _, reasons = compile_catalog(A.patterns)
        for name, backend, kw in [x for x in ARMS if x[0] in a.arms.split(",")]:
            m = A.matcher(backend, procs=a.procs, **kw); matchers.append((name, m))
        info[key] = dict(rule_sets=getattr(A, "rule_sets", None), patterns=len(A.patterns), rdkit=rdBase.rdkitVersion, compiler_rejected={str(p): r for p, r in reasons.items()},
                         arms={n: dict(m.info(), rdkit_pattern_ids=m.rdkit_patterns) for n, m in matchers})
        json.dump(info, open(os.path.join(G, "info.json"), "w"), indent=1)
        for corpus, f in files:
            lines = read(f)[:a.limit or None]; excluded = []
            if A.invalid == "raise":      # the library raises on an unparsable molecule: leave those rows out for every arm, and count them
                excluded = [i for i, l in enumerate(lines) if Chem.MolFromSmiles(l[0]) is None]
                lines = [l for i, l in enumerate(lines) if i not in set(excluded)]
            items = A.items([l[0] for l in lines], [l[1] for l in lines]); base = os.path.basename(f)
            if key == "w1a" and base == os.path.basename(files[0][1]):
                n_chk = min(300, len(items)); d = A.library(items[:n_chk], n_jobs=a.procs)
                nd = A.n_differences(d, reference(A, key, items[:n_chk], a.procs, a.w1a_batch))[0]
                print("w1a default vs batch_size=%d on %d molecules: %d differences" % (a.w1a_batch, n_chk, nd), flush=True)
                info[key]["default_vs_batched"] = dict(n=n_chk, differences=nd); json.dump(info, open(os.path.join(G, "info.json"), "w"), indent=1)
                assert nd == 0
            t = time.time(); ref = reference(A, key, items, a.procs, a.w1a_batch); t_ref = time.time() - t; dref = A.digest(ref); mem_ref = mem.take()
            refs.setdefault(key, {})[base] = dict(digest=dref, n=len(items), excluded_rows=excluded)
            json.dump(refs, open(os.path.join(G, "refs.json"), "w"), indent=1)
            for c in {c for c, _ in files}:        # harness_session.py --ref format: {workload: [digest per input file, in file order]}
                json.dump({w: [v[os.path.basename(g)]["digest"] for cc, g in files if cc == c and os.path.basename(g) in v] for w, v in refs.items()},
                          open(os.path.join(G, "ref_%s.json" % c), "w"), indent=1)
            full = len(read(next(g for c, g in files if c == corpus))[:a.limit or None])     # size of the corpus' first (full) chunk
            for name, m in matchers + ([("Gw", matchers[0][1])] if policies else []):
                m.task_size = max(500, math.ceil(full / a.tasks))
                m.reset_stats(); t = time.time()
                if name == "Gw":
                    d = os.path.join(corpus_dir, base)
                    if not os.path.exists(os.path.join(d, "meta.json")):
                        m.pack(A.smiles(items)).save(d)
                    out = A.run_corpus(items, cs.load(d), m)
                else:
                    out = next(A.run([items], m))
                wall = time.time() - t
                nd, pos = A.n_differences(ref, out); dg = A.digest(out); mem_arm = mem.take(); peak_all = max(peak_all, mem_ref, mem_arm)
                rec = dict(workload=key, corpus=corpus, file=base, arm=name, n=len(items), n_excluded=len(excluded), ref_digest=dref, digest=dg,
                           n_diff=nd, diff_positions=pos, task_size=m.task_size, procs=a.procs, w1a_batch=a.w1a_batch, untimed_wall_s=wall, untimed_ref_s=t_ref, stats=m.stats,
                           peak_pss_gb_ref=mem_ref, peak_pss_gb_arm=mem_arm)
                rows.write(json.dumps(rec) + "\n"); rows.flush()
                ok = nd == 0 and dg == dref
                print("%s %-11s %-16s %-6s n=%d diff=%d %s (ref %.0fs, ours %.1fs; peak PSS %.1f / %.1f GB)" % ("OK  " if ok else "FAIL", key, base, name, len(items), nd,
                      "" if dg == dref else "DIGEST", t_ref, wall, mem_ref, mem_arm), flush=True)
                if not ok:
                    failed.append((key, base, name, nd))
                    rr, ro = A.rows(ref) if hasattr(A, "rows") else ref, A.rows(out) if hasattr(A, "rows") else out
                    with open(os.path.join(G, "diffs_%s_%s_%s.tsv" % (key, base, name)), "w") as fh:
                        for i in pos:
                            if hasattr(A, "rows"):
                                fh.write("%d\t%s\t%r\t%r\n" % (i, lines[i][0], rr[i], ro[i]))
                            else:
                                bad = (rr[i] != ro[i]).nonzero()[0].tolist()
                                fh.write("%d\t%s\tbits=%s\tref=%s\n" % (i, lines[i][0], bad, rr[i][bad].tolist()))
                del out
                m.close()             # one worker pool at a time: idle pools of several matchers do not fit in RAM next to a full chunk
            del ref
        for _, m in matchers:
            m.close()
    if corpus_dir:
        shutil.rmtree(corpus_dir)
    print("peak summed PSS of the process tree: %.1f GB" % peak_all, flush=True)
    print("GATE", "FAILED %s" % failed if failed else "PASSED", flush=True)
    json.dump(dict(failed=failed, peak_pss_gb=peak_all), open(os.path.join(G, "verdict.json"), "w"))


if __name__ == "__main__":
    main()
