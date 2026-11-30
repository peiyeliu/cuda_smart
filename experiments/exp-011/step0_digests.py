#!/usr/bin/env python
"""exp-011 Step 0: in env cs_v5, with the Python packer, the output digests of our arms (G, CE-d2, CE-c2) on edge100k and the first ChEMBL chunk
must equal the exp-010 X0 references (library as shipped, job exp-010-20261126-174739-7l3v). --library also recomputes the library in this env.
usage (repo root / job snapshot): python experiments/exp-011/step0_digests.py [--library] [--out DIR]"""
import argparse, json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); X10 = os.path.join(ROOT, "experiments/exp-010")
sys.path[:0] = [os.path.join(ROOT, "python"), X10]
import x0_gate                      # sets CUDA_SMARTS_NATIVE=1 and NVCC as in exp-010
from x0_gate import ARMS, check_input, read, reference
from adapters import get
from rdkit import Chem, rdBase

REF = os.path.join(ROOT, "research/results/exp-010/exp-010-20261126-174739-7l3v/gate/ref_%s.json")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--workloads", default="w1a,w1b,w1b_default,w2,nc"); ap.add_argument("--library", action="store_true")
    ap.add_argument("--procs", type=int, default=22); ap.add_argument("--out", default=os.environ.get("JOB_OUT", "."))
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); bad = []
    assert rdBase.rdkitVersion == "2026.03.6", rdBase.rdkitVersion
    print("python", sys.version.split()[0], "rdkit", rdBase.rdkitVersion, flush=True)
    files = [("edge", "data/exp010/corpus/edge.smi"), ("chembl", "data/exp010/corpus/chembl_000.smi")]
    refs = {c: json.load(open(REF % c)) for c, _ in files}
    out = open(os.path.join(a.out, "step0_digests.jsonl"), "a")
    for key in a.workloads.split(","):
        A = get(key)
        for corpus, f in files:
            check_input(f); lines = read(f)
            if A.invalid == "raise":
                lines = [l for l in lines if Chem.MolFromSmiles(l[0]) is not None]
            items = A.items([l[0] for l in lines], [l[1] for l in lines]); want = refs[corpus][key][0]
            arms = list(ARMS) + ([("library", None, None)] if a.library else [])
            for name, backend, kw in arms:
                t = time.time()
                if name == "library":
                    res = reference(A, key, items, a.procs, 1000)
                else:
                    m = A.matcher(backend, procs=a.procs, **kw); m.task_size = max(500, math.ceil(len(items) / 16))
                    res = next(A.run([items], m)); m.close()
                d = A.digest(res); del res
                ok = d == want
                if not ok: bad.append((key, corpus, name))
                out.write(json.dumps(dict(workload=key, corpus=corpus, arm=name, n=len(items), digest=d, ref=want, ok=ok, untimed_wall_s=time.time() - t)) + "\n"); out.flush()
                print("%s %-11s %-6s %-7s n=%d (%.1f s)" % ("OK  " if ok else "FAIL", key, corpus, name, len(items), time.time() - t), flush=True)
    print("STEP0", "FAILED %s" % bad if bad else "PASSED", flush=True)
    sys.exit(1 if bad else 0)


if __name__ == "__main__": main()
