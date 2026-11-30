#!/usr/bin/env python
"""exp-015 check 5: smoke timing, cleaned tree vs the pre-cleanup tree, in one job on a quiet machine, interleaved. Matching stage = Matcher.match
on an already packed corpus (native packer, 1155-union catalog): G (d2) and CE (c2), ChEMBL 100k (seed-0 sample) and the first full-ChEMBL chunk
(250k). Fresh process per run: pack, one untimed match, one timed match. 1 warm-up repeat + 5 timed; tree order alternates. Pass: for every
(arm, data set) the medians agree within +-6% and all output digests are equal. usage (repo root / job snapshot): smoke_timing.py <pre rev> <out>"""
import csv, hashlib, json, math, os, re, statistics, subprocess, sys, time
UNION = "experiments/exp-001/catalogs/union.csv"
DATA = dict(s100k=("data/exp010/corpus/perm0_1m.smi", 100000), chunk0=("data/exp010/corpus/chembl_000.smi", 250000))
ARMS = dict(G=("cuda", {}), CE=("cpu", dict(cpu_arm="cpu-c2")))


def run(tree, arm, data):
    sys.path.insert(0, os.path.join(tree, "python"))
    import numpy as np
    from rdkit import rdBase
    import cuda_smarts as cs
    assert os.path.abspath(cs.__file__).startswith(os.path.abspath(tree) + os.sep), cs.__file__
    f, n = DATA[data]
    with open(f) as h: smiles = [l.split()[0] for _, l in zip(range(n), h)]
    pats = [r["smarts"] for r in csv.DictReader(open(UNION))]; backend, kw = ARMS[arm]
    with rdBase.BlockLogs(), cs.Matcher(pats, backend, packer="native", procs=22, threads=22, engine_threads=22, invalid="false", **kw) as m:
        assert m.info()["packer"] == "native"
        corpus = m.pack(smiles); m.match(corpus); m.reset_stats()
        t = time.perf_counter(); r = m.match(corpus); wall = time.perf_counter() - t
        print(json.dumps(dict(wall_s=wall, n=len(smiles), hits=int(r.sum()), digest=hashlib.sha256(np.packbits(r).tobytes()).hexdigest(), stats=dict(m.stats))))


def other_jobs(own):
    t = subprocess.run(["jobrunner", "jobs"], capture_output=True, text=True).stdout
    return [l for l in t.splitlines() if "[running" in l and own not in l]


def main():
    if sys.argv[1] == "--run": return run(*sys.argv[2:5])
    rev, out = sys.argv[1], sys.argv[2]; own = os.path.basename(out.rstrip("/")); pre = os.path.join(out, "pre_tree"); os.makedirs(pre, exist_ok=True)
    subprocess.run("git archive %s python csrc | tar -x -C %s" % (rev, pre), shell=True, check=True)
    assert not other_jobs(own), other_jobs(own)
    env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", CUDA_SMARTS_NATIVE="1", PYTHONWARNINGS="ignore")
    gpu = subprocess.Popen(["nvidia-smi", "--query-gpu=timestamp,clocks.sm,clocks.mem,power.draw,temperature.gpu,utilization.gpu,memory.used", "--format=csv", "-lms", "1000"], stdout=open(out + "/gpu_clocks.csv", "w"))
    trees = dict(pre=pre, cleaned="."); rows = []; noisy = []
    for rep in range(6):
        for data in DATA:
            for arm in ARMS:
                for label in (("pre", "cleaned") if rep % 2 == 0 else ("cleaned", "pre")):
                    p = subprocess.run([sys.executable, __file__, "--run", trees[label], arm, data], env=env, capture_output=True, text=True)
                    if p.returncode: print(p.stdout[-2000:], p.stderr[-4000:]); gpu.terminate(); sys.exit("run failed: %s %s %s" % (label, arm, data))
                    r = json.loads(p.stdout.strip().splitlines()[-1]); r.update(tree=label, arm=arm, data=data, rep=rep, warmup=rep == 0, t_end=time.time()); rows.append(r)
                    open(out + "/runs.jsonl", "a").write(json.dumps(r) + "\n")
                    print("rep %d %-6s %-2s %-7s wall %.3f s hits %d" % (rep, data, arm, label, r["wall_s"], r["hits"]), flush=True)
        noisy += other_jobs(own)
    gpu.terminate()
    import csv as c
    pw = [(float(x[3].split()[0]), float(x[1].split()[0]), float(x[5].split()[0])) for x in list(c.reader(open(out + "/gpu_clocks.csv")))[1:] if len(x) > 5 and "[" not in x[3]]
    busy = [x for x in pw if x[2] > 50]
    state = dict(busy_samples=len(busy), median_busy_power_W=statistics.median(x[0] for x in busy) if busy else None, median_busy_sm_MHz=statistics.median(x[1] for x in busy) if busy else None)
    res = dict(quiet=not noisy, gpu_state=state, cells=[]); ok = not noisy
    for data in DATA:
        for arm in ARMS:
            q = {l: [r for r in rows if (r["data"], r["arm"], r["tree"]) == (data, arm, l)] for l in trees}
            med = {l: statistics.median(r["wall_s"] for r in v if not r["warmup"]) for l, v in q.items()}
            same = len({r["digest"] for v in q.values() for r in v}) == 1; d = med["cleaned"] / med["pre"] - 1; good = same and abs(d) <= 0.06; ok &= good
            res["cells"].append(dict(data=data, arm=arm, pre_s=med["pre"], cleaned_s=med["cleaned"], diff=d, digests_equal=same, passed=good,
                                     walls={l: [r["wall_s"] for r in v if not r["warmup"]] for l, v in q.items()}))
            print("%-6s %-2s pre %.3f s  cleaned %.3f s  %+.1f%%  digests equal %s  %s" % (data, arm, med["pre"], med["cleaned"], 100 * d, same, "ok" if good else "FAIL"))
    json.dump(res, open(out + "/smoke.json", "w"), indent=1)
    print("GPU state", state, "quiet", res["quiet"]); print("CHECK 5", "PASSED" if ok else "FAILED"); sys.exit(0 if ok else 1)


if __name__ == "__main__": main()
