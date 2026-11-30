#!/usr/bin/env python
"""exp-016: core-count sensitivity of R = CE_new / G_new (research/plans/exp-016.md, short form: 3 timed repeats at 8 cores, 2 at 4).
One interleaved job. A core budget c confines an arm's whole process tree to logical CPUs 0..c-1 (taskset) with --procs c --threads c; the
driver, the sampler and the clock logger stay on CPUs 8-23 (at c = 22 the arm gets all 24 CPUs, no mask, as in exp-011). Arm runner, sampler,
low-memory abort, quiet check: experiments/exp-011/harness_session.py. Digests of every run against the X0 (job 7l3v) and gate-G0 matrix references.
Writes $JOB_OUT/{runs.jsonl, timeline_c*.jsonl, gpu_clocks.csv (power and SM clock every 1 s), load.log, session.json, arm_logs/}.
--smoke: edge100k, one run per (workload, arm) at c = 4, digests only."""
import argparse, glob, json, os, statistics, subprocess, sys, threading, time, types
import psutil
HERE = os.path.dirname(os.path.abspath(__file__)); X11 = os.path.join(HERE, "..", "exp-011"); sys.path.insert(0, X11)
import harness_session as H

W = ("w1a", "w1b", "w2", "u1155"); ARMS = ("G_new", "CE_new")
X0 = "research/results/exp-010/exp-010-20261126-174739-7l3v/gate/ref_%s.json"
M0REF = "research/results/exp-011/exp-011-20261128-224653-w50t/gate/ref_matrix_%s.json"
MONITOR = set(range(8, 24))
REPS = {8: 3, 4: 2, 22: 3}                      # timed repeats per budget (short form at 4 cores)


class CPULog(threading.Thread):
    """per-logical-CPU utilisation (mean over the run) and whatever frequency data the VM exposes"""
    def __init__(self):
        super().__init__(daemon=True); self.halt = threading.Event(); self.n = 0; self.sum = [0.0] * psutil.cpu_count()
    def run(self):
        psutil.cpu_percent(percpu=True)
        while not self.halt.wait(2.0):
            for i, v in enumerate(psutil.cpu_percent(percpu=True)): self.sum[i] += v
            self.n += 1
    def result(self):
        self.halt.set(); self.join()
        try: f = [x.current for x in psutil.cpu_freq(percpu=True)]
        except Exception: f = None
        return dict(cpu_util_pct=[round(v / max(1, self.n), 1) for v in self.sum], cpu_freq_mhz_end=f)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--smoke", action="store_true"); ap.add_argument("--out", default=os.environ.get("JOB_OUT"))
    o = ap.parse_args(); assert o.out, "no output directory"; os.makedirs(o.out + "/arm_logs", exist_ok=True); own = os.path.basename(o.out.rstrip("/"))
    assert psutil.cpu_count() == 24 and os.sched_getaffinity(0) == set(range(24)), "expected all 24 logical CPUs at start"
    cfg = json.load(open(os.path.join(X11, "step0_config.json")))
    for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[k] = "1"      # as exp-011; thread counts are passed explicitly
    os.environ.setdefault("NVCC", "nvcc"); os.environ["CUDA_SMARTS_NATIVE"] = "1"; os.environ["PYTHONWARNINGS"] = "ignore"
    corpus = "edge" if o.smoke else "chembl"
    files = ["data/exp010/corpus/edge.smi"] if o.smoke else sorted(glob.glob("data/exp010/corpus/chembl_*.smi")); assert files and all(map(os.path.exists, files)), files
    x0 = json.load(open(X0 % corpus)); ref = {w: x0[w] for w in W[:3]}; ref["u1155"] = json.load(open(M0REF % corpus))["u1155"]
    if not o.smoke:
        if H.other_jobs(own): sys.exit("not quiet: other jobs %s" % H.other_jobs(own))
    os.sched_setaffinity(0, MONITOR)             # threads and child processes started from here inherit it; arms are re-pinned by taskset
    clocks = subprocess.Popen(["nvidia-smi", "--query-gpu=timestamp,clocks.sm,clocks.mem,power.draw,temperature.gpu,utilization.gpu,memory.used", "--format=csv", "-lms", "1000"], stdout=open(o.out + "/gpu_clocks.csv", "w"))
    noisy = []; stop = threading.Event()
    def load_log():
        while True:
            q = H.other_jobs(own)
            if q: noisy.append((time.time(), q))
            with open(o.out + "/load.log", "a") as f: f.write("%s | %s%s\n" % (time.strftime("%F %T"), subprocess.run(["uptime"], capture_output=True, text=True).stdout, H.jobs_text()))
            if stop.wait(300): return
    threading.Thread(target=load_log, daemon=True).start()
    rows = []; bad = []

    inputs = {w: files for w in W}
    if o.smoke:       # edge100k holds invalid SMILES: adapters that raise on them get the valid lines only (as gate G0, whose X0 edge references these are)
        sys.path[:0] = ["python", os.path.join(HERE, "..", "exp-010"), X11]
        from rdkit import Chem, rdBase
        import native_adapters as NA
        for w in W:
            if NA.get(w).invalid == "raise":
                with rdBase.BlockLogs():
                    keep = [l for l in open(files[0]) if Chem.MolFromSmiles(l.split()[0]) is not None]
                p = os.path.join(o.out, "edge_valid_%s.smi" % w); open(p, "w").writelines(keep); inputs[w] = [p]

    def one(w, arm, c, rep):
        mask = "0-23" if c == 22 else "0-%d" % (c - 1)
        a = types.SimpleNamespace(prefix=["taskset", "-c", mask], tag="_c%d" % c, tasks=cfg["tasks"], native_tasks=cfg["native_tasks"], threads=c, procs=c,
                                  cpu_arms=cfg["cpu_arms"], p_procs={}, calls=1, l_batch=cfg["l_batch"])
        log = CPULog(); log.start()
        row = H.run_arm(a, o.out, w, arm, rep, ["--files"] + inputs[w], []); row.update(log.result()); row.update(budget=c, mask=mask, t_start=row["t_end"] - row["proc_wall_s"])   # t_start..t_end selects the GPU log samples
        if row["exit"] == 0:
            d = row["calls"][0]["digests"]; row["digest_ok"] = d == ref[w]; row["digest_chunks_equal"] = sum(x == y for x, y in zip(d, ref[w]))
            assert row["info"]["packer"] == "native" and row["procs"] == c and row["info"]["threads"] == c, (row["info"], row["procs"])
        if row["exit"] != 0 or not row.get("digest_ok") or row["low_memory_abort"]: bad.append((w, arm, c, rep, row["exit"]))
        rows.append(row)
        with open(o.out + "/runs.jsonl", "a") as f: f.write(json.dumps(row) + "\n")
        print("c=%-2d rep %d %-6s %-6s exit %d wall %.1f s cpu %.0f s rss %.1f GB digest_ok %s" % (c, rep, w, arm, row["exit"], row.get("wall_s", -1), row["cpu_s"], row["peak_rss_gb"], row.get("digest_ok")), flush=True)
        if row["low_memory_abort"]:
            stop.set(); clocks.terminate(); sys.exit("SESSION FAILED: available memory below the limit in %s %s c=%d rep %d" % (w, arm, c, rep))

    def block(rep, budgets_of):
        """one repeat: workload-major, budgets and arms interleaved, order alternating with the repeat number"""
        for w in W:
            bs = budgets_of(w)
            for c in (bs if rep % 2 else bs[::-1]):
                for arm in (ARMS if rep % 2 else ARMS[::-1]):
                    one(w, arm, c, rep)

    extra = []
    if o.smoke:
        for w in W:
            for arm in ARMS: one(w, arm, 4, 0)
    else:
        block(0, lambda w: [8, 22] if w == "u1155" else [8])            # warm-ups: every (workload, arm) at 8; the 22-core link has its own
        for rep in range(1, 4):
            block(rep, lambda w: [c for c in ((8, 4, 22) if w == "u1155" else (8, 4)) if rep <= REPS[c]])
        for w in W:                                                      # the > 6% rule per workload and budget (needs 3 repeats: not at 4 cores)
            for c in (8, 22):
                t = {(r["arm"], r["rep"]): r.get("wall_s") for r in rows if r["workload"] == w and r["budget"] == c and r["rep"] and r["exit"] == 0}
                q = [t[("CE_new", i)] / t[("G_new", i)] for i in (1, 2, 3) if ("CE_new", i) in t and ("G_new", i) in t]
                if len(q) >= 3 and max(abs(v / statistics.median(q) - 1) for v in q) > 0.06: extra.append((w, c))
        if extra: print("> 6%% rule: extra repeats for %s" % extra, flush=True)
        for rep in (4, 5):
            for w, c in extra:
                for arm in (ARMS if rep % 2 else ARMS[::-1]): one(w, arm, c, rep)
    stop.set(); clocks.terminate()
    json.dump(dict(session="exp-016" + ("-smoke" if o.smoke else ""), corpus=corpus, reps=REPS, extra_reps=extra, failed=bad, quiet=not noisy, noisy=noisy, reference=ref), open(o.out + "/session.json", "w"))
    print("session done: %d runs, failed/mismatch %d, quiet %s" % (len(rows), len(bad), not noisy))
    sys.exit(1 if bad else 0)


if __name__ == "__main__": main()
