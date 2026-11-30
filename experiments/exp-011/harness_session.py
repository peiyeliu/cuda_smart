#!/usr/bin/env python
"""exp-011: one interleaved timing session (one jobrunner job): exp-010's harness_session.py (same sampler, quiet checks, rep-major order,
6% rule) with the arms of exp-011/harness_arm.py. Writes $JOB_OUT/{runs.jsonl, timeline.jsonl, gpu_clocks*.csv, load*.log,
session*.json, arm_logs/}. headline wall_s = process wall - digest time. Every timed repeat's digests must equal the reference
(--ref JSON {workload: [digest per chunk]}; without it the first arm that returns digests is the reference of the session).
> 6% rule: if any per-rep ratio X / G_new moves more than 6% from its median, 2 more repeats of that workload (once)."""
import argparse, glob, json, os, re, statistics, subprocess, sys, threading, time
import psutil

HERE = os.path.dirname(os.path.abspath(__file__))
JOB = re.compile(r"exp-\d{3}-\d{8}-\d{6}-[a-z0-9]{4}")

def jobs_text():
    return subprocess.run(["jobrunner", "jobs"], capture_output=True, text=True).stdout

def other_jobs(own):
    return sorted({j for l in jobs_text().splitlines() if "[running" in l for j in JOB.findall(l)[:1]} - {own})   # queued jobs do not disturb

MIN_AVAILABLE = 2 * 2**30      # clarification C2 item 8: below this the arm and the session are aborted (failed), instead of swapping


class Sampler(threading.Thread):
    """CPU seconds, resident memory (sum of RSS; sum of PSS every 4th sample) and busy cores of a process tree"""
    def __init__(self, pid):
        super().__init__(daemon=True); self.pid = pid; self.cpu = {}; self.rss = 0; self.pss = 0; self.halt = threading.Event()
        self.min_available = None; self.low_memory = False
    def run(self):
        k = 0
        while not self.halt.is_set():
            try: root = psutil.Process(self.pid); procs = [root] + root.children(recursive=True)
            except psutil.Error: break
            av = psutil.virtual_memory().available; self.min_available = min(av, self.min_available or av)
            if av < MIN_AVAILABLE:
                self.low_memory = True
                for p in procs[::-1]:      # children first, the arm process last
                    try: p.kill()
                    except psutil.Error: pass
                break
            rss = pss = 0
            for p in procs:
                try:
                    # keyed by pid only: create_time drifts on WSL2, which double-counted processes (X3)
                    t = p.cpu_times(); self.cpu[p.pid] = max(self.cpu.get(p.pid, 0.0), t.user + t.system); rss += p.memory_info().rss
                    if k % 4 == 0:
                        with open("/proc/%d/smaps_rollup" % p.pid) as f: pss += next(int(l.split()[1]) * 1024 for l in f if l.startswith("Pss:"))
                except (psutil.Error, OSError, StopIteration): pass
            self.rss = max(self.rss, rss); self.pss = max(self.pss, pss); k += 1; self.halt.wait(0.5)

def run_bridge(a, out, workload, rep):
    """M0 arm B: the unchanged exp-007 c2_pipeline.py (d2, 16 pack workers) in this environment, one repeat per call. Input: pickled binary molecules (not
    SMILES); wall_s = its own total_wall_s (the exp-007 quantity, job 4b2w). Warm-up: exactness against the archived ground truth; every call saves the hit
    list and its digest must equal the warm-up's."""
    import hashlib
    import numpy as np
    d = os.path.join(out, "arm_logs", "bridge_r%d%s" % (rep, a.tag)); log = d + ".log"
    cmd = [sys.executable, os.path.join(HERE, "..", "exp-007", "c2_pipeline.py"), "--packed", "data/chembl36/packed256", "--label", "C2_full", "--reps", "0+1", "--lazy",
           "--e2e", "data/chembl36/chunks", "--coo", "--blobs", "data/chembl36/blobs", "--perm", "cost", "--pack-procs", "16", "--procs", "16", "--t4", "d2~16:1000:8",
           "--save-hits", os.path.join(d, "hits"), "--out", d] + ([] if rep == 0 else ["--no-compare"])
    os.makedirs(d, exist_ok=True)
    with open(log, "w") as f:
        t0 = time.perf_counter(); p = subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT); s = Sampler(p.pid); s.start()
        _, status, ru = os.wait4(p.pid, 0); wall = time.perf_counter() - t0; p.returncode = os.waitstatus_to_exitcode(status)
    s.halt.set(); s.join()
    row = dict(workload=workload, arm="B", rep=rep, warmup=rep == 0, exit=p.returncode, proc_wall_s=wall, tag=a.tag,
               cpu_s=max(sum(s.cpu.values()), ru.ru_utime + ru.ru_stime), peak_rss_gb=s.rss / 2**30, peak_pss_gb=s.pss / 2**30, t_end=time.time(),
               min_available_gb=s.min_available / 2**30 if s.min_available else None, low_memory_abort=s.low_memory)
    if p.returncode == 0:
        r = json.loads(open(os.path.join(d, "runs.jsonl")).readlines()[-1]); row["bridge"] = r; row["wall_s"] = r["total_wall_s"]; row["gpu_idle_frac"] = r["gpu_idle_frac"]
        h = np.load(os.path.join(d, "hits_d2.npz")); dg = hashlib.sha256(h["row"].astype(np.int64).tobytes() + h["col"].astype(np.int64).tobytes()).hexdigest()
        os.remove(os.path.join(d, "hits_d2.npz")); row["calls"] = [dict(digests=[dg])]
        if rep == 0:
            row["exactness"] = r.get("exactness")
    else:
        print(open(log).read()[-3000:], flush=True)
    return row

def run_arm(a, out, workload, arm, rep, inputs, extra):
    tag = "%s_%s_r%d%s" % (workload, arm, rep, a.tag); jf = os.path.join(out, "arm_logs", tag + ".json"); log = os.path.join(out, "arm_logs", tag + ".log")
    cmd = list(getattr(a, "prefix", [])) + [sys.executable, os.path.join(HERE, "harness_arm.py"), "--workload", workload, "--arm", arm, "--out", jf, "--tasks", str(a.tasks),
           "--native-tasks", str(a.native_tasks), "--threads", str(a.threads), "--cpu-arm", a.cpu_arms.get(workload, "cpu-c2"),
           "--procs", str(a.p_procs.get(workload, a.procs) if arm in ("P", "P-ee") else a.procs), "--calls", str(a.calls), "--l-batch", str(a.l_batch)] + inputs + extra
    with open(log, "w") as f:
        t0 = time.perf_counter(); p = subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT); s = Sampler(p.pid); s.start()
        _, status, ru = os.wait4(p.pid, 0); wall = time.perf_counter() - t0; p.returncode = os.waitstatus_to_exitcode(status)
    s.halt.set(); s.join()
    row = dict(workload=workload, arm=arm, rep=rep, warmup=rep == 0, exit=p.returncode, proc_wall_s=wall, tag=a.tag,
               cpu_s=max(sum(s.cpu.values()), ru.ru_utime + ru.ru_stime), peak_rss_gb=s.rss / 2**30, peak_pss_gb=s.pss / 2**30, t_end=time.time(),
               min_available_gb=s.min_available / 2**30 if s.min_available else None, low_memory_abort=s.low_memory)
    if p.returncode == 0:
        r = json.load(open(jf)); row.update(r); row["digest_s_total"] = sum(c["digest_s"] for c in r["calls"])
        # fresh-process wall: process wall minus the later in-process calls (X3) and minus the digest time of the first call; "in_process_wall_s" = last call without its digest
        later = sum(c["wall_s"] for c in r["calls"][1:])
        row["wall_s"] = wall - later - r["calls"][0]["digest_s"]; row["cores_used"] = row["cpu_s"] / wall
        row["in_process_wall_s"] = r["calls"][-1]["wall_s"] - r["calls"][-1]["digest_s"] if len(r["calls"]) > 1 else None
        st = r["calls"][0].get("stats")
        if st: row["gpu_idle_frac"] = 1 - st["gpu_busy_s"] / r["calls"][0]["wall_s"] if arm.startswith("G") else None
        with open(os.path.join(out, "timeline%s.jsonl" % a.tag), "a") as tl:       # per-chunk timeline of every run of our arms
            for call, c in enumerate(row["calls"]):
                ev = c.pop("timeline", None)
                if ev is not None: tl.write(json.dumps(dict(workload=workload, arm=arm, rep=rep, call=call, warmup=rep == 0, t_mono=c["t_mono"], events=ev)) + "\n")
    else:
        print(open(log).read()[-3000:], flush=True)
    return row

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--session", required=True); ap.add_argument("--workloads", required=True); ap.add_argument("--arms", required=True)
    ap.add_argument("--files", help="glob of .smi chunk files"); ap.add_argument("--file"); ap.add_argument("--first", type=int, default=0)
    ap.add_argument("--reps", type=int, default=3); ap.add_argument("--warmup", type=int, default=1); ap.add_argument("--max-reps", type=int, default=5)
    ap.add_argument("--procs", type=int, default=22); ap.add_argument("--p-procs", default="", help="w:n,... workers of arm P per workload (Step 0)")
    ap.add_argument("--tasks", type=int, default=16); ap.add_argument("--calls", type=int, default=1); ap.add_argument("--ref"); ap.add_argument("--tag", default="")
    ap.add_argument("--l-batch", type=int, default=0, help="medchem batch_size for arm L of w1a (exp-010 Step 0)")
    ap.add_argument("--native-tasks", type=int, default=16); ap.add_argument("--threads", type=int, default=22); ap.add_argument("--cpu-arms", default="", help="w:cpu-c2,... CPU engine variant per workload")
    ap.add_argument("--skip", default="", help="workload:arm,... combinations that do not exist"); ap.add_argument("--no-quiet-check", action="store_true"); ap.add_argument("--no-extra-reps", action="store_true")
    ap.add_argument("--config", help="settings (experiments/exp-011/step0_config.json): tasks, p_procs, l_batch (as exp-010), native_tasks, threads, cpu_arms")
    ap.add_argument("--out", default=os.environ.get("JOB_OUT"))
    a = ap.parse_args(); assert a.out, "no output directory"
    a.p_procs = {k: int(v) for k, v in (x.split(":") for x in a.p_procs.split(",") if x)}
    a.cpu_arms = dict(x.split(":") for x in a.cpu_arms.split(",") if x)
    if a.config:
        c = json.load(open(a.config)); a.tasks = c["tasks"]; a.l_batch = c["l_batch"]; a.p_procs = c["p_procs"]
        a.native_tasks = c["native_tasks"]; a.threads = c["threads"]; a.cpu_arms = c["cpu_arms"]
    out = a.out; os.makedirs(out + "/arm_logs", exist_ok=True); own = os.path.basename(out.rstrip("/"))
    if not a.no_quiet_check and other_jobs(own): sys.exit("not quiet: other jobs %s" % other_jobs(own))
    for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[k] = "1"
    os.environ.setdefault("NVCC", "nvcc"); os.environ["CUDA_SMARTS_NATIVE"] = "1"; os.environ["PYTHONWARNINGS"] = "ignore"
    inputs = (["--files"] + sorted(glob.glob(a.files))) if a.files else (["--file", a.file] + (["--first", str(a.first)] if a.first else []))
    assert len(inputs) > 1
    clocks = subprocess.Popen(["nvidia-smi", "--query-gpu=timestamp,clocks.sm,clocks.mem,power.draw,temperature.gpu,utilization.gpu,memory.used", "--format=csv", "-l", "5"], stdout=open(out + "/gpu_clocks%s.csv" % a.tag, "w"))
    noisy = []; stop = threading.Event()
    def load_log():
        while True:
            o = other_jobs(own)
            if o: noisy.append((time.time(), o))
            with open(out + "/load%s.log" % a.tag, "a") as f: f.write("%s | %s%s\n" % (time.strftime("%F %T"), subprocess.run(["uptime"], capture_output=True, text=True).stdout, jobs_text()))
            if stop.wait(300): return
    th = threading.Thread(target=load_log, daemon=True); th.start()
    workloads = a.workloads.split(","); arms = a.arms.split(","); skip = {tuple(x.split(":")) for x in a.skip.split(",") if x}
    ref = json.load(open(a.ref)) if a.ref else {}; rows = []; bad = []
    bridge_ref = []
    def one(w, arm, rep):
        row = run_bridge(a, out, w, rep) if arm == "B" else run_arm(a, out, w, arm, rep, inputs, [])
        if arm == "B" and row["exit"] == 0:
            if not bridge_ref: bridge_ref.append(row["calls"][0]["digests"])
            ex = row.get("exactness")
            row["digest_ok"] = row["calls"][0]["digests"] == bridge_ref[0] and (ex is None or (ex.get("FP") == 0 and ex.get("FN") == 0))
        elif row["exit"] == 0:
            for c in row["calls"]:
                if w not in ref: ref[w] = c["digests"]; row["is_reference"] = True
                want = ref.get(w)
                row["digest_ok"] = row.get("digest_ok", True) and c["digests"] == want
                row["digest_chunks_equal"] = sum(x == y for x, y in zip(c["digests"], want or []))
        if row["exit"] != 0 or row.get("digest_ok") is False or row["low_memory_abort"]: bad.append((w, arm, rep, row["exit"]))
        rows.append(row)
        with open(out + "/runs.jsonl", "a") as f: f.write(json.dumps(row) + "\n")
        print("%s rep %d %-12s %-5s exit %d wall %.1f s (proc %.1f) cpu %.0f s rss %.1f GB pss %.1f GB digest_ok %s" % (a.session, rep, w, arm, row["exit"], row.get("wall_s", -1), row["proc_wall_s"],
              row["cpu_s"], row["peak_rss_gb"], row["peak_pss_gb"], row.get("digest_ok")), flush=True)
        if row["low_memory_abort"]:
            stop.set(); clocks.terminate()
            sys.exit("SESSION FAILED: available memory below %.0f GB in %s %s rep %d; arm killed, session aborted" % (MIN_AVAILABLE / 2**30, w, arm, rep))
    todo = [(w, arm) for w in workloads for arm in arms if (w, arm) not in skip]
    for rep in range(1 - a.warmup, a.reps + 1):
        for w, arm in todo:
            one(w, arm, rep)
    extra = []
    for w in workloads:
        t = {(r["arm"], r["rep"]): r.get("wall_s") for r in rows if r["workload"] == w and not r["warmup"] and r["exit"] == 0}
        for x in sorted({k[0] for k in t} - {"G_new"}):
            q = [t[(x, i)] / t[("G_new", i)] for i in range(1, a.reps + 1) if (x, i) in t and ("G_new", i) in t]
            if len(q) >= 3 and max(abs(v / statistics.median(q) - 1) for v in q) > 0.06: extra.append(w); break
    if extra and not a.no_extra_reps:
        print("> 6%% rule: extra repeats for %s" % extra, flush=True)
        for rep in range(a.reps + 1, min(a.reps + 2, a.max_reps) + 1):
            for w, arm in todo:
                if w in extra: one(w, arm, rep)
    stop.set(); clocks.terminate()
    json.dump(dict(session=a.session, args={k: v for k, v in vars(a).items()}, extra_reps=extra, failed=bad, quiet=not noisy, noisy=noisy, reference=ref, reference_from="file" if a.ref else "first arm"),
              open(out + "/session%s.json" % a.tag, "w"))
    print("session %s done: %d runs, failed/mismatch %d, quiet %s" % (a.session, len(rows), len(bad), not noisy))
    sys.exit(1 if bad else 0)

if __name__ == "__main__": main()
