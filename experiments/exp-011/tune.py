#!/usr/bin/env python
"""exp-011: the task-size rule of the native path (threads x tasks per chunk), chosen on the seed-1 100k sample (perm1_100k) by our own
throughput only: fresh process per run (harness_arm.py), arms G_new and CE_new, no baseline is run. Choice: the pair with the smallest
geometric mean, over workloads and both arms, of wall / (smallest wall of that workload and arm). One job: --gpus 1 --cpus 22, quiet.
usage: tune.py [--threads 16,19,22] [--tasks 4,8,16,32] [--reps 2] (1 warm-up + reps) [--workloads ...] [--wait-policy default,passive]"""
import argparse, json, math, os, statistics, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
F = "data/exp010/corpus/perm1_100k.smi"


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--threads", default="16,19,22"); ap.add_argument("--tasks", default="4,8,16,32"); ap.add_argument("--reps", type=int, default=2)
    ap.add_argument("--workloads", default="w1a,w1b,w2,u1155"); ap.add_argument("--arms", default="G_new,CE_new"); ap.add_argument("--out", default=os.environ.get("JOB_OUT"))
    a = ap.parse_args(); out = a.out; os.makedirs(out + "/arm_logs", exist_ok=True)
    cfg = json.load(open(os.path.join(HERE, "step0_config.json")))
    env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", CUDA_SMARTS_NATIVE="1", PYTHONWARNINGS="ignore")   # as harness_session.py
    env.setdefault("NVCC", "nvcc")
    grid = [(int(t), int(k)) for t in a.threads.split(",") for k in a.tasks.split(",")]
    rows = []; digest = {}
    for rep in range(a.reps + 1):                        # rep 0: warm-up
        for w in a.workloads.split(","):
            for arm in a.arms.split(","):
                for th, k in grid[rep % len(grid):] + grid[:rep % len(grid)]:
                    jf = "%s/arm_logs/%s_%s_t%d_k%d_r%d.json" % (out, w, arm, th, k, rep)
                    cmd = [sys.executable, os.path.join(HERE, "harness_arm.py"), "--workload", w, "--arm", arm, "--out", jf, "--file", F, "--threads", str(th),
                           "--native-tasks", str(k), "--cpu-arm", cfg["cpu_arms"][w]]
                    t = time.perf_counter(); p = subprocess.run(cmd, env=env, capture_output=True, text=True); wall = time.perf_counter() - t
                    if p.returncode:
                        print(p.stdout[-2000:], p.stderr[-2000:]); sys.exit("run failed: %s" % cmd)
                    r = json.load(open(jf)); c = r["calls"][0]
                    assert digest.setdefault(w, c["digests"]) == c["digests"], ("digests differ", w, arm, th, k)
                    row = dict(workload=w, arm=arm, threads=th, tasks=k, rep=rep, wall_s=wall - c["digest_s"], stream_s=c["wall_s"] - c["digest_s"], stats=c["stats"])
                    c.pop("timeline", None); json.dump(r, open(jf, "w"))
                    rows.append(row); open(out + "/tune.jsonl", "a").write(json.dumps(row) + "\n")
                    print("rep %d %-11s %-6s threads %2d tasks %2d wall %.2f s (stream %.2f)" % (rep, w, arm, th, k, row["wall_s"], row["stream_s"]), flush=True)
    med = {}
    for r in rows:
        if r["rep"]:
            med.setdefault((r["workload"], r["arm"], r["threads"], r["tasks"]), []).append(r["wall_s"])
    med = {k: statistics.median(v) for k, v in med.items()}
    best = {}
    for (w, arm, th, k), v in med.items():
        best[(w, arm)] = min(best.get((w, arm), v), v)
    score = {g: math.exp(statistics.mean(math.log(med[(w, arm) + g] / b) for (w, arm), b in best.items())) for g in grid}
    chosen = min(score, key=score.get)
    res = dict(chosen=dict(threads=chosen[0], tasks=chosen[1]), score={"t%d_k%d" % g: round(v, 4) for g, v in sorted(score.items(), key=lambda x: x[1])},
               median_wall_s={"%s|%s|t%d_k%d" % k: round(v, 3) for k, v in sorted(med.items())})
    json.dump(res, open(out + "/tune.json", "w"), indent=1); print(json.dumps(res["chosen"]), json.dumps(res["score"]))


if __name__ == "__main__": main()
