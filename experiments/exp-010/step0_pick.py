#!/usr/bin/env python
"""exp-010 Step 0.6: reads the tuning job's runs.jsonl, prints the tables, writes experiments/exp-010/step0_config.json. Rules (fixed before the job):
tasks = the k in {4,8,16} with the smallest sum over workloads of the median G wall; p_procs[w] = workers of arm P with the smallest median wall (per workload; warm = that of w1b);
l_batch = batch_size with the smallest arm-L wall.  usage: step0_pick.py <job output dir>"""
import collections, json, statistics, sys
rows = [json.loads(l) for l in open(sys.argv[1] + "/runs.jsonl")]
assert all(r["exit"] == 0 for r in rows), [(r["tag"], r["workload"]) for r in rows if r["exit"]]
W = collections.defaultdict(list)
for r in rows: W[(r["tag"].rsplit("_i", 1)[0], r["workload"], r["arm"])].append(r["wall_s"])
med = {k: statistics.median(v) for k, v in W.items()}
for k in sorted(med): print("%-16s %-12s %-3s median %.1f s  (n=%d, %.1f-%.1f)" % (k + (med[k], len(W[k]), min(W[k]), max(W[k]))))
tasks = {k: sum(v for (t, w, a), v in med.items() if t == "_tasks%d" % k) for k in (4, 8, 16)}
p = {}
for w in ("w1a", "w1b", "w1b_default", "w2", "nc"): p[w] = min((16, 19, 22), key=lambda n: med[("_p%d" % n, w, "P")])
p["warm"] = p["w1b"]
lb = {b: med[("_lbatch%d" % b, "w1a", "L")] for b in (100, 200, 500, 1000, 2000)}
c = dict(tasks=min(tasks, key=tasks.get), l_batch=min(lb, key=lb.get), p_procs=p, job=sys.argv[1].rstrip("/").split("/")[-1],
         tasks_sum_s={str(k): round(v, 1) for k, v in tasks.items()}, l_batch_wall_s={str(k): round(v, 1) for k, v in lb.items()},
         l_default_4k_wall_s=round(med[("_ldefault4k", "w1a", "L")], 1))
print(json.dumps(c, indent=1)); json.dump(c, open("experiments/exp-010/step0_config.json", "w"), indent=1)
