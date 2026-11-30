#!/usr/bin/env python
"""exp-010: the CPU baseline of a workload = the arm (L or P) with the smaller median wall over the timed, digest-correct runs of the given X1 session
output directories. usage: pick_baseline.py <workload> <X1 job dir> [...]  -> prints L or P"""
import json, statistics, sys
w = sys.argv[1]; t = {}
for d in sys.argv[2:]:
    for l in open(d + "/runs.jsonl"):
        r = json.loads(l)
        if r["workload"] == w and r["arm"] in ("L", "P") and not r["warmup"] and r["exit"] == 0 and r.get("digest_ok"): t.setdefault(r["arm"], []).append(r["wall_s"])
assert set(t) == {"L", "P"}, "workload %s: timed runs of both L and P needed, got %s" % (w, sorted(t))
med = {a: statistics.median(v) for a, v in t.items()}
print("baseline", w, {a: (round(med[a], 1), len(t[a])) for a in med}, file=sys.stderr)
print(min(med, key=med.get))
