"""exp-007 B: tables from runs.jsonl of a B session (median/mean wall and kernel per (label, arm+policy)); gate status; ratios. usage: analyze_B.py JOBDIR [out.json]"""
import json, sys, collections, numpy as np
W = collections.defaultdict(list); Kn = collections.defaultdict(list); gate = {}
for l in open(sys.argv[1] + "/runs.jsonl"):
    r = json.loads(l); k = (r["data"], r["kmode"])
    if r.get("warmup"):
        e = r.get("exactness", {}); gate[k] = e.get("checksum_match", e.get("FP", 0) == 0 and e.get("FN", 0) == 0); continue
    W[k].append(r["total_wall_s"]); Kn[k].append(r["kernel_ms"] / 1000)
out = {}
for k in sorted(W):
    out["%s|%s" % k] = dict(wall_mean=float(np.mean(W[k])), wall_med=float(np.median(W[k])), wall_sd=float(np.std(W[k], ddof=1)) if len(W[k]) > 1 else 0, kernel_mean=float(np.mean(Kn[k])), kernel_med=float(np.median(Kn[k])), n=len(W[k]), gate_ok=bool(gate.get(k)))
    print(k, "wall med %.3f mean %.3f ± %.3f | kernel med %.3f | gate %s | n=%d" % (np.median(W[k]), np.mean(W[k]), out["%s|%s" % k]["wall_sd"], np.median(Kn[k]), gate.get(k), len(W[k])))
if len(sys.argv) > 2: json.dump(out, open(sys.argv[2], "w"), indent=1)
