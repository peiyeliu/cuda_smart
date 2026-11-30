"""Aggregate E3 batch reports -> research/results/exp-004/fuzz/summary.json (+ per-reason unsupported table)."""
import json, glob, re, collections
R = sorted(glob.glob("research/results/exp-004/fuzz/reports/batch_*.json")); tot = collections.Counter(); arms = collections.defaultdict(collections.Counter); un = collections.Counter(); ex = []
for f in R:
    d = json.load(open(f)); tot["batches"] += 1; tot["patterns"] += d["n_patterns"]; tot["supported"] += d["n_supported"]; tot["gt_pairs"] += d["gt_pairs"]; tot["gt_patterns_with_hit"] += d["gt_patterns_with_hit"]
    for r, n in d["unsupported"].items(): un[re.sub(r"\d+", "N", r.replace("\n", " "))[:70]] += n
    for a, v in d["arms"].items():
        for k in ("FP", "FN", "escapes", "patterns_with_disagreement"): arms[a][k] += v[k]
        ex += [[d["batch"], a] + e for e in v["examples"]]
n_edge = 100000
out = dict(totals=dict(tot), pairs_checked_supported=int(tot["supported"]) * n_edge, per_arm={a: dict(v) for a, v in arms.items()}, unsupported_by_reason=dict(un.most_common()), disagreement_examples=ex[:200])
for a, v in arms.items(): out["per_arm"][a]["rule_of_three_upper_95"] = (3.0 / out["pairs_checked_supported"]) if v["FP"] + v["FN"] == 0 else None
json.dump(out, open("research/results/exp-004/fuzz/summary.json", "w"), indent=1); print(json.dumps({k: out[k] for k in ("totals", "pairs_checked_supported", "per_arm")}, indent=1)); print(dict(list(un.most_common())[:8]))
