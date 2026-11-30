"""exp-012 v2 tables from a job directory. usage: analyze.py <job dir> [--needs-extra]
Marginal wall per pattern set: policies (T(10) - T(1)) / 9; matrix: median of calls 2 and 3 of a process. R_PL = CEw / Gw, medians of the timed repeats (rep >= 1)."""
import collections, json, os, statistics as st, sys

d = sys.argv[1]
R = [json.loads(l) for l in open(os.path.join(d, "runs.jsonl"))]
MEM = [json.loads(l) for l in open(os.path.join(d, "memory.jsonl"))]
P = collections.defaultdict(list)
for r in R:
    P[(r["set"] if r["set"] in ("M1155", "K7605") else "policies", r["arm"], r["rep"])].append(r)


def marginal(w, rows):
    if w == "policies":
        T = {r["set"]: r["t_since_start_s"] for r in rows}; assert len(T) == 10
        return (T["pol10"] - T["pol1"]) / 9
    c = {r["call"]: r["wall_s"] for r in rows}; return st.median([c[1], c[2]])


M = {k: marginal(k[0], v) for k, v in P.items() if k[2] >= 1}
W = sorted({k[0] for k in M})
ratios = {w: {rep: M[(w, "CEw", rep)] / M[(w, "Gw", rep)] for (x, a, rep) in M if x == w and a == "Gw"} for w in W}
if "--needs-extra" in sys.argv:
    print("yes" if any(abs(v / st.median(r.values()) - 1) > 0.06 for r in ratios.values() for v in r.values()) else "no"); sys.exit(0)


def s(x):
    return dict(per_rep=x, median=st.median(x), min=min(x), max=max(x), mean=st.mean(x), std=st.stdev(x) if len(x) > 1 else 0.0)


out = {}
for w in W:
    reps = sorted(ratios[w]); o = {}
    for a in ("Gw", "CEw"):
        rows = [P[(w, a, rep)] for rep in reps]
        mm = [m for m in MEM if m["arm"] == a and m["set"] == w and m["rep"] >= 1]
        o[a] = dict(marginal_s=s([M[(w, a, rep)] for rep in reps]), peak_rss_gb=max(m["peak_rss_gb"] for m in mm), peak_pss_gb=max(m["peak_pss_gb"] for m in mm))
        if w == "policies":
            for k in (1, 3, 10):
                o[a]["T%d_s" % k] = s([next(r["t_since_start_s"] for r in v if r["set"] == "pol%d" % k) for v in rows])
            marg = [r for v in rows for r in v if r["set"] != "pol1"]
        else:
            o[a]["T1_s"] = s([next(r["t_since_start_s"] for r in v if r["call"] == 0) for v in rows])
            marg = [r for v in rows for r in v if r["call"] > 0]
        stages = collections.Counter()
        for r in marg:
            stages.update(r["stages_s"])
        total = sum(r["wall_s"] for r in marg)
        o[a]["fallback_share"] = sum(stages[k] for k in ("fallback_wait", "fallback_submit", "escape_group")) / total
        o[a]["stage_share"] = {k: v / total for k, v in sorted(stages.items(), key=lambda x: -x[1])}
        o[a]["gpu_busy_share"] = sum(r["stats"].get("gpu_busy_s", 0) for r in marg) / total
        o[a]["fallback_worker_s_per_set"] = sum(r["stats"].get("rdkit_s", 0) for r in marg) / len(marg)
    o["R_PL"] = o["CEw"]["marginal_s"]["median"] / o["Gw"]["marginal_s"]["median"]
    o["ratio_per_rep"] = s([ratios[w][r] for r in reps])
    out[w] = o
if "policies" in out:
    g = out["policies"]["Gw"]["marginal_s"]["median"]
    out["bridge"] = dict(gw_marginal_s=g, x2_range_s=[37.6, 39.0], within_6pct=37.6 * 0.94 <= g <= 39.0 * 1.06)
json.dump(out, open(os.path.join(d, "analysis.json"), "w"), indent=1)
for w in W:
    o = out[w]; print(w, "R_PL %.3f" % o["R_PL"], "per rep", [round(x, 3) for x in o["ratio_per_rep"]["per_rep"]])
    for a in ("Gw", "CEw"):
        print("  ", a, "marginal %.2f s" % o[a]["marginal_s"]["median"], "fallback share %.3f" % o[a]["fallback_share"], {k: round(v, 3) for k, v in o[a]["stage_share"].items() if v > 0.02})
if "bridge" in out:
    print("bridge", out["bridge"])
