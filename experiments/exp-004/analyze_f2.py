"""F2 analysis: H5 ratios (R3 same-session / cpu arm), C1-on-CPU ratios (sharing, trie, filter) with 95% bootstrap CIs, thread scaling. -> research/results/exp-004/cpu/metrics_f2.json"""
import json, sys, collections, numpy as np
sys.path.insert(0, "experiments/exp-003"); from analysis import ratio_ci
F2 = [json.loads(l) for l in open("research/results/exp-004/cpu_F2/runs.jsonl")]
R3 = [json.loads(l) for l in open("research/results/exp-001/runs.jsonl")]; R3 = [r for r in R3 if r.get("tag") == "exp004_f2_session" and not r["warmup"]]
r3 = [r["wall_s"] for r in R3]; g = collections.defaultdict(list); e = collections.defaultdict(list); tail = collections.defaultdict(list)
for r in F2:
    if r["warmup"]: continue
    k = (r["tag"], r["arm"], r["threads"]); g[k].append(r["total_wall_s"]); e[k].append(r["engine_s"]); tail[k].append(r["fallback_tail_s"])
med = lambda v: float(np.median(v)); out = dict(R3_100k_session=dict(n=len(r3), median=med(r3), walls=r3))
tab = {f"{k[0]}|{k[1]}|{k[2]}": dict(n=len(v), median=med(v), sd=float(np.std(v, ddof=1)) if len(v) > 1 else None, engine_median=med(e[k]), tail_median=med(tail[k])) for k, v in g.items()}; out["timings"] = tab
def ratio(a, b): est, ci = ratio_ci(a, b); return dict(ratio=est, ci95=ci)
K = lambda arm, tag="F2_100k", t=22: g[(tag, arm, t)]
out["H5_100k"] = {a: ratio(r3, K(a)) for a in ("cpu-d2", "cpu-c2", "cpu-b2", "cpu-a")}
out["H5_100k"]["R3_over_d2_target_<=14.5s"] = dict(d2_median_s=med(K("cpu-d2")), threshold_s=14.5, pass_=med(K("cpu-d2")) <= 14.5)
out["H5_full_point"] = {a: dict(R3_full_946_5_s=946.5, wall_s=med(g[("F2_full", a, 22)]), ratio=946.5 / med(g[("F2_full", a, 22)])) for a in ("cpu-d2", "cpu-c2", "cpu-b2") if ("F2_full", a, 22) in g}
c1 = {}
for name, (num, den, tag) in dict(sharing_100k=("cpu-a", "cpu-b2", "F2_100k"), trie_100k=("cpu-c2", "cpu-d2", "F2_100k"), filter_100k=("cpu-b2", "cpu-c2", "F2_100k"), d2_filter_100k=("cpu-d2-nofilter", "cpu-d2", "F2_100k"),
                                  trie_full=("cpu-c2", "cpu-d2", "F2_full"), filter_full=("cpu-b2", "cpu-c2", "F2_full"), d2_filter_full=("cpu-d2-nofilter", "cpu-d2", "F2_full")).items():
    c1[name] = ratio(g[(tag, num, 22)], g[(tag, den, 22)])
    if name.startswith(("sharing", "trie", "filter")): c1[name]["pays_CI_lower>=1.2"] = bool(c1[name]["ci95"][0] >= 1.2)
c1["sharing_full_point_cpu-a_1rep"] = dict(ratio=med(g[("F2_full_cpua", "cpu-a", 22)]) / med(g[("F2_full", "cpu-b2", 22)]), note="cpu-a full: 1 timed repetition")
# engine-only (excluding the RDKit tail for >256-atom molecules)
c1["sharing_100k_engine_only"] = ratio(e[("F2_100k", "cpu-a", 22)], e[("F2_100k", "cpu-b2", 22)]); out["C1_cpu"] = c1
out["scaling_cpu-d2_100k"] = {t: dict(median=med(g[("F2_scaling", "cpu-d2", t)]) if ("F2_scaling", "cpu-d2", t) in g else med(g[("F2_100k", "cpu-d2", t)])) for t in (1, 4, 16, 22)}
json.dump(out, open("research/results/exp-004/cpu/metrics_f2.json", "w"), indent=1); print(json.dumps({k: out[k] for k in ("H5_100k", "C1_cpu", "scaling_cpu-d2_100k")}, indent=1)[:3500])
