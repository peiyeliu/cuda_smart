"""T2 analysis: medians + bootstrap CIs of wall / GPU-loop / kernel ratios (S, T rules of plan v3) and E&R rows. usage: t2_analyze.py -> research/results/exp-005/T2/T2_summary.json"""
import json, collections, numpy as np
rng = np.random.default_rng(0); R = [json.loads(l) for l in open("research/results/exp-005/T2/runs.jsonl") if l.startswith("{")]
D = collections.defaultdict(list)
for r in R:
    if "kmode" in r and not r["warmup"]: D[(r["data"], r["kmode"])].append(r)
def v(d, a, key): 
    k = {"wall": "total_wall_s", "gpu": "gpu_loop_wall_s", "kernel": "kernel_ms"}[key]; return np.array([r[k] / (1e3 if key == "kernel" else 1) for r in D[(d, a)]])
def ratio(d, num, den, key):
    a, b = v(d, num, key), v(d, den, key); r = [np.median(rng.choice(a, len(a))) / np.median(rng.choice(b, len(b))) for _ in range(4000)]
    return [float(np.median(a) / np.median(b)), float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))]
out = {}
for d in ("T2_100k", "T2_full"):
    o = {"medians": {a: {k: float(np.median(v(d, a, k))) for k in ("wall", "gpu", "kernel")} for (dd, a) in D if dd == d}}
    pairs = dict(dedup_same_layout="b2nd/b2g", dedup_incl_layout="b2nd/b2", layout_cost="b2g/b2", precompute_a0pp="a0p/b2nd", precompute_a0_128="a0@128/b2nd", precompute_a0="a0/b2nd", d2_vs_c2="d2/c2")
    o["ratios"] = {n: {k: ratio(d, *p.split("/"), k) for k in ("wall", "gpu", "kernel")} for n, p in pairs.items()}
    ref = min(["a0", "a0@128", "a0p"], key=lambda a: np.median(v(d, a, "wall"))); o["ref"] = ref
    o["H1b_ref_over_d2"] = {k: ratio(d, ref, "d2", k) for k in ("wall", "gpu", "kernel")}
    o["b2_ref_over_b2"] = {k: ratio(d, ref, "b2", k) for k in ("wall", "gpu", "kernel")}
    o["c2_ref_over_c2"] = {k: ratio(d, ref, "c2", k) for k in ("wall", "gpu", "kernel")}
    out[d] = o; print(d, "ref", ref, "| ref/d2 wall %.2f [%.2f,%.2f] kernel %.2f" % (*o["H1b_ref_over_d2"]["wall"], o["H1b_ref_over_d2"]["kernel"][0]), "| ref/b2 %.2f ref/c2 %.2f" % (o["b2_ref_over_b2"]["wall"][0], o["c2_ref_over_c2"]["wall"][0]))
    for n, r in o["ratios"].items(): print("  ", n, "wall %.2f [%.2f,%.2f]  gpu %.2f  kernel %.2f [%.2f,%.2f]" % (*r["wall"], r["gpu"][0], *r["kernel"]))
er = {a: {k: float(np.median(v("ER", a, k))) for k in ("wall", "kernel")} for (dd, a) in D if dd == "ER"}; out["ER"] = er; print("ER", er)
json.dump(out, open("research/results/exp-005/T2/T2_summary.json", "w"), indent=1)
