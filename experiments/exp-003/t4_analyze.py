"""T4 analysis: medians per arm, exactness (rep 0), escapes + GPU-answered fraction, bootstrap 95% CI of wall ratios. usage: t4_analyze.py runs.jsonl OUT.json"""
import sys, json, collections, numpy as np
rows = [json.loads(l) for l in open(sys.argv[1])]; rng = np.random.default_rng(0)
NM = {"seed0_100k_T4": (100000, 129), "full_T4": (2851501, 3299)}
def boot(a, b, n=4000):
    a, b = np.array(a), np.array(b); r = [np.median(rng.choice(a, len(a))) / np.median(rng.choice(b, len(b))) for _ in range(n)]
    return float(np.median(a) / np.median(b)), float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))
out = {}
for data in ("seed0_100k_T4", "full_T4"):
    R = [r for r in rows if r["data"] == data]
    if not R: continue
    D = collections.defaultdict(list)
    for r in R: D[r["kmode"]].append(r)
    nm, cpu = NM[data]; res = {}
    for arm, v in D.items():
        t = [r for r in v if not r["warmup"]]; e = [r for r in v if r["warmup"]][0].get("exactness", {}); esc = t[0]["n_escapes"]
        res[arm] = dict(budget=v[0]["budget"], warps=v[0]["warps"], n_timed=len(t), wall_s=[float(np.median([r["total_wall_s"] for r in t])), float(np.std([r["total_wall_s"] for r in t]))], kernel_s=float(np.median([r["kernel_ms"] for r in t])) / 1e3,
                        walls=[r["total_wall_s"] for r in t], n_escapes=esc, gpu_answered_frac=1 - (esc + cpu * 1155) / (nm * 1155), fallback_tail_s=float(np.median([r["fallback_tail_s"] for r in t])), fallback_cpu_s=float(np.median([r["fallback_cpu_s"] for r in t])), FP=e.get("FP"), FN=e.get("FN"))
    ref = min(("a0", "a1", "a0p"), key=lambda a: res[a]["wall_s"][0]); res["_ref"] = ref
    for a in res:
        if a.startswith("_"): continue
        res[a]["ratio_ref_over_arm"] = boot(res[ref]["walls"], res[a]["walls"])
    out[data] = res
    print("##", data, "reference arm =", ref, "(min median wall of a0', a0'', a1')")
    for a, r in sorted(((a, r) for a, r in res.items() if not a.startswith("_")), key=lambda x: x[1]["wall_s"][0]):
        print(f"{a:11s} B={r['budget']:.0e} w{r['warps']:2d} wall {r['wall_s'][0]:6.2f}±{r['wall_s'][1]:.2f} kern {r['kernel_s']:6.2f} esc {r['n_escapes']:6d} gpu-ans {r['gpu_answered_frac']:.6f} tail {r['fallback_tail_s']:.2f} FP/FN {r['FP']}/{r['FN']}  ref/arm {r['ratio_ref_over_arm'][0]:.2f} [{r['ratio_ref_over_arm'][1]:.2f},{r['ratio_ref_over_arm'][2]:.2f}]")
json.dump(out, open(sys.argv[2], "w"), indent=1)
