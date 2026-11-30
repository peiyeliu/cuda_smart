"""H1 analysis: per dataset arm medians/CI, exactness, escapes + GPU-answered; host floor before/after; e2e; H1a with preparation."""
import json, glob, collections, numpy as np, sys
OUT = "research/results/exp-004/H1"; rng = np.random.default_rng(0)
R = [json.loads(l) for l in open(f"{OUT}/runs.jsonl")]
def boot(a, b, n=4000):
    a, b = np.array(a), np.array(b); r = [np.median(rng.choice(a, len(a))) / np.median(rng.choice(b, len(b))) for _ in range(n)]
    return float(np.median(a) / np.median(b)), float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))
NM = {"H1_100k": (100000, 129), "H1_full": (2851501, 3299)}
res = {}
for data in ("H1_100k", "H1_full"):
    D = collections.defaultdict(list)
    for r in R:
        if r["data"] == data: D[r["kmode"]].append(r)
    nm, cpu = NM[data]; arms = {}
    for a, v in D.items():
        t = [r for r in v if not r["warmup"]]; e = [r for r in v if r["warmup"]][0].get("exactness", {}); esc = t[0]["n_escapes"]; w = [r["total_wall_s"] for r in t]
        arms[a] = dict(budget=v[0]["budget"], warps=v[0]["warps"], wall=[float(np.median(w)), float(np.std(w))], walls=w, kernel_s=float(np.median([r["kernel_ms"] for r in t])) / 1e3, tail=float(np.median([r["fallback_tail_s"] for r in t])), escapes=esc, FP=e.get("FP"), FN=e.get("FN"))
    nonshare = [a for a in arms if a.startswith("a")]; ref = min(nonshare, key=lambda a: arms[a]["wall"][0]); arms["_ref"] = ref
    for a in arms:
        if not a.startswith("_"): arms[a]["ref_over_arm"] = boot(arms[ref]["walls"], arms[a]["walls"])
    res[data] = arms; print("##", data, "ref =", ref)
    for a, r in sorted(((a, r) for a, r in arms.items() if not a.startswith("_")), key=lambda x: x[1]["wall"][0]):
        print(f"{a:14s} B={r['budget']:.0e} w{r['warps']:2d} wall {r['wall'][0]:6.2f}±{r['wall'][1]:.2f} kern {r['kernel_s']:6.2f} tail {r['tail']:.2f} esc {r['escapes']:7d} FP/FN {r['FP']}/{r['FN']} ref/arm {r['ref_over_arm'][0]:.2f} [{r['ref_over_arm'][1]:.2f},{r['ref_over_arm'][2]:.2f}]")
# floor
F = [json.loads(l) for l in open(f"{OUT}/floor/runs.jsonl")]; fl = collections.defaultdict(list)
for r in F:
    if not r["warmup"]: fl[(r["kmode"], r["data"].split("_")[1])].append(r["total_wall_s"])
print("## host floor (M=10, 100k): median wall s before -> after (2 rounds x 5 reps)")
res["floor"] = {}
for a in sorted({k[0] for k in fl}):
    b = np.median(fl[(a, "before")]); af = np.median(fl[(a, "after")]); res["floor"][a] = [float(b), float(af)]; print(f"{a:12s} {b:.3f} -> {af:.3f}")
# e2e
print("## end to end (pack+match overlapped)")
for data in ("E2E_100k", "E2E1127_100k", "E2E_full", "E2E1127_full"):
    D = collections.defaultdict(list)
    for r in R:
        if r["data"] == data and not r["warmup"]: D[r["kmode"]].append(r["total_wall_s"])
    res[data] = {a: [float(np.median(w)), len(w), w] for a, w in D.items()}; print(data, {a: (round(np.median(w), 2), len(w)) for a, w in D.items()})
json.dump(res, open(f"{OUT}/H1_summary.json", "w"), indent=1)
