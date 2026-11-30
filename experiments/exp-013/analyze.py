"""exp-013 analysis of the timed job. usage: analyze.py <job dir>  ->  <job dir>/analysis.json and tables.md
Ratios are ratios of median matching-stage wall (total_wall_s) over the timed repeats; 95% intervals by independent bootstrap of the repeats
(4000 draws, seed 0), as experiments/exp-005/t2_analyze.py does for H1b. beta: least-squares slope of log(median) on log(GPU-scope patterns), six sizes."""
import collections, json, os, sys
import numpy as np

d = sys.argv[1]
R = [json.loads(l) for l in open(os.path.join(d, "runs.jsonl"))]
S = json.load(open("data/exp013/sizes.json"))
SIZES = [300, 600, 1155, 3000, 5000, 7605]
ARMS = ["a0p", "b2", "c2", "d2", "d2_nofilter"]
NAME = dict(a0p="a0'", b2="b2", c2="c2", d2="d2", d2_nofilter="d2-nf")
D = collections.defaultdict(list); gate = {}
for r in R:
    scope, K = r["data"].split("_K"); arm = r["kmode"].split("+")[0]; k = (scope, int(K), arm)
    if r["repeat"] == 0:
        gate[k] = r.get("exactness", {}).get("checksum_match")
    if not r["warmup"]:
        D[k].append(r)
rng = np.random.default_rng(0)
vals = lambda k, key: np.array([r[key] / (1e3 if key == "kernel_ms" else 1) for r in D[k]])
boot = lambda x: np.median(rng.choice(x, (4000, len(x))), axis=1)


def ratio(num, den, key="total_wall_s"):
    a, b = vals(num, key), vals(den, key); q = boot(a) / boot(b)
    return [float(np.median(a) / np.median(b)), float(np.percentile(q, 2.5)), float(np.percentile(q, 97.5))]


out = dict(job=os.path.basename(d.rstrip("/")), gate_cells=len(gate), gate_failed=["%s K%d %s" % k for k, v in gate.items() if v is not True], scopes={})
md = ["# exp-013 tables, job %s" % out["job"], "", "Gate re-check in repetition 0: %d cells, %d failed." % (len(gate), len(out["gate_failed"]))]
for scope in ("full", "100k"):
    o = dict(cells={}, speedup_over_a0p={}, factorial={}, beta={})
    md += ["", "## %s: median wall / kernel seconds (escaped pairs, RDKit tail s)" % scope, "",
           "| K | " + " | ".join(NAME[a] for a in ARMS) + " | n |", "|---" * (len(ARMS) + 2) + "|"]
    for K in SIZES:
        row = []
        for a in ARMS:
            k = (scope, K, a)
            c = dict(n=len(D[k]), **{x: dict(median=float(np.median(vals(k, y))), min=float(vals(k, y).min()), max=float(vals(k, y).max()))
                                     for x, y in (("wall_s", "total_wall_s"), ("kernel_s", "kernel_ms"))},
                     escapes=float(np.median([r["n_escapes"] for r in D[k]])), tail_s=float(np.median([r["fallback_tail_s"] for r in D[k]])))
            o["cells"]["%d %s" % (K, a)] = c
            row.append("%.3f / %.3f (%d, %.2f)" % (c["wall_s"]["median"], c["kernel_s"]["median"], c["escapes"], c["tail_s"]))
        md.append("| %d | %s | %d |" % (K, " | ".join(row), c["n"]))
    md += ["", "## %s: a0' / arm, wall [95%%] (kernel)" % scope, "", "| K | b2 | c2 | d2 | d2-nf |", "|---|---|---|---|---|"]
    for K in SIZES:
        o["speedup_over_a0p"][K] = {a: dict(wall=ratio((scope, K, "a0p"), (scope, K, a)), kernel=ratio((scope, K, "a0p"), (scope, K, a), "kernel_ms")) for a in ARMS[1:]}
        md.append("| %d | %s |" % (K, " | ".join("%.2f [%.2f, %.2f] (%.2f)" % (*v["wall"], v["kernel"][0]) for v in o["speedup_over_a0p"][K].values())))
    md += ["", "## %s: 2x2 {trie, filter}, time ratios, wall [95%%] (below 1: the first is faster)" % scope, "",
           "| K | d2-nf / b2 (trie, no filter) | c2 / b2 (filter, no trie) | d2 / c2 (trie, with filter) | d2 / d2-nf (filter, with trie) | interaction (d2/d2-nf)/(c2/b2) |", "|---|---|---|---|---|---|"]
    for K in SIZES:
        f = {n: ratio((scope, K, x), (scope, K, y)) for n, x, y in (("d2nf_b2", "d2_nofilter", "b2"), ("c2_b2", "c2", "b2"), ("d2_c2", "d2", "c2"), ("d2_d2nf", "d2", "d2_nofilter"))}
        v = {a: vals((scope, K, a), "total_wall_s") for a in ARMS[1:]}; q = (boot(v["d2"]) / boot(v["d2_nofilter"])) / (boot(v["c2"]) / boot(v["b2"]))
        f["interaction"] = [f["d2_d2nf"][0] / f["c2_b2"][0], float(np.percentile(q, 2.5)), float(np.percentile(q, 97.5))]
        o["factorial"][K] = f
        md.append("| %d | %s |" % (K, " | ".join("%.3f [%.3f, %.3f]" % tuple(x) for x in f.values())))
    x = np.log([S[str(K)]["gpu_mask"] for K in SIZES])
    md += ["", "## %s: scaling exponent beta [95%%] (x = patterns in the checked GPU scope)" % scope, "", "| arm | wall | kernel |", "|---|---|---|"]
    for a in ARMS:
        o["beta"][a] = {}
        for nm, key in (("wall", "total_wall_s"), ("kernel", "kernel_ms")):
            med = np.log([np.median(vals((scope, K, a), key)) for K in SIZES]); B = np.log(np.stack([boot(vals((scope, K, a), key)) for K in SIZES]))
            q = np.polyfit(x, B, 1)[0]
            o["beta"][a][nm] = [float(np.polyfit(x, med, 1)[0]), float(np.percentile(q, 2.5)), float(np.percentile(q, 97.5))]
        md.append("| %s | %.3f [%.3f, %.3f] | %.3f [%.3f, %.3f] |" % (NAME[a], *o["beta"][a]["wall"], *o["beta"][a]["kernel"]))
    out["scopes"][scope] = o
# decision rule (full ChEMBL, wall)
s = {K: out["scopes"]["full"]["speedup_over_a0p"][K]["d2"]["wall"] for K in SIZES}
met = s[7605][0] >= 3 and s[7605][1] > 2.5
N = next((K for i, K in enumerate(SIZES) if all(s[L][0] >= 3 for L in SIZES[i:])), None) if met else None
out["rule"] = dict(at_7605=s[7605], met=bool(met), N=N)
md += ["", "## Decision rule", "", "d2 speed-up over a0' on full ChEMBL at K = 7605: %.2f [%.2f, %.2f]. Rule (>= 3 and lower bound > 2.5): **%s**%s." % (*s[7605], "met" if met else "not met", "; N = %s" % N if met else "")]
# bridge to exp-007 B
OLD = {("full", 1155): "exp-007-20261124-142936-js46", ("full", 3000): "exp-007-20261124-152142-15m6", ("full", 7605): "exp-007-20261124-183246-qq0u",
       ("100k", 1155): "exp-007-20261124-145930-oxwu", ("100k", 3000): "exp-007-20261124-145930-oxwu", ("100k", 7605): "exp-007-20261124-145930-oxwu"}
out["bridge"] = []; md += ["", "## Bridge to exp-007 B (median wall, this session / old)", "", "| scope | K | arm | old job | old s | new s | new/old | within 6% |", "|---|---|---|---|---|---|---|---|"]
for (scope, K), job in OLD.items():
    old = [json.loads(l) for l in open("research/results/exp-007/%s/runs.jsonl" % job)]
    for a in ("a0p", "b2", "d2"):
        o_ = [r["total_wall_s"] for r in old if not r["warmup"] and r["data"].endswith("%s_K%d" % (scope, K)) and r["kmode"] == a + "+grouped"]
        if not o_:
            md.append("| %s | %d | %s | %s | not found | | | |" % (scope, K, NAME[a], job[-4:])); continue
        om, nm = float(np.median(o_)), out["scopes"][scope]["cells"]["%d %s" % (K, a)]["wall_s"]["median"]
        out["bridge"].append(dict(scope=scope, K=K, arm=a, job=job, old_s=om, new_s=nm, ratio=nm / om, within=abs(nm / om - 1) <= 0.06))
        md.append("| %s | %d | %s | %s | %.3f | %.3f | %.3f | %s |" % (scope, K, NAME[a], job[-4:], om, nm, nm / om, "yes" if abs(nm / om - 1) <= 0.06 else "NO"))
json.dump(out, open(os.path.join(d, "analysis.json"), "w"), indent=1)
open(os.path.join(d, "tables.md"), "w").write("\n".join(md) + "\n")
print("\n".join(md))
