"""Prints every E4 number of the paper from the committed R4 folders (run from the repository root: python research/results/exp-020/pod2_a100/R4_numbers.py).
Full-size rows and 100k probes of w1a and w1b: median_s, min_s, max_s, n of each folder's summary.json (row key <cell>/<arm>). w2 has no summary.json (stopped): median over the repeats 1.. of results.jsonl rows (cell cold_w2_probe, field wall_s; repeat 0 is the warm-up)."""
import json, statistics as st, os
R = os.path.join("research", "results", "exp-020", "pod2_a100")
def summ(folder):
    d = json.load(open(os.path.join(R, folder, "summary.json"))); return d.get("cells", d)
def line(name, v): print("%-46s median %8.2f  min %8.2f  max %8.2f  n=%d" % (name, v["median_s"], v["min_s"], v["max_s"], v["n"]))
a = summ("R4_cold_w1a_ph3"); b = summ("R4_cold_w1b"); bp = summ("R4_cold_w1b_P"); a1 = summ("R4_cold_w1a_ph1")
for k in ("cold_w1a/h_G_w1a", "cold_w1a/h_CE_d2_w1a", "cold_w1a/h_P_w1a", "cold_w1a_probe/h_L_w1a", "cold_w1a_probe/h_P_w1a"): line("w1a " + k, a[k])
for k in ("cold_w1b/h_G_w1b", "cold_w1b/h_CE_d2_w1b", "cold_w1b/h_L_w1b", "cold_w1b_probe/h_L_w1b", "cold_w1b_probe/h_G_w1b", "cold_w1b_probe/h_CE_d2_w1b"): line("w1b " + k, b[k])
line("w1b P (R4_cold_w1b_P) cold_w1b/h_P_w1b", bp["cold_w1b/h_P_w1b"]); line("w1b P probe cold_w1b_probe/h_P_w1b", bp["cold_w1b_probe/h_P_w1b"])
g, ce, p = a["cold_w1a/h_G_w1a"]["median_s"], a["cold_w1a/h_CE_d2_w1a"]["median_s"], a["cold_w1a/h_P_w1a"]["median_s"]
print("medchem ratios: pool/GPU %.2f  pool/CPU engine %.2f  CPU engine/GPU %.3f" % (p / g, p / ce, ce / g))
g, ce, l, p = (b["cold_w1b/h_G_w1b"]["median_s"], b["cold_w1b/h_CE_d2_w1b"]["median_s"], b["cold_w1b/h_L_w1b"]["median_s"], bp["cold_w1b/h_P_w1b"]["median_s"])
print("rd_filters ratios: library/GPU %.2f  library/CPU engine %.2f  pool/GPU %.2f  CPU engine/GPU %.3f" % (l / g, l / ce, p / g, ce / g))
rows = [json.loads(x) for x in open(os.path.join(R, "R4_cold_w2", "results.jsonl"))]; d = {}
for r in rows:
    if r.get("cell") == "cold_w2_probe" and r.get("kind") == "repeat" and r["rep"] >= 1: d.setdefault(r["arm"], []).append(r["wall_s"])
for k, v in d.items(): print("w2 probe %-12s median of repeats>=1 %.2f  (n=%d)" % (k, st.median(v), len(v)))
for f in ("R4_cold_w1a_ph3", "R4_cold_w1b", "R4_cold_w2"):
    print(f, "info.n_patterns", sorted({r["info"]["n_patterns"] for r in map(json.loads, open(os.path.join(R, f, "results.jsonl"))) if r.get("info") and "n_patterns" in r["info"]}))
