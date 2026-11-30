"""summarise T3 grids: python t3_tables.py runs1.jsonl [runs2.jsonl ...] -> per (arm,budget,warps) medians + best per arm for original (1e3..1e6) and extended (1e2..1e6) grids"""
import sys, json, collections, numpy as np
def load(paths):
    D = collections.defaultdict(list)
    for p in paths:
        for l in open(p): r = json.loads(l); D[(r["kmode"], r["budget"], r["warps"])].append(r)
    rows = []
    for k, v in sorted(D.items()):
        t = [r for r in v if not r["warmup"]]
        if not t: continue
        e = v[0].get("exactness", {}); esc = t[0]["n_escapes"]
        rows.append(dict(arm=k[0], budget=k[1], warps=k[2], median_wall_s=float(np.median([r["total_wall_s"] for r in t])), median_kernel_s=float(np.median([r["kernel_ms"] for r in t])) / 1e3, n_escapes=esc,
                         gpu_answered_frac=1 - (esc + 129 * 1155) / (1e5 * 1155), fallback_tail_s=float(np.median([r["fallback_tail_s"] for r in t])), fallback_cpu_s=float(np.median([r["fallback_cpu_s"] for r in t])), FP=e.get("FP"), FN=e.get("FN")))
    return rows
def best(rows, grid):
    b = {}
    for r in rows:
        if r["budget"] in grid and (r["arm"] not in b or r["median_wall_s"] < b[r["arm"]]["median_wall_s"]): b[r["arm"]] = r
    return b
if __name__ == "__main__":
    rows = load(sys.argv[1:]); print("inexact:", sum(1 for r in rows if r["FP"] or r["FN"]), "of", len(rows))
    for name, g in (("orig 1e3..1e6", (1000, 10000, 100000, 1000000)), ("ext 1e2..1e6", (100, 300, 1000, 10000, 100000, 1000000))):
        print("##", name)
        for a, r in best(rows, g).items(): print(f"{a:12s} budget {r['budget']:.0e} warps {r['warps']:2d} wall {r['median_wall_s']:.2f} kernel {r['median_kernel_s']:.2f} esc {r['n_escapes']} gpu-ans {r['gpu_answered_frac']:.6f} tail {r['fallback_tail_s']:.2f} cpu {r['fallback_cpu_s']:.0f}")
