"""Bootstrap/slope analysis for exp-003. Reads runs.jsonl rows (keys: arm, data, M [optional], draw [optional], wall_s, warmup, optional kernel_s).
  ratio:  analysis.py ratio RUNS DATA REF_ARM NUM_ARM [DATA...]   -> median(ref)/median(num) with 95% bootstrap CI (resample repeats of both arms)
  slope:  analysis.py slope RUNS DATA ARM [Mmin]                 -> OLS log-log slope of wall vs M (M>=Mmin), CI by resampling repeats within (M,draw) cells
  table:  analysis.py table RUNS DATA                            -> median/CV per arm
Fixed RNG seed; 10000 resamples."""
import sys, json, collections, numpy as np
rng = np.random.default_rng(0); B = 10000
def load(p, **flt):
    rows = [json.loads(l) for l in open(p)]
    return [r for r in rows if not r.get("warmup") and all(r.get(k) == v for k, v in flt.items())]
def walls(rows, key="wall_s"): return np.array([r[key] for r in rows if key in r], float)
def ratio_ci(ref, num):
    ref, num = np.asarray(ref), np.asarray(num)
    est = np.median(ref) / np.median(num)
    bs = np.array([np.median(rng.choice(ref, len(ref))) / np.median(rng.choice(num, len(num))) for _ in range(B)])
    return float(est), [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]
def slope_fit(cells, Mmin=100):
    """cells: {(M,draw): array of walls}. Fit on per-cell medians? No: on all (M, wall) pairs with M>=Mmin, as in exp-001 E3."""
    def fit(c):
        x = np.concatenate([[np.log(M)] * len(v) for (M, d), v in c.items() if M >= Mmin]); y = np.log(np.concatenate([v for (M, d), v in c.items() if M >= Mmin]))
        return np.polyfit(x, y, 1)[0]
    b = fit(cells); bs = []
    for _ in range(B // 5):
        bs.append(fit({k: rng.choice(v, len(v)) for k, v in cells.items()}))
        # also resample draws within each M
    # two-level bootstrap: draws within M, then repeats within cell
    bs2 = []; byM = collections.defaultdict(list)
    for (M, d), v in cells.items(): byM[M].append((d, v))
    for _ in range(B // 5):
        c = {}
        for M, lst in byM.items():
            for j in rng.integers(0, len(lst), len(lst)): c[(M, len(c))] = rng.choice(lst[j][1], len(lst[j][1]))
        bs2.append(fit(c))
    return float(b), [float(np.percentile(bs2, 2.5)), float(np.percentile(bs2, 97.5))], [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]
if __name__ == "__main__":
    cmd, runs, data = sys.argv[1:4]
    if cmd == "ratio":
        ref, num = sys.argv[4:6]; kind = "wall_s"
        print(json.dumps(dict(zip(("ratio", "ci95"), ratio_ci(walls(load(runs, data=data, arm=ref)), walls(load(runs, data=data, arm=num)))))))
    elif cmd == "slope":
        arm = sys.argv[4]; Mmin = int(sys.argv[5]) if len(sys.argv) > 5 else 100; cells = collections.defaultdict(list)
        for r in load(runs, data=data, arm=arm): cells[(r["M"], r.get("draw", 0))].append(r["wall_s"])
        b, ci, ci_rep = slope_fit({k: np.array(v) for k, v in cells.items()}, Mmin)
        print(json.dumps(dict(slope=b, ci95_draws_and_repeats=ci, ci95_repeats_only=ci_rep, points=sorted({k[0] for k in cells}))))
    elif cmd == "table":
        by = collections.defaultdict(list)
        for r in load(runs, data=data): by[r["arm"]].append(r["wall_s"])
        for a, v in by.items(): print(a, len(v), "median %.3f" % np.median(v), "CV %.1f%%" % (100 * np.std(v) / np.mean(v)))
