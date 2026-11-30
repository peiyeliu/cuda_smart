"""Redraws the figures from the result tables in repro/figures/data/ (copies of files under research/results/, at the same relative paths).
Usage (any directory): python repro/figures/make_figures.py [--out DIR]     (default: repro/figures/out/)
Needs numpy and matplotlib. Data: exp-004/H1/H1_summary.json (fig_speedup), exp-003/T7/msweep_slopes.json (fig_msweep), exp-004/Zg/runs.jsonl
(fig_throughput; its CPU, nvMolKit and RDKit bars are the single values listed in research/results/exp-004/positioning.md), exp-007/B_full_K*.json
(fig_big), exp-010/figures/breakeven_{N,M}.csv (fig_app; the three full-corpus points are constants from research/results/exp-010/metrics.json).
fig_system is a diagram without input data. The PDFs are not byte-identical from run to run."""
import json, os, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import argparse
HERE = os.path.dirname(os.path.abspath(__file__))
_ap = argparse.ArgumentParser(); _ap.add_argument("--out", default=os.path.join(HERE, "out"))
root = os.path.join(HERE, "data")                 # the tables keep their research/results/... relative paths under data/
out = _ap.parse_args().out; os.makedirs(out, exist_ok=True)
C = {"a0": "#7f7f7f", "b2": "#0072B2", "c2": "#009E73", "d2": "#D55E00", "nof": "#CC79A7", "nv": "#E69F00", "rd": "#56B4E9"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150})

# Fig 1: ratio to reference (a0' <=128), wall and kernel, final session
H = json.load(open(os.path.join(root, "research/results/exp-004/H1/H1_summary.json")))
arms = [("b2", "SharedPred"), ("c2", "+CountFilter"), ("d2", "+Trie"), ("d2_nofilter", "TrieOnly")]
cols = [C["b2"], C["c2"], C["d2"], C["nof"]]
fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.6), sharey=True)
for ax, key, title in zip(axes, ["H1_100k", "H1_full"], ["100k molecules", "full ChEMBL (2.85M)"]):
    ref = H[key]["a0@128"]
    rw = ref["wall"][0]; rk = ref["kernel_s"]
    x = np.arange(len(arms)); w = 0.38
    wall = [rw / H[key][a]["wall"][0] for a, _ in arms]
    kern = [rk / H[key][a]["kernel_s"] for a, _ in arms]
    b1 = ax.bar(x - w/2, wall, w, color=cols, label="wall time")
    b2 = ax.bar(x + w/2, kern, w, color=cols, alpha=0.45, hatch="//", label="kernel time")
    for xi, v in zip(x - w/2, wall): ax.text(xi, v + 0.04, f"{v:.2f}", ha="center", fontsize=7)
    for xi, v in zip(x + w/2, kern): ax.text(xi, v + 0.04, f"{v:.2f}", ha="center", fontsize=7)
    ax.axhline(1, color="k", lw=0.6); ax.set_xticks(x); ax.set_xticklabels([l for _, l in arms], fontsize=7)
    ax.set_title(title, fontsize=9); ax.set_ylim(0, 2.8)
axes[0].set_ylabel("speed-up over PerPair ($\\leq$128 path)")
from matplotlib.patches import Patch
axes[1].legend(handles=[Patch(fc="#888", label="wall time"), Patch(fc="#888", alpha=.45, hatch="//", label="kernel time")], frameon=False, fontsize=7, loc="upper right")
fig.tight_layout(); fig.savefig(os.path.join(out, "fig_speedup.pdf")); plt.close(fig)

# Fig 2: M sweep (seed-0 100k), research/results/exp-003/T7/msweep_slopes.json (derived from T7/runs.jsonl;
# jobs 191211-kxzq / 191234-dxwt of exp-003)
T7 = json.load(open(os.path.join(root, "research/results/exp-003/T7/msweep_slopes.json")))
def series(key):
    per = T7[key]["per_M"]; Ms = sorted(int(k) for k in per)
    return np.array(Ms), np.array([per[str(m)][0] for m in Ms]), T7[key]["slope_M_ge_100"]
fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.7), sharex=True)
for ax, metric, ttl in zip(axes, ["total_wall_s", "kernel_s"], ["wall time", "kernel time"]):
    Ma, ya, sa = series("a0:" + metric); Md, yd, sd = series("d2:" + metric)
    ax.loglog(Ma, ya, "o-", color=C["a0"], label="PerPair")
    ax.loglog(Md, yd, "s-", color=C["d2"], label="+Trie")
    ref = np.array([100, 1155]); ax.loglog(ref, yd[list(Md).index(100)] * ref / 100, ":", color="k", lw=0.8, label="slope 1")
    ax.set_title(f"{ttl}\nslopes (M$\\geq$100): PerPair {sa:.2f}, +Trie {sd:.2f}", fontsize=8); ax.set_xlabel("catalog size $M$")
axes[0].set_ylabel("seconds (100k molecules)"); axes[0].legend(frameon=False, fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(out, "fig_msweep.pdf")); plt.close(fig)

# Fig 3: throughput, ZINC-10M x PAINS 480 (4.8e9 pairs). GPU rows: median of 3 timed repeats of
# research/results/exp-004/Zg/runs.jsonl (job tgad). Other rows from positioning.md: CPU engine job kiip (38.0 s),
# nvMolKit Zg/nv_pains (69.16 s, build excluded), RDKit R3 job pq3o (1025 s), RDKit R1 job nfz9 (10438 s).
rows = [json.loads(l) for l in open(os.path.join(root, "research/results/exp-004/Zg/runs.jsonl"))]
def gpu(mode):
    v = [r["total_wall_s"] for r in rows if r["data"] == "ZINC_pains" and r["kmode"] == mode and not r["warmup"]]
    return float(np.median(v))
labels = ["GPU +Trie", "GPU +CountFilter", "GPU PerPair", "CPU +Trie (22 thr)", "nvMolKit (build excl.)", "RDKit pool (22 proc)", "RDKit 1 core"]
walls = [gpu("d2"), gpu("c2"), gpu("a0"), 38.0, 69.16, 1025.0, 10438.0]
thr = [4.8e9 / w for w in walls]
colr = [C["d2"], C["c2"], C["a0"], C["b2"], C["nv"], C["rd"], C["rd"]]
fig, ax = plt.subplots(figsize=(6.2, 2.6))
y = np.arange(len(labels))[::-1]
ax.barh(y, thr, color=colr)
for yi, t in zip(y, thr): ax.text(t * 1.1, yi, f"{t:.1e}", va="center", fontsize=7)
ax.set_xscale("log"); ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=8)
ax.set_xlabel("pairs per second (ZINC20 10M $\\times$ PAINS 480, matching stage)"); ax.set_xlim(1e5, 5e9)
fig.tight_layout(); fig.savefig(os.path.join(out, "fig_throughput.pdf")); plt.close(fig)

# Fig 4: system overview diagram
from matplotlib.patches import FancyBboxPatch
fig, ax = plt.subplots(figsize=(6.8, 2.5)); ax.axis("off"); ax.set_xlim(0, 100); ax.set_ylim(0, 40)
def box(x, y, w, h, text, fc):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4", fc=fc, ec="#333", lw=0.8))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=7)
def arrow(x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="->", lw=0.9))
box(1, 24, 17, 12, "RDKit parse\n+ perception\n(molecules)", "#eeeeee")
box(1, 4, 17, 12, "SMARTS catalog\n(1155 patterns)", "#eeeeee")
box(26, 24, 17, 12, "Packer\nbitset adjacency,\nW = 1, 2, 4 words", "#cfe3f3")
box(26, 4, 22, 12, "Compiler: dedup predicate\n+ environment table,\ncount filter, trie", "#cfe3f3")
box(55, 14, 25, 12, "Kernel (GPU) / engine (CPU)\nshared bitmatrix per molecule,\nbitset DFS, step budget", "#f6d6b8")
box(85, 24, 14, 12, "RDKit pool:\n>256 atoms,\nescaped pairs", "#eeeeee")
box(85, 4, 14, 12, "Hit matrix\n(RDKit-exact)", "#d8efe3")
arrow(19.5, 30, 25, 30); arrow(19.5, 10, 25, 10); arrow(35, 23, 55, 21); arrow(49, 10, 55, 17)
arrow(81, 22, 85, 28); arrow(81, 18, 85, 10); arrow(92, 23, 92, 17)
fig.tight_layout(); fig.savefig(os.path.join(out, "fig_system.pdf")); plt.close(fig)

# Fig 5 (post-hoc exp-007 B): full ChEMBL, wall time vs GPU patterns and a0'/d2 ratio. Jobs js46, 15m6, qq0u.
# source: research/results/exp-007/B_full_K{1155_js46,3000_15m6,7605_qq0u}.json (medians of 3 repeats)
import glob
Bf = {}
for f in sorted(glob.glob(os.path.join(root, "research/results/exp-007/B_full_K*.json"))):
    if "0p7m" in f: continue  # superseded session
    for k, v in json.load(open(f)).items():
        Bf[k] = v
Ks = sorted({k.split("|")[0] for k in Bf}, key=lambda s: int(s.split("_K")[1]))
npat = {"Bfull_K1155": 1155, "Bfull_K3000": 2997, "Bfull_K7605": 7595}  # GPU scope from exp-007-review B table
x = [npat[k] for k in Ks]
g = lambda k, a: Bf[f"{k}|{a}"]["wall_med"]
fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.6))
ax = axes[0]
ax.loglog(x, [g(k, "a0p+grouped") for k in Ks], "o-", color=C["a0"], label="PerPair")
ax.loglog(x, [g(k, "d2+naive") for k in Ks], "^--", color=C["nof"], label="+Trie, naive split")
ax.loglog(x, [g(k, "d2+grouped") for k in Ks], "s-", color=C["d2"], label="+Trie, grouped split")
ax.set_xlabel("GPU patterns"); ax.set_ylabel("wall time (s), full ChEMBL"); ax.legend(frameon=False, fontsize=7)
ax = axes[1]
ax.plot(x, [g(k, "a0p+grouped") / g(k, "d2+grouped") for k in Ks], "s-", color=C["d2"], label="grouped split")
ax.plot(x, [g(k, "a0p+grouped") / g(k, "d2+naive") for k in Ks], "^--", color=C["nof"], label="naive split")
ax.set_xlabel("GPU patterns"); ax.set_ylabel("PerPair / +Trie (wall)"); ax.set_ylim(0, 4); ax.legend(frameon=False, fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(out, "fig_big.pdf")); plt.close(fig)

# Fig 6 (exp-010 application study, Python packer). Data: research/results/exp-010/figures/breakeven_{N,M}.csv
# (iq66 N sweep; imsm M sweep; full-corpus N points from cfod/3r83)
import csv
D = os.path.join(root, "research/results/exp-010/figures")
rd = lambda n: list(csv.DictReader(open(os.path.join(D, n))))
sty = {"w1a": ("W1a", C["d2"], "o"), "w2": ("W2", C["b2"], "s"), "nc": ("NC", C["a0"], "^")}
full = {"w1a": 17.40900752093441, "w2": 6.462546037543759, "nc": 0.7771074842909457}  # metrics.json S_chembl
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(6.9, 2.7)); N = rd("breakeven_N.csv")
for w, (lab, c, m) in sty.items():
    pts = {int(float(r["x"])): float(r["S"]) for r in N if r["workload"] == w}; pts[2854800] = full[w]
    k = sorted(pts); ax.loglog(k, [pts[v] for v in k], m + "-", color=c, label=lab, ms=4)
ax.set_xlabel("molecules per call"); ax.set_ylabel("$S$ (GPU, vs min(L, P))"); ax.legend(frameon=False, fontsize=7); ax.set_title("(a) batch size", fontsize=9)
M = rd("breakeven_M.csv"); xm = [float(r["x"]) for r in M]
ax2.loglog(xm, [float(r["S"]) for r in M], "o-", color=C["d2"], label="GPU", ms=4)
ax2.loglog(xm, [float(r["base_s"]) / float(r["CE_s"]) for r in M], "s--", color="#009E73", label="CPU engine", ms=4)
ax2.set_xlabel("catalog size $M$ ($10^6$ molecules)"); ax2.set_ylabel("speed-up over RDKit pool"); ax2.legend(frameon=False, fontsize=7); ax2.set_title("(b) catalog size (vs tuned RDKit pool)", fontsize=9)
for a in (ax, ax2):
    for h in (1, 1.2): a.axhline(h, color="k", lw=0.6, ls=":")
fig.tight_layout(); fig.savefig(os.path.join(out, "fig_app.pdf")); plt.close(fig)
