"""E2 analysis (<worker-1>): stats, CIs, V1/V2 checks, R-sweep slopes, figures, metrics_cpu.json"""
import json, csv, numpy as np, collections
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
RES = "research/results/exp-001"; G = "data/chembl36/gt"
rng = np.random.default_rng(0)
runs = [json.loads(l) for l in open(f"{RES}/runs.jsonl")]; runs = [r for r in runs if str(r.get("mode", "")).startswith("R")]
def boot(x, f=np.median):
    x = np.array(x); b = [f(rng.choice(x, len(x))) for _ in range(10000)]; return float(f(x)), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))
out = {"timing": {}}
for mode in ["R1", "R2", "R3", "R4", "R5"]:
    rr = [r for r in runs if r["mode"] == mode and r["tag"] == "main" and not r["warmup"]]
    t = [r["wall_s"] for r in rr]; med, lo, hi = boot(t)
    out["timing"][mode] = dict(n=len(t), median_s=med, ci95=[lo, hi], cv=float(np.std(t, ddof=1)/np.mean(t)), mols_per_s=100000/med, pairs_per_s=100000*1155/med,
                               warmup_s=[r["wall_s"] for r in runs if r["mode"] == mode and r["tag"] == "main" and r["warmup"]],
                               procs=rr[0]["procs"], **({"build_s_median": float(np.median([r["build_s"] for r in rr]))} if mode == "R5" else {}))
best_par = min(["R3", "R4", "R5"], key=lambda m: out["timing"][m]["median_s"]); out["best_parallel_rdkit"] = best_par
for m in ["R1", "R2"]: out["timing"][m]["speedup_R3_over"] = out["timing"][m]["median_s"]/out["timing"]["R3"]["median_s"]
gf = [r for r in runs if r["tag"] == "full_gt"]
if gf: out["R3_full"] = dict(wall_s=gf[0]["wall_s"], mols=gf[0]["mols"], mols_per_s=gf[0]["mols_per_s"], hits=gf[0]["hits"], procs=gf[0]["procs"], note="single run (doubles as ground truth)")
# ---- V2: hit-set identity on 100k
pats = list(csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))); bad = {int(p["id"]) for p in pats if p["flags"]}
def load(n):
    d = np.load(f"{G}/{n}.npz"); return set((d["row"].astype(np.int64)*2048 + d["col"]).tolist()), d
S = {m: load(f"{m}_sub100k")[0] for m in ["R1", "R2", "R3", "R4", "R5"]}
strip = lambda s: {x for x in s if (x % 2048) not in bad}
out["V2"] = dict(R1_vs_R3=len(S["R1"] ^ S["R3"]), R1_vs_R5=len(S["R1"] ^ S["R5"]), R2_vs_R4=len(S["R2"] ^ S["R4"]), R1_vs_R2_excluding_count_entries=len(strip(S["R1"]) ^ strip(S["R2"])),
                 R1_vs_R2_raw=len(S["R1"] ^ S["R2"]), n_count_threshold_patterns_excluded=len(bad), hits_R1=len(S["R1"]), hits_R2=len(S["R2"]))
# ---- V1: GT coverage and consistency with sub100k
Sf, df = load("R3_full"); sel = np.load("data/chembl36/chunks/subsample100k_idx.npy"); pos = {int(g): i for i, g in enumerate(sel)}
mask = np.isin(df["row"], sel); r, c = df["row"][mask], df["col"][mask]
sub_from_full = set((np.array([pos[int(x)] for x in r], np.int64)*2048 + c).tolist())
out["V1"] = dict(full_mols=int(df["n_mols"]), full_patterns=int(df["n_pat"]), full_hits=len(Sf), full_hit_rate=len(Sf)/(int(df["n_mols"])*int(df["n_pat"])), full_vs_sub100k_symdiff=len(sub_from_full ^ S["R3"]))
# ---- R-sweep
sw = [r for r in runs if r["tag"] == "sweep"]
Ms = [10, 30, 100, 300, 1000, 1155]; tm = collections.defaultdict(list)
for r in sw: tm[(r["M"], r["draw"])] = r["wall_s"]
full_t = out["timing"]["R3"]["median_s"]; xs, ys = [], []
per = {}
for d in range(5):
    t = [tm[(M, d)] for M in Ms[:-1] if (M, d) in tm] + [full_t]; m = [M for M in Ms[:-1] if (M, d) in tm] + [1155]
    per[d] = (m, t); xs += m; ys += t
def slope(draws):
    x = np.log(np.concatenate([per[d][0] for d in draws])); y = np.log(np.concatenate([per[d][1] for d in draws])); return np.polyfit(x, y, 1)[0]
bs = [slope(rng.choice(5, 5)) for _ in range(5000)]
out["sweep"] = dict(slope_b=float(slope(range(5))), ci95=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                    time_by_M={str(M): float(np.mean([tm[(M, d)] for d in range(5) if (M, d) in tm])) for M in Ms[:-1]} | {"1155": full_t}, n_runs=len(sw))
json.dump(out, open(f"{RES}/metrics_cpu.json", "w"), indent=1); print(json.dumps(out, indent=1))
# ---- figures
import os; os.makedirs(f"{RES}/figures", exist_ok=True)
fig, ax = plt.subplots(figsize=(5, 3.2)); ms = ["R1", "R2", "R3", "R4", "R5"]
ax.bar(ms, [out["timing"][m]["mols_per_s"] for m in ms], yerr=[[out["timing"][m]["mols_per_s"]*(1-out["timing"][m]["median_s"]/out["timing"][m]["ci95"][1]) for m in ms], [out["timing"][m]["mols_per_s"]*(out["timing"][m]["median_s"]/out["timing"][m]["ci95"][0]-1) for m in ms]], color="#4477aa")
ax.set_yscale("log"); ax.set_ylabel("molecules / s (100k x 1155)"); ax.set_title("RDKit baselines (matching stage)"); fig.tight_layout(); fig.savefig(f"{RES}/figures/rdkit_throughput.png", dpi=150)
fig, ax = plt.subplots(figsize=(4.5, 3.5))
for d in range(5): ax.plot(per[d][0], per[d][1], "o-", alpha=.6, label=f"draw {d}")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("M (patterns)"); ax.set_ylabel("R3 wall s, 100k mols"); ax.set_title(f"R-sweep slope b={out['sweep']['slope_b']:.2f}"); ax.legend(fontsize=6); fig.tight_layout(); fig.savefig(f"{RES}/figures/rdkit_msweep.png", dpi=150)
