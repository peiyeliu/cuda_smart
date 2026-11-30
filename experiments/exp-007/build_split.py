"""exp-007 B: compile the nested catalogs (research/results/exp-007/catalogs/catalog_K<k>.smarts) into sub-catalogs per splitting policy.
Output (gitignored): data/exp007/cat/K<k>_<policy>/part_<i>.npz (+ stats.json); policy 'whole' only when the catalog fits one pass (K <= 1000 bits and <= 1280 patterns).
Selectivity statistics for the compiler (trie order / pattern order only) come from the disjoint seed-1 sample (research/results/exp-003/seed1_stats/e7_predicates.csv), unknown predicates default to 0.5.
usage: build_split.py [K ...]"""
import csv, json, os, sys, time, numpy as np
from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
sys.path.insert(0, "python")
from cuda_smarts.compile2 import compile_v2
from cuda_smarts.split import compile_split, split_patterns, split_stats, KMAX, NMAX, BMAX, BMAX
freq = {r["predicate"]: float(r["frac_atoms_100k"]) for r in csv.DictReader(open("research/results/exp-003/seed1_stats/e7_predicates.csv"))}
Ks = [int(x) for x in sys.argv[1:]] or [1155, 2000, 3000, 5000, 7605]
os.makedirs("data/exp007/cat", exist_ok=True); allst = {}
for K in Ks:
    sm = [l.rstrip("\n") for l in open(f"research/results/exp-007/catalogs/catalog_K{K}.smarts") if l.strip()]
    t0 = time.time(); Zw = compile_v2(sm, freq)[3]; nsup = int(Zw["supported"].sum()); kb = int(Zw["n_pred"]); rb = int(Zw["n_env"]); tw = time.time() - t0
    allst[K] = dict(patterns=len(sm), supported=nsup, steps_gt32=int((np.diff(Zw["pat_step_off"].astype(np.int64)) > 32).sum()), K_bits=kb, R_env=rb, compile_whole_s=tw)
    for pol in ("whole", "naive", "grouped"):
        if pol == "whole":
            if kb > KMAX or nsup > NMAX or kb + rb > BMAX: continue
            parts = [(list(np.nonzero(Zw["supported"])[0]), Zw)]; st = dict(n_sub=1, bits_sum=kb + rb, bits_whole=kb + rb, overhead=1.0, k_max=kb)
        else:
            t0 = time.time(); parts, st = compile_split(sm, freq, pol, Zwhole=Zw); st["compile_s"] = time.time() - t0
        d = f"data/exp007/cat/K{K}_{pol}"; os.makedirs(d, exist_ok=True)
        for f in os.listdir(d): os.remove(os.path.join(d, f))
        for i, (g, Z) in enumerate(parts): np.savez(f"{d}/part_{i:02d}.npz", **Z)
        st["part_sizes"] = [len(g) for g, _ in parts]; st["part_K"] = [int(Z["n_pred"]) for _, Z in parts]; st["part_R"] = [int(Z["n_env"]) for _, Z in parts]
        json.dump(st, open(f"{d}/stats.json", "w")); allst[K][pol] = st
        print(K, pol, {k: v for k, v in st.items() if not k.startswith("part_")}, flush=True)
json.dump(allst, open("research/results/exp-007/B_split_stats.json" if Ks == [1155, 2000, 3000, 5000, 7605] else "data/exp007/cat/stats_partial.json", "w"), indent=1)
