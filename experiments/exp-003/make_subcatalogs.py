"""Sub-catalogs (T6 1127-pattern catalog, T7 M sweep) with compiler v2, selectivity from seed-1 only. All keep P=1155 pattern ids: patterns not selected have
supported=0 and contribute nothing to predicates/envs/sched/count filter/trie (matrix as small as for a real M-pattern catalog).
 - experiments/exp-003/catalog/catalog_v2_1127.npz : the 1127 nvMolKit-supported patterns (data/chembl36/gt/supported_ids.npy)
 - experiments/exp-003/catalog/msweep/catalog_v2_M{M}_d{draw}.npz, M in {10,30,100,300,1000}, draw 0-4: ids = sorted(default_rng(draw).permutation(1155)[:M])
   (nested within a draw; same convention as exp-001 rdkit_baselines.py); array `selected` lists the ids. M=1155 is catalog_v2.npz."""
import sys, csv, os, numpy as np
sys.path.insert(0, "src")
from cspk.compile2 import compile_v2
pats = list(csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))); S = [p["smarts"] for p in pats]
freq = {r["predicate"]: float(r["frac_atoms_100k"]) for r in csv.DictReader(open("research/results/exp-003/seed1_stats/e7_predicates.csv"))}
OUT = "experiments/exp-003/catalog"; os.makedirs(OUT + "/msweep", exist_ok=True)
def build(ids, path):
    C, cp, reasons, Z = compile_v2(S, freq, keep=ids); assert int(Z["supported"].sum()) == len(ids), (len(ids), reasons)
    Z["selected"] = np.array(sorted(int(i) for i in ids), np.uint16); np.savez(path, **Z)
    print(os.path.basename(path), "n", len(ids), "K", len(C.preds), "R", len(C.rec_order), "sched", len(Z["sched"]), "trie nodes", len(Z["tn_step"]), flush=True)
build(np.load("data/chembl36/gt/supported_ids.npy").tolist(), f"{OUT}/catalog_v2_1127.npz")
for draw in range(5):
    perm = np.random.default_rng(draw).permutation(len(S))
    for M in (10, 30, 100, 300, 1000): build(np.sort(perm[:M]).tolist(), f"{OUT}/msweep/catalog_v2_M{M}_d{draw}.npz")
