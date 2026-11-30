"""P2 unit test: compile catalog_v2 (selectivity from seed-1 stats only), run CPU reference arms b, c, d, d-nofilter vs RDKit GT (R3_full) on the first N mols of the seed-0 100k.
usage: test_v2.py N procs [--build-only]"""
import sys, csv, pickle, glob, json, time, collections, numpy as np, multiprocessing as mp
sys.path.insert(0, "src")
from rdkit import Chem
from cspk.compile2 import compile_v2
from cspk.pack import pack_mols, size_class
from cspk.refmatch import MolView
from cspk.refmatch2 import Catalog2, compute_P, filter_alive, ring_bonds, match_b, match_c, match_d
NM = int(sys.argv[1]); NP = int(sys.argv[2]); OUT = "experiments/exp-003/catalog"
pats = list(csv.DictReader(open("experiments/exp-001/catalogs/union.csv")))
freq = {r["predicate"]: float(r["frac_atoms_100k"]) for r in csv.DictReader(open("research/results/exp-003/seed1_stats/e7_predicates.csv"))}
import os; os.makedirs(OUT, exist_ok=True)
C, cp, reasons, Z = compile_v2([p["smarts"] for p in pats], freq)
np.savez(f"{OUT}/catalog_v2.npz", **Z)
nn = len(Z["tn_step"]); tot = int(Z["pat_step_off"][-1])
print("supported", int(Z["supported"].sum()), "K", len(C.preds), "R", len(C.rec_order), "steps", tot, "trie nodes", nn, "shared", 1 - nn / tot, flush=True)
if "--build-only" in sys.argv: sys.exit()
cat = Catalog2(Z)
sel = np.load("data/chembl36/chunks/subsample100k_idx.npy")[:NM]
gt = np.load("data/chembl36/gt/R3_full.npz"); gtd = collections.defaultdict(set)
for r, c in zip(gt["row"].tolist(), gt["col"].tolist()): gtd[r].add(c)
off, need, mols = 0, set(sel.tolist()), {}
for c in sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl")):
    ids, bl = pickle.load(open(c, "rb"))
    for g in need:
        if off <= g < off + len(ids): mols[g] = bl[g - off]
    off += len(ids)
def work(g):
    m = Chem.Mol(mols[g]); W = size_class(m)
    if W == 0: return g, None
    p = pack_mols([m], W); mv = MolView(p["atoms"], p["adj"]); Pcol, _ = compute_P(cat, mv)
    alive = filter_alive(cat, mv, Pcol, ring_bonds(mv))
    return g, dict(b=match_b(cat, mv, Pcol), c=match_b(cat, mv, Pcol, alive), d=match_d(cat, mv), dnf=match_d(cat, mv, use_filter=False),
                   alive=int(alive.sum()), sup=int(cat.supported.sum()), natoms=mv.n, alive_set=np.nonzero(alive)[0].tolist())
if __name__ == "__main__":
    t = time.time()
    with mp.get_context("fork").Pool(NP) as pool: res = pool.map(work, [int(g) for g in sel], chunksize=2)
    rep = {k: [0, 0] for k in ("b", "c", "d", "dnf")}; falserej = 0; alive = 0; nm = 0; bad = []
    for g, r in res:
        if r is None: continue
        nm += 1; exp = {c for c in gtd[g] if Z["supported"][c]}; alive += r["alive"]
        falserej += len(exp - set(r["alive_set"]))
        for k in rep:
            hs = set(r[k]); rep[k][0] += len(hs - exp); rep[k][1] += len(exp - hs)
            if hs != exp and len(bad) < 10: bad.append((k, g, sorted(hs - exp)[:3], sorted(exp - hs)[:3]))
    out = dict(mols=nm, FP_FN=rep, filter_false_rejections=falserej, filter_alive_fraction=alive / (nm * int(Z["supported"].sum())), wall_s=time.time() - t, bad=bad)
    print(json.dumps(out)); json.dump(out, open(f"research/results/exp-003/test_v2_{NM}.json", "w"), indent=1)
