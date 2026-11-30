"""E0: parse the E&R reduced set (SIGMo repo data files at the pinned commit), write RDKit blob chunks (same format as ChEMBL), stats, compile the 618 queries (compiler v2, ChEMBL seed-1 predicate statistics) -> data/er/*, research/results/exp-005/data/stats.json."""
import sys, csv, json, pickle, os, collections, numpy as np
sys.path.insert(0, "src")
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
smi = [l.rstrip("\n") for l in open("data/er/data.smarts") if l.strip()]; sma = [l.rstrip("\n") for l in open("data/er/query.smarts") if l.strip()]
ids, blobs, nat, fails = [], [], [], []
for i, s in enumerate(smi):
    m = Chem.MolFromSmiles(s)
    if m is None: fails.append(i); continue
    ids.append(i); blobs.append(m.ToBinary()); nat.append(m.GetNumHeavyAtoms())
os.makedirs("data/er/chunks", exist_ok=True); pickle.dump((ids, blobs), open("data/er/chunks/chunk_000.pkl", "wb"), protocol=4)
nat = np.array(nat); qs = [Chem.MolFromSmarts(s) for s in sma]; qbad = [i for i, q in enumerate(qs) if q is None]
st = dict(molecules_file=len(smi), parsed=len(ids), failed=len(fails), fail_rate=len(fails) / len(smi), heavy_mean=float(nat.mean()), heavy_pcts={str(q): float(np.percentile(nat, q)) for q in (1, 25, 50, 75, 99, 99.9)}, heavy_max=int(nat.max()),
          n_gt64=int((nat > 64).sum()), n_gt128=int((nat > 128).sum()), n_gt256=int((nat > 256).sum()), queries_file=len(sma), queries_parsed=len(sma) - len(qbad), queries_failed=len(qbad),
          query_atoms_mean=float(np.mean([q.GetNumAtoms() for q in qs if q is not None])), query_atoms_max=max(q.GetNumAtoms() for q in qs if q is not None), single_atom_queries=sum(1 for q in qs if q is not None and q.GetNumAtoms() == 1),
          recursive_queries=sum(1 for s in sma if "$(" in s), pairs=len(ids) * (len(sma) - len(qbad)))
from cspk.compile2 import compile_v2
fr = {r["predicate"]: float(r["frac_atoms_100k"]) for r in csv.DictReader(open("research/results/exp-003/seed1_stats/e7_predicates.csv"))}
good = [s for s, q in zip(sma, qs) if q is not None]; C, cp, reasons, Z = compile_v2(good, fr); sup = np.asarray(Z["supported"]).astype(bool)
st.update(compiled_supported=int(sup.sum()), compiler_rejected=int((~sup).sum()), K=int(Z["n_pred"]), R=int(Z["n_env"]), rejected_reasons=dict(collections.Counter(str(r)[:80] for r, s in zip(reasons, sup) if not s)) if not sup.all() else {})
os.makedirs("research/results/exp-005/data", exist_ok=True); np.savez("data/er/catalog_v2_er.npz", **Z); json.dump(st, open("research/results/exp-005/data/stats.json", "w"), indent=1); print(json.dumps({k: v for k, v in st.items() if k != "rejected_reasons"}))
