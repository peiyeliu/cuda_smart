"""Fallback-tail hypothesis test: per-(molecule, pattern) RDKit HasSubstructMatch times for the molecules the GPU path hands to RDKit (>256 atoms) in the seed-0 100k sample x 1155 patterns, single core.
Reports total CPU-s, the longest pairs and what the critical path of 16 workers would be with perfect balance vs the longest single pair/molecule."""
import csv, json, sys, time, numpy as np
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
fb = np.load("data/chembl36/packed256_100k/fallback_idx.npy"); BO = np.load("data/chembl36/blobs.off.npy", mmap_mode="r"); BL = np.memmap("data/chembl36/blobs.bin", np.uint8, "r")
Q = [Chem.MolFromSmarts(r["smarts"]) for r in csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))]
rows = []; mol_t = []
for g in fb:
    m = Chem.Mol(bytes(BL[BO[g]:BO[g + 1]])); tm = 0.0
    for p, q in enumerate(Q):
        t0 = time.perf_counter(); m.HasSubstructMatch(q); dt = time.perf_counter() - t0; tm += dt; rows.append((dt, int(g), p, m.GetNumAtoms()))
    mol_t.append((tm, int(g), m.GetNumAtoms()))
rows.sort(reverse=True); mol_t.sort(reverse=True); tot = sum(r[0] for r in rows)
out = dict(n_molecules=len(fb), pairs=len(rows), total_cpu_s=tot, top_pairs=[dict(s=r[0], gid=r[1], pat=r[2], atoms=r[3]) for r in rows[:10]], top_molecules=[dict(s=r[0], gid=r[1], atoms=r[2]) for r in mol_t[:5]],
           perfect_16_workers_s=tot / 16, longest_single_pair_s=rows[0][0], longest_molecule_s=mol_t[0][0], pairs_over_100ms=sum(1 for r in rows if r[0] > 0.1), cpu_s_in_pairs_over_100ms=sum(r[0] for r in rows if r[0] > 0.1))
json.dump(out, open("research/results/exp-004/fsched/pair_times.json", "w"), indent=1); print(json.dumps({k: v for k, v in out.items() if k not in ("top_pairs", "top_molecules")}), "\ntop pairs:", [(round(r[0], 3), r[2], r[3]) for r in rows[:5]])
