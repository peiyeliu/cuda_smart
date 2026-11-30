"""exp-007 C1 gate: every ChEMBL 36 molecule with 257..1024 heavy atoms (and, for reference, how many are >1024 / class-0 for other reasons) x 1155 patterns,
GPU mode 13 (b2-big, global-memory molecule tile, W=8/16) vs the archived R3_full ground truth. Budget escapes are answered by RDKit and counted.
usage: c1_gate.py [--budget 1000000] [--warps 8] [--out research/results/exp-007/C]"""
import argparse, csv, glob, json, os, pickle, sys, time, numpy as np
sys.path.insert(0, "python")
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
ap = argparse.ArgumentParser(); ap.add_argument("--budget", type=int, default=1_000_000); ap.add_argument("--warps", type=int, default=8)
ap.add_argument("--out", default=os.environ.get("JOB_OUT", "research/results/exp-007/C")); ap.add_argument("--catalog", default="experiments/exp-003/catalog/catalog_v2.npz"); a = ap.parse_args()
from cuda_smarts import gpu
from cuda_smarts.pack import pack_mols
os.makedirs(a.out, exist_ok=True)
gid, mols, off = [], [], 0; n_over = 0; sizes = []
for f in sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl")):
    ids, blobs = pickle.load(open(f, "rb"))
    for j, b in enumerate(blobs):
        # atom count from the blob header is not cheap; use RDKit (only molecules the packer skips, i.e. > 256 atoms, are kept)
        m = Chem.Mol(b); n = m.GetNumAtoms()
        if n > 256:
            sizes.append(n)
            if n > 1024: n_over += 1
            else: gid.append(off + j); mols.append(m)
    off += len(blobs)
print("molecules > 256 atoms:", len(sizes), " of which > 1024:", n_over, " GPU path set:", len(mols), flush=True)
v = np.load(a.catalog); G = gpu.GpuCatalog(v, limit_envs=False); G.set_perm(G.cost_perm()); G.set_sched()
gpu.lib().cs_set_mode(13); gpu.lib().cs_set_warps(a.warps)
gt = np.load("data/chembl36/gt/R3_full.npz"); gr, gc = gt["row"].astype(np.int64), gt["col"].astype(np.int64)
sel = np.isin(gr, np.array(gid)); exp = set(zip(gr[sel].tolist(), gc[sel].tolist()))
sup = np.asarray(v["supported"]).astype(bool); exp = {(r, c) for r, c in exp if sup[c]}
got, esc_all, t_gpu = set(), [], 0.0
for W, lo, hi in ((8, 257, 512), (16, 513, 1024)):
    idx = [i for i, m in enumerate(mols) if lo <= m.GetNumAtoms() <= hi]
    if not idx: continue
    for s in range(0, len(idx), 64):    # small chunks keep the per-block scratch and the transfers small
        part = idx[s:s + 64]; p = pack_mols([mols[i] for i in part], W); p["n_mols"] = len(part); p["W"] = W; p["n_atoms"] = int(p["atom_off"][-1])
        t0 = time.perf_counter(); hits, esc, tm, k = gpu.match(G, gpu.GpuChunk(p), budget=a.budget); t_gpu += time.perf_counter() - t0
        bits = np.unpackbits(hits.view(np.uint8), axis=1, bitorder="little")[:, :G.M]
        r, c = np.nonzero(bits); got |= {(gid[part[x]], int(y)) for x, y in zip(r, c)}
        for mi, pi in esc: esc_all.append((gid[part[int(mi)]], int(pi), part[int(mi)]))
rows = list(csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))); Q = {}
t0 = time.perf_counter(); gm = {g: m for g, m in zip(gid, mols)}
for g, pi, _ in esc_all:
    Q.setdefault(pi, Chem.MolFromSmarts(rows[pi]["smarts"]))
    if gm[g].HasSubstructMatch(Q[pi]): got.add((g, pi))
    else: got.discard((g, pi))
t_fb = time.perf_counter() - t0
unsup = [c for c in np.nonzero(~sup)[0]]   # patterns the compiler leaves to RDKit are not part of the gate (same for every size class)
fp, fn = len(got - exp), len(exp - got)
rec = dict(n_gt_mols=len(sizes), n_over_1024=n_over, n_gpu_mols=len(mols), n_by_W8=sum(1 for m in mols if m.GetNumAtoms() <= 512), n_pairs=len(mols) * int(sup.sum()), gt_hits=len(exp), tool_hits=len(got), FP=fp, FN=fn,
           n_escapes=len(esc_all), gpu_s=t_gpu, rdkit_escape_s=t_fb, budget=a.budget, warps=a.warps, max_atoms=int(max(m.GetNumAtoms() for m in mols)))
print(json.dumps(rec)); json.dump(rec, open(os.path.join(a.out, "c1_gate.json"), "w"), indent=1)
sys.exit(0 if (fp, fn) == (0, 0) else 1)
