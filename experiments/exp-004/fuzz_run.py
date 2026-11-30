"""E3 fuzz runner. For pattern batches (1000 patterns each, ids b*1000..): compile (compiler v2, seed-1 stats), run the CPU engine arms on the edge-case set,
RDKit GT (HasSubstructMatch, all patterns incl. those our compiler rejects), compare; store GT bit-matrix (packbits) and a JSON report per batch.
usage: fuzz_run.py --batches 0:5 [--arms cpu-d2,cpu-c2] [--threads 16] [--gt-procs 22] [--budget 100000]"""
import argparse, gzip, json, os, pickle, sys, time, csv, collections, multiprocessing as mp, numpy as np
sys.path.insert(0, "src"); sys.path.insert(0, "experiments/exp-004")
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
ap = argparse.ArgumentParser(); ap.add_argument("--batches", default="0:1"); ap.add_argument("--arms", default="cpu-d2,cpu-c2"); ap.add_argument("--threads", type=int, default=16)
ap.add_argument("--gt-procs", type=int, default=22); ap.add_argument("--budget", type=int, default=100000); ap.add_argument("--bs", type=int, default=1000)
ap.add_argument("--patterns", default="research/results/exp-004/fuzz/patterns.tsv.gz"); ap.add_argument("--edge", default="data/edge/edge100k.pkl"); ap.add_argument("--max-mols", type=int, default=0)
ap.add_argument("--out", default="research/results/exp-004/fuzz/reports"); ap.add_argument("--gtdir", default="data/edge/gt"); ap.add_argument("--no-gt-store", action="store_true")
A = ap.parse_args(); os.makedirs(A.out, exist_ok=True); os.makedirs(A.gtdir, exist_ok=True)
E = pickle.load(open(A.edge, "rb")); BL = E["blobs"][:A.max_mols] if A.max_mols else E["blobs"]; N = len(BL)
PATS = [l.rstrip("\n").split("\t") for l in gzip.open(A.patterns, "rt")][1:]
QS = []
def gt_task(rng):
    lo, hi = rng; out = []
    for i in range(lo, hi):
        m = Chem.Mol(BL[i])
        for p, q in enumerate(QS):
            if m.HasSubstructMatch(q): out.append((i, p))
    return out
def pack_edge():
    from cspk.pack import pack_mols, size_class
    mols = [Chem.Mol(b) for b in BL]; cls = np.array([size_class(m) for m in mols]); chunks = []
    for W in (1, 2, 4):
        idx = np.nonzero(cls == W)[0]
        for k in range(0, len(idx), 50000):
            s = idx[k:k + 50000]; p = pack_mols([mols[i] for i in s], W); p.update(W=W, n_mols=len(s), mol_gid=s.astype(np.uint32)); chunks.append(p)
    return chunks, np.nonzero(cls == 0)[0]
def main():
    from cspk import cpu
    from cspk.compile2 import compile_v2
    chunks, big = pack_edge(); fr = {r["predicate"]: float(r["frac_atoms_100k"]) for r in csv.DictReader(open("research/results/exp-003/seed1_stats/e7_predicates.csv"))}
    b0, b1 = map(int, A.batches.split(":")); arms = A.arms.split(","); pool = None
    for b in range(b0, b1):
        t0 = time.time(); rows = PATS[b * A.bs:(b + 1) * A.bs]
        if not rows: break
        from fuzz_prescreen import prescreen
        slow = prescreen([r[2] for r in rows], A.edge); rows = [r for i, r in enumerate(rows) if i not in slow]; slow_ids = [int(PATS[b * A.bs + i][0]) for i in sorted(slow)]
        sm = [r[2] for r in rows]; P = len(sm)
        C, cp, reasons, Z = compile_v2(sm, fr); sup = np.asarray(Z["supported"]).astype(bool); t_comp = time.time() - t0
        global QS; QS = [Chem.MolFromSmarts(s) for s in sm]
        t1 = time.time()
        from gt_supervised import gt_all
        gt, flagged, slow_tasks = gt_all(BL, sm, A.gt_procs); sup &= ~np.isin(np.arange(P), list(flagged))
        t_gt = time.time() - t1
        if not A.no_gt_store: np.savez_compressed(f"{A.gtdir}/gt_b{b:04d}.npz", bits=np.packbits(gt, axis=1), n_mols=N, n_pat=P)
        rep = dict(batch=b, n_patterns=P, gt_timeout_ids=slow_ids, gt_timeout_pairs_patterns=[int(rows[p][0]) for p in sorted(flagged)], gt_slow_tasks=len(slow_tasks), n_supported=int(sup.sum()), unsupported={r: int((np.array([reasons.get(p, "") for p in range(P)]) == r).sum()) for r in set(reasons.values())},
                   gt_pairs=int(gt.sum()), gt_patterns_with_hit=int(gt.any(1).sum()), t_compile=t_comp, t_gt=t_gt, arms={})
        cat = cpu.CpuCatalog(Z)
        for arm in arms:
            t2 = time.time(); got = np.zeros((P, N), bool); esc = 0
            for ch in chunks:
                h, e, st = cpu.match(cat, ch, arm, A.budget, A.threads); bits = np.unpackbits(h.view(np.uint8), axis=1, bitorder="little")[:, :P]
                r, c = np.nonzero(bits); got[c, ch["mol_gid"][r]] = True
                esc += len(e)
                for a_, p_ in e: got[p_, ch["mol_gid"][a_]] = gt[p_, ch["mol_gid"][a_]]   # escaped pair answered by RDKit (= GT by construction)
            for i in big: got[sup, i] = gt[sup, i]     # >256-atom molecules go to RDKit
            fp = got & ~gt & sup[:, None]; fn = gt & ~got & sup[:, None]
            bad = np.argwhere(fp | fn)
            rep["arms"][arm] = dict(FP=int(fp.sum()), FN=int(fn.sum()), escapes=esc, wall_s=time.time() - t2, patterns_with_disagreement=int((fp | fn).any(1).sum()),
                                    examples=[[int(rows[p][0]), int(m), "FP" if fp[p, m] else "FN"] for p, m in bad[:40]])
        json.dump(rep, open(f"{A.out}/batch_{b:04d}.json", "w"))
        print(json.dumps({k: rep[k] for k in ("batch", "n_supported", "gt_pairs", "t_gt")} | {a: (v["FP"], v["FN"], v["escapes"]) for a, v in rep["arms"].items()}), flush=True)
if __name__ == "__main__": main()
