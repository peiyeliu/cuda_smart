"""E3 GPU rows: our GPU c2 / d2 and nvMolKit 0.7.0 (lib DFS) on the fuzzed SMARTS vs the stored RDKit GT (<worker-1>'s campaign). Same batches/rows/compiler as fuzz_run.py.
Escaped pairs and >256-atom molecules are answered by RDKit (= GT), as for the CPU arms. nvMolKit: patterns it rejects (exception) are counted per reason; accepted ones are compared.
usage: fuzz_gpu.py --batches 0:100 [--arms c2,d2,nv] [--gtdir data/edge/gt] -> research/results/exp-004/fuzz_gpu/batch_NNNN.json"""
import argparse, gzip, json, os, pickle, sys, csv, collections, time, numpy as np
sys.path.insert(0, "src"); sys.path.insert(0, "experiments/exp-004")
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
ap = argparse.ArgumentParser(); ap.add_argument("--batches", default="0:1"); ap.add_argument("--arms", default="c2,d2,nv"); ap.add_argument("--bs", type=int, default=1000)
ap.add_argument("--patterns", default="research/results/exp-004/fuzz/patterns.tsv.gz"); ap.add_argument("--edge", default="data/edge/edge100k.pkl"); ap.add_argument("--gtdir", default="data/edge/gt")
ap.add_argument("--reports", default="research/results/exp-004/fuzz/reports"); ap.add_argument("--out", default="research/results/exp-004/fuzz_gpu"); ap.add_argument("--budget", type=int, default=100000); ap.add_argument("--nv-api", default="raw", choices=["raw", "lib"], help="raw = index-preserving hasSubstructMatch matrix (default); lib = SubstructLibrary (indices can shift if the library skips molecules)")
A = ap.parse_args(); os.makedirs(A.out, exist_ok=True)
E = pickle.load(open(A.edge, "rb")); BL = E["blobs"]; N = len(BL); PATS = [l.rstrip("\n").split("\t") for l in gzip.open(A.patterns, "rt")][1:]
MODE = dict(c2=9, d2=6)
def pack_edge():
    from cspk.pack import pack_mols, size_class
    mols = [Chem.Mol(b) for b in BL]; cls = np.array([size_class(m) for m in mols]); chunks = []
    for W in (1, 2, 4):
        idx = np.nonzero(cls == W)[0]
        for k in range(0, len(idx), 50000):
            s = idx[k:k + 50000]; p = pack_mols([mols[i] for i in s], W); p.update(W=W, n_mols=len(s), n_atoms=len(p["atoms"]), mol_gid=s.astype(np.uint32)); chunks.append(p)
    return mols, chunks, np.nonzero(cls == 0)[0]
def main():
    from cspk import gpu
    from cspk.compile2 import compile_v2
    mols, chunks, big = pack_edge(); gch = [gpu.GpuChunk(p) for p in chunks]
    fr = {r["predicate"]: float(r["frac_atoms_100k"]) for r in csv.DictReader(open("research/results/exp-003/seed1_stats/e7_predicates.csv"))}
    nv = None
    if "nv" in A.arms.split(","):
        from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
        from nvmolkit.substruct_library import SubstructLibrary
        for m in mols: Chem.GetSymmSSSR(m)
        nv = (hasSubstructMatch, SubstructSearchConfig, SubstructLibrary)
    b0, b1 = map(int, A.batches.split(":"))
    for b in range(b0, b1):
        t0 = time.time(); rep0 = json.load(open(f"{A.reports}/batch_{b:04d}.json")); drop = set(rep0.get("gt_timeout_ids", []))
        allrows = PATS[b * A.bs:(b + 1) * A.bs]; rows = [r for r in allrows if int(r[0]) not in drop]; sm = [r[2] for r in rows]; P = len(sm)
        gtz = np.load(f"{A.gtdir}/gt_b{b:04d}.npz"); gt = np.unpackbits(gtz["bits"], axis=1)[:, :N].astype(bool); assert gt.shape[0] == P, (gt.shape, P)
        flagged = set(rep0.get("gt_timeout_pairs_patterns", []))            # patterns whose GT was cut by the watchdog (excluded from the comparison, as in the CPU campaign)
        keep = np.array([int(r[0]) not in flagged for r in rows])
        subs = []; sup = np.zeros(P, bool)
        def split(ids):
            C, cp, reasons, Z = compile_v2(sm, fr, keep=ids); K, R = int(Z["n_pred"]), int(Z["n_env"])
            if (K > 1000 or K + R > 1300) and len(ids) > 1: h = len(ids) // 2; split(ids[:h]); split(ids[h:]); return
            subs.append((ids, Z)); sup[:] |= np.asarray(Z["supported"]).astype(bool)
        step = 250
        for k0 in range(0, P, step): split(list(range(k0, min(P, k0 + step))))
        sup &= keep
        rep = dict(batch=b, n_patterns=P, n_supported=int(sup.sum()), n_subcatalogs=len(subs), arms={})
        Gs = []
        for ids, Z in subs:
            G = gpu.GpuCatalog(Z); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(Z); G.set_trie(Z); G.set_rq(Z); Gs.append(G)
        for arm in A.arms.split(","):
            if arm == "nv": continue
            gpu.lib().cs_set_mode(MODE[arm]); gpu.lib().cs_set_warps(8); got = np.zeros((P, N), bool); esc = 0; t1 = time.time()
            for G in Gs:
                for ch, p in zip(gch, chunks):
                    cm, cpat, e, tm, k = gpu.match_coo(G, ch, budget=A.budget); got[cpat, p["mol_gid"][cm]] = True; esc += k
                    for li, pt in e: got[pt, p["mol_gid"][li]] = gt[pt, p["mol_gid"][li]]
            for i in big: got[sup, i] = gt[sup, i]
            fp = got & ~gt & sup[:, None]; fn = gt & ~got & sup[:, None]; bad = np.argwhere(fp | fn)
            rep["arms"][arm] = dict(FP=int(fp.sum()), FN=int(fn.sum()), escapes=esc, wall_s=time.time() - t1, patterns_with_disagreement=int((fp | fn).any(1).sum()),
                                    examples=[[int(rows[p][0]), int(m), "FP" if fp[p, m] else "FN"] for p, m in bad[:40]])
        if nv is not None:
            hasSub, Cfg, Lib = nv; qs = [Chem.MolFromSmarts(s) for s in sm]; ok = []; rej = collections.Counter(); probe = mols[:200]
            for i, q in enumerate(qs):
                if not keep[i] or q is None: continue
                try: hasSub(probe, [q], Cfg()); ok.append(i)
                except Exception as ex: rej[str(ex)[:60]] += 1
            got = np.zeros((P, N), bool); t1 = time.time()
            if A.nv_api == "lib":
                lib = Lib(Cfg(batchSize=4096, algorithm="dfs"), True); lib.addMols(mols); lib.finalize(); futs = {i: lib.getMatches(qs[i]) for i in ok}
                for i, f in futs.items():
                    idx = np.asarray(f.result(), np.int64)
                    if len(idx): got[i, idx] = True
                del lib
            else:
                cfg = Cfg(batchSize=4096, algorithm="dfs"); qok = [qs[i] for i in ok]
                for s0 in range(0, N, 50000):
                    r = np.asarray(hasSub(mols[s0:s0 + 50000], qok, cfg)).astype(bool)      # [mols, patterns], index-preserving
                    mi, pj = np.nonzero(r); got[np.array(ok)[pj], mi + s0] = True
            msk = np.zeros(P, bool); msk[ok] = True; fp = got & ~gt & msk[:, None]; fn = gt & ~got & msk[:, None]; bad = np.argwhere(fp | fn)
            pp = {int(rows[p][0]): dict(smarts=rows[p][2], FP=int(fp[p].sum()), FN=int(fn[p].sum()), first_mol=int(np.nonzero(fp[p] | fn[p])[0][0])) for p in np.nonzero((fp | fn).any(1))[0]}
            rep["arms"]["nv"] = dict(answered_patterns=len(ok), rejected=dict(rej), FP=int(fp.sum()), FN=int(fn.sum()), wall_s=time.time() - t1, patterns_with_disagreement=int((fp | fn).any(1).sum()), per_pattern=pp,
                                     examples=[[int(rows[p][0]), int(m), "FP" if fp[p, m] else "FN"] for p, m in bad[:40]])
        rep["wall_s"] = time.time() - t0; json.dump(rep, open(f"{A.out}/batch_{b:04d}.json", "w"))
        print(json.dumps({"batch": b} | {a: (v["FP"], v["FN"]) for a, v in rep["arms"].items()}), flush=True)
if __name__ == "__main__": main()
