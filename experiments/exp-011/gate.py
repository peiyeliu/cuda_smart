#!/usr/bin/env python
"""exp-011 gate G0, native packer against the Python packer / the X0 references (untimed). env cs_v5, repo root / job snapshot:
  gate.py bytes   [--corpora edge,chembl,zinc] [--limit N]    items 1-4: .cspk sections, routing lists, blobs (22 threads; 1 thread on
                                                               chembl and edge), dm.to_mol reference, W2 extras
  gate.py digests [--workloads ...] [--corpora edge,chembl]   item 5: output digests of G and CE (d2, c2) on the native path against
                                                               exp-010 X0 (job 7l3v); u1155 / pains against the RDKit pool in this job
  gate.py micro                                                item 6: microseconds per molecule on perm1_100k, 1 and 22 threads
Results: $JOB_OUT/gate/*.jsonl ; exit 1 on any failure."""
import argparse, glob, hashlib, json, math, os, pickle, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); X10 = os.path.join(ROOT, "experiments/exp-010")
sys.path[:0] = [os.path.join(ROOT, "python"), X10, HERE]
import x0_gate                      # sets CUDA_SMARTS_NATIVE=1 and NVCC as in exp-010
from x0_gate import check_input, read
import numpy as np
from rdkit import Chem, rdBase, RDLogger
RDLogger.DisableLog("rdApp.*")
import cuda_smarts as cs
from cuda_smarts import pack_native
from cuda_smarts.pack import SECTIONS
import native_adapters as NA

REF = os.path.join(ROOT, "research/results/exp-010/exp-010-20261126-174739-7l3v/gate/ref_%s.json")
CORPUS = "data/exp010/corpus/"


def files_of(corpus):
    if corpus == "s100k":          # the seed-0 100k sample (M0): the first 100,000 lines of perm0_1m.smi
        return [CORPUS + "perm0_1m.smi"]
    f = sorted(glob.glob(CORPUS + ("edge.smi" if corpus == "edge" else corpus + "_*.smi"))); assert f, corpus
    return f


def sections(c):
    """sha256 of every section of every part of a PackedCorpus, as written to .cspk, plus routing lists and blobs"""
    h = lambda a: hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
    d = {"part%03d_W%d_%s" % (i, p["W"], s): h(p[s]) for i, p in enumerate(c.parts) for s in SECTIONS}
    d.update(n_parts=len(c.parts), fallback=h(c.fallback), invalid=h(c.invalid), blob_off=h(c.blob_off), blobs=h(c.blobs))
    return d


def first_difference(a, b, smiles):
    """the first differing molecule of two corpora (for the dump of a failed chunk)"""
    for key, x, y in (("fallback", a.fallback, b.fallback), ("invalid", a.invalid, b.invalid)):
        d = np.setxor1d(x, y)
        if len(d):
            i = int(d[0]); return dict(section=key, row=i, smiles=smiles[i])
    for pa, pb in zip(a.parts, b.parts):
        if not np.array_equal(pa["mol_gid"], pb["mol_gid"]):
            return dict(section="mol_gid", W=pa["W"])
        for k, g in enumerate(pa["mol_gid"].tolist()):
            for s in ("atoms", "adj"):
                x = pa[s][pa["atom_off"][k]:pa["atom_off"][k + 1]]; y = pb[s][pb["atom_off"][k]:pb["atom_off"][k + 1]]
                if x.shape != y.shape or x.tobytes() != y.tobytes():
                    return dict(section=s, row=g, smiles=smiles[g], python=repr(x[:8]), native=repr(y[:8]))
    for i in range(len(a)):
        if a.blob(i) != b.blob(i):
            ma, mb = (Chem.Mol(a.blob(i)), Chem.Mol(b.blob(i)))
            return dict(section="blobs", row=i, smiles=smiles[i], smiles_after_load=[Chem.MolToSmiles(ma), Chem.MolToSmiles(mb)])
    return None


def gate_bytes(a, out):
    failed = []; log = open(out + "/bytes.jsonl", "a")
    w1a, w2 = NA.get("w1a"), NA.get("w2")

    def rec(**kw):
        log.write(json.dumps(kw) + "\n"); log.flush()
        print("%s %-8s %-16s %-14s n=%d %s" % ("OK  " if kw["ok"] else "FAIL", kw["item"], kw["file"], kw.get("ref", ""), kw["n"], kw.get("note", "")), flush=True)
        if not kw["ok"]:
            failed.append((kw["item"], kw["file"]))

    common = dict(procs=a.procs, invalid="false")
    py = cs.Matcher([], "cpu", **common)
    nat = cs.Matcher([], "cpu", packer="native", **common)
    nat1 = cs.Matcher([], "cpu", packer="native", threads=1, **common)
    py_dm = cs.Matcher([], "cpu", mol_fn=w1a.mol_fn, **common)
    py_w2 = cs.Matcher([], "cpu", extra_fn=w2.extra_fn, **common)
    nat_w2 = cs.Matcher([], "cpu", packer="native", **dict(w2.native_kw, extra_fn=w2.extra_fn), **common)
    for m in (nat, nat1, nat_w2):
        assert m.info()["packer"] == "native", m.info()
    for corpus in a.corpora.split(","):
        for f in files_of(corpus):
            check_input(f); base = os.path.basename(f); smiles = [l[0] for l in read(f)][:a.limit or None]; n = len(smiles)
            # item 1 (all corpora) and item 4: the W2 matchers also pack, their extras are compared
            t = time.time(); cp = py_w2.pack(smiles); t_py = time.time() - t
            sp = sections(cp)
            t = time.time(); cn = nat_w2.pack(smiles); t_nat = time.time() - t
            sn = sections(cn); bad = sorted(k for k in set(sp) | set(sn) if sp.get(k) != sn.get(k))
            rec(item="item1", file=base, n=n, ok=not bad, ref="python", differing=bad, first=first_difference(cp, cn, smiles) if bad else None,
                n_fallback=len(cp.fallback), n_invalid=len(cp.invalid), sections=sn, untimed_py_s=t_py, untimed_native_s=t_nat)
            eq = (cp.extra.shape == cn.extra.shape) and np.array_equal(cp.extra, cn.extra, equal_nan=True)
            d = [] if eq else np.nonzero(~((cp.extra == cn.extra) | (np.isnan(cp.extra) & np.isnan(cn.extra))).all(axis=1))[0] if cp.extra.shape == cn.extra.shape else []
            rec(item="item4", file=base, n=n, ok=bool(eq), ref="w2 extras", n_diff=len(d), examples=[smiles[i] for i in d[:20]])
            if corpus != "zinc":      # item 2
                s1 = sections(nat1.pack(smiles)); bad = sorted(k for k in set(s1) | set(sn) if s1.get(k) != sn.get(k))
                rec(item="item2", file=base, n=n, ok=not bad, ref="1 thread", differing=bad)
            cd = py_dm.pack(smiles); sd = sections(cd); bad = sorted(k for k in set(sd) | set(sn) if sd.get(k) != sn.get(k))   # item 3
            rec(item="item3", file=base, n=n, ok=not bad, ref="dm.to_mol", differing=bad, first=first_difference(cd, cn, smiles) if bad else None)
            del cp, cn, cd
    for m in (py, nat, nat1, py_dm, py_w2, nat_w2):
        m.close()
    return failed


def rdkit_pool_matrix(A, items, procs):
    """arm P of exp-010 / R3: has-match matrix by an RDKit process pool"""
    import multiprocessing as mp
    with mp.get_context("fork").Pool(procs, _pool_init, (A.patterns,)) as pool:
        step = max(1, min(500, math.ceil(len(items) / (4 * procs))))
        bits = [b for b in pool.imap(_pool_task, (items[i:i + step] for i in range(0, len(items), step)))]
    return np.unpackbits(np.concatenate(bits), axis=1, count=len(A.patterns))


_Q = None


def _pool_init(patterns):
    global _Q
    RDLogger.DisableLog("rdApp.*"); _Q = [Chem.MolFromSmarts(s) for s in patterns]


def _pool_task(smiles):
    out = np.zeros((len(smiles), len(_Q)), bool)
    for i, s in enumerate(smiles):
        m = Chem.MolFromSmiles(s)
        if m is not None:
            out[i] = [m.HasSubstructMatch(q) for q in _Q]
    return np.packbits(out, axis=1)


def compare_ground_truth(A, matrix, base_row, n, name, out):
    """the RDKit-pool reference of the 1155 union against the archived ground truth of exp-001 (data/chembl36/gt/R3_full.npz), once per chunk;
    recorded, not part of the pass / fail verdict (the SMILES chunk files and the archive are compared by row number)"""
    f = "data/chembl36/gt/R3_full.npz"
    if not os.path.exists(f):
        rec = dict(file=name, archive="absent")
    else:
        g = np.load(f); r = g["row"]; k = (r >= base_row) & (r < base_row + n); T = np.zeros((n, len(A.patterns)), np.uint8); T[r[k] - base_row, g["col"][k]] = 1
        d = np.nonzero((T != matrix).any(axis=1))[0]
        rec = dict(file=name, archive_n_mols=int(g["n_mols"]) if "n_mols" in g.files else None, n=n, archive_hits=int(k.sum()), reference_hits=int(matrix.sum()),
                   differing_molecules=len(d), first=d[:20].tolist())
    open(out + "/ground_truth.jsonl", "a").write(json.dumps(rec) + "\n"); print("ground truth", rec, flush=True)


def gate_digests(a, out):
    failed = []; log = open(out + "/digests.jsonl", "a"); refs_out = {}
    for key in a.workloads.split(","):
        A = NA.get(key); matrix_key = key in ("u1155", "pains")
        for corpus in a.corpora.split(","):
            want = None if matrix_key else json.load(open(REF % corpus))[key]
            for arm, backend, kw in x0_gate.ARMS:
                m = NA.matcher(A, backend, "native", procs=a.procs, **kw); assert m.info()["packer"] == "native", m.info()
                for k, f in enumerate(files_of(corpus)[:a.max_files or None]):
                    check_input(f); base = os.path.basename(f)
                    lines = read(f)[:a.limit or (100000 if corpus == "s100k" else None)]
                    if A.invalid == "raise":
                        lines = [l for l in lines if Chem.MolFromSmiles(l[0]) is not None]
                    items = A.items([l[0] for l in lines], [l[1] for l in lines])
                    if matrix_key or a.limit or corpus == "s100k":
                        r = refs_out.get((key, base))
                        if r is None:
                            res = rdkit_pool_matrix(A, items, a.procs) if matrix_key else x0_gate.reference(A, key, items, a.procs, 1000)
                            r = refs_out[(key, base)] = A.digest(res)
                            if key == "u1155" and corpus == "chembl" and not a.limit:
                                compare_ground_truth(A, res, k * 250000, len(items), base, out)
                            del res
                    else:
                        r = want[k]
                    m.task_size = max(500, math.ceil(len(items) / a.tasks)); m.reset_stats(); t = time.time()
                    res = next(A.run([items], m)); wall = time.time() - t; d = A.digest(res); del res
                    ok = d == r
                    if not ok:
                        failed.append((key, base, arm))
                    log.write(json.dumps(dict(workload=key, corpus=corpus, file=base, arm=arm, n=len(items), digest=d, ref=r, ok=ok, untimed_wall_s=wall, info=m.info(), stats=m.stats)) + "\n"); log.flush()
                    print("%s %-11s %-16s %-6s n=%d (%.1f s)" % ("OK  " if ok else "FAIL", key, base, arm, len(items), wall), flush=True)
                m.close()
        if matrix_key:
            for corpus in a.corpora.split(","):
                names = [os.path.basename(f) for f in files_of(corpus)[:a.max_files or None]]
                p = out + "/ref_matrix_%s.json" % corpus; d = json.load(open(p)) if os.path.exists(p) else {}
                d[key] = [refs_out[(key, n)] for n in names]; json.dump(d, open(p, "w"), indent=1)
    return failed


def gate_micro(a, out):
    f = CORPUS + "perm1_100k.smi"; check_input(f); smiles = [l[0] for l in read(f)][:a.limit or None]; n = len(smiles); res = dict(n=n)
    from cuda_smarts.pack import pack_mols, size_class
    # Python packer, one process
    t = time.perf_counter(); mols = [Chem.MolFromSmiles(s) for s in smiles]; res["python_1_parse_us"] = (time.perf_counter() - t) / n * 1e6
    t = time.perf_counter()
    cls = np.array([size_class(m) if m.GetNumAtoms() else 0 for m in mols])
    parts = [(W, np.nonzero(cls == W)[0], pack_mols([mols[i] for i in np.nonzero(cls == W)[0]], W)) for W in (1, 2, 4) if (cls == W).any()]
    res["python_1_pack_us"] = (time.perf_counter() - t) / n * 1e6; del mols
    # the old path's hand-over: pickle in the worker, unpickle in the parent (tasks of n/16 molecules)
    t = time.perf_counter(); b = pickle.dumps(parts, protocol=pickle.HIGHEST_PROTOCOL); pickle.loads(b); res["python_ipc_pickle_roundtrip_us"] = (time.perf_counter() - t) / n * 1e6
    res["packed_bytes_per_molecule"] = len(b) / n
    # Python packer, 22 processes (the old path as it runs: wall per molecule, including IPC)
    with cs.Matcher([], "cpu", procs=22) as m:
        m._start_pool(); t = time.perf_counter(); m.pack(smiles); res["python_22_pack_wall_us_per_mol"] = (time.perf_counter() - t) / n * 1e6
        res["python_22_stats"] = {k: m.stats[k] for k in ("parse_s", "pack_s")}
    for th in (1, 22):
        rows = []
        for rep in range(4):
            parse = pack = 0.0; t0 = time.perf_counter()
            for i in range(0, n, max(1, math.ceil(n / 16))):
                r = pack_native.pack(smiles[i:i + math.ceil(n / 16)], th)
                parse += r["times"]["parse"][1] - r["times"]["parse"][0]; pack += r["times"]["pack"][1] - r["times"]["pack"][0]
            rows.append(((time.perf_counter() - t0) / n * 1e6, parse / n * 1e6, pack / n * 1e6))
        w, p, k = np.median(np.array(rows[1:]), axis=0)
        res.update({"native_%d_wall_us" % th: w, "native_%d_parse_us" % th: p, "native_%d_pack_us" % th: k})
        t = time.perf_counter(); j = pack_native.join(smiles); res["native_join_us"] = (time.perf_counter() - t) / n * 1e6
    res["native_note"] = "arrays are written directly into numpy memory of the calling process: no hand-over copy"
    json.dump(res, open(out + "/micro.json", "w"), indent=1); print(json.dumps(res, indent=1))
    return []


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("what", choices=["bytes", "digests", "micro"])
    ap.add_argument("--corpora", default=None); ap.add_argument("--workloads", default="w1a,w1b,w1b_default,w2,nc,u1155,pains"); ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--max-files", type=int, default=0, help="digests: only the first N files of each corpus (exp-015 check 3: first ChEMBL chunk)")
    ap.add_argument("--procs", type=int, default=22); ap.add_argument("--tasks", type=int, default=16); ap.add_argument("--out", default=os.environ.get("JOB_OUT"))
    a = ap.parse_args(); assert a.out, "no output directory"
    a.corpora = a.corpora or ("edge,chembl,zinc" if a.what == "bytes" else "edge,chembl")
    out = os.path.join(a.out, "gate"); os.makedirs(out, exist_ok=True)
    pack_native.load(); print("rdkit", rdBase.rdkitVersion, "native packer", pack_native.build(), flush=True)
    failed = dict(bytes=gate_bytes, digests=gate_digests, micro=gate_micro)[a.what](a, out)
    json.dump(dict(failed=failed), open(out + "/verdict_%s.json" % a.what, "w"))
    print("GATE %s" % a.what, "FAILED %s" % failed[:50] if failed else "PASSED", flush=True)
    sys.exit(1 if failed else 0)


if __name__ == "__main__": main()
