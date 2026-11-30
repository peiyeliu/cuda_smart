"""X1: packed fields == RDKit values, computed by an independent code path (different RDKit accessors than the packer).
usage: validate_pack.py --dir data/chembl36/packed [--limit N]"""
import argparse, glob, pickle, sys, json, numpy as np, multiprocessing as mp
sys.path.insert(0, "src")
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')   # RDKit GetExplicitValence deprecation warnings produced GBs of per-atom log lines
from cspk.pack import read_cspk
ap = argparse.ArgumentParser(); ap.add_argument("--dir", default="data/chembl36/packed"); ap.add_argument("--procs", type=int, default=22); ap.add_argument("--limit", type=int, default=0); ap.add_argument("--json", default="research/results/exp-002/x1_validation.json"); a = ap.parse_args()
FIELDS = ["Z", "degree", "total_degree", "total_H", "implicit_H", "h_atom", "charge", "total_valence", "flags", "ring_count", "min_ring", "ring_bonds", "hybrid", "hetero_nbrs", "aliph_hetero_nbrs", "isotope"]
_BL = None
def load_blobs():
    out = []
    import os
    for c in sorted(glob.glob(os.environ.get("PACK_CHUNKS", "data/chembl36/chunks") + "/chunk_*.pkl")): out += pickle.load(open(c, "rb"))[1]
    return out
def check(args):
    path, lo, hi = args
    P = read_cspk(path); W = P["W"]; bad = {f: 0 for f in FIELDS}; bad["adj"] = 0; n_atoms = 0
    for k in range(lo, hi):
        m = Chem.Mol(_BL[int(P["mol_gid"][k])]); o = int(P["atom_off"][k]); n = int(P["atom_off"][k + 1]) - o
        assert n == m.GetNumAtoms()
        A = P["atoms"][o:o + n]; ring_atoms = [set(r) for r in m.GetRingInfo().AtomRings()]
        ringb = {b.GetIdx() for b in m.GetBonds() if m.GetRingInfo().NumBondRings(b.GetIdx())}
        for i, a in enumerate(m.GetAtoms()):
            nbrs = [x for x in a.GetNeighbors()]
            rb = sum(1 for bnd in m.GetBonds() if bnd.GetIdx() in ringb and i in (bnd.GetBeginAtomIdx(), bnd.GetEndAtomIdx()))
            expect = dict(Z=a.GetAtomicNum(), degree=len(nbrs), total_degree=len(nbrs) + a.GetTotalNumHs(), total_H=a.GetNumExplicitHs() + a.GetNumImplicitHs() + sum(1 for x in nbrs if x.GetAtomicNum() == 1),
                          implicit_H=a.GetNumImplicitHs(), h_atom=a.GetNumExplicitHs() + a.GetNumImplicitHs(), charge=a.GetFormalCharge(), total_valence=a.GetExplicitValence() + a.GetImplicitValence(),
                          flags=int(a.GetIsAromatic()) | (int(any(i in r for r in ring_atoms)) << 1), ring_count=sum(1 for r in ring_atoms if i in r),
                          min_ring=min([len(r) for r in ring_atoms if i in r], default=0), ring_bonds=rb, hybrid=int(a.GetHybridization()),
                          hetero_nbrs=sum(1 for x in nbrs if x.GetAtomicNum() not in (1, 6)), aliph_hetero_nbrs=sum(1 for x in nbrs if x.GetAtomicNum() not in (1, 6) and not x.GetIsAromatic()), isotope=a.GetIsotope())
            for f in FIELDS:
                if int(A[f][i]) != expect[f]: bad[f] += 1
        # adjacency: rebuild from bond list with BondType names
        exp = np.zeros((n, 6, W), np.uint64)
        for b in m.GetBonds():
            t = str(b.GetBondType()); r = {"SINGLE": 0, "DOUBLE": 1, "TRIPLE": 2, "AROMATIC": 3}.get(t, 4)
            for x, y in ((b.GetBeginAtomIdx(), b.GetEndAtomIdx()), (b.GetEndAtomIdx(), b.GetBeginAtomIdx())):
                exp[x, r, y // 64] |= np.uint64(1 << (y % 64))
                if b.GetIdx() in ringb: exp[x, 5, y // 64] |= np.uint64(1 << (y % 64))
        if not np.array_equal(exp, P["adj"][o:o + n]): bad["adj"] += 1
        n_atoms += n
    return bad, hi - lo, n_atoms
if __name__ == "__main__":
    _BL = load_blobs()
    jobs = []
    for path in sorted(glob.glob(f"{a.dir}/chunk_*.cspk")):
        n = int(read_cspk(path)["n_mols"]); n = min(n, a.limit) if a.limit else n
        jobs += [(path, k, min(k + 5000, n)) for k in range(0, n, 5000)]
    with mp.get_context("fork").Pool(a.procs) as pool: res = pool.map(check, jobs)
    tot = {k: sum(r[0][k] for r in res) for k in res[0][0]}; nm = sum(r[1] for r in res); na = sum(r[2] for r in res)
    out = dict(mols_checked=nm, atoms_checked=na, mismatches=tot, ok=all(v == 0 for v in tot.values())); print(json.dumps(out))
    json.dump(out, open(a.json, "w"), indent=1)
