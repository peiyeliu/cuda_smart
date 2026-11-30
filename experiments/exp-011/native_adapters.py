"""exp-011: the exp-010 adapters (unchanged, imported from experiments/exp-010) with what the native packer needs.

    from native_adapters import get, matcher            # sys.path: <repo>/python, experiments/exp-010, experiments/exp-011
    A = get("w2")                                        # w1a | w1b | w1b_default | w2 | nc | u1155 (the matching benchmark) | pains
    m = matcher(A, "cuda", "native", procs=22)           # packer "python" gives exactly the exp-010 matcher

Path per adapter on the native packer (design 12.4 table; W1a and W2 depend on gate items 3 and 4):
  w1a          dm.to_mol declared equivalent to Chem.MolFromSmiles; extras: validity only, from the packer: no Python Mol
  w1b*         native parse and pack; the six descriptors stay in Python (worker pool, second parse)
  w2           atom counts of skfp's requirement filter derived from the packed arrays: no Python Mol
  nc, u1155,
  pains        no extras: no Python Mol"""
import csv, os
import numpy as np
from rdkit import Chem

from adapters import get as get10
from adapters.common import MatrixAdapter, ROOT
from adapters.fr import to_mol

UNION_CSV = os.path.join(ROOT, "experiments/exp-001/catalogs/union.csv")        # the 1155-pattern union of the paper


def union_rows():
    return list(csv.DictReader(open(UNION_CSV)))


class _Union(MatrixAdapter):
    mol_fn = staticmethod(to_mol)

    def __init__(self, patterns):
        self.patterns = patterns


def valid_packed(atom_off, atoms):
    return [()] * (len(atom_off) - 1)


class KlekotaCounts:
    """skfp's KlekotaRothFingerprint._count_atom_patterns evaluated on atom records: every count depends only on (Z, aromatic flag,
    total H count without explicit neighbours, sign of the charge) of each atom"""
    def __init__(self):
        from adapters.skfp_kr import KEYS
        self.keys = KEYS; self.col = {k: j for j, k in enumerate(KEYS)}; self.table = Chem.GetPeriodicTable(); self.cache = {}

    def vector(self, code):
        z, arom, h, sign = code & 255, (code >> 8) & 1, (code >> 9) & 255, ((code >> 17) & 3) - 1
        v = np.zeros(len(self.keys), np.int32); col = self.col
        s = self.table.GetElementSymbol(int(z))
        s = s.lower() if arom else s
        names = [s, "[#%d]" % z, "[%s&H%d]" % (s, h)]
        if sign:
            names.append("[%s&%s]" % (s, "+" if sign > 0 else "-"))
        for n in names:
            if n in col:
                v[col[n]] += 1
        if z != 1:
            v[col["[!#1]"]] += 1
        return v

    def __call__(self, atom_off, atoms):
        n = len(atom_off) - 1
        code = (atoms["Z"].astype(np.int64) | ((atoms["flags"] & 1).astype(np.int64) << 8) | (atoms["h_atom"].astype(np.int64) << 9)
                | ((np.sign(atoms["charge"].astype(np.int64)) + 1) << 17))
        u, inv = np.unique(code, return_inverse=True)
        cum = np.zeros((len(code) + 1, len(self.keys)), np.int32)
        if len(u):
            for c in u.tolist():
                if c not in self.cache:
                    self.cache[c] = self.vector(c)
            np.cumsum(np.stack([self.cache[c] for c in u.tolist()])[inv], axis=0, out=cum[1:])
        off = np.asarray(atom_off, np.int64)
        return list(map(tuple, (cum[off[1:]] - cum[off[:-1]]).tolist())) if n else []


def get(key):
    if key == "u1155":
        A = _Union([r["smarts"] for r in union_rows()]); assert len(A.patterns) == 1155
    elif key == "pains":
        A = _Union([r["smarts"] for r in union_rows() if "PAINS" in r["families"].upper()])
    else:
        A = get10(key)
    A.key = key
    A.native_kw = dict(mol_fn_native=True)
    if key == "w1a":
        A.native_kw["extra_packed"] = valid_packed
    elif key == "w2":
        A.native_kw["extra_packed"] = KlekotaCounts()
    return A


def matcher(A, backend, packer, **kw):
    if packer == "native":
        kw = dict(A.native_kw, **kw)
    return A.matcher(backend, packer=packer, **kw)
