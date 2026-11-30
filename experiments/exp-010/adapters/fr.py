"""NC: RDKit's 85 fr_ functional-group counts (rdkit.Chem.Fragments), binarised (count > 0). Output: uint8 [N, 85] in Fragments.fns order."""
from multiprocessing import Pool
import numpy as np
from rdkit import Chem
from rdkit.Chem import Fragments

from .common import MatrixAdapter


def to_mol(smiles):
    return Chem.MolFromSmiles(smiles)


def _row(smiles):
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise ValueError("invalid SMILES: %r" % smiles)
    return np.array([fn(m) > 0 for _, fn in Fragments.fns], np.uint8)


def patterns():
    """SMARTS of FragmentDescriptors.csv in the order of Fragments.fns, checked against the query each function holds"""
    rows = {}
    for line in open(Fragments.defaultPatternFileName):
        p = line.split("\t")
        if line and line[0] != "#" and len(p) >= 3:
            rows[p[0].replace("=", "_").replace("-", "_")] = p[2].strip()
    out = []
    for name, fn in Fragments.fns:
        q = next(d for d in fn.__defaults__ if isinstance(d, Chem.Mol))
        assert Chem.MolToSmarts(q) == Chem.MolToSmarts(Chem.MolFromSmarts(rows[name])), name
        out.append(rows[name])
    return out


class FragmentsBinary(MatrixAdapter):
    mol_fn = staticmethod(to_mol)

    def __init__(self):
        self.patterns = patterns()
        assert len(self.patterns) == len(Fragments.fns) == 85

    def library(self, items, n_jobs=22, pool=None):
        if pool is not None:
            rows = pool.map(_row, items)
        else:
            with Pool(n_jobs) as p:
                rows = p.map(_row, items)
        return np.array(rows, np.uint8).reshape(len(items), 85)
