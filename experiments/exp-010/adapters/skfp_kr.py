"""W2: scikit-fingerprints KlekotaRothFingerprint (binary, dense uint8 [N, 4860]).
The library walks a pattern tree and skips a node (and its subtree) when the molecule's atom counts are below the node's `atom_requirements`.
Those counts use GetTotalNumHs() without explicit-H neighbours, so e.g. a [CH3] requirement fails on a deuterated methyl although the SMARTS
matches. To return the library's output, ours is: has-match of the flat 4860 SMARTS, then the bits whose tree path has an unmet requirement are
cleared (counts computed by the library's own method in the workers). Ancestor node patterns are not matched; whether that matters is what the
exactness gate (X0) measures."""
import numpy as np
from rdkit import Chem
from skfp.fingerprints import KlekotaRothFingerprint
from skfp.fingerprints.klekota_roth.smarts_tree import _load_tree

from .common import MatrixAdapter

N_BITS = 4860
_ROOT, _NAMES, _ATOM_KEYS = _load_tree()
KEYS = list(_ATOM_KEYS)
_LIB = KlekotaRothFingerprint()


def to_mol(smiles):                 # skfp.utils.ensure_mols
    return Chem.MolFromSmiles(smiles)


def atom_counts(mol):
    c = _LIB._count_atom_patterns(mol)
    return tuple(c[k] for k in KEYS)


def path_requirements():
    """int array [4860, len(KEYS)]: the largest requirement of each key on the tree path (root children .. terminal node) of each bit"""
    R = np.zeros((N_BITS, len(KEYS)), np.int32); seen = np.zeros(N_BITS, bool); col = {k: j for j, k in enumerate(KEYS)}

    def walk(node, req):
        if node.atom_requirements:
            req = req.copy()
            for k, v in node.atom_requirements.items():
                req[col[k]] = max(req[col[k]], v)
        if node.is_terminal:
            assert not seen[node.feature_bit], "feature bit on two tree nodes"
            R[node.feature_bit] = req; seen[node.feature_bit] = True
        for child in node.children:
            walk(child, req)

    for child in _ROOT.children:
        walk(child, np.zeros(len(KEYS), np.int32))
    assert seen.all()
    return R


class KlekotaRoth(MatrixAdapter):
    mol_fn = staticmethod(to_mol)
    extra_fn = staticmethod(atom_counts)

    def __init__(self):
        self.patterns = [str(s) for s in _LIB.get_feature_names_out()]
        assert len(self.patterns) == N_BITS
        R = path_requirements()
        # per key with any requirement: table[c] = packed mask of the bits satisfied when the molecule's count is c (c capped at the maximum)
        self.tables = [(j, np.stack([np.packbits(R[:, j] <= c) for c in range(int(R[:, j].max()) + 1)])) for j in range(len(KEYS)) if R[:, j].max() > 0]

    def consume(self, items, matrix, extra):
        """clears (in place) the bits the library's pruning would not set"""
        out = matrix.view(np.uint8); n = len(out)
        counts = np.array(extra, np.int64).reshape(n, len(KEYS))
        for a in range(0, n, 20000):
            c = counts[a:a + 20000]; mask = np.full((len(c), (N_BITS + 7) // 8), 255, np.uint8)
            for j, table in self.tables:
                mask &= table[np.minimum(c[:, j], len(table) - 1)]
            out[a:a + 20000] &= np.unpackbits(mask, axis=1, count=N_BITS)
        return out

    def corpus_extra(self, corpus):
        return corpus.extra.astype(np.int64)

    def library(self, items, n_jobs=22):
        return KlekotaRothFingerprint(n_jobs=n_jobs).transform(list(items))
