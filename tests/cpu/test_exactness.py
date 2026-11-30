import numpy as np
from rdkit import Chem
from cuda_smarts.exactness import compare, minimise

def test_compare_counts_fp_fn():
    gt = (np.array([0, 0, 1]), np.array([3, 4, 3])); tool = (np.array([0, 1, 2]), np.array([3, 3, 5]))   # tool misses (0,4), adds (2,5)
    res, per_pat, fp, fn = compare(tool, gt, n_mols=3, n_pat=10)
    assert (res["FP"], res["FN"], res["gt_hits"], res["tool_hits"]) == (1, 1, 3, 3)
    assert per_pat[5] == (1, 0) and per_pat[4] == (0, 1)

def test_compare_masks():
    gt = (np.array([0, 1]), np.array([1, 2])); tool = (np.array([0]), np.array([1]))
    mask = np.array([True, True, False])                      # pattern 2 unsupported by the tool -> excluded, not an FN
    res, *_ = compare(tool, gt, 2, 3, pattern_mask=mask); assert res["FP"] == 0 and res["FN"] == 0 and res["n_pairs"] == 4

def test_minimiser_finds_planted_bug():
    """Planted 'bug': the tool wrongly reports a hit iff the molecule contains a nitro group. The 1-minimal molecule keeps only what triggers it."""
    patt = Chem.MolFromSmarts("[N+](=O)[O-]")
    mol = Chem.MolFromSmiles("CCOc1ccc(cc1)C(=O)NC[N+](=O)[O-]")
    small, calls = minimise(mol, lambda m: m.HasSubstructMatch(patt))
    assert small.HasSubstructMatch(patt) and small.GetNumAtoms() < mol.GetNumAtoms() and calls > 0   # 1-minimal under valid-sanitisation atom removal
