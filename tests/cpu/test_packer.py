import numpy as np, pytest
from rdkit import Chem
from cuda_smarts.pack import pack_mols, size_class, atom_fields

EDGE = ["[H][H]", "[Na+].[Cl-]", "[2H]C([2H])([2H])O", "c1ccc2[nH]ccc2c1", "C[N+](C)(C)C", "[O-][n+]1ccccc1", "O=C=O", "C1CC1", "[13CH4]", "N#N", "C", "[Cu+2]", "CC(C)(C)c1ccccc1"]

@pytest.mark.parametrize("smi", EDGE)
def test_fields_match_rdkit(smi):
    m = Chem.MolFromSmiles(smi); assert m is not None
    p = pack_mols([m], 1)
    f = atom_fields(m)
    assert len(p["atoms"]) == m.GetNumAtoms() == len(f)
    for a, t, rec in zip(m.GetAtoms(), f, p["atoms"]):
        assert rec["Z"] == a.GetAtomicNum() == t[0] and rec["degree"] == a.GetDegree() and rec["charge"] == a.GetFormalCharge()
        assert rec["total_H"] == a.GetTotalNumHs(True) and rec["isotope"] == a.GetIsotope() and bool(rec["flags"] & 1) == a.GetIsAromatic()

def test_adjacency_is_symmetric_and_bond_typed():
    m = Chem.MolFromSmiles("C=CC#Cc1ccccc1"); p = pack_mols([m], 1)
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        row = {Chem.BondType.SINGLE: 0, Chem.BondType.DOUBLE: 1, Chem.BondType.TRIPLE: 2, Chem.BondType.AROMATIC: 3}[b.GetBondType()]
        assert (int(p["adj"][i, row, 0]) >> j) & 1 and (int(p["adj"][j, row, 0]) >> i) & 1

def test_size_classes():
    assert size_class(Chem.MolFromSmiles("C" * 64)) == 1 and size_class(Chem.MolFromSmiles("C" * 65)) == 2
    assert size_class(Chem.MolFromSmiles("C" * 129)) == 4 and size_class(Chem.MolFromSmiles("C" * 257)) == 0
