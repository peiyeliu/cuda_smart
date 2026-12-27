"""Molecules above 256 atoms on the GPU (exp-018 step M): packing W = 8 / 16, oversized="gpu" (mode 13), max_atoms, corpus format versions."""
import json, os
import numpy as np, pytest
from rdkit import Chem, RDLogger
import cuda_smarts as cs
from cuda_smarts import api as cs_api
from cuda_smarts.pack import size_class, size_class_n, pack_mols

RDLogger.DisableLog("rdApp.*")
SMARTS = ["[#6]~[#8]", "c1ccccc1", "[CX4]([CX4])[CX4]", "C(=O)[OH]", "[$([#6]~[#7]);$([#6]~[#8])]", "[N;R]", "C~C~C~C~C~C~N", "[#6]-[#6]=O"]
SMILES = ["C" * 299 + "N", "c1ccccc1" + "CC(=O)O" * 90, "C" * 600 + "O", "CC(=O)O" * 160, "CCO", "C" * 150 + "N", "C" * 2000, "c1ccccc1" + "CC(=O)O" * 60]


def truth(smiles):
    q = [Chem.MolFromSmarts(s) for s in SMARTS]
    return np.array([[m.HasSubstructMatch(p) for p in q] for m in map(Chem.MolFromSmiles, smiles)])


def test_size_classes():
    assert [size_class_n(n) for n in (1, 64, 65, 128, 129, 256, 257, 1000)] == [1, 1, 2, 2, 4, 4, 0, 0]
    assert [size_class_n(n, oversized=True) for n in (256, 257, 512, 513, 1024, 1025)] == [4, 8, 8, 16, 16, 0]
    m = Chem.MolFromSmiles("C" * 300); assert size_class(m) == 0 and size_class(m, True) == 8


def test_packed_bytes_of_oversized():
    ms = [Chem.MolFromSmiles("C" * 300), Chem.MolFromSmiles("C" * 400 + "N")]
    p = pack_mols(ms, 8)
    assert p["adj"].shape == (701, 6, 8) and p["adj"].dtype == np.uint64 and int(p["atom_off"][-1]) == 701
    ms = [Chem.MolFromSmiles("C" * 900)]
    assert pack_mols(ms, 16)["adj"].shape == (900, 6, 16)


@pytest.mark.gpu
@pytest.mark.parametrize("oversized", ["rdkit", "gpu"])
@pytest.mark.parametrize("max_atoms", [256, 128])
def test_oversized_equals_rdkit(oversized, max_atoms):
    t = truth(SMILES)
    with cs.Matcher(SMARTS, "cuda", oversized=oversized, max_atoms=max_atoms, procs=2, budget=10**6) as m:
        out = m.match(SMILES)
        assert (out == t).all(), np.argwhere(out != t)[:5]
        if oversized == "gpu":
            assert m.stats.get("rdkit_mols", 0) == 1       # only the 2,000-atom chain is not packable
        elif max_atoms == 256:
            assert m.stats.get("rdkit_mols", 0) == 5


@pytest.mark.gpu
def test_oversized_warm_corpus_and_versions(tmp_path):
    t = truth(SMILES)
    with cs.Matcher(SMARTS, "cuda", oversized="gpu", procs=2, budget=10**6) as m:
        c = m.pack(SMILES); assert {p["W"] for p in c.parts} >= {8, 16}
        c.save(str(tmp_path / "c")); assert json.load(open(tmp_path / "c" / "meta.json"))["version"] == 2
        c2 = cs.load(str(tmp_path / "c")); assert (m.match(c2) == t).all()
        with cs.Matcher(SMARTS, "cuda", procs=2, budget=10**6) as m2:      # default oversized="rdkit": the W=8/16 parts go to RDKit
            assert (m2.match(c2) == t).all()
    with cs.Matcher(SMARTS, "cuda", procs=2) as m3:                        # a version 1 corpus (no oversized parts) still loads
        c3 = m3.pack(SMILES[4:6]); c3.save(str(tmp_path / "old"))
        meta = json.load(open(tmp_path / "old" / "meta.json")); meta["version"] = 1; json.dump(meta, open(tmp_path / "old" / "meta.json", "w"))
        assert (m3.match(cs.load(str(tmp_path / "old"))) == truth(SMILES[4:6])).all()


EDGE = [(256, 4, False), (257, 8, True), (512, 8, True), (513, 16, True), (1024, 16, True), (1025, 0, False)]


def _edge_mols():
    out = []
    for n, _, _ in EDGE:
        out.append("C" * (n - 1) + "N")                                    # chain with one heteroatom at the end
        out.append("c1ccccc1" + "C" * (n - 6))                             # ring plus a chain: exactly n atoms
        out.append("CC(=O)O" * ((n - 1) // 4) + "N" * (n - 4 * ((n - 1) // 4)))   # branched acids; exactly n atoms
    return out


def test_edge_sizes_have_the_expected_classes():
    for n, W, _ in EDGE:
        for s in _edge_mols():
            m = Chem.MolFromSmiles(s)
            if m.GetNumAtoms() == n:
                assert size_class(m, True) == W, (n, size_class(m, True))
    assert {Chem.MolFromSmiles(s).GetNumAtoms() for s in _edge_mols()} >= {n for n, _, _ in EDGE}


@pytest.mark.gpu
@pytest.mark.parametrize("oversized", ["rdkit", "gpu"])
@pytest.mark.parametrize("budget", [100, 10**6])
def test_edge_sizes_equal_rdkit(oversized, budget):
    smi = _edge_mols(); t = truth(smi)
    with cs.Matcher(SMARTS, "cuda", oversized=oversized, procs=2, budget=budget) as m:
        out = m.match(smi)
        assert (out == t).all(), np.argwhere(out != t)[:5]
        # molecules on the GPU: <= 256 atoms always; 257-1,024 only with oversized="gpu"; 1,025 never
        n_atoms = [Chem.MolFromSmiles(s).GetNumAtoms() for s in smi]
        expect_rdkit = sum(1 for a in n_atoms if a > 1024 or (a > 256 and oversized == "rdkit"))
        assert m.stats["rdkit_mols"] == expect_rdkit, (m.stats["rdkit_mols"], expect_rdkit)
