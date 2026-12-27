"""Native packer (csrc/cpu/pack_native.cpp) against the Python packer (pack.py, the reference): byte identity of the packed arrays,
routing lists and molecule blobs, thread-count independence, and equal has-match matrices. Skipped where the native library cannot be
built (it needs the RDKit development files of the environment: librdkit-dev, libboost-devel)."""
import os
import numpy as np, pytest
from rdkit import Chem, rdBase

import cuda_smarts as cs
from cuda_smarts import pack_native

try:
    pack_native.load()
except RuntimeError as e:
    pytest.skip(str(e), allow_module_level=True)

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
EDGE = ["", "not a smiles", "c1cccc1", "C(C)(C)(C)(C)C", "[H][H]", "[Na+].[Cl-]", "[2H]C([2H])([2H])O", "c1ccc2[nH]ccc2c1", "C[N+](C)(C)C",
        "[O-][n+]1ccccc1", "[13CH4]", "[256C]", "[300U]", "*CC*", "[*:1]c1ccccc1", "C/C=C/C", "N[C@@H](C)C(=O)O", "CCO ethanol", "C" * 64, "C" * 65,
        "C" * 128, "C" * 129, "C" * 256, "C" * 257, "[Cu+2]", "[Fe-4]", "C1CC1", "F[S](F)(F)(F)(F)F", "[H]c1ccccc1", "[CH3]"]


def sample():
    return [l.split("\t")[0] for l in open(os.path.join(ROOT, "tests", "data", "chembl36_sample1000.smi")) if not l.startswith("#")]


def corpus(items, **kw):
    with cs.Matcher([], "cpu", invalid="false", **kw) as m:
        if kw.get("packer") == "native":
            assert m.info()["packer"] == "native"
        return m.pack(items)


def assert_same(a, b):
    assert len(a) == len(b) and len(a.parts) == len(b.parts)
    for p, q in zip(a.parts, b.parts):
        assert p["W"] == q["W"]
        for s in ("mol_gid", "atom_off", "atoms", "adj"):
            assert p[s].dtype == q[s].dtype and np.array_equal(p[s].shape, q[s].shape) and p[s].tobytes() == q[s].tobytes(), s
    for s in ("fallback", "invalid", "blob_off", "blobs"):
        assert np.array_equal(getattr(a, s), getattr(b, s)), s


@pytest.mark.parametrize("items", [EDGE, sample() + EDGE, [""], ["bad"], []], ids=["edge", "chembl1k", "empty-mol", "invalid-only", "no-input"])
def test_byte_identical(items):
    assert_same(corpus(items, procs=1), corpus(items, procs=4, packer="native"))


def test_routing():
    c = corpus(EDGE, procs=1, packer="native")
    at = EDGE.index
    assert {at("not a smiles"), at("c1cccc1")} <= set(c.invalid.tolist())
    assert {at(""), at("C" * 257), at("[256C]"), at("[300U]")} <= set(c.fallback.tolist())


def test_threads_do_not_change_bytes():
    items = (sample() + EDGE) * 3
    assert_same(corpus(items, procs=2, threads=1, packer="native", task_size=700), corpus(items, procs=2, threads=7, packer="native", task_size=700))


@pytest.mark.parametrize("delegate", ["native", "python"])
@pytest.mark.parametrize("procs", [1, 3])
def test_matrix_equals_rdkit(delegate, procs):
    items = sample()[:300] + [x for x in EDGE if Chem.MolFromSmiles(x) is not None]
    pats = ["[CH3]", "c1ccccc1", "[#7+]", "C=C-C=C", "[$(C=O)][#8]", "C/C=C/C", "[C@@H]", "[#6]" + "~[#6]" * 33, "[13C]", "*"]
    mols = [Chem.MolFromSmiles(s) for s in items]; q = [Chem.MolFromSmarts(p) for p in pats]
    truth = np.array([[m.HasSubstructMatch(x) for x in q] for m in mols])
    with cs.Matcher(pats, "cpu", procs=procs, packer="native", delegate=delegate, task_size=100) as m:
        assert m.rdkit_patterns                        # the RDKit share is exercised
        got = list(m.match_stream([items, items[:7], []], inline=procs <= 1))
    assert np.array_equal(got[0], truth) and np.array_equal(got[1], truth[:7]) and got[2].shape == (0, len(pats))


def test_extras_invalid_and_non_string_items():
    items = ["CCO", "bad", "c1ccccc1"]
    fn = lambda m: (m.GetNumAtoms(),)
    with cs.Matcher(["[#8]"], "cpu", procs=1, packer="native", invalid="false", extra_fn=fn) as m:
        out, extra = next(m.match_stream([items], with_extra=True))
        assert extra == [(3,), None, (6,)] and out[:, 0].tolist() == [True, False, False]
        assert m.match([Chem.MolFromSmiles("CO"), None])[:, 0].tolist() == [True, False]
    with cs.Matcher(["[#8]"], "cpu", procs=1, packer="native") as m:
        with pytest.raises(ValueError, match="invalid molecule"):
            m.match(items)


def _pid_and_atoms(m):
    return (os.getpid(), m.GetNumAtoms())


@pytest.mark.parametrize("n", [0, 1, 2, 200])
def test_extras_split_over_pool_keep_input_order(n):
    """each native task's Python extras are split over the workers; values stay in input order and every task is shared"""
    items = (sample()[:n] + ["bad"])[:n + 1]
    want = [None if m is None else m.GetNumAtoms() for m in (Chem.MolFromSmiles(s) for s in items)]
    with cs.Matcher(["[#8]"], "cpu", procs=3, packer="native", invalid="false", extra_fn=_pid_and_atoms, task_size=90, trace=True) as m:
        got = list(m.match_stream([items, items[:5]], with_extra=True))
        assert [None if e is None else e[1] for e in got[0][1]] == want
        assert [None if e is None else e[1] for e in got[1][1]] == want[:5]
        starts = [e for e in m.trace if e["stage"] == "extra"]
        if n >= 200:
            assert len(starts) >= 3 * len(range(0, len(items), 90))


@pytest.mark.parametrize("procs", [1, 3])
def test_escaped_pairs_str_and_mol_items(procs):
    """a step budget of 1 sends pairs to RDKit (C++ for SMILES items, Python for Mol items)"""
    items = sample()[:200]; pats = ["c1ccccc1CC(=O)N", "CCOCC", "[#7]~[#6]~[#8]"]
    mols = [Chem.MolFromSmiles(s) for s in items]; truth = np.array([[m.HasSubstructMatch(Chem.MolFromSmarts(p)) for p in pats] for m in mols])
    with cs.Matcher(pats, "cpu", procs=procs, packer="native", budget=1, task_size=64) as m:
        for x in (items, mols):
            m.reset_stats()
            got = next(m.match_stream([x], inline=procs <= 1))
            assert m.stats["escaped_pairs"] > 0 and np.array_equal(got, truth)


def test_mol_fn_falls_back_to_python():
    with cs.Matcher(["C"], "cpu", packer="native", mol_fn=lambda s: Chem.MolFromSmiles(s)) as m:
        assert m.info()["packer"] == "python" and "mol_fn" in m.info()["packer_note"]


def test_version_is_checked():
    L = pack_native.load()
    assert L.cs_pk_build_rdkit_version().decode() == L.cs_pk_linked_rdkit_version().decode() == rdBase.rdkitVersion


def test_oversized_classes_byte_identical_to_python_packer():
    """W = 8 (257-512 atoms) and W = 16 (513-1024) from the native packer equal pack.pack_mols(mols, W) byte for byte; without oversized they stay in the fallback list"""
    from cuda_smarts import pack as P
    items = ["C" * n for n in (257, 300, 512, 513, 700, 1024, 1025)] + ["C" * 40 + "c1ccccc1" * 40 + "O" * 7, "N" * 300 + "C" * 5, "[2H]" + "C" * 400, "C" * 100, "C" * 600 + "[300U]"]
    items += ["C1CC2" + "C" * 90 + "CC2C1" + "C" * 200 + "O" * 3]
    out = pack_native.pack(items, 3, oversized=True); mols = [Chem.MolFromSmiles(s) for s in items]; assert all(m is not None for m in mols)
    want = {}
    for i, m in enumerate(mols):
        k = P.size_class(m, oversized=True)
        if k: want.setdefault(k, []).append(i)
    got = {W: (ids, p) for W, ids, p in out["parts"]}
    assert set(got) == set(want) and {8, 16} <= set(got)
    for W, ids_ref in want.items():
        ids, p = got[W]; ref = P.pack_mols([mols[i] for i in ids_ref], W)
        assert list(ids) == ids_ref
        for s in ("atom_off", "atoms", "adj"):
            assert p[s].dtype == ref[s].dtype and p[s].shape == ref[s].shape and p[s].tobytes() == ref[s].tobytes(), (W, s)
    assert out["fallback"] == [i for i in range(len(items)) if i not in {j for v in want.values() for j in v} and mols[i] is not None]
    plain = pack_native.pack(items, 3)
    assert {W for W, _, _ in plain["parts"]} <= {1, 2, 4} and len(plain["fallback"]) > len(out["fallback"])
