"""Native fallback (csrc/cpu/fallback_native.cpp) against the Python process pool and against RDKit: identical hit sets for whole molecules and for listed
pairs, from SMILES and from RDKit binaries, independent of the thread count; unreadable input raises with the molecule's row; a missing native library
falls back to the pool with one warning; the core budget reads the affinity and the cgroup quota. (exp-018 check 2, small version.)"""
import os
import numpy as np, pytest
from rdkit import Chem

from cuda_smarts import fallback as fb, pack_native

try:
    pack_native.load()
    HAVE_NATIVE = True
except RuntimeError:
    HAVE_NATIVE = False
native = pytest.mark.skipif(not HAVE_NATIVE, reason="native library not built")

EDGE = ["c1ccccc1", "CC(=O)O", "C" * 300, "[2H]C([2H])O", "N[C@@H](C)C(=O)O", "c1ccc2[nH]ccc2c1"]


@pytest.fixture(scope="module")
def data(mols_1k, smarts_1155):
    smi = [Chem.MolToSmiles(m) for m in mols_1k[:120]] + EDGE[:2] + EDGE[3:]
    mols = [Chem.MolFromSmiles(s) for s in smi]; assert all(m is not None for m in mols)
    pats = smarts_1155[:150]; q = [Chem.MolFromSmarts(p) for p in pats]
    truth = {(i, j) for i, m in enumerate(mols) for j, p in enumerate(q) if m.HasSubstructMatch(p)}
    return smi, [m.ToBinary() for m in mols], pats, truth


def _as_set(R, C):
    assert list(zip(R.tolist(), C.tolist())) == sorted(zip(R.tolist(), C.tolist()))   # sorted by (row, column)
    return set(zip(R.tolist(), C.tolist()))


@pytest.mark.parametrize("kind", ["python", pytest.param("native", marks=native)])
@pytest.mark.parametrize("binary", [False, True])
def test_whole_equals_rdkit(data, kind, binary):
    smi, blobs, pats, truth = data; items = blobs if binary else smi
    with fb.Fallback(pats, kind, threads=3) as f:
        assert f.kind == kind
        R, C = f.whole(np.arange(len(items)), lambda r: items[r])
        assert _as_set(R, C) == truth
        sub = np.array([5, 40, 7]); R, C = f.whole(sub, lambda r: items[r], pats=[0, 3, 9])   # row subset and pattern subset
        assert _as_set(R, C) == {(i, j) for (i, j) in truth if i in {5, 40, 7} and j in {0, 3, 9}}


@pytest.mark.parametrize("kind", ["python", pytest.param("native", marks=native)])
@pytest.mark.parametrize("binary", [False, True])
def test_pairs_equal_rdkit(data, kind, binary):
    smi, blobs, pats, truth = data; items = blobs if binary else smi
    rng = np.random.default_rng(0); rows = rng.integers(0, len(items), 3000); cols = rng.integers(0, len(pats), 3000)
    want = {(int(r), int(c)) for r, c in zip(rows, cols) if (int(r), int(c)) in truth}
    with fb.Fallback(pats, kind, threads=2) as f:
        R, C = f.pairs(rows, cols, lambda r: items[r])
        assert _as_set(R, C) == want


@native
def test_thread_count_independent_and_native_equals_python(data):
    smi, blobs, pats, truth = data
    res = []
    for th in (1, 2, fb.core_budget()):
        with fb.Fallback(pats, "native", threads=th) as f:
            res.append(f.whole(np.arange(len(blobs)), lambda r: blobs[r]))
    for R, C in res[1:]:
        assert np.array_equal(R, res[0][0]) and np.array_equal(C, res[0][1])
    with fb.Fallback(pats, "python", threads=2) as g:
        R, C = g.whole(np.arange(len(blobs)), lambda r: blobs[r])
    assert np.array_equal(R, res[0][0]) and np.array_equal(C, res[0][1])


@native
def test_background_submission_and_stats(data):
    smi, blobs, pats, truth = data
    with fb.Fallback(pats, "native", threads=2) as f:
        fut = f.submit_whole(np.arange(len(blobs)), lambda r: blobs[r])
        R, C = fut.result(); assert _as_set(R, C) == truth
        s = f.stats; assert s["fallback_native"] == 1 and s["fallback_mols"] == len(blobs) and s["fallback_pairs"] == len(blobs) * len(pats)
        assert s["fallback_cpu_s"] > 0 and s["fallback_wall_s"] > 0 and s["fallback_threads"] == 2


@pytest.mark.parametrize("kind", ["python", pytest.param("native", marks=native)])
def test_unreadable_input_raises_with_row(data, kind):
    smi, blobs, pats, truth = data
    bad_blob = list(blobs); bad_blob[7] = b"not a pickle"
    with fb.Fallback(pats, kind, threads=2) as f:
        with pytest.raises(fb.FallbackError, match="row 7"):
            f.whole(np.arange(10), lambda r: bad_blob[r])
        with pytest.raises(fb.FallbackError, match="row 3"):
            f.pairs([2, 3], [0, 0], lambda r: "not a smiles" if r == 3 else smi[r])
        with pytest.raises(fb.FallbackError):
            f.pairs([4], [1], lambda r: b"")


@native
def test_missing_native_library_falls_back_with_a_warning(data, monkeypatch):
    smi, blobs, pats, truth = data
    monkeypatch.setattr(pack_native, "load", lambda: (_ for _ in ()).throw(RuntimeError("no library")))
    with pytest.warns(RuntimeWarning, match="native fallback unavailable"):
        f = fb.Fallback(pats, "native", threads=2)
    with f:
        assert f.kind == "python" and f.stats["fallback_native"] == 0
        R, C = f.whole(np.arange(20), lambda r: smi[r]); assert _as_set(R, C) == {(i, j) for i, j in truth if i < 20}


def test_core_budget(tmp_path):
    assert 1 <= fb.core_budget() <= len(os.sched_getaffinity(0))
    (tmp_path / "cpu.max").write_text("250000 100000\n"); assert fb.core_budget(str(tmp_path)) == min(2, len(os.sched_getaffinity(0)))
    (tmp_path / "cpu.max").write_text("max 100000\n"); assert fb.core_budget(str(tmp_path)) == len(os.sched_getaffinity(0))
    (tmp_path / "cpu.max").write_text("50000 100000\n"); assert fb.core_budget(str(tmp_path)) == 1
    v1 = tmp_path / "v1"; (v1 / "cpu").mkdir(parents=True)
    (v1 / "cpu" / "cpu.cfs_quota_us").write_text("400000\n"); (v1 / "cpu" / "cpu.cfs_period_us").write_text("100000\n")
    assert fb.core_budget(str(v1)) == min(4, len(os.sched_getaffinity(0)))
