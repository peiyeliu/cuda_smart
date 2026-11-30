"""exp-010 Step 0.4: engine limits for the new pattern sets and the overflow paths, through the public API (cuda_smarts.Matcher).
Needs data/exp010/patterns (experiments/exp-010/fetch_patterns.py) and the ChEMBL 36 chunks; run: pytest -m gpu tests/gpu/test_exp010_limits.py"""
import json, multiprocessing as mp, os, pickle
import numpy as np, pytest
from rdkit import Chem
pytest.importorskip("cuda_smarts.gpu")
from cuda_smarts import api, gpu
from cuda_smarts.compile2 import compile_v2
from cuda_smarts.pack import pack_mols
pytestmark = [pytest.mark.gpu, pytest.mark.slow]
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
PDIR = os.path.join(ROOT, "data/exp010/patterns")
SETS = ["medchem", "rdfilters_all", "rdfilters_default", "klekota_roth", "fr", "laggner"]
N = 10000

def patterns(key):
    f = os.path.join(PDIR, key + ".json")
    if not os.path.exists(f): pytest.skip("run experiments/exp-010/fetch_patterns.py first")
    return [r["smarts"] for r in json.load(open(f))]

_Q = None
def _init(p):
    global _Q; _Q = [Chem.MolFromSmarts(s) for s in p]
def _row(b):
    m = Chem.Mol(b); return np.packbits(np.fromiter((m.HasSubstructMatch(q) for q in _Q), bool, len(_Q)))

@pytest.fixture(scope="module")
def blobs():
    f = os.path.join(ROOT, "data/chembl36/chunks/chunk_000.pkl")
    if not os.path.exists(f): pytest.skip("ChEMBL chunks not present")
    return pickle.load(open(f, "rb"))[1][:N]

@pytest.fixture(scope="module")
def truth(blobs):
    p = patterns("rdfilters_all")
    with mp.get_context("spawn").Pool(min(22, os.cpu_count()), _init, (p,)) as pool: rows = pool.map(_row, blobs, chunksize=50)
    return np.unpackbits(np.stack(rows), axis=1, count=len(p)).astype(bool)

@pytest.mark.parametrize("key", SETS)
def test_sub_catalogs_within_limits(key):
    p = patterns(key); m = api.Matcher(p, "cuda"); seen = 0
    for Z in m._parts_z:
        n = int(np.asarray(Z["supported"]).sum()); k, r = int(Z["n_pred"]), int(Z["n_env"]); seen += n
        assert n <= api.NMAX and k <= api.KMAX and k + r <= api.BMAX
        assert int(np.diff(Z["pat_step_off"].astype(np.int64)).max()) <= api.MAXSTEPS
    assert seen + len(m.rdkit_patterns) == len(p)

def test_k1025_is_split_and_unsplit_launch_errors():
    smarts = ["[%d*]" % i for i in range(1, 1026)]          # 1025 distinct isotope predicates
    Z = compile_v2(smarts, {})[3]; assert int(Z["n_pred"]) >= 1025
    m = api.Matcher(smarts, "cuda"); assert m.n_sub >= 2 and max(int(z["n_pred"]) for z in m._parts_z) <= api.KMAX
    mols = [Chem.MolFromSmiles(s) for s in ("[13CH4]", "[2H]C", "CCO", "[1000C]", "[1025C]C")]
    got = m.match(mols); want = np.array([[x.HasSubstructMatch(Chem.MolFromSmarts(s)) for s in smarts] for x in mols])
    assert (got == want).all() and got.sum() >= 3
    G = gpu.GpuCatalog(Z, limit_envs=False); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(Z); G.set_trie(Z); G.set_rq(Z)
    c = pack_mols(mols[:3], 1); c.update(n_mols=3, W=1, n_atoms=int(c["atom_off"][-1]))   # isotopes > 255 are not packable (RDKit path)
    with pytest.raises(RuntimeError): gpu.match(G, gpu.GpuChunk(c), mode=6, warps=8)

def test_over_32_steps_goes_to_rdkit():
    smarts = ["C" * 33, "C" * 32, "[OX2H]"]
    m = api.Matcher(smarts, "cuda"); assert m.rdkit_patterns == [0]
    mols = [Chem.MolFromSmiles(s) for s in ("C" * 40, "C" * 32 + "O", "CCO")]
    got = m.match(mols); assert (got == np.array([[x.HasSubstructMatch(Chem.MolFromSmarts(s)) for s in smarts] for x in mols])).all()
    assert m.stats["rdkit_pairs"] == len(mols)

@pytest.mark.parametrize("kw,counter", [(dict(), None), (dict(budget=3, esc_cap=64), "relaunch_esc"), (dict(coo_cap=64), "relaunch_coo")])
def test_overflow_paths_exact_on_10k(blobs, truth, kw, counter):
    with api.Matcher(patterns("rdfilters_all"), "cuda", **kw) as m:
        got = m.match([Chem.Mol(b) for b in blobs]); s = dict(m.stats)
    assert (got != truth).sum() == 0
    assert s["sub_catalog_passes"] >= m.n_sub and s["n_mols"] == N
    if counter:
        assert s[counter] > 0, s
        if counter == "relaunch_esc": assert s["escaped_pairs"] > 64
