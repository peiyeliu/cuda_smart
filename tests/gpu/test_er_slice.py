"""E&R slice (Enamine-REAL-like set of the SIGMo benchmark; data from data/scripts, not shipped): GPU modes b2, c2, d2 vs the archived RDKit ground truth
(data/er/gt/R3_er.npz, job qp88) on the first packed chunk: 0 FP / 0 FN on the 616 supported patterns. Skipped when the data are absent."""
import os, glob, numpy as np, pytest
gpu = pytest.importorskip("cuda_smarts.gpu")
from cuda_smarts.pack import read_cspk
pytestmark = [pytest.mark.gpu, pytest.mark.slow]
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
CAT, GT, PK = (os.path.join(ROOT, "data/er", p) for p in ("catalog_v2_er.npz", "gt/R3_er.npz", "packed256"))

@pytest.mark.skipif(not (os.path.exists(CAT) and os.path.exists(GT) and glob.glob(PK + "/chunk_*.cspk")), reason="E&R data not downloaded")
@pytest.mark.parametrize("mode", [8, 9, 6])
def test_er_chunk_exact(mode):
    v = np.load(CAT); G = gpu.GpuCatalog(v, limit_envs=False); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(v); G.set_trie(v); G.set_rq(v)
    p = read_cspk(sorted(glob.glob(PK + "/chunk_*.cspk"))[0]); ch = gpu.GpuChunk(p)
    hits, esc, _, k = gpu.match(G, ch, budget=10**8, mode=mode, warps=8); assert len(esc) == 0
    bits = np.unpackbits(hits.view(np.uint8), axis=1, bitorder="little")[:, :G.M]
    r, c = np.nonzero(bits); got = set(zip(p["mol_gid"][r].astype(np.int64).tolist(), c.tolist()))
    g = np.load(GT); gids = np.sort(p["mol_gid"].astype(np.int64)); sel = np.isin(g["row"], gids) & np.asarray(v["supported"]).astype(bool)[g["col"]]
    exp = set(zip(g["row"][sel].tolist(), g["col"][sel].tolist()))
    assert len(exp) > 1000 and got == exp, (len(got - exp), len(exp - got))
