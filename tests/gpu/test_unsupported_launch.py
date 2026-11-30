"""An unknown kernel mode, or an unsupported warps value or word width, is an error, not a silent run of another kernel."""
import numpy as np, pytest
from rdkit import Chem

pytestmark = pytest.mark.gpu
from cuda_smarts import gpu
from cuda_smarts.compile2 import compile_v2
from cuda_smarts.pack import pack_mols

SMARTS = ["[#6]~[#8]", "c1ccccc1"]


def _catalog():
    Z = compile_v2(SMARTS, {})[3]
    G = gpu.GpuCatalog(Z, limit_envs=False); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(Z); G.set_trie(Z); G.set_rq(Z)
    return G


def _chunk(W):
    p = pack_mols([Chem.MolFromSmiles(s) for s in ("CCO", "c1ccccc1O")], W); p.update(n_mols=2, W=W, n_atoms=int(p["atom_off"][-1])); return gpu.GpuChunk(p)


@pytest.mark.parametrize("mode,warps", [(6, 1), (6, 2), (6, 5), (6, 32), (8, 0), (0, 2), (13, 2), (1, 16), (1, 3)])
def test_unsupported_warps_raises(mode, warps):
    G, ch = _catalog(), _chunk(1)
    for f in (gpu.match, gpu.match_coo):
        with pytest.raises(RuntimeError):
            f(G, ch, mode=mode, warps=warps)


@pytest.mark.parametrize("mode", [-1, 14, 99])
@pytest.mark.parametrize("warps", [4, 8])
def test_unknown_mode_raises(mode, warps):
    G, ch = _catalog(), _chunk(1)
    for f in (gpu.match, gpu.match_coo):
        with pytest.raises(RuntimeError):
            f(G, ch, mode=mode, warps=warps)


@pytest.mark.parametrize("mode", [1, 6, 8])
def test_unsupported_width_raises(mode):
    G, ch = _catalog(), _chunk(8)
    for f in (gpu.match, gpu.match_coo):
        with pytest.raises(RuntimeError):
            f(G, ch, mode=mode, warps=4)


@pytest.mark.parametrize("mode,warps", [(1, 1), (1, 2), (1, 4), (1, 8), (0, 16), (6, 4), (6, 8), (6, 16)])
def test_supported_values_run(mode, warps):
    G = _catalog()
    hits = gpu.match(G, _chunk(1), budget=10**6, mode=mode, warps=warps)[0]
    assert np.unpackbits(hits.view(np.uint8), axis=1, bitorder="little")[:, :2].tolist() == [[1, 0], [1, 1]]
