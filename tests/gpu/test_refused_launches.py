"""A launch whose catalog lacks what the mode reads, or that the kernel cannot hold, is refused with an error (exp-018 step A):
before this check the kernel dereferenced null device pointers or overran per-pair arrays."""
import numpy as np, pytest
from rdkit import Chem

pytestmark = pytest.mark.gpu
from cuda_smarts import gpu
from cuda_smarts.compile2 import compile_v2
from cuda_smarts.pack import pack_mols

SMARTS = ["[#6]~[#8]", "c1ccccc1", "[$([#6]~[#7]);$([#6]~[#8])]"]


def _chunk(W=1):
    p = pack_mols([Chem.MolFromSmiles(s) for s in ("CCO", "c1ccccc1O")], W); p.update(n_mols=2, W=W, n_atoms=int(p["atom_off"][-1])); return gpu.GpuChunk(p)


def _catalog(sched=True, filt=True, trie=True, rq=True, smarts=SMARTS, limit_envs=False):
    Z = compile_v2(smarts, {})[3]
    G = gpu.GpuCatalog(Z, limit_envs=limit_envs); G.set_perm(G.cost_perm())
    if sched: G.set_sched()
    if filt: G.set_filter(Z)
    if trie: G.set_trie(Z)
    if rq: G.set_rq(Z)
    return G


@pytest.mark.parametrize("mode", [2, 3, 4, 5, 6, 7, 8, 9, 11, 13])
def test_missing_schedule_refused(mode):
    with pytest.raises(RuntimeError, match="level schedule"):
        gpu.match(_catalog(sched=False), _chunk(), mode=mode, warps=8)


@pytest.mark.parametrize("mode", [3, 4, 6, 9])
def test_missing_count_filter_refused(mode):
    with pytest.raises(RuntimeError, match="count-filter tables"):
        gpu.match(_catalog(filt=False), _chunk(), mode=mode, warps=8)
    with pytest.raises(RuntimeError, match="count-filter tables"):
        gpu.match_coo(_catalog(filt=False), _chunk(), mode=mode, warps=8)


@pytest.mark.parametrize("mode", [4, 5, 6, 7])
def test_missing_trie_refused(mode):
    with pytest.raises(RuntimeError, match="trie tables"):
        gpu.match(_catalog(trie=False), _chunk(), mode=mode, warps=8)


def test_missing_leaf_tables_refused():
    with pytest.raises(RuntimeError, match="shared leaf tables"):
        gpu.match(_catalog(), _chunk(), mode=12, warps=8)


def test_modes_without_those_tables_still_run():
    G = _catalog(filt=False, trie=False)
    for mode in (0, 1, 2, 8, 10, 11):
        gpu.match(G, _chunk(), mode=mode, warps=8 if mode != 1 else 4)


@pytest.mark.parametrize("mode", [0, 1, 10])
def test_too_many_environments_refused(mode):
    smarts = SMARTS + ["[#6;" + ";".join("$([#6]~[#%d])" % z for z in range(1, 66)) + "]"]   # 65 distinct environments
    G = _catalog(smarts=smarts)
    for f in (gpu.match, gpu.match_coo):
        with pytest.raises(RuntimeError, match="recursive environments per pattern"):
            f(G, _chunk(), mode=mode, warps=4)
    gpu.match(G, _chunk(), mode=6, warps=8)             # the shared-matrix modes hold them
