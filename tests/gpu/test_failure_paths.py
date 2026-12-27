"""Failure paths of the C interface: a message for every failure, and a process that stays usable afterwards (exp-017 check 3e)."""
import ctypes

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


def _chunk(W=1):
    p = pack_mols([Chem.MolFromSmiles(s) for s in ("CCO", "c1ccccc1O")], W); p.update(n_mols=2, W=W, n_atoms=int(p["atom_off"][-1])); return gpu.GpuChunk(p)


def test_error_message_reaches_python():
    G, ch = _catalog(), _chunk()
    with pytest.raises(RuntimeError, match="unknown kernel mode 99"):
        gpu.match(G, ch, mode=99, warps=4)
    with pytest.raises(RuntimeError, match="warps per block"):
        gpu.match_coo(G, ch, mode=6, warps=5)


@pytest.mark.slow   # a failing 34 GB cudaMalloc takes about a minute on this machine (WSL2)
def test_failed_allocation_raises_and_process_stays_usable():
    G, ch = _catalog(), _chunk()
    before = gpu.match(G, ch, mode=6, warps=8)[0]
    L = gpu.lib()
    h = L.cs_chunk_create(1, 2, (1 << 31) - 1, None, None, None)   # 2**31 - 1 atoms: tens of GB, more than the GPU has
    assert not h
    assert b"cudaMalloc" in L.cs_last_error()
    after = gpu.match(G, ch, mode=6, warps=8)[0]             # no stale CUDA error is left behind
    assert np.array_equal(before, after)


def test_stats_without_enabling_raises():
    G = _catalog()
    G.set_debug(0, 1, False)
    with pytest.raises(RuntimeError, match="statistics are not enabled"):
        G.get_stats()
