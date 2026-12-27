"""A hit found before an environment search overflowed is not reported when the molecule's environment overflowed; the pair escapes (so RDKit decides).
Arms with a shared matrix and the trie arms: every supported pattern of the molecule escapes. Per-pair arms (modes 0 and 10): only the patterns that use the overflowed environment escape; the other patterns keep their hit."""
import numpy as np, pytest
from rdkit import Chem
gpu = pytest.importorskip("cuda_smarts.gpu")
from cuda_smarts.compile2 import compile_v2
from cuda_smarts.pack import pack_mols

pytestmark = pytest.mark.gpu
# pattern 0 uses a deep environment that needs more steps than the budget; pattern 1 is one atom and is a hit within the budget
SMARTS = ["[#6;$([#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6])]", "[#6]"]
BUDGET = 3


def _run(mode):
    mol = Chem.MolFromSmiles("CCCCCCCCCCCC")
    Z = compile_v2(SMARTS, {})[3]
    G = gpu.GpuCatalog(Z, limit_envs=(mode in (0, 10))); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(Z); G.set_trie(Z); G.set_rq(Z)
    p = pack_mols([mol], 1); p.update(n_mols=1, W=1, n_atoms=int(p["atom_off"][-1]))
    h, esc, _, _ = gpu.match(G, gpu.GpuChunk(p), budget=BUDGET, mode=mode, warps=8)
    got = np.unpackbits(h.view(np.uint8), axis=1, bitorder="little")[0, :2].astype(bool)
    e = {int(b) for a, b in esc}
    return got, e


@pytest.mark.parametrize("mode", [6, 7, 8, 9, 11])
def test_shared_matrix_arms_escape_all_patterns(mode):
    got, e = _run(mode)
    assert not got.any(), "mode %d reported a hit of a molecule whose environment overflowed" % mode
    assert e == {0, 1}


@pytest.mark.parametrize("mode", [0, 10])
def test_per_pair_arms_escape_only_the_pattern_with_the_environment(mode):
    got, e = _run(mode)
    assert not got[0] and 0 in e                  # the pattern that uses the environment escapes and is not reported
    assert got[1] and 1 not in e                  # the one-atom pattern is not affected
