"""exp-019 T3: variant 1 lets the warps of a block fetch pattern positions from a shared counter (modes 8, 9, 10, 11). It must give the same hits and the same escapes as
variant 0 at every budget (no silent miss, no FP), for 4, 8 and 16 warps and a pattern count that is not a multiple of the warps. Modes 12 and 13: tests/gpu/test_low_budget.py and check4_oversized under CS_VARIANT=1."""
import numpy as np, pytest
from rdkit import Chem
gpu = pytest.importorskip("cuda_smarts.gpu")
from cuda_smarts.compile2 import compile_v2
from cuda_smarts.pack import pack_mols

pytestmark = pytest.mark.gpu
# nested environments (two and three deep), negation, a pattern without environments
SMARTS = ["[#6;$([#6]~[#7])]", "[#6;!$([#6]~[#8])]~[#6]", "[#6;$([#6]~[#6;$([#6]~[#7])])]", "[#7;!$([#7]~[#6;$([#6]~[#6;$([#6]~[#8])])])]",
          "[#6;$([#6]=[#8]);!$([#6]~[#6;$([#6]~[#7;$([#7]~[#6])])])]", "[#6]~[#6]~[#6]", "c1ccccc1", "[#8;$([#8]~[#6;$([#6]~[#7])])]~[#6]", "[#6]-[#6]-[#7]", "[#16]"]
SMILES = ["CCN", "CC(=O)NC", "NCC(=O)O", "c1ccccc1CCN", "CC(C)(C)CCCCCCCCN", "OC(=O)CC(N)C(=O)NC(C)C", "CCOC(=O)c1ccccc1N", "CSCCN", "O=C(N)C(C)C(=O)O"] + \
         ["C" * (n - 1) + "N" for n in (31, 32, 33, 63, 64, 65)] + ["NC(=O)" + "C" * (n - 6) for n in (32, 33)]


def _setup(variant, mode):
    Z = compile_v2(SMARTS, {})[3]
    G = gpu.GpuCatalog(Z, limit_envs=(mode in (0, 10))); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(Z); G.set_trie(Z); G.set_rq(Z); G.set_variant(variant)
    mols = [Chem.MolFromSmiles(s) for s in SMILES]
    p = pack_mols(mols, 2); p.update(n_mols=len(mols), W=2, n_atoms=int(p["atom_off"][-1]))
    q = [Chem.MolFromSmarts(s) for s in SMARTS]
    truth = np.array([[m.HasSubstructMatch(x) for x in q] for m in mols]) & np.asarray(Z["supported"]).astype(bool)[None, :]
    return G, gpu.GpuChunk(p), truth


def _run(G, ch, budget, warps, mode):
    h, esc, _, k = gpu.match(G, ch, budget=budget, mode=mode, warps=warps)
    M = len(SMARTS); got = np.unpackbits(h.view(np.uint8), axis=1, bitorder="little")[:, :M].astype(bool)
    e = np.zeros_like(got)
    for a, b in esc: e[a, b] = True
    return got, e


@pytest.mark.parametrize("mode", [0, 10])
@pytest.mark.parametrize("warps", [4, 8, 16])
@pytest.mark.parametrize("budget", [1, 2, 3, 5, 10, 20, 50, 100, 300, 1000])
def test_variant_same_as_base_and_exact(budget, warps, mode):
    G0, ch0, truth = _setup(0, mode); G1, ch1, _ = _setup(1, mode)
    g0, e0 = _run(G0, ch0, budget, warps, mode); g1, e1 = _run(G1, ch1, budget, warps, mode)
    for g, e in ((g0, e0), (g1, e1)):
        assert not (truth & ~g & ~e).any(), "silent miss"
        assert not (g & ~truth).any(), "false positive"
    assert (g0 == g1).all() and (e0 == e1).all()      # the counter only changes which warp takes which pattern


@pytest.mark.parametrize("variant,mode", [(2, 10), (4, 10), (3, 10), (1, 8), (1, 9), (1, 11), (1, 12), (1, 13), (1, 6), (1, 7), (1, 1), (1, 2)])
def test_other_variants_refused(variant, mode):
    """only variant 1 (T3) exists, and only for modes 0 and 10: every other variant bit, or the variant on another mode, is an error and no kernel runs"""
    with pytest.raises(Exception, match="variant"):      # an unknown variant is refused when it is set, the variant on another mode when the kernel is launched
        G, ch, _ = _setup(variant, 10)
        _run(G, ch, 300, 8, mode)
