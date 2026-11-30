"""GPU matcher exactness vs RDKit on a small self-contained set (no downloads). Run: pytest -m gpu tests/gpu
Modes (match(..., mode=)): 0 a0, 10 a0p, 2 b, 8 b2, 9 c2, 6 d2, 7 d2 without filter."""
import numpy as np, pytest
from rdkit import Chem
gpu = pytest.importorskip("cuda_smarts.gpu")
from cuda_smarts.compile2 import compile_v2
from cuda_smarts.pack import pack_mols, size_class

pytestmark = pytest.mark.gpu
SMILES = ["c1ccccc1O", "CC(=O)[O-]", "C[NH3+]", "[2H]C(Cl)(Cl)Cl", "C1CC1N", "OC(=O)c1ccc(N)cc1", "[nH]1cccc1", "O=S(=O)(N)c1ccccc1", "C#CC=C", "[Na+].[Cl-]",
          "CC(C)Cc1ccc(cc1)C(C)C(=O)O", "CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "O=C(C)Oc1ccccc1C(=O)O", "C[C@H](N)C(=O)O", "OCC(O)CO", "FC(F)(F)c1ccncc1", "CCOC(=O)C=C", "N#Cc1ccc(Br)cc1"]
SMARTS = ["c1ccccc1", "[OX2H]", "[$([NX3;H2])]", "C(=O)[O-,OH]", "[#6;R1]~[#7]", "[nH]", "[2H]", "[Cl;D1]", "[!#6;!#1]", "[c;!$(c-O)]", "[CH3,CH2;!R]", "C=,#C", "[N;+0;H2]", "S(=O)(=O)N",
          "[$(C=O)][OX2H1]", "c[$(C#N),$([N+](=O)[O-])]", "[#6]-[#8;H1]", "[C;$(C(=O)O);!$(C(=O)[O-])]", "[NX3;H2,H1;!$(NC=O)]", "C1CC1"]

def _truth(smiles, smarts):
    ms = [Chem.MolFromSmiles(s) for s in smiles]; qs = [Chem.MolFromSmarts(s) for s in smarts]
    return ms, np.array([[m.HasSubstructMatch(q) for q in qs] for m in ms])

def _catalog(smarts, dedup=True, leaf=False):
    C, pats, reasons, Z = compile_v2(smarts, {}, dedup=dedup)
    assert not reasons, reasons
    G = gpu.GpuCatalog(Z, limit_envs=False, leaf=leaf); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(Z)
    if dedup: G.set_trie(Z); G.set_rq(Z)
    return G

def _chunk(mols, W):
    from cuda_smarts.pack import write_cspk, read_cspk
    p = pack_mols(mols, W); p["n_mols"] = len(mols); p["W"] = W; p["n_atoms"] = int(p["atom_off"][-1]); return gpu.GpuChunk(p)

def _run(G, mols, W, mode, warps, budget=10**7):
    ch = _chunk(mols, W); hits, esc, tm, k = gpu.match(G, ch, budget=budget, mode=mode, warps=warps)
    bits = np.unpackbits(hits.view(np.uint8), axis=1, bitorder="little")[:, :G.M].astype(bool)
    return bits, esc

@pytest.mark.parametrize("mode", [0, 10, 2, 8, 9, 6, 7])
@pytest.mark.parametrize("warps", [4, 8])
def test_modes_equal_rdkit(mode, warps):
    mols, truth = _truth(SMILES, SMARTS)
    G = _catalog(SMARTS)
    bits, esc = _run(G, mols, 1, mode, warps)
    assert len(esc) == 0
    assert (bits == truth).all(), np.argwhere(bits != truth)

def test_nodedup_b2_equal_rdkit():
    mols, truth = _truth(SMILES, SMARTS)
    bits, esc = _run(_catalog(SMARTS, dedup=False), mols, 1, 8, 8)
    assert len(esc) == 0 and (bits == truth).all()

@pytest.mark.parametrize("warps", [4, 8])
def test_nodedup_sl_equal_rdkit(warps):
    """exp-007 arm b2-nodedup-sl (mode 12): per-occurrence predicates reading shared leaf bitsets"""
    mols, truth = _truth(SMILES, SMARTS)
    bits, esc = _run(_catalog(SMARTS, dedup=False, leaf=True), mols, 1, 12, warps)
    assert len(esc) == 0 and (bits == truth).all(), np.argwhere(bits != truth)

def test_budget_escape_never_false_positive():
    """a tiny step budget must route hard pairs to the escape list, never report a wrong hit (hits subset of truth); a large budget is exact."""
    smarts = ["C(C(C(C(C(C(C(C(C(C(C)C)C)C)C)C)C)C)C)C)C", "[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[N,O]"]
    smiles = ["C" * 40 + "N", "CC(C)(C)C(C)(C)C(C)(C)C(C)(C)C(C)(C)C(C)(C)C(C)(C)C(C)(C)CC(C)(C)C(C)(C)O"]
    mols, truth = _truth(smiles, smarts); G = _catalog(smarts)
    bits, esc = _run(G, mols, 1, 8, 4, budget=20)
    assert not (bits & ~truth).any()
    assert len(esc) > 0 or (bits == truth).all()
    bits, esc = _run(G, mols, 1, 8, 4, budget=10**8)
    assert len(esc) == 0 and (bits == truth).all()

def test_w4_chunk_equal_rdkit():
    big = [Chem.MolFromSmiles("C" * 150 + "N"), Chem.MolFromSmiles("c1ccccc1" + "CC(=O)O" * 40)]
    assert all(size_class(m) == 4 for m in big)
    mols, truth = _truth([Chem.MolToSmiles(m) for m in big], SMARTS); G = _catalog(SMARTS)
    bits, esc = _run(G, big, 4, 8, 4)
    assert len(esc) == 0 and (bits == truth).all()

def test_dynamic_smem_guard_raises():
    """a0p with W=4 and 16 warps needs 102,400 B dynamic shared memory; devices with a smaller per-block opt-in limit (sm_120: 99 KB) must get a clear
    RuntimeError, not a crash or silent wrong output; devices with a larger limit run it exactly. The library stays usable afterwards."""
    mols, truth = _truth(["C" * 150 + "N"], ["C", "N", "CN"]); G = _catalog(["C", "N", "CN"])
    try:
        bits, _ = _run(G, mols, 4, 10, 16); assert (bits == truth).all()      # device allows >= 102,400 B
    except RuntimeError as e:
        assert "cs_match" in str(e)
    bits, _ = _run(G, mols, 4, 8, 4)
    assert (bits == truth).all()

@pytest.mark.parametrize("W,nat", [(1, 30), (4, 200), (8, 400), (16, 900)])
def test_b2big_large_molecules(W, nat):
    """exp-007 C1 (mode 13, global-memory tile, atoms indexed beyond 255): chains/rings of up to 900 atoms vs RDKit"""
    smi = ["C" * (nat - 1) + "N", "c1ccccc1" + "CC(=O)O" * ((nat - 6) // 4)]
    mols, truth = _truth(smi, SMARTS); G = _catalog(SMARTS)
    assert all(m.GetNumAtoms() <= 64 * W for m in mols)
    bits, esc = _run(G, mols, W, 13, 8, budget=10**7)
    assert len(esc) == 0 and (bits == truth).all(), np.argwhere(bits != truth)

def test_escape_list_never_truncated():
    """more escapes than esc_cap: the wrappers re-launch with a larger list instead of dropping escapes (silent false negatives before exp-007)"""
    smarts = ["C(C(C(C(C(C(C(C(C(C(C)C)C)C)C)C)C)C)C)C)C", "[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[N,O]"]
    smiles = ["C" * 40 + "N", "CC(C)(C)C(C)(C)C(C)(C)C(C)(C)C(C)(C)C(C)(C)C(C)(C)C(C)(C)CC(C)(C)C(C)(C)O"] * 4
    mols, _ = _truth(smiles, smarts); G = _catalog(smarts)
    ch = _chunk(mols, 1)
    _, esc_all, _, k_all = gpu.match(G, ch, budget=20, esc_cap=1 << 20, mode=8, warps=4)
    assert k_all >= 2
    _, esc, _, k = gpu.match(G, ch, budget=20, esc_cap=1, mode=8, warps=4)
    assert k == k_all and len(esc) == k_all
    cm, cp, esc2, _, ne = gpu.match_coo(G, ch, budget=20, esc_cap=1, mode=8, warps=4)
    assert ne == k_all and len(esc2) == k_all
