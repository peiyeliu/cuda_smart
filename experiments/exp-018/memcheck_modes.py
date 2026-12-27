"""All modes 0-13 on a small valid set, dense (cs_match) and COO (cs_match_coo); run under compute-sanitizer --tool memcheck.
Also (exp-019 kept versions): the T3 versions of modes 0 and 10 (variant bit 0), a pass at the 128-atom limit (only chunks of width 1 and 2), a pass with 16 warps and budget 1,000
(a configuration the device refuses, e.g. for shared memory, is counted and listed, not hidden), and mode 13 on molecules above 256 atoms (300 and 900 atoms, W = 8 and 16).
usage: python memcheck_modes.py [n_mols] [n_patterns]"""
import csv, os, sys
import numpy as np
from rdkit import Chem
from cuda_smarts import gpu
from cuda_smarts.compile2 import compile_v2
from cuda_smarts.pack import pack_mols, size_class

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
nm, npat = int(sys.argv[1]) if len(sys.argv) > 1 else 60, int(sys.argv[2]) if len(sys.argv) > 2 else 120
smarts = [r["smarts"] for r in csv.DictReader(open(os.path.join(ROOT, "experiments/exp-001/catalogs/union.csv")))][:npat]
mols = [Chem.MolFromSmiles(l.split()[0]) for l in open(os.path.join(ROOT, "tests/data/chembl36_sample1000.smi")) if not l.startswith("#") and l.strip()][:nm]
mols.append(Chem.MolFromSmiles("C" * 150))
def chunk(W):
    idx = [m for m in mols if size_class(m) == W]
    if not idx: return None
    p = pack_mols(idx, W); p.update(n_mols=len(idx), W=W, n_atoms=int(p["atom_off"][-1])); return gpu.GpuChunk(p)
chunks = [c for c in (chunk(1), chunk(2), chunk(4)) if c is not None]

def cat(dedup):
    Z = compile_v2(smarts, {}, dedup=dedup)[3]
    G = gpu.GpuCatalog(Z, limit_envs=False, leaf=not dedup); G.set_perm(G.cost_perm()); G.set_sched(); G.set_rq(Z)
    if dedup: G.set_filter(Z); G.set_trie(Z)
    return G
def big_chunk(W, nat):
    ms = [Chem.MolFromSmiles("C" * (nat - 1) + "N"), Chem.MolFromSmiles("c1ccccc1" + "CC(=O)O" * ((nat - 6) // 4))]
    p = pack_mols(ms, W); p.update(n_mols=len(ms), W=W, n_atoms=int(p["atom_off"][-1])); return gpu.GpuChunk(p)
big = [big_chunk(8, 300), big_chunk(16, 900)]
G, GN = cat(True), cat(False)
n = 0; refused = []; ok_launches = {}
def launch(g, ch, mode, warps, budget, variant=0):
    """dense and COO launch; a configuration the device refuses is recorded"""
    global n
    try:
        if os.environ.get("CS_MEMCHECK_INJECT") == "fault" and n == 40: raise RuntimeError("test hook: cs_match failed: an illegal memory access was encountered")   # tests/gpu/test_memcheck_gate.py
        if mode in (0, 10): g.set_variant(variant)
        gpu.match(g, ch, budget=budget, mode=mode, warps=warps); gpu.match_coo(g, ch, budget=budget, mode=mode, warps=warps); n += 2
    except gpu.LaunchTooLarge as e:        # the library's own shared-memory refusal (status -2): expected for some configurations; any other error propagates and fails the script
        refused.append((mode, warps, budget, variant, ch.W, str(e)))
    else:
        ok_launches[(mode, variant, "big" if ch.W > 4 else "std")] = ok_launches.get((mode, variant, "big" if ch.W > 4 else "std"), 0) + 1
    finally:
        if mode in (0, 10): g.set_variant(0)
for mode in range(14):
    for warps in (4, 8):
        if mode == 1 and warps > 4: continue
        for ch in chunks:
            for budget in (3, 300):
                launch(GN if mode == 12 else G, ch, mode, warps, budget)
for mode in (0, 10):                                   # the kept T3 versions
    for warps in (4, 8, 16):
        for ch in chunks:
            for budget in (3, 300, 1000):
                launch(G, ch, mode, warps, budget, variant=1)
chunks128 = [c for c in chunks if c.W <= 2]            # the 128-atom limit: chunks of width 1 and 2 only
for mode in range(14):
    if mode == 13: continue
    for warps in (4, 8, 16):
        if mode == 1 and warps > 4: continue
        for ch in chunks128:
            for variant in ((0, 1) if mode in (0, 10) else (0,)):
                launch(GN if mode == 12 else G, ch, mode, warps, 1000, variant)
for mode in range(14):                                 # 16 warps with budget 1,000 on every chunk
    if mode in (1, 13): continue
    for ch in chunks:
        launch(GN if mode == 12 else G, ch, mode, 16, 1000)
for ch in big:                                         # molecules above 256 atoms: mode 13 only
    for warps in (4, 8, 16):
        for budget in (3, 300, 1000):
            launch(G, ch, 13, warps, budget)
need = [(m, 0, "std") for m in range(13)] + [(0, 1, "std"), (10, 1, "std"), (13, 0, "big")]   # every mode 0-12, the T3 versions and mode 13 above 256 atoms had a successful launch
missing = [k for k in need if not ok_launches.get(k)]
if missing: print("FAIL: no successful launch for", missing); sys.exit(1)
print("launches", n, "ok;", len(refused), "configurations refused by the device")
for r in refused: print("refused", r)
