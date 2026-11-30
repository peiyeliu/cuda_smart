#!/usr/bin/env python
"""exp-008 v2 S2: every launch configuration whose dynamic shared memory exceeds this device's per-block opt-in limit is launched once; the guard
in csrc/cuda/arm_a.cu must reject it. Sizes as in tools/multiarch_check.py. usage (bundle root): guard_list.py <arch 80|86|89|90|120> <out.json>"""
import ctypes, json, subprocess, sys
sys.path.insert(0, "python")
import numpy as np
from rdkit import Chem
from cuda_smarts import gpu
from cuda_smarts.pack import pack_mols

arch, out = sys.argv[1], sys.argv[2]
kMaxRec, kMaxSteps = 64, 32
cu = ctypes.CDLL("libcuda.so.1"); cu.cuInit(0); dev = ctypes.c_int(); cu.cuDeviceGet(ctypes.byref(dev), 0); lim = ctypes.c_int()
cu.cuDeviceGetAttribute(ctypes.byref(lim), 97, dev)      # CU_DEVICE_ATTRIBUTE_MAX_SHARED_MEMORY_PER_BLOCK_OPTIN
LIMIT = lim.value
base = lambda W: 64 * W * (6 * W * 8 + 16)


def demand(mode, W, nw, KR):
    rbs = kMaxRec * W * 8; nbw = (KR + 63) // 64
    return {"a1": base(W), "a0": base(W) + nw * rbs, "a0p": base(W) + nw * rbs + nw * kMaxSteps * W * 8, "b/c (v1)": base(W) + 64 * W * nbw * 8,
            "b2/c2/d2": base(W) + KR * W * 8, "b2-global": base(W)}[mode]


MODE = {"a1": 1, "a0": 0, "a0p": 10, "b/c (v1)": 2, "b2/c2/d2": 8, "b2-global": 11}
cats = {}


def catalog(KR):
    if KR not in cats:
        if KR == 918:
            Z = np.load("experiments/exp-003/catalog/catalog_v2.npz"); G = gpu.GpuCatalog(Z)
        else:
            Z = np.load("experiments/exp-005/catalog_v2_nodedup.npz"); G = gpu.GpuCatalog(Z, limit_envs=False)
        G.set_perm(G.cost_perm()); G.set_sched(); cats[KR] = G
    return cats[KR]


mols = [Chem.MolFromSmiles("c1ccccc1CCN")] * 4
rows = []
for mode in MODE:
    for KR in (918, 14625):
        for W in (1, 2, 4):
            for nw in ((4, 8, 16) if mode != "a1" else (4, 8)):
                d = demand(mode, W, nw, KR)
                if d <= LIMIT:
                    continue
                row = dict(mode=mode, catalog_KR=KR, W=W, warps=nw, bytes=d, limit=LIMIT)
                try:
                    p = pack_mols(mols, W); p.update(n_mols=len(mols), W=W, n_atoms=int(p["atom_off"][-1]))
                    gpu.lib().cs_set_mode(MODE[mode]); gpu.lib().cs_set_warps(nw)
                    gpu.match(catalog(KR), gpu.GpuChunk(p))
                    row["guard"] = "NOT REJECTED (ran)"
                except RuntimeError as e:
                    row["guard"] = "rejected: %s" % e
                except Exception as e:      # recorded as it is: not the guard
                    row["guard"] = "other error: %r" % e
                print(row, flush=True); rows.append(row)
res = dict(arch="sm_" + arch, optin_limit_bytes=LIMIT, n_exceeding=len(rows), n_rejected=sum(r["guard"].startswith("rejected") for r in rows), configs=rows)
json.dump(res, open(out, "w"), indent=1); print("guard: %d configurations exceed %d B; %d rejected" % (len(rows), LIMIT, res["n_rejected"]))
sys.exit(0 if res["n_rejected"] == len(rows) else 1)
