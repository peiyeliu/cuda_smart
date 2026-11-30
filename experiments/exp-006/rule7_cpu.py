"""exp-006 rule 7 (CPU): packaged engine (python/cuda_smarts/cpu.py via _native) on seed-0 100k x 1155 (packed256_100k, catalog_v2) vs the archived result.
Checks (a) hit set == RDKit ground truth R3_full on all packed molecules (escapes answered by RDKit = GT), (b) engine seconds vs the archived 1.16 s (cpu-d2, exp-004 F2; +-10% sanity band).
usage: rule7_cpu.py MODE [THREADS]; env CUDA_SMARTS_NATIVE=1 -> -march=native build. Output: $JOB_OUT/rule7_<mode>_<flags>.json"""
import glob, json, os, sys, time, numpy as np
sys.path.insert(0, "python")
from cuda_smarts import cpu, _native
from cuda_smarts.pack import read_cspk
mode = sys.argv[1]; thr = int(sys.argv[2]) if len(sys.argv) > 2 else 22
Z = np.load("experiments/exp-003/catalog/catalog_v2.npz"); cat = cpu.CpuCatalog(Z); P = cat.P
chunks = [read_cspk(f) for f in sorted(glob.glob("data/chembl36/packed256_100k/chunk_*_W*.cspk"))]
gt = np.load("data/chembl36/gt/R3_full.npz"); gtk = set((gt["row"].astype(np.int64) * 2048 + gt["col"]).tolist()); gids = set()
def run():
    t = time.perf_counter(); out = [cpu.match(cat, c, mode, budget=100000, threads=thr) for c in chunks]; return time.perf_counter() - t, out
ts = []
for rep in range(6):
    dt, out = run(); ts.append(dt)
fp = fn = esc = 0; tool = set(); mols = set()
for c, (hits, e, st) in zip(chunks, out):
    gid = c["mol_gid"].astype(np.int64); mols |= set(gid.tolist()); esc += len(e)
    bits = np.unpackbits(hits.view(np.uint8), axis=1, bitorder="little")[:, :P]; r, k = np.nonzero(bits)
    s = set((gid[r] * 2048 + k).tolist())
    for a, b in e: s.discard(int(gid[a]) * 2048 + int(b)); 
    for a, b in e:
        key = int(gid[a]) * 2048 + int(b)
        if key in gtk: s.add(key)
    tool |= s
gtp = {k for k in gtk if k // 2048 in mols}
res = dict(mode=mode, threads=thr, native=os.environ.get("CUDA_SMARTS_NATIVE") == "1", lib=os.path.basename(cpu.lib()._name), mols=len(mols), tool_hits=len(tool), gt_hits=len(gtp),
           FP=len(tool - gtp), FN=len(gtp - tool), escapes=esc, engine_s_reps=ts, engine_s_median_timed=float(np.median(ts[1:])))
print(json.dumps(res)); json.dump(res, open(os.path.join(os.environ.get("JOB_OUT", "."), "rule7_%s_%s.json" % (mode, "native" if res["native"] else "portable")), "w"))
