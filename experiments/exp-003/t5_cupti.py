"""T5 (H1c): CUPTI kernel-busy time of our matcher on 100k via torch.profiler (nsys has no CUDA trace on WSL2; exp-001 E5 method).
usage: t5_cupti.py ARM BUDGET WARPS CATALOG LABEL [reps]   (catalog: catalog_v2.npz = 1155 patterns, catalog_v2_1127.npz = nvMolKit patterns)"""
import sys, os, glob, json, time, numpy as np
sys.path.insert(0, "src")
import torch
from torch.profiler import profile, ProfilerActivity
from cspk import gpu, pipeline
arm, bud, wp, catp, label = sys.argv[1], int(float(sys.argv[2])), int(sys.argv[3]), sys.argv[4], sys.argv[5]; reps = int(sys.argv[6]) if len(sys.argv) > 6 else 5
torch.zeros(1, device="cuda")                      # make CUPTI/primary context exist before our library
v = np.load(catp); G = gpu.GpuCatalog(v); M = G.M; MODE = dict(a0=0, a1=1, b=2, c=3, d=4, d_nofilter=5, d2=6, d2_nofilter=7, b2=8, c2=9, a0p=10)
G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(v); G.set_trie(v); G.set_rq(v); gpu.lib().cs_set_mode(MODE[arm]); gpu.lib().cs_set_warps(wp)
chunks = pipeline.load_host(sorted(glob.glob("data/chembl36/packed256_100k/chunk_*.cspk"))); chs = [gpu.GpuChunk(p) for p in chunks]
def go():
    k = 0
    for ch in chs: k += gpu.match(G, ch, budget=bud)[2][0]
    return k
go(); go()
def busy(evs):
    iv = sorted((e.time_range.start, e.time_range.end) for e in evs); tot = 0; cur = None
    for s, t2 in iv:
        if cur is None or s > cur[1]:
            if cur: tot += cur[1] - cur[0]
            cur = [s, t2]
        else: cur[1] = max(cur[1], t2)
    if cur: tot += cur[1] - cur[0]
    return tot / 1e6
res = []
for r in range(reps):
    with profile(activities=[ProfilerActivity.CUDA]) as prof:
        ev_ms = go(); torch.cuda.synchronize()
    ev = [e for e in prof.events() if e.device_type == torch.autograd.DeviceType.CUDA]
    kern = [e for e in ev if "memcpy" not in e.name.lower() and "memset" not in e.name.lower()]
    res.append(dict(rep=r, n_events=len(ev), n_kernels=len(kern), kernel_union_busy_s=busy(kern), kernel_sum_s=sum(e.time_range.elapsed_us() for e in kern) / 1e6, cuda_event_kernel_ms=ev_ms))
    print(res[-1], flush=True)
med = float(np.median([x["kernel_union_busy_s"] for x in res]))
out = dict(arm=arm, budget=bud, warps=wp, catalog=catp, patterns=M, n_mols=sum(c.n for c in chs), median_kernel_busy_s=med, reps=res, commit=os.popen("git rev-parse HEAD").read().strip())
os.makedirs("research/results/exp-003/cupti", exist_ok=True); json.dump(out, open(f"research/results/exp-003/cupti/{label}.json", "w"), indent=1); print("median kernel busy", med)
