"""E5 fallback: kernel-time share via CUPTI (torch.profiler) since nsys has no CUDA trace on WSL2."""
import sys, os, time, json, glob, pickle
os.environ.setdefault('CUDA_SMART_ROOT', os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')))
sys.path.insert(0, os.path.dirname(__file__))
import torch, numpy as np
from torch.profiler import profile, ProfilerActivity
import nv_bench as nb
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
from nvmolkit.substruct_library import SubstructLibrary
mode, algo, batch, n = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
mols, _ = nb.load_targets(n); _, qs = nb.load_patterns(0, 0)
def go():
    if mode == 'raw': nb.run_raw(mols, qs, algo, batch, 50000, None)
    else:
        lib = SubstructLibrary(SubstructSearchConfig(batchSize=batch, algorithm=algo), True); lib.addMols(mols); lib.finalize()
        nb.run_lib(lib, qs, None)
go()  # warmup
torch.cuda.synchronize()
with profile(activities=[ProfilerActivity.CUDA, ProfilerActivity.CPU]) as prof:
    t = time.perf_counter(); go(); torch.cuda.synchronize(); wall = time.perf_counter() - t
ev = [e for e in prof.events() if e.device_type == torch.autograd.DeviceType.CUDA]
print('n cuda events', len(ev))
kern = [e for e in ev if 'memcpy' not in e.name.lower() and 'memset' not in e.name.lower()]
mem = [e for e in ev if 'memcpy' in e.name.lower() or 'memset' in e.name.lower()]
def busy(evs):
    iv = sorted((e.time_range.start, e.time_range.end) for e in evs); tot = 0; cur = None
    for s, t2 in iv:
        if cur is None or s > cur[1]:
            if cur: tot += cur[1] - cur[0]
            cur = [s, t2]
        else: cur[1] = max(cur[1], t2)
    if cur: tot += cur[1] - cur[0]
    return tot / 1e6
from collections import defaultdict
agg = defaultdict(float)
for e in kern: agg[e.name[:90]] += e.time_range.elapsed_us() / 1e6
out = dict(mode=mode, algo=algo, batch=batch, n_mols=len(mols), wall_s=wall, kernel_union_busy_s=busy(kern), kernel_sum_s=sum(agg.values()),
           memcpy_union_busy_s=busy(mem), gpu_union_busy_s=busy(ev), n_kernels=len(kern), top=sorted(agg.items(), key=lambda x: -x[1])[:15])
print(json.dumps(out, indent=1))
json.dump(out, open(os.environ['CUDA_SMART_ROOT'] + f'/research/results/exp-001/nsys/kernprof_{mode}_{algo}_b{batch}_n{n}.json', 'w'), indent=1)
