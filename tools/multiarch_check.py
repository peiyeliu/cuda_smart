"""P4 multi-arch compile check: build the CUDA library for sm_80, sm_90 and sm_120 (nvcc -gencode), record success and per-kernel resource usage (ptxas -v: registers, static shared memory, stack frame, spills),
and check the DYNAMIC shared-memory demand of every launch configuration (kernel mode x size class W x warps x catalog) against each architecture's per-block opt-in limit.
Compile-checked only: no execution on non-sm_120 hardware. usage: multiarch_check.py [--src A.cu B.cu ... (default: every .cu and .cpp under csrc/cuda)] [-I DIR ...] [--archs 80,89,90,120] [--nvcc PATH] [--out build/multiarch]
Every source is compiled to an object (no relocatable device code) and the objects are linked into the library, so the check covers the whole library.
(release/multiarch holds the record of the v0.1.0 check and is not overwritten.)"""
import argparse, json, os, re, subprocess, sys, time
ap = argparse.ArgumentParser(); ap.add_argument("--src", nargs="+", default=None); ap.add_argument("-I", action="append", default=None); ap.add_argument("--nvcc", default=os.environ.get("NVCC", "nvcc")); ap.add_argument("--out", default="build/multiarch")
ap.add_argument("--archs", default="80,89,90,120"); A = ap.parse_args(); os.makedirs(A.out, exist_ok=True)
if A.src is None: A.src = sorted(os.path.join(d, f) for d, _, fs in os.walk("csrc/cuda") for f in fs if f.endswith((".cu", ".cpp")))
if A.I is None: A.I = ["csrc", "csrc/cuda", "csrc/cuda/include"]
# per-block opt-in shared memory limits (bytes) from the CUDA programming guide (compute capability table); sm_120 = 99 KB (101,376 B)
LIMIT = {"80": 163 * 1024, "89": 99 * 1024, "90": 227 * 1024, "120": 99 * 1024}
def demangle(n): return subprocess.run(["c++filt", n], capture_output=True, text=True).stdout.strip()
res = {}
for arch in A.archs.split(","):
    t0 = time.time(); so = f"{A.out}/libcheck_sm{arch}.so"
    base = [A.nvcc, "-O3", f"-gencode=arch=compute_{arch},code=sm_{arch}", "--default-stream", "per-thread", "-Xcompiler", "-fPIC", "-std=c++17", "-lineinfo"] + [x for d in A.I for x in ("-I", d)]
    objs, log, rc = [], "", 0
    for src in A.src:   # one object per source, as the library build does; ptxas -v of every object goes into the log
        o = f"{A.out}/{os.path.basename(src)}.sm{arch}.o"; objs.append(o); r = subprocess.run(base + ["-Xptxas", "-v", "-c", src, "-o", o], capture_output=True, text=True); log += r.stderr; rc |= r.returncode
        if r.returncode: break
    if not rc: r = subprocess.run(base + ["--shared"] + objs + ["-o", so], capture_output=True, text=True); log += r.stderr; rc |= r.returncode
    open(f"{A.out}/ptxas_sm{arch}.log", "w").write(log); cmd = base
    for o in objs: os.path.exists(o) and os.remove(o)
    kernels = []; cur = None
    for ln in log.splitlines():
        m = re.search(r"Compiling entry function '(\S+)' for 'sm_(\d+)'", ln)
        if m: cur = dict(name=demangle(m.group(1))); kernels.append(cur); continue
        if cur is None: continue
        m = re.search(r"Used (\d+) registers.*?(?:(\d+) bytes smem)?", ln)
        if m and "registers" in ln:
            cur["registers"] = int(m.group(1)); s = re.search(r"(\d+) bytes smem", ln); cur["static_smem"] = int(s.group(1)) if s else 0
        m = re.search(r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads", ln)
        if m: cur["stack"], cur["spill_st"], cur["spill_ld"] = map(int, m.groups())
    for k in kernels: k["name"] = re.sub(r"\s+", " ", k["name"])[:140]
    res[arch] = dict(ok=rc == 0, wall_s=round(time.time() - t0, 1), n_kernels=len(kernels), kernels=kernels, nvcc=" ".join(cmd[:4]))
    print(f"sm_{arch}: compile {'OK' if rc == 0 else 'FAILED'} in {res[arch]['wall_s']} s, {len(kernels)} kernel instantiations", flush=True)
    if rc: print(log[-800:])
# dynamic shared memory per launch (mirrors the launch code in cs_match/launch_match): base = atoms+adjacency of one molecule; kernel-specific extras
kMaxRec, kMaxSteps = 64, 32
def base(W): return 64 * W * (6 * W * 8 + 16)
def demand(mode, W, nw, KR):
    rbs = kMaxRec * W * 8; nbw = (KR + 63) // 64
    return {"a1": base(W), "a0": base(W) + nw * rbs, "a0p": base(W) + nw * rbs + nw * kMaxSteps * W * 8, "b/c (v1 P[atom][nbw])": base(W) + 64 * W * nbw * 8,
            "b2/c2/d2 (PT[bit][W])": base(W) + KR * W * 8, "b2-global (scratch in global)": base(W)}[mode]
rows = []
for mode in ("a1", "a0", "a0p", "b/c (v1 P[atom][nbw])", "b2/c2/d2 (PT[bit][W])", "b2-global (scratch in global)"):
    for cat, KR in (("catalog_v2 (K+R=918)", 918), ("no-dedup (K+R=14,625)", 14625)):
        for W in (1, 2, 4):
            for nw in ((4, 8, 16) if mode != "a1" else (4, 8)):
                d = demand(mode, W, nw, KR); rows.append(dict(mode=mode, catalog=cat, W=W, warps=nw, bytes=d, fits={a: d <= LIMIT[a] for a in LIMIT}))
res["dynamic_smem_rows"] = rows; res["limits_bytes"] = LIMIT
viol = [r for r in rows if not all(r["fits"][a] for a in LIMIT if a in A.archs.split(","))]
json.dump(res, open(f"{A.out}/multiarch.json", "w"), indent=1)
L = ["# Multi-architecture compile check (P4) — generated by tools/multiarch_check.py", "Compile-checked only (nvcc " + subprocess.run([A.nvcc, "--version"], capture_output=True, text=True).stdout.strip().splitlines()[-1] + "); **no execution on non-sm_120 hardware** (tested only on RTX 5090 Laptop, sm_120).", "", "| arch | compile | kernel instantiations | wall s | max registers | max stack frame B | kernels with spills |", "|---|---|---|---|---|---|---|"]
for a in A.archs.split(","):
    k = res[a]["kernels"]; L.append(f"| sm_{a} | {'OK' if res[a]['ok'] else 'FAILED'} | {len(k)} | {res[a]['wall_s']} | {max([x.get('registers', 0) for x in k] or [0])} | {max([x.get('stack', 0) for x in k] or [0])} | {sum(1 for x in k if x.get('spill_st', 0) or x.get('spill_ld', 0))} |")
L += ["", "## Dynamic shared memory per launch vs per-block opt-in limit (bytes)", "Limits: " + ", ".join(f"sm_{a} {v}" for a, v in LIMIT.items()), "", "Configurations that exceed the limit of at least one checked architecture:", "", "| mode | catalog | W | warps | bytes | exceeds |", "|---|---|---|---|---|---|"]
for r in viol: L.append(f"| {r['mode']} | {r['catalog']} | {r['W']} | {r['warps']} | {r['bytes']} | " + ", ".join(f"sm_{a}" for a in LIMIT if not r["fits"][a] and a in A.archs.split(",")) + " |")
L += ["", f"{len(viol)} of {len(rows)} configurations exceed a limit. Only the configurations listed are affected; the launcher must reject them with a clear error (see release check rule 4)."]
open(f"{A.out}/multiarch.md", "w").write("\n".join(L) + "\n"); print("\n".join(L[:12]))
