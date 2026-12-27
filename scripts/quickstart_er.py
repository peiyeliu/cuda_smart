#!/usr/bin/env python
"""Quickstart: Ehrlich-Rarey reduced benchmark (114,901 molecules x 619 SMARTS) with the CPU engine (cpu-d2) or the GPU engine (gpu-d2), checked against RDKit computed here.

  python scripts/quickstart_er.py [--engine cpu-d2] [--threads N] [--data data/er] [--no-gt]

Steps: download (pinned commit, SHA-256 checked; data/scripts/download_er.py) -> parse -> compile the catalog -> pack -> match -> RDKit ground truth
(process pool, same machine) -> compare. Pairs the engine does not handle (3 unsupported patterns, step-budget escapes) are answered by RDKit, as in the paper.
Expected output (deterministic): total hits 6,597,667 over 619 patterns; 0 FP / 0 FN. Timings are indicative (development machine: Core Ultra 9 275HX, WSL2)."""
import argparse, os, sys, time, multiprocessing as mp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "data", "scripts"))
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
EXPECTED_HITS = 6_597_667

_Q = None
def _init(sma):
    global _Q; _Q = [Chem.MolFromSmarts(s) for s in sma]

def _gt_chunk(args):
    blobs, npat = args; out = []
    for b in blobs:
        m = Chem.Mol(b); out.append([j for j in range(npat) if m.HasSubstructMatch(_Q[j])])
    return out

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--data", default="data/er")
    ap.add_argument("--engine", default="cpu-d2", help="cpu-a|cpu-b2|cpu-c2|cpu-d2 |gpu-d2")
    ap.add_argument("--threads", type=int, default=os.cpu_count()); ap.add_argument("--no-gt", action="store_true"); a = ap.parse_args()
    from download_er import fetch; fetch(a.data)
    from cuda_smarts.compile2 import compile_v2
    from cuda_smarts.pack import pack_mols
    smi = [l.strip() for l in open(os.path.join(a.data, "data.smarts")) if l.strip()]; sma = [l.strip() for l in open(os.path.join(a.data, "query.smarts")) if l.strip()]
    t0 = time.perf_counter(); mols = [Chem.MolFromSmiles(s) for s in smi]; assert all(m is not None for m in mols)
    C, pats, reasons, Z = compile_v2(sma, {}); sup = Z["supported"].astype(bool); P = len(sma)
    print("molecules %d, patterns %d (compiled %d, via RDKit %d); K=%d predicate bits, R=%d environments; parse+compile %.1f s"
          % (len(mols), P, sup.sum(), (~sup).sum(), int(Z["n_pred"]), int(Z["n_env"]), time.perf_counter() - t0))
    p = pack_mols(mols, 1); p["W"] = 1; p["n_mols"] = len(mols)
    t0 = time.perf_counter()
    if a.engine.startswith("cpu"):
        from cuda_smarts import cpu
        cat = cpu.CpuCatalog(Z); hits, esc, st = cpu.match(cat, p, a.engine, budget=100000, threads=a.threads)
    elif a.engine == "gpu-d2":   # needs the CUDA library (pip install with WITH_CUDA=ON, or nvcc >= 12.8 on PATH / NVCC for the source checkout)
        from cuda_smarts import gpu
        G = gpu.GpuCatalog(Z, limit_envs=False); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(Z); G.set_trie(Z); G.set_rq(Z)
        p["n_atoms"] = int(p["atom_off"][-1]); hits, esc, tm, _ = gpu.match(G, gpu.GpuChunk(p), budget=1000, mode=6, warps=8)
    else: sys.exit("unknown engine %r (cpu-a|cpu-b2|cpu-c2|cpu-d2|gpu-d2)" % a.engine)
    t_eng = time.perf_counter() - t0
    # fallback: escaped pairs and unsupported patterns are answered by RDKit
    t0 = time.perf_counter(); Q = [Chem.MolFromSmarts(s) for s in sma]
    bits = np.unpackbits(hits.view(np.uint8), axis=1, bitorder="little")[:, :P]
    rr, cc = np.nonzero(bits); got = set(zip(rr.tolist(), cc.tolist()))
    for r, c in esc:
        key = (int(r), int(c))
        if mols[key[0]].HasSubstructMatch(Q[key[1]]): got.add(key)
        else: got.discard(key)
    for c in np.nonzero(~sup)[0]: got |= {(r, int(c)) for r, m in enumerate(mols) if m.HasSubstructMatch(Q[int(c)])}
    t_fb = time.perf_counter() - t0
    print("%s: engine %.2f s (%d threads), RDKit fallback %.2f s (%d escaped pairs, %d unsupported patterns); total hits %d"
          % (a.engine, t_eng, a.threads, t_fb, len(esc), (~sup).sum(), len(got)))
    if a.no_gt: return
    t0 = time.perf_counter(); blobs = [m.ToBinary() for m in mols]; cs = 512
    with mp.get_context("fork").Pool(a.threads, initializer=_init, initargs=(sma,)) as pool:
        res = pool.map(_gt_chunk, [(blobs[i:i + cs], P) for i in range(0, len(blobs), cs)])
    gt = {(i * cs + k, j) for i, ch in enumerate(res) for k, js in enumerate(ch) for j in js}
    print("RDKit ground truth: %.1f s (%d processes); hits %d" % (time.perf_counter() - t0, a.threads, len(gt)))
    fp, fn = len(got - gt), len(gt - got); ok = (fp, fn) == (0, 0) and len(gt) == EXPECTED_HITS
    print("FP %d  FN %d  | expected hits %d: %s" % (fp, fn, EXPECTED_HITS, "OK" if ok else "MISMATCH"))
    sys.exit(0 if ok else 1)

if __name__ == "__main__": main()
