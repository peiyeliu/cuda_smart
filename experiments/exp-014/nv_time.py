"""exp-014 (d): one nvMolKit configuration, one fresh process: ChEMBL 100k sample x the patterns this version answers.

usage (repo root): python experiments/exp-014/nv_time.py <out.jsonl> --mode raw|lib --algo dfs|gsi --batch B [--reps 1+1] [--tag T]
Timing as in the archived comparison (experiments/exp-001/nv_bench.py): matching wall only; library build separate.
The last timed repetition's hits are compared with the RDKit ground truth on the answered patterns.
"""
import argparse
import csv
import json
import os
import sys
import time

import numpy as np
import rdkit
from rdkit import Chem, RDLogger

sys.path.insert(0, "experiments/exp-001")
import nv_bench as nb  # noqa: E402
import nvmolkit  # noqa: E402
from nvmolkit.substructure import SubstructSearchConfig, hasSubstructMatch  # noqa: E402
from nvmolkit.substruct_library import SubstructLibrary  # noqa: E402

RDLogger.DisableLog("rdApp.*")
a = argparse.ArgumentParser()
a.add_argument("out")
a.add_argument("--mode", required=True, choices=["raw", "lib"])
a.add_argument("--algo", required=True, choices=["dfs", "gsi"])
a.add_argument("--batch", type=int, required=True)
a.add_argument("--reps", default="1+1")
a.add_argument("--tag", default="")
a = a.parse_args()
warm, timed = map(int, a.reps.split("+"))
mols, gids = nb.load_targets("sub100k")
pats = [Chem.MolFromSmarts(r["smarts"]) for r in csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))]
ok, rej = [], 0
for i, q in enumerate(pats):
    try:
        hasSubstructMatch(mols[:200], [q], SubstructSearchConfig())
        ok.append(i)
    except Exception:
        rej += 1
qs = [pats[i] for i in ok]
smp = nb.Sampler(a.out + f".{a.tag or 'smi'}.csv")
time.sleep(1)
lib, build = None, None
if a.mode == "lib":
    t0 = time.perf_counter()
    lib = SubstructLibrary(SubstructSearchConfig(batchSize=a.batch, algorithm=a.algo), True)
    lib.addMols(mols)
    lib.finalize()
    build = time.perf_counter() - t0
for rep in range(warm + timed):
    hits = [] if rep == warm + timed - 1 else None
    w0, t0 = time.time(), time.perf_counter()
    if a.mode == "raw":
        nb.run_raw(mols, qs, a.algo, a.batch, 50000, hits)
    else:
        nb.run_lib(lib, qs, hits)
    wall = time.perf_counter() - t0
    w1 = time.time()
    time.sleep(0.5)
    row = dict(tag=a.tag, nvmolkit=getattr(nvmolkit, "__version__", "?"), rdkit=rdkit.__version__, mode=a.mode,
               algo=a.algo, batch=a.batch, rep=rep, warmup=rep < warm, wall_s=wall, build_s=build, n_mols=len(mols),
               n_answered=len(ok), n_rejected=rej, gpu=smp.window(w0, w1), ts=w1)
    if hits is not None:
        K = 2000
        gt = np.load("data/chembl36/gt/R3_full.npz")
        pid = np.array(ok)
        nk = np.sort(np.concatenate([gids[i].astype(np.int64) * K + pid[j] for i, j in hits]))
        keep = np.isin(gt["row"], gids) & np.isin(gt["col"], pid)
        gk = np.sort(gt["row"][keep].astype(np.int64) * K + gt["col"][keep])
        row.update(nv_hits=len(nk), gt_hits=len(gk), FP=len(np.setdiff1d(nk, gk)), FN=len(np.setdiff1d(gk, nk)))
    with open(a.out, "a") as f:
        f.write(json.dumps(row) + "\n")
    print({k: row[k] for k in row if k not in ("gpu",)}, flush=True)
smp.stop()
