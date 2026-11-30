"""exp-014 (a)-(c): re-run the reported nvMolKit defects in the current environment (run once per environment).

usage (repo root): python experiments/exp-014/defects.py <out_dir> [--parts abc] [--limit-chunks N]
  a  full ChEMBL x the 1127 patterns of the paper's exactness table, library DFS b2048 and raw DFS b4096, vs RDKit GT
  b  Ehrlich-Rarey, raw DFS b4096 and library DFS b4096, per-pattern FP/FN vs RDKit GT
  c  the 44 minimal fuzz cases (exp-004) and the curated / Ehrlich-Rarey reproducer scripts, each in a fresh process
The stored ground truths were computed with RDKit 2026.03.6; the script asserts that version.
--limit-chunks is for smoke tests only.
"""
import argparse
import collections
import glob
import json
import os
import subprocess
import sys

import numpy as np
import rdkit
from rdkit import Chem, RDLogger

sys.path.insert(0, "experiments/exp-001")
import nv_bench as nb  # noqa: E402  (the archived runner: loading, raw and library calls)
import nvmolkit  # noqa: E402
from nvmolkit.substructure import SubstructSearchConfig, hasSubstructMatch  # noqa: E402
from nvmolkit.substruct_library import SubstructLibrary  # noqa: E402

RDLogger.DisableLog("rdApp.*")
K = 2000
ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("--parts", default="abc")
ap.add_argument("--limit-chunks", type=int, default=0)
a = ap.parse_args()
assert rdkit.__version__ == "2026.03.6", rdkit.__version__
info = dict(nvmolkit=getattr(nvmolkit, "__version__", "?"), nvmolkit_path=nvmolkit.__file__, rdkit=rdkit.__version__,
            python=sys.version.split()[0])
print(info, flush=True)


def save(name, obj):
    json.dump(dict(env=info, **obj), open(os.path.join(a.out, name), "w"), indent=1)


def supported(pats, probe):
    ok, rej = [], {}
    for i, q in enumerate(pats):
        try:
            hasSubstructMatch(probe, [q], SubstructSearchConfig())
            ok.append(i)
        except Exception as e:  # nvMolKit's loud rejection of a pattern
            rej[i] = str(e)[:200]
    return ok, rej


def compare(hit_keys, gt_keys, n_mols):
    gt_keys = gt_keys[gt_keys // K < n_mols]
    fp, fn = np.setdiff1d(hit_keys, gt_keys), np.setdiff1d(gt_keys, hit_keys)
    per = collections.Counter()
    for tag, arr in (("FP", fp), ("FN", fn)):
        for p, n in zip(*np.unique(arr % K, return_counts=True)):
            per[f"{int(p)}:{tag}"] = int(n)
    return dict(n_mols=n_mols, nv_hits=int(len(hit_keys)), gt_hits=int(len(gt_keys)), FP=int(len(fp)), FN=int(len(fn)),
                per_pattern=dict(per))


def library(mols, qs, batch):
    lib = SubstructLibrary(SubstructSearchConfig(batchSize=batch, algorithm="dfs"), True)
    lib.addMols(mols)
    lib.finalize()
    h = []
    nb.run_lib(lib, qs, h)
    return h


def run_corpus(chdir, pats, gt_path, configs, name):
    nb.CH = chdir
    gt = np.load(gt_path)
    probe, _ = nb.load_targets(200)
    ok, rej = supported(pats, probe)
    qs, pid = [pats[i] for i in ok], np.array(ok)
    gk = gt["row"].astype(np.int64) * K + gt["col"]
    gk = np.sort(gk[np.isin(gt["col"], pid)])
    keys = {c: [] for c in configs}
    n = 0
    for k, (mols, gids) in enumerate(nb.iter_chunks()):
        if a.limit_chunks and k >= a.limit_chunks:
            break
        for c, (mode, batch) in configs.items():
            if mode == "raw":
                h = []
                nb.run_raw(mols, qs, "dfs", batch, 50000, h)
            else:
                h = library(mols, qs, batch)
            keys[c] += [gids[i] * K + pid[j] for i, j in h]
        n += len(mols)
        print(name, "chunk", k, "molecules", n, flush=True)
    res = {c: compare(np.sort(np.concatenate(v).astype(np.int64)), gk, n) for c, v in keys.items()}
    for c, r in res.items():
        print(name, c, {x: r[x] for x in ("n_mols", "nv_hits", "gt_hits", "FP", "FN", "per_pattern")}, flush=True)
    save(name + ".json", dict(n_answered=len(ok), n_patterns=len(pats), rejected=rej, configs=res))


if "a" in a.parts:
    import csv
    union = [Chem.MolFromSmarts(r["smarts"]) for r in csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))]
    run_corpus(os.path.abspath("data/chembl36"), union, "data/chembl36/gt/R3_full.npz",
               {"lib_dfs_b2048": ("lib", 2048), "raw_dfs_b4096": ("raw", 4096)}, "a_chembl")
if "b" in a.parts:
    er = [Chem.MolFromSmarts(l) for l in open("data/er/query.smarts").read().split("\n") if l.strip()]
    run_corpus(os.path.abspath("data/er"), er, "data/er/gt/R3_er.npz",
               {"raw_dfs_b4096": ("raw", 4096), "lib_dfs_b4096": ("lib", 4096)}, "b_er")
if "c" in a.parts:
    import pickle
    blobs = pickle.load(open("data/edge/edge100k.pkl", "rb"))["blobs"]
    cases = []
    for r in json.load(open("research/results/exp-004/upstream/fuzz/minimal_cases.json")):
        # the stored minimal molecule is a SMILES; atom-level hydrogen state can be lost on re-parsing (exp-004 note),
        # so both the original molecule + original SMARTS and the minimal pair are checked
        for kind, mol, sma in (("original", Chem.Mol(blobs[r["first_mol"]]), r["smarts"]),
                               ("minimal", Chem.MolFromSmiles(r["minimal_smiles"]), r["minimal_smarts"])):
            row = dict(batch=r["batch"], pid=r["pid"], kind=kind, smarts=sma)
            q = Chem.MolFromSmarts(sma)
            if mol is None or q is None:
                row["status"] = "unparsable"
            else:
                try:
                    nv = bool(hasSubstructMatch([mol], [q], SubstructSearchConfig(algorithm="dfs"))[0][0])
                    rd = mol.HasSubstructMatch(q)
                    row.update(nv=nv, rdkit=rd, status="disagree" if nv != rd else "agree")
                except Exception as e:
                    row.update(status="rejected", error=str(e)[:200])
            cases.append(row)
    scripts = sorted(glob.glob("research/results/exp-004/upstream/fuzz/repro_[ABCD]_*.py")) \
        + ["research/results/exp-004/upstream/repro_h_primitive.py"] \
        + sorted(glob.glob("research/results/exp-005/upstream/er_repro_*.py"))
    runs = []
    for s in scripts:
        p = subprocess.run([sys.executable, "-I", s], capture_output=True, text=True, timeout=600)
        runs.append(dict(script=s, rc=p.returncode, stdout=p.stdout, stderr=p.stderr[-2000:]))
        print("$", s, "rc", p.returncode, "\n" + p.stdout + p.stderr[-500:], flush=True)
    tally = collections.Counter((c["kind"], c["status"]) for c in cases)
    print("minimal-case tally", dict(tally), flush=True)
    save("c_fuzz.json", dict(tally={f"{k}:{v}": n for (k, v), n in tally.items()}, cases=cases, scripts=runs))
