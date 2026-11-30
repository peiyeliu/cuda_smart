#!/usr/bin/env python
"""exp-010: SMILES input files (gitignored data/exp010/corpus/), one "SMILES<space>ID" line per molecule.
  chembl_NNN.smi  the 12 chunks of data/chembl36/chunks (same molecules, same order; the 15 rows RDKit does not parse are not in them)
  perm1_100k.smi  first 100k of the seed-1 permutation (Step 0 samples)       perm0_1m.smi  first 10^6 of the seed-0 permutation (X3, X4)
  zinc_NNN.smi    the chunks of data/zinc/chunks (ZINC-10M sample, X5)        edge.smi      edge100k as canonical SMILES of the stored molecules (X0)
Writes corpus.sha256.json next to this script (--check compares)."""
import argparse, glob, gzip, hashlib, json, os, pickle, sys
import numpy as np
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")

OUT = "data/exp010/corpus"; REF = "experiments/exp-010/corpus.sha256.json"

def write(name, lines, info):
    b = "".join("%s %s\n" % x for x in lines).encode(); open("%s/%s" % (OUT, name), "wb").write(b)
    info[name] = dict(n=len(lines), sha256=hashlib.sha256(b).hexdigest())

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True); info = {}
    smi = {}
    with gzip.open("data/chembl36/chembl_36_chemreps.txt.gz", "rt") as f:
        h = f.readline().rstrip("\n").split("\t"); ci, si = h.index("chembl_id"), h.index("canonical_smiles")
        for line in f:
            p = line.rstrip("\n").split("\t"); smi[p[ci]] = p[si]
    every = []
    for i, c in enumerate(sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl"))):
        rows = [(smi[x], x) for x in pickle.load(open(c, "rb"))[0]]; write("chembl_%03d.smi" % i, rows, info); every += rows
    n = len(every)
    write("perm1_100k.smi", [every[i] for i in np.random.default_rng(1).permutation(n)[:100000]], info)
    write("perm0_1m.smi", [every[i] for i in np.random.default_rng(0).permutation(n)[:1000000]], info)
    del every, smi
    for i, c in enumerate(sorted(glob.glob("data/zinc/chunks/chunk_*.pkl"))):
        ids, blobs = pickle.load(open(c, "rb"))
        if i == 0: z = {}; 
        if i == 0:
            with gzip.open("data/zinc/zinc10m.smi.gz", "rt") as f:
                for line in f:
                    s, k = line.split()[:2]; z[k] = s
        write("zinc_%03d.smi" % i, [(z[str(x)], x) for x in ids], info)
    e = pickle.load(open("data/edge/edge100k.pkl", "rb")); rows, bad = [], 0
    for j, b in enumerate(e["blobs"]):
        s = Chem.MolToSmiles(Chem.Mol(b))
        if not s or " " in s or Chem.MolFromSmiles(s) is None: bad += 1
        rows.append((s, "edge%d" % j))
    write("edge.smi", rows, info); info["edge.smi"]["n_unreparsable"] = bad
    if a.check:
        ref = json.load(open(REF)); diff = [k for k in ref if ref[k] != info.get(k)]
        sys.exit("corpus differs: %s" % diff) if diff else print("corpus matches", REF)
    else:
        json.dump(info, open(REF, "w"), indent=1)
    print(len(info), "files;", sum(v["n"] for k, v in info.items() if k.startswith("chembl_")), "chembl;", sum(v["n"] for k, v in info.items() if k.startswith("zinc_")), "zinc; edge unreparsable", bad)

if __name__ == "__main__": main()
