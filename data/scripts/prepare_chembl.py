#!/usr/bin/env python
"""ChEMBL 36: download chemreps, parse to RDKit binary chunks, draw the seeded 100k subsamples used in the paper.

  python data/scripts/prepare_chembl.py --out data/chembl36 [--seeds 0 1]

Source:  https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_36/chembl_36_chemreps.txt.gz
Terms:   ChEMBL is licensed CC BY-SA 3.0 (attribution; share-alike): https://www.ebi.ac.uk/chembl/  (see also https://chembl.gitbook.io/chembl-interface-documentation/about)
Expected SHA-256 of the file used in the paper: f9c2fa730ac5000da9b0c0d4033c99bfd8fe2b99950f19df1d842c6e73dd7cc4 (2,854,815 rows; 2,854,800 parse with RDKit 2026.03.6)
Outputs: <out>/chunks/chunk_NNN.pkl (250k molecules each: (chembl_ids, RDKit-binary blobs)), <out>/chunks/subsample100k[_seedK]_idx.npy
Also writes the SMILES files the RunPod suite reads (the canonical_smiles text of the rows RDKit parses, one `smiles<TAB>chembl_id` per line, in file order):
<out>/chembl36.smi (all parsed rows), <out>/subsample_100k_seed0.smi and ..._seed1.smi (rows at the sorted subsample indices), <out>/unparsed_ids.txt.
RULE for the unparsable rows (15 of 2,854,815 with RDKit 2026.03.6): they are dropped from every file, so the molecules of every arm and of the ground truth are the 2,854,800 parsed rows,
and the subsample indices count parsed rows. In a full run seed 0 is checked against experiments/exp-001/subsample_100k_seed0_ids.txt and the run stops on a difference.
Options for a small rehearsal: --limit-rows N (first N rows of the file), --sub-k K (subsample size), --gz PATH (a copy of the chemreps file already on the machine; its SHA-256 is still checked).
Subsamples: seed 0 = np.random.default_rng(0).choice(N, 100000, replace=False) (sorted); seed K>=1 = the same draw from the complement of seed 0
(seed 1 = compiler statistics only, disjoint from the seed-0 evaluation sample). Both were checked against the archived index files."""
import argparse, gzip, hashlib, os, pickle, sys, urllib.request
import numpy as np

URL = "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_36/chembl_36_chemreps.txt.gz"
SHA = "f9c2fa730ac5000da9b0c0d4033c99bfd8fe2b99950f19df1d842c6e73dd7cc4"
CH = 250_000

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    return h.hexdigest()

def subsample(n, seed, k=100_000, exclude=None):
    if seed == 0 or exclude is None: return np.sort(np.random.default_rng(seed).choice(n, k, replace=False))
    rest = np.setdiff1d(np.arange(n), exclude); return np.sort(rest[np.random.default_rng(seed).choice(len(rest), k, replace=False)])

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", default="data/chembl36"); ap.add_argument("--seeds", type=int, nargs="*", default=[0, 1]); ap.add_argument("--gz", default=None); ap.add_argument("--limit-rows", type=int, default=None); ap.add_argument("--sub-k", type=int, default=100_000)
    ap.add_argument("--ids-check", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "experiments", "exp-001", "subsample_100k_seed0_ids.txt")); a = ap.parse_args()
    from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
    print("ChEMBL terms: CC BY-SA 3.0, https://www.ebi.ac.uk/chembl/ ; cite the ChEMBL papers")
    os.makedirs(a.out + "/chunks", exist_ok=True); gz = a.gz or a.out + "/chembl_36_chemreps.txt.gz"
    if not os.path.exists(gz): print("downloading", URL); urllib.request.urlretrieve(URL, gz)
    got = sha256(gz); print("sha256", got); 
    if got != SHA: sys.exit("checksum mismatch (expected %s): not the file used in the paper" % SHA)
    ids, blobs, chunk, total, allids, fails, smis = [], [], 0, 0, [], [], []
    def flush():
        nonlocal ids, blobs, chunk
        if ids: pickle.dump((ids, blobs), open("%s/chunks/chunk_%03d.pkl" % (a.out, chunk), "wb"), protocol=4); chunk += 1; ids, blobs = [], []
    with gzip.open(gz, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t"); ci, si = hdr.index("chembl_id"), hdr.index("canonical_smiles")
        for line in f:
            if a.limit_rows and total >= a.limit_rows: break
            p = line.rstrip("\n").split("\t"); total += 1; m = Chem.MolFromSmiles(p[si])
            if m is None: fails.append(p[ci]); continue
            ids.append(p[ci]); allids.append(p[ci]); smis.append(p[si]); blobs.append(m.ToBinary())
            if len(ids) == CH: flush()
    flush(); n = len(allids); print("rows", total, "parsed", n, "failed", len(fails))
    k = a.sub_k; s0 = subsample(n, 0, k); np.save(a.out + "/chunks/subsample100k_idx.npy", s0); subs = {0: s0}
    for s_ in a.seeds:
        if s_: subs[s_] = subsample(n, s_, k, exclude=s0); np.save("%s/chunks/subsample100k_seed%d_idx.npy" % (a.out, s_), subs[s_])
    open(a.out + "/chunks/chembl_ids_seed0.txt", "w").write("\n".join(allids[i] for i in s0) + "\n")
    if a.limit_rows is None and a.sub_k == 100_000 and os.path.exists(a.ids_check):   # the full run reproduces the archived seed-0 sample
        want = [l.strip() for l in open(a.ids_check) if l.strip()]
        if [allids[i] for i in s0] != want: sys.exit("seed-0 sample differs from %s" % a.ids_check)
        print("seed 0 equals the archived id list (%d ids)" % len(want))
    pf = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "research", "results", "exp-001", "parse_failures.txt")
    if a.limit_rows is None:   # the ids RDKit cannot parse are those recorded in exp-001; the file must exist on a full run
        if not os.path.exists(pf): sys.exit("%s is missing: cannot check the unparsable ids" % pf)
        want_f = sorted(set(l.strip() for l in open(pf) if l.strip()))
        if sorted(set(fails)) != want_f: sys.exit("unparsable ids differ from %s: %s vs %s" % (pf, sorted(set(fails)), want_f))
        print("unparsable ids equal %s (%d)" % (os.path.basename(pf), len(want_f)))
    hdr = ""   # no comment line: the exp-010 harness (R4 cold runs) reads these files as they are, and a '#' line would be taken for a molecule. Columns: smiles <TAB> chembl_id (ChEMBL 36, CC BY-SA 3.0); rows RDKit cannot parse are dropped
    def write(path, idx):
        with open(path, "w") as g: g.write(hdr); g.writelines("%s\t%s\n" % (smis[i], allids[i]) for i in idx)
    write(a.out + "/chembl36.smi", range(n))
    for s_, ix in subs.items(): write("%s/subsample_100k_seed%d.smi" % (a.out, s_), ix)
    open(a.out + "/unparsed_ids.txt", "w").write("\n".join(fails) + "\n"); print("wrote chembl36.smi (%d rows), %d subsample files, %d unparsed ids" % (n, len(subs), len(fails)))

if __name__ == "__main__": main()
