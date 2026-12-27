#!/usr/bin/env python
"""RDKit-only ground truth: (row, column) pairs of Chem.Mol.HasSubstructMatch for molecules x patterns. Imports nothing from this project.
usage: ground_truth.py --smiles FILE --patterns CSV(column smarts) --out DIR [--processes N] [--limit N] [--part-size 100000]
Written in parts of --part-size molecules (a restart skips finished parts; the parts are merged into one file and deleted), plus mol_keys.npy (64-bit key of each SMILES), patterns.csv and line checksums.
Writes DIR/pairs.npz (rows int64, cols int64, sorted), DIR/counts.json (n_mols, n_patterns, n_pairs, n_invalid, sha256 of the sorted pair bytes, rdkit version)."""
import argparse, csv, hashlib, json, multiprocessing as mp, os, shutil

import numpy as np
from rdkit import Chem, RDLogger, rdBase

RDLogger.DisableLog("rdApp.*")
_Q = None


def _init(smarts):
    global _Q
    _Q = [Chem.MolFromSmarts(s) for s in smarts]


def _work(chunk):
    out = []
    for i, smi in chunk:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            out.append((i, None)); continue
        out.append((i, [j for j, q in enumerate(_Q) if m.HasSubstructMatch(q)]))
    return out


def mol_key(smi):
    """64-bit key of a SMILES string (blake2b), the same function as truth_store.mol_keys: a stored truth is found by the text of the molecule, not by its position"""
    return int.from_bytes(hashlib.blake2b(smi.encode(), digest_size=8).digest(), "little", signed=True)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--smiles", required=True); ap.add_argument("--patterns", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--processes", type=int, default=len(os.sched_getaffinity(0))); ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--part-size", type=int, default=100_000, help="molecules per part: each part is written as soon as it is finished and skipped on a restart")
    a = ap.parse_args()
    smi = [l.split()[0] for l in open(a.smiles) if l.strip() and not l.startswith("#")]
    if a.limit: smi = smi[:a.limit]
    pats = [r["smarts"] for r in csv.DictReader(open(a.patterns))]
    os.makedirs(a.out, exist_ok=True); pdir = os.path.join(a.out, "parts"); os.makedirs(pdir, exist_ok=True)
    np.save(os.path.join(a.out, "mol_keys.npy"), np.array([mol_key(x) for x in smi], np.int64))
    with open(os.path.join(a.out, "patterns.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["smarts"]); [w.writerow([x]) for x in pats]
    n_parts = (len(smi) + a.part_size - 1) // a.part_size
    with mp.get_context("fork").Pool(a.processes, initializer=_init, initargs=(pats,)) as pool:
        for k in range(n_parts):
            f = os.path.join(pdir, "part_%06d.npz" % k)
            if os.path.exists(f): continue
            lo = k * a.part_size; sub = smi[lo:lo + a.part_size]; R, C, bad = [], [], 0
            for part in pool.imap(_work, [[(lo + j, x) for j, x in enumerate(sub[q:q + 500], q)] for q in range(0, len(sub), 500)]):
                for i, hits in part:
                    if hits is None: bad += 1; continue
                    R += [i] * len(hits); C += hits
            r, c = np.array(R, np.int64), np.array(C, np.int64); o = np.lexsort((c, r))
            np.savez(f + ".tmp.npz", rows=r[o].astype(np.int32), cols=c[o].astype(np.int32), n_invalid=bad); os.replace(f + ".tmp.npz", f)   # a part is complete or absent
            print("part %d/%d: %d pairs" % (k + 1, n_parts, len(r)), flush=True)
    # merge in order: the parts cover increasing row ranges and are sorted inside, so the stream equals the sorted whole; the checksum is that of the whole (int64 rows and columns interleaved)
    h = hashlib.sha256(); total, bad = 0, 0; sizes = []
    for k in range(n_parts):
        z = np.load(os.path.join(pdir, "part_%06d.npz" % k)); sizes.append(len(z["rows"])); bad += int(z["n_invalid"]); total += sizes[-1]
        h.update(np.ascontiguousarray(np.stack([z["rows"].astype(np.int64), z["cols"].astype(np.int64)], 1)).tobytes())
    r, c = np.empty(total, np.int32), np.empty(total, np.int32); at = 0
    for k in range(n_parts):
        z = np.load(os.path.join(pdir, "part_%06d.npz" % k)); r[at:at + sizes[k]] = z["rows"]; c[at:at + sizes[k]] = z["cols"]; at += sizes[k]
    np.savez(os.path.join(a.out, "pairs.npz"), rows=r, cols=c); sha = h.hexdigest()
    lines = lambda xs: hashlib.sha256(("\n".join(xs) + "\n").encode()).hexdigest()
    json.dump(dict(n_mols=len(smi), n_patterns=len(pats), n_pairs=int(total), n_invalid=bad, sha256=sha, rdkit=rdBase.rdkitVersion, mol_lines_sha256=lines(smi), pattern_lines_sha256=lines(pats), parts=n_parts, part_size=a.part_size),
              open(os.path.join(a.out, "counts.json"), "w"), indent=1)
    shutil.rmtree(pdir)   # the merged file replaces the parts
    print("ground truth: %d molecules x %d patterns, %d pairs, %d invalid, sha256 %s" % (len(smi), len(pats), total, bad, sha))


if __name__ == "__main__":
    main()
