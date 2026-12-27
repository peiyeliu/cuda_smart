#!/usr/bin/env python
"""R6 catalogs: ten catalogs of 1,155 patterns each, drawn from the 7,605-pattern list (seed 42): round r uses numpy default_rng(42) draw r, `choice(7605, 1155, replace=False)`, sorted.
Writes experiments/splits/r6_catalogs/manifest.json: for each round the pattern ids (columns of the 7,605 ground truth) and the sha256 of its pattern lines, plus the sha256 of the 7,605 list.
usage: make_r6_catalogs.py --list PATH_TO_catalog_K7605.smarts [--out manifest.json] [--check]   (--check: recompute and compare with the committed manifest; exit 1 on a difference)"""
import argparse, hashlib, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); DEFAULT = os.path.join(HERE, "..", "splits", "r6_catalogs", "manifest.json")
SEED, ROUNDS, SIZE = 42, 10, 1155
ZINC_DEFAULT = os.path.join(HERE, "..", "splits", "r6_catalogs", "manifest_zinc.json"); ZINC_SIZE = 578


def build(pats, size=SIZE):
    rng = np.random.default_rng(SEED); out = []
    for r in range(ROUNDS):
        ids = np.sort(rng.choice(len(pats), size, replace=False)); lines = "".join(pats[i] + "\n" for i in ids)
        out.append(dict(round=r, ids=[int(i) for i in ids], sha256=hashlib.sha256(lines.encode()).hexdigest()))
    return dict(seed=SEED, rounds=ROUNDS, size=size, n_source=len(pats), source_sha256=hashlib.sha256("".join(p + "\n" for p in pats).encode()).hexdigest(), catalogs=out)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--list", required=True); ap.add_argument("--zinc", action="store_true", help="ZINC20 rounds: ten catalogs of 578 patterns drawn from the 1,155 catalog (--list: its pattern lines or the union.csv); default out manifest_zinc.json"); ap.add_argument("--out", default=None); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    if a.out is None: a.out = ZINC_DEFAULT if a.zinc else DEFAULT
    if a.list.endswith(".csv"):
        import csv; pats = [r["smarts"] for r in csv.DictReader(open(a.list))]
    else:
        pats = [l.rstrip("\n") for l in open(a.list) if l.strip()]
    m = build(pats, ZINC_SIZE if a.zinc else SIZE)
    if a.check:
        old = json.load(open(a.out)); same = old == m; print("manifest", "matches" if same else "DIFFERS"); sys.exit(0 if same else 1)
    os.makedirs(os.path.dirname(a.out), exist_ok=True); json.dump(m, open(a.out, "w")); print("wrote", a.out, "source", m["source_sha256"][:12])


if __name__ == "__main__":
    main()
