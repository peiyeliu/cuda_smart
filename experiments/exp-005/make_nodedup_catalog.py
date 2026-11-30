"""S0: compile the union catalog (or a sub-catalog) with compiler v2 and --no-dedup: one atom-predicate column per pattern-atom occurrence, one environment per occurrence (nested
environments duplicated too), same bytecode and step format otherwise; trie arrays empty (b2-style arms only); count-filter arrays are produced but weak (unique predicates).
usage: make_nodedup_catalog.py [--no-dedup] [--keep ids.npy] --out PATH   (default dedup=True reproduces catalog_v2)"""
import argparse, csv, sys, numpy as np
sys.path.insert(0, "src")
from cspk.compile2 import compile_v2
ap = argparse.ArgumentParser(); ap.add_argument("--no-dedup", action="store_true"); ap.add_argument("--keep", default=""); ap.add_argument("--out", required=True); a = ap.parse_args()
S = [r["smarts"] for r in csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))]
freq = {r["predicate"]: float(r["frac_atoms_100k"]) for r in csv.DictReader(open("research/results/exp-003/seed1_stats/e7_predicates.csv"))}
keep = np.load(a.keep).tolist() if a.keep else None
C, cp, reasons, Z = compile_v2(S, freq, keep=keep, dedup=not a.no_dedup)
np.savez(a.out, **Z)
print(f"dedup={not a.no_dedup} supported={int(Z['supported'].sum())} K(atom predicate columns)={len(C.preds)} R(environments)={len(C.rec_order)} bits/atom={len(C.preds)+len(C.rec_order)} steps={int(Z['pat_step_off'][-1])} env_steps={len(Z['rec_steps'])}")
