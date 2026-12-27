"""Fallback-only patterns per catalog size: patterns the compiled (CUDA) path cannot answer (Matcher.rdkit_patterns) for the pattern sets of the H100 session.
Run from the repo root with the project environment: python research/results/exp-020/pod4_h100s1b/fallback_only_counts.py OUT.json
Needs only the pattern files (CPU); no GPU use (the matcher is built with backend 'cuda' only to apply the GPU limits)."""
import csv, hashlib, json, sys
sys.path.insert(0, "python")
from cuda_smarts import api
FILES = {"n300": "data/exp013/catalog_K300.smarts", "n600": "data/exp013/catalog_K600.smarts", "n3000": "research/results/exp-007/catalogs/catalog_K3000.smarts",
         "n7605": "research/results/exp-007/catalogs/catalog_K7605.smarts"}
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
out = {}
sets = {}
for k, f in FILES.items(): sets[k] = (f, [l.rstrip("\n") for l in open(f) if l.strip()])
u = "experiments/exp-001/catalogs/union.csv"; rows = list(csv.DictReader(open(u)))
col = "smarts" if "smarts" in rows[0] else list(rows[0])[0]
sets["union1155"] = (u, [r[col] for r in rows])
for k, (f, pats) in sets.items():
    with api.Matcher(pats, backend="cuda", procs=1) as m:
        out[k] = dict(file=f, sha256=sha(f), n_patterns=len(pats), fallback_only_patterns=len(m.rdkit_patterns), gpu_patterns=len(pats) - len(m.rdkit_patterns))
    print(k, out[k], flush=True)
json.dump(out, open(sys.argv[1], "w"), indent=1)
