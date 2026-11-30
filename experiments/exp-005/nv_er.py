"""nvMolKit 0.7.0 on the E&R reduced set via exp-001's nv_bench (CH=data/er, queries = data/er/query.smarts). Build time is reported separately (library mode).
usage: nv_er.py RESDIR -- <nv_bench args>   e.g. -- --mode lib --algo dfs --data 200000 --batch 4096 --repeats 5 --warmup 1 --tag er_lib_dfs --save-hits"""
import os, sys, json, numpy as np
sys.path.insert(0, "experiments/exp-001")
import nv_bench as nb
res = sys.argv[1]; rest = sys.argv[sys.argv.index("--") + 1:]
nb.CH = os.path.join(nb.ROOT, "data/er"); nb.RES = os.path.join(nb.ROOT, res); os.makedirs(nb.RES + "/nv", exist_ok=True); os.makedirs(nb.CH + "/nv_hits", exist_ok=True)
from rdkit import Chem
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
def lp(m, seed):
    sma = [l.rstrip("\n") for l in open(os.path.join(nb.CH, "query.smarts")) if l.strip()]; pats = [Chem.MolFromSmarts(s) for s in sma]; probe, _ = nb.load_targets(200); ok, rej = [], {}
    for i, q in enumerate(pats):
        try: hasSubstructMatch(probe, [q], SubstructSearchConfig()); ok.append(i)
        except Exception as e: rej[i] = str(e)[:100]
    json.dump(dict(supported=ok, rejected=rej, n_total=len(pats)), open(nb.RES + "/nv/supported_patterns.json", "w"), indent=1); print("nvMolKit answers", len(ok), "of", len(pats), "queries", flush=True)
    return ok, [pats[i] for i in ok]
nb.load_patterns = lp
sys.argv = ["nv_bench.py"] + rest; nb.main()
