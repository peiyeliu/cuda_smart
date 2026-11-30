"""nvMolKit 0.7.0 on ZINC-10M (streamed in the 40 chunks of 250k, as exp-001's full-ChEMBL mode): wraps exp-001 nv_bench.main_stream with CH=data/zinc and an optional pattern subset.
usage: nv_zinc.py PATTERN_IDS.npy|all RESDIR -- <nv_bench args>   e.g. -- --mode lib --algo dfs --data full --batch 4096 --repeats 3 --warmup 1 --tag zinc_lib_dfs_pains"""
import os, sys, shutil, json, numpy as np
sys.path.insert(0, "experiments/exp-001")
import nv_bench as nb
pat, res = sys.argv[1], sys.argv[2]; rest = sys.argv[sys.argv.index("--") + 1:]
nb.CH = os.path.join(nb.ROOT, "data/zinc"); nb.RES = os.path.join(nb.ROOT, res); os.makedirs(nb.RES + "/nv", exist_ok=True)
shutil.copy("research/results/exp-001/nv/supported_patterns.json", nb.RES + "/nv/supported_patterns.json")      # same 1127/1155 acceptance list as exp-001 (pattern-only property)
orig = nb.load_patterns
def lp(m, seed):
    ids, qs = orig(0, 0)
    if pat != "all":
        keep = set(np.load(pat).tolist()); sel = [(i, q) for i, q in zip(ids, qs) if i in keep]; ids, qs = [i for i, _ in sel], [q for _, q in sel]
    print("nvMolKit patterns:", len(ids), flush=True); return ids, qs
nb.load_patterns = lp
sys.argv = ["nv_bench.py"] + rest; nb.main()
