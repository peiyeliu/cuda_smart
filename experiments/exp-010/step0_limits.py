#!/usr/bin/env python
"""exp-010 Step 0.3: engine limits per pattern set, as compiled by the public API (cuda_smarts.Matcher: compile_v2 + grouped split, freq={}).
Writes research/results/exp-010/step0_limits.json."""
import collections, json, sys, time, warnings; warnings.filterwarnings("ignore"); sys.path.insert(0, "python")
import numpy as np
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
from cuda_smarts import api, gpu
from cuda_smarts.compile2 import compile_v2

SETS = ["medchem", "rdfilters_all", "rdfilters_default", "klekota_roth", "fr", "laggner"]
out = {}
for key in (sys.argv[1:] or SETS):
    pats = [r["smarts"] for r in json.load(open("data/exp010/patterns/%s.json" % key))]
    t = time.time(); m = api.Matcher(pats, "cuda"); dt = time.time() - t
    Zw = compile_v2(pats, {})[3]; sup = np.asarray(Zw["supported"]).astype(bool); ns = np.diff(Zw["pat_step_off"].astype(np.int64))
    C = compile_v2(pats, {})[0]
    reasons = collections.Counter()
    for p in m.rdkit_patterns:
        q = Chem.MolFromSmarts(pats[p])
        if not sup[p]:
            chir = any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in q.GetAtoms()); st = any(b.GetStereo() != Chem.BondStereo.STEREONONE or b.GetBondDir() != Chem.BondDir.NONE for b in q.GetBonds())
            reasons["chirality" if chir else "bond stereo/direction" if st else "other compiler rejection"] += 1
        elif ns[p] > api.MAXSTEPS: reasons["> %d steps" % api.MAXSTEPS] += 1
        else: reasons["predicate stack > %d" % api.GPU_STACK] += 1
    subs = []
    for Z in m._parts_z:
        s = np.diff(Z["pat_step_off"].astype(np.int64)); envs = gpu.pattern_envs({k: Z[k] for k in ("steps", "rec_steps", "pred_code", "pred_off", "rec_order", "rec_step_off", "pat_step_off")})
        subs.append(dict(patterns=int(np.asarray(Z["supported"]).sum()), K=int(Z["n_pred"]), R=int(Z["n_env"]), max_steps=int(s.max()), max_env_per_pattern=max(map(len, envs))))
    out[key] = dict(n_patterns=len(pats), n_unique=len(set(pats)), rdkit_patterns=len(m.rdkit_patterns), rdkit_reasons=dict(reasons),
                    max_steps_supported=int(max(ns[sup])) if sup.any() else 0, n_over_max_steps=int((ns[sup] > api.MAXSTEPS).sum()),
                    sub_catalogs=len(subs), subs=subs, limits=dict(KMAX=api.KMAX, NMAX=api.NMAX, BMAX=api.BMAX, MAXSTEPS=api.MAXSTEPS), compile_s=round(dt, 2))
    s = out[key]; print(key, s["n_patterns"], "rdkit", s["rdkit_patterns"], s["rdkit_reasons"], "subs", s["sub_catalogs"], "maxK", max(x["K"] for x in subs), "maxB", max(x["K"] + x["R"] for x in subs),
                       "maxN", max(x["patterns"] for x in subs), "maxEnv", max(x["max_env_per_pattern"] for x in subs), "compile %.1fs" % dt, flush=True)
f = "research/results/exp-010/step0_limits.json"
try: old = json.load(open(f))
except FileNotFoundError: old = {}
old.update(out); json.dump(old, open(f, "w"), indent=1)
