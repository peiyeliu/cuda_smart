"""Aggregate E3 GPU rows: c2/d2 vs RDKit GT and nvMolKit (answered/rejected, FP/FN, patterns affected) over all batches -> research/results/exp-004/fuzz_gpu_raw/summary.json"""
import json, glob, collections, numpy as np
R = [json.load(open(f)) for f in sorted(glob.glob("research/results/exp-004/fuzz_gpu_raw/batch_*.json"))]; N = 100000
tot = dict(batches=len(R), patterns=sum(r["n_patterns"] for r in R), supported=sum(r["n_supported"] for r in R), subcatalogs=sum(r["n_subcatalogs"] for r in R))
for a in ("c2", "d2"):
    if "c2" not in R[0]["arms"]: continue
    tot[a] = dict(FP=sum(r["arms"][a]["FP"] for r in R), FN=sum(r["arms"][a]["FN"] for r in R), escapes=sum(r["arms"][a]["escapes"] for r in R), patterns_with_disagreement=sum(r["arms"][a]["patterns_with_disagreement"] for r in R))
nv = [r["arms"]["nv"] for r in R if "nv" in r["arms"]]; rej = collections.Counter()
for x in nv:
    for k, v in x["rejected"].items(): rej[k] += v
ans = sum(x["answered_patterns"] for x in nv); fp = sum(x["FP"] for x in nv); fn = sum(x["FN"] for x in nv); aff = sum(x["patterns_with_disagreement"] for x in nv)
tot["nv"] = dict(answered=ans, rejected=int(sum(rej.values())), rejected_by_reason=dict(rej.most_common()), FP=fp, FN=fn, patterns_with_disagreement=aff, share_of_answered_patterns=aff / max(1, ans), answered_pairs=ans * N, wrong_pair_fraction=(fp + fn) / max(1, ans * N))
json.dump(tot, open("research/results/exp-004/fuzz_gpu_raw/summary.json", "w"), indent=1)
print(json.dumps({k: v for k, v in tot.items() if k != "nv"}), "\nnv:", json.dumps({k: v for k, v in tot["nv"].items() if k != "rejected_by_reason"}), "\nrejected:", list(rej.most_common(8)))
