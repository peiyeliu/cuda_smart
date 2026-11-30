"""G3: per-query SIGMo Find-First counts against the RDKit ground truth (unmodified SIGMo binary and converter).

SIGMo prints only a total match count. In Find-First mode a (data graph, query graph) pair counts at most once, so with
one query per run the count is the number of molecules hit. For each query q in SE + PEB (g3_rules.py):
  restricted run (data = the molecules in GT(q)):  count == |GT(q)|  <=>  SIGMo hits are a superset of RDKit hits
  full run       (data = all molecules):           count == |GT(q)| and superset  <=>  identical hit sets
Usage: python g3_run.py <repo> <out_dir>   (env.sh sourced; GT needs numpy only)
"""
import json
import os
import re
import subprocess
import sys

import numpy as np

repo, out = sys.argv[1], sys.argv[2]
S = os.path.join(os.environ["EXP009_HOME"], "src", "SIGMo")
sys.path.insert(0, os.path.join(S, "scripts"))
import smile2graph as sg  # noqa: E402  (SIGMo's converter, unmodified)

subsets = json.load(open(os.path.join(repo, "research/results/exp-009/g3_subsets.json")))
queries = [l for l in open(os.path.join(repo, "data/er/query.smarts")).read().split("\n") if l.strip()]
gt = np.load(os.path.join(repo, "data/er/gt/R3_er.npz"))
data = open(os.path.join(S, "data/SIGMO/data.dat")).read().rstrip("\n").split("\n")
assert len(data) == int(gt["n_mols"]) == 114901 and len(queries) == int(gt["n_pat"]) == subsets["n_queries"]
work = os.path.join(out, "work")
os.makedirs(work, exist_ok=True)
qfile, sub = os.path.join(work, "q.dat"), os.path.join(work, "sub.dat")


def run(dfile):
    # no --skip-candidates-analysis: with it the unmodified binary crashes at exit (job ...011816-0r4z)
    cmd = [os.path.join(S, "build/sigmo"), "-i", "5", "-c", "query", "-Q", qfile, "-D", dfile]
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    m = re.search(r"# Matches: ([\d.]+)", p.stdout)
    if p.returncode or not m:
        return None, f"rc={p.returncode} {p.stderr.strip()[-300:]}"
    return int(m.group(1).replace(".", "")), None


rows = []
ids = sorted(set(subsets["SE"]) | set(subsets["PEB"]))
for n, q in enumerate(ids):
    with open(qfile, "w") as f:
        sg.SIGMOParser(sg.get_graph_list([queries[q]])).parse(f)
    mols = np.sort(gt["row"][gt["col"] == q])
    r = {"q": q, "smarts": queries[q], "peb": q in subsets["PEB"], "n_gt": int(len(mols))}
    if len(mols):
        with open(sub, "w") as f:
            f.write("".join(data[i] + "\n" for i in mols))
        r["hits_in_gt"], r["err_restricted"] = run(sub)
    else:
        r["hits_in_gt"], r["err_restricted"] = 0, None
    r["hits_full"], r["err_full"] = run(os.path.join(S, "data/SIGMO/data.dat"))
    rows.append(r)
    print(n + 1, len(ids), q, r["n_gt"], r["hits_in_gt"], r["hits_full"], r["err_restricted"] or "", r["err_full"] or "", flush=True)
    json.dump(rows, open(os.path.join(out, "g3_rows.json"), "w"))


def tally(sel):
    ok = [r for r in sel if r["hits_in_gt"] is not None and r["hits_full"] is not None]
    sup = [r for r in ok if r["hits_in_gt"] == r["n_gt"]]
    eq = [r for r in sup if r["hits_full"] == r["n_gt"]]
    return {"queries": len(sel), "ran": len(ok), "superset_of_rdkit": len(sup), "equal_to_rdkit": len(eq),
            "with_gt_hits": sum(r["n_gt"] > 0 for r in sel), "rdkit_pairs": sum(r["n_gt"] for r in ok),
            "rdkit_pairs_found": sum(r["hits_in_gt"] for r in ok), "sigmo_pairs": sum(r["hits_full"] for r in ok)}


summary = {"SE": tally([r for r in rows if r["q"] in set(subsets["SE"])]), "PEB": tally([r for r in rows if r["peb"]])}
summary["G3_pass"] = (summary["SE"]["superset_of_rdkit"] == summary["SE"]["queries"]
                      and summary["PEB"]["equal_to_rdkit"] == summary["PEB"]["queries"])
json.dump(summary, open(os.path.join(out, "g3_summary.json"), "w"), indent=1)
print(json.dumps(summary))
