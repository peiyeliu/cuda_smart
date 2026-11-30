"""G3 diagnostic (after the fail): are the missed hits an artefact of the harness, of refinement filtering, or unstable?

For a few queries from the G3 run: counts on the GT-only data file at -i 0..5, three repeats at -i 5 on the GT-only and
full data files, and one missed molecule (found by bisection at -i 5) run alone, with its SMILES and an RDKit re-check.
Usage: python g3_diag.py <repo> <out_dir>   (env.sh sourced)
"""
import json
import os
import re
import subprocess
import sys

import numpy as np
from rdkit import Chem

repo, out = sys.argv[1], sys.argv[2]
S = os.path.join(os.environ["EXP009_HOME"], "src", "SIGMo")
sys.path.insert(0, os.path.join(S, "scripts"))
import smile2graph as sg  # noqa: E402

lines = lambda p: [l for l in open(p).read().split("\n") if l.strip()]
queries = lines(os.path.join(repo, "data/er/query.smarts"))
smiles = lines(os.path.join(repo, "data/er/data.smarts"))
data = lines(os.path.join(S, "data/SIGMO/data.dat"))
gt = np.load(os.path.join(repo, "data/er/gt/R3_er.npz"))
qfile, sub, full = os.path.join(out, "q.dat"), os.path.join(out, "sub.dat"), os.path.join(S, "data/SIGMO/data.dat")


def run(dfile, i=5):
    p = subprocess.run([os.path.join(S, "build/sigmo"), "-i", str(i), "-c", "query", "-Q", qfile, "-D", dfile],
                       capture_output=True, text=True, timeout=300)
    m = re.search(r"# Matches: ([\d.]+)", p.stdout)
    return int(m.group(1).replace(".", "")) if m and not p.returncode else f"rc={p.returncode}"


def run_ids(ids, i=5):
    with open(sub, "w") as f:
        f.write("".join(data[k] + "\n" for k in ids))
    return run(sub, i)


res = []
for q in (44, 246, 354, 531):
    with open(qfile, "w") as f:
        sg.SIGMOParser(sg.get_graph_list([queries[q]])).parse(f)
    ids = [int(k) for k in np.sort(gt["row"][gt["col"] == q])]
    r = {"q": q, "smarts": queries[q], "n_gt": len(ids), "gt_only_by_i": [run_ids(ids, i) for i in range(6)],
         "gt_only_repeats": [run_ids(ids) for _ in range(3)], "full_repeats": [run(full) for _ in range(3)]}
    cand = ids
    if run_ids(cand) != len(cand):
        while len(cand) > 1:                                   # keep a half that still loses a hit
            a, b = cand[: len(cand) // 2], cand[len(cand) // 2:]
            if run_ids(a) != len(a):
                cand = a
            elif run_ids(b) != len(b):
                cand = b
            else:
                break                                          # miss only appears in the combination
        m = Chem.MolFromSmiles(smiles[cand[0]])
        r["bisect"] = {"left": len(cand), "count": run_ids(cand), "mol_id": cand[0], "smiles": smiles[cand[0]],
                       "rdkit_match": m.HasSubstructMatch(Chem.MolFromSmarts(queries[q])),
                       "alone_by_i": [run_ids(cand[:1], i) for i in range(6)], "graph": data[cand[0]]}
    res.append(r)
    print(json.dumps(r), flush=True)
    json.dump(res, open(os.path.join(out, "g3_diag.json"), "w"), indent=1)
