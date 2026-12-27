#!/usr/bin/env python
"""R8: run every reproducer of repro/nvmolkit/ in a fresh interpreter (python -I) with each nvMolKit environment and record the output next to the stored one (written for 0.7.0).
A difference is a RESULT (the defect is fixed, changed or still present in that version), not a failure; the expected files are never rewritten.
usage: run_repro.py --out DIR [--python LABEL=PATH ...]   default labels: nvmolkit_0.7.0 = $CS_NVMOLKIT_0_7_0_PYTHON, nvmolkit_0.8.0 = $CS_NVMOLKIT_0_8_0_PYTHON"""
import argparse, glob, json, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPRO = os.path.join(HERE, "..", "..", "repro", "nvmolkit")
ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); ap.add_argument("--python", action="append", default=[]); a = ap.parse_args()
envs = dict(x.split("=", 1) for x in a.python) or {k: os.environ[v] for k, v in (("nvmolkit_0.7.0", "CS_NVMOLKIT_0_7_0_PYTHON"), ("nvmolkit_0.8.0", "CS_NVMOLKIT_0_8_0_PYTHON")) if os.environ.get(v)}
os.makedirs(a.out, exist_ok=True); res = {}
for label, py in envs.items():
    for f in sorted(glob.glob(os.path.join(REPRO, "*.py"))):
        n = os.path.basename(f)[:-3]
        if n == "run_all": continue
        r = subprocess.run([py, "-I", f], capture_output=True, text=True)
        body = [l for l in r.stdout.strip().splitlines() if not l.startswith("rdkit ")]
        ef = os.path.join(REPRO, "expected", n + ".txt"); exp = open(ef).read().strip().splitlines() if os.path.exists(ef) else None
        res.setdefault(n, {})[label] = dict(returncode=r.returncode, output=body, equals_expected_0_7_0=(exp == body), stderr_tail=r.stderr.strip().splitlines()[-1:] )
json.dump(res, open(os.path.join(a.out, "repro_results.json"), "w"), indent=1)
for n, d in res.items(): print(n, {k: ("same" if v["equals_expected_0_7_0"] else "DIFF") + ("" if v["returncode"] == 0 else " rc=%d" % v["returncode"]) for k, v in d.items()})
