#!/usr/bin/env python
"""exp-011: checks before submitting a timed session; exit 1 on any failure. usage: preflight.py M0|X1a|X1b|X3 <gate job output dir> <gated commit> [partial re-gate job output dir]
(the partial re-gate of clarification C2: its digest verdict and both pytest logs must pass as well)
code (python, csrc, adapters) equal to the gated commit; no uncommitted file under experiments/exp-007, exp-010, exp-011, python/ csrc/ tests/; the gate verdicts passed and
the references exist; no running or queued jobrunner job; free RAM >= 20 GB."""
import json, os, subprocess, sys
import psutil
def sh(*c): return subprocess.run(c, capture_output=True, text=True, check=True).stdout.strip()
x, gate, gated = sys.argv[1:4]; partial = sys.argv[4:5]; bad = []
d = sh("git", "diff", "--stat", gated, "HEAD", "--", "python", "csrc", "experiments/exp-010/adapters", "experiments/exp-010/x0_gate.py", "experiments/exp-011/native_adapters.py", "experiments/exp-007/c2_pipeline.py")
if d: bad.append("code differs from the gated commit:\n" + d)
d = sh("git", "status", "--short", "--", "experiments/exp-007", "experiments/exp-010", "experiments/exp-011", "python", "csrc", "tests")   # the directories these sessions use
if d: bad.append("uncommitted code:\n" + d)
for what in ("bytes", "digests"):
    f = os.path.join(gate, "gate", "verdict_%s.json" % what)
    if not os.path.exists(f) or json.load(open(f))["failed"]: bad.append("gate verdict %s missing or failed (%s)" % (what, f))
for p in partial:
    f = os.path.join(p, "gate", "verdict_digests.json")
    if not os.path.exists(f) or json.load(open(f))["failed"]: bad.append("partial re-gate digest verdict missing or failed (%s)" % f)
    for d in ("python", "native"):
        f = os.path.join(p, "gate", "pytest_%s.log" % d); last = open(f).read().strip().splitlines()[-1] if os.path.exists(f) else ""
        if " passed" not in last or " failed" in last or " error" in last: bad.append("partial re-gate pytest (%s) missing or failed: %r" % (d, last))
if x == "M0":
    r = json.load(open(os.path.join(gate, "gate/ref_matrix_chembl.json")))
    if any(len(r.get(w, [])) != 12 for w in ("u1155", "pains")): bad.append("matrix reference incomplete")
    if not os.path.exists(os.path.join(gate, "gate/ref_matrix_s100k.json")): bad.append("100k reference missing")
jobs = sh("jobrunner", "jobs")
if "[running" in jobs or "[queued" in jobs: bad.append("other jobs are running or queued")
free = psutil.virtual_memory().available / 2**30
if free < 20: bad.append("free RAM %.1f GB < 20" % free)
print(jobs); print("branch", sh("git", "branch", "--show-current"), "HEAD", sh("git", "rev-parse", "--short", "HEAD"), "free RAM %.1f GB" % free)
print("\n".join("FAIL " + b for b in bad) or "preflight OK for " + x); sys.exit(1 if bad else 0)
