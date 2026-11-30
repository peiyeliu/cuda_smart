#!/usr/bin/env python
"""exp-010: checks before submitting a timed session; exit 1 on any failure. usage: preflight.py X1a|... <ref json|-> <gated commit>
code (python, csrc, adapters) equal to the gated commit; no uncommitted file under experiments/ python/ csrc/ tests/; the reference holds 12 chunk digests for
every workload of the session; no running or queued jobrunner job (info); no leftover exp-010 / loky processes; free RAM >= 24 GB."""
import json, subprocess, sys
import psutil
NEED = {"X1a-ee": ["w1b"]}
NEED.update(X1a=["w1a", "w1b", "w1b_default", "nc"], X1b=["w2"], X2=["pol%d" % i for i in range(1, 11)], X3=[], X4=[], X5=[])
def sh(*c): return subprocess.run(c, capture_output=True, text=True, check=True).stdout.strip()
x, ref, gated = sys.argv[1:4]; bad = []
d = sh("git", "diff", "--stat", gated, "HEAD", "--", "python", "csrc", "experiments/exp-010/adapters")
if d: bad.append("code differs from the gated commit:\n" + d)
d = sh("git", "status", "--short", "--", "experiments", "python", "csrc", "tests")
if d: bad.append("uncommitted code:\n" + d)
if NEED[x]:
    r = json.load(open(ref)); miss = [w for w in NEED[x] if len(r.get(w, [])) != 12]
    if miss: bad.append("reference incomplete for %s" % miss)
me = psutil.Process(); mine = {me.pid} | {p.pid for p in me.parents()}       # the shell that runs this check names the env in its command line
stray = [str(p.pid) for p in psutil.process_iter(["cmdline"]) if p.pid not in mine and any("envs/cs_exp010" in c or "loky" in c for c in (p.info["cmdline"] or [])[:3])]
if stray and "[running" not in sh("jobrunner", "jobs"): bad.append("leftover processes of exp-010 / loky with no job running: pids " + " ".join(stray))
free = psutil.virtual_memory().available / 2**30
if free < 24: bad.append("free RAM %.1f GB < 24" % free)
print(sh("jobrunner", "jobs")); print("branch", sh("git", "branch", "--show-current"), "HEAD", sh("git", "rev-parse", "--short", "HEAD"), "free RAM %.1f GB" % free)
print("\n".join("FAIL " + b for b in bad) or "preflight OK for " + x); sys.exit(1 if bad else 0)
