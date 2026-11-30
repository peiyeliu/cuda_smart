#!/usr/bin/env python
"""exp-015 item 2: the formatting commit changes layout only: every file under csrc/ equals its version at <rev> after removing comments,
line continuations and all white space. usage (repo root): format_check.py <rev>"""
import glob, re, subprocess, sys
def norm(s):
    s = s.replace("\\\n", "")
    s = re.sub(r'("(?:\\.|[^"\\\n])*"|\'(?:\\.|[^\'\\\n])*\')|//[^\n]*|/\*.*?\*/', lambda m: m.group(1) or " ", s, flags=re.S)
    return re.sub(r"\s+", "", s)
bad = []
files = sorted(glob.glob("csrc/*/*.cpp") + glob.glob("csrc/*/*.cu") + glob.glob("csrc/*/*.cuh"))
for f in files:
    old = subprocess.run(["git", "show", "%s:%s" % (sys.argv[1], f)], capture_output=True, text=True, check=True).stdout
    same = norm(old) == norm(open(f).read()); print("%-28s %s" % (f, "same tokens" if same else "DIFFERS"))
    if not same: bad.append(f)
sys.exit(1 if bad else 0)
