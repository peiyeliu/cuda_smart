"""usage: memwrap.py out.jsonl arm set rep cmd...  Runs cmd, samples its process tree every 0.5 s from outside (no thread in the measured process), appends the peaks."""
import json, subprocess, sys, time
import psutil

out, arm, s, rep, cmd = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5:]
p = subprocess.Popen(cmd); rss_max = pss_max = k = 0
while p.poll() is None:
    rss = pss = 0
    try:
        root = psutil.Process(p.pid); procs = [root] + root.children(recursive=True)
    except psutil.Error:
        procs = []
    for q in procs:
        try:
            rss += q.memory_info().rss
            if k % 4 == 0:
                with open("/proc/%d/smaps_rollup" % q.pid) as f:
                    pss += next(int(l.split()[1]) * 1024 for l in f if l.startswith("Pss:"))
        except (psutil.Error, OSError, StopIteration):
            pass
    rss_max = max(rss_max, rss); pss_max = max(pss_max, pss); k += 1; time.sleep(0.5)
with open(out, "a") as f:
    f.write(json.dumps(dict(arm=arm, set=s, rep=rep, exit=p.returncode, peak_rss_gb=rss_max / 2**30, peak_pss_gb=pss_max / 2**30)) + "\n")
sys.exit(p.returncode if p.returncode >= 0 else 128 - p.returncode)
