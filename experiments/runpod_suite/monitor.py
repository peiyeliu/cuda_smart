#!/usr/bin/env python
"""GPU and CPU monitor: power, temperature, clocks, memory, throttle reasons (nvidia-smi) and CPU load, one CSV line per sample.
usage: monitor.py --out FILE [--hz 1] [--seconds N]   (10 Hz for 100k runs; stops on SIGTERM / SIGINT or after --seconds)"""
import argparse, os, signal, subprocess, time

FIELDS = "timestamp,power.draw,temperature.gpu,clocks.sm,clocks.mem,memory.used,utilization.gpu,clocks_throttle_reasons.active"


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); ap.add_argument("--hz", type=float, default=1.0); ap.add_argument("--seconds", type=float, default=0)
    a = ap.parse_args(); stop = []
    for s in (signal.SIGTERM, signal.SIGINT):
        signal.signal(s, lambda *_: stop.append(1))
    ms = max(10, int(1000 / a.hz))
    p = subprocess.Popen(["nvidia-smi", "--query-gpu=" + FIELDS, "--format=csv,noheader,nounits", "-lms", str(ms)], stdout=subprocess.PIPE, text=True) if _has_smi() else None
    t0 = time.time()
    with open(a.out, "w") as f:
        f.write(FIELDS + ",load1\n")
        while not stop and (not a.seconds or time.time() - t0 < a.seconds):
            line = p.stdout.readline().strip() if p else ""
            if p and not line:
                break
            f.write("%s,%.2f\n" % (line or time.strftime("%Y/%m/%d %H:%M:%S"), os.getloadavg()[0])); f.flush()
            if not p:
                time.sleep(1.0 / a.hz)
    if p:
        p.terminate()


def _has_smi():
    try:
        return subprocess.run(["nvidia-smi", "-L"], capture_output=True, timeout=20).returncode == 0
    except Exception:
        return False


if __name__ == "__main__":
    main()
