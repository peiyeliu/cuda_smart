#!/usr/bin/env python
"""Spending log of a RunPod campaign: pod time x price per stage, against the cap of the plan. Append-only JSONL (default $CS_OUT_DIR/spend.jsonl), no network, no secrets.
  spend_log.py pod-start --pod ID --gpu NAME --price USD_PER_H [--storage-usd-per-day X]
  spend_log.py pod-stop  --pod ID                 (the cost of the pod ends here)
  spend_log.py stage-start --stage R1 --pod ID    /  spend_log.py stage-end --stage R1 --pod ID
  spend_log.py report [--cap 100] [--now]         per pod and per stage cost, total, projection to the cap; exit 2 when the total reaches the cap, 1 above 90% of it
Times come from the clock of the machine running the command (UTC, ISO 8601); --at "2026-12-20T10:00:00Z" overrides it (for logging an event afterwards).
A stage's cost is the pod's price times the stage's duration (several stages on one pod share the pod's total: the report also gives the unattributed remainder)."""
import argparse, json, os, sys, time
OUT = os.environ.get("CS_OUT_DIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "research", "results", "runpod_suite"))


def now(a): return a.at or time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
def ts(s): return time.mktime(time.strptime(s, "%Y-%m-%dT%H:%M:%SZ")) - time.timezone


def read(path): return [json.loads(l) for l in open(path)] if os.path.exists(path) else []


def report(ev, cap, at_now):
    pods, stages, t_now = {}, {}, ts(at_now)
    for e in ev:
        k = e["event"]
        if k == "pod-start": pods[e["pod"]] = dict(gpu=e["gpu"], price=e["price"], storage_day=e.get("storage_usd_per_day", 0.0), t0=ts(e["time"]), t1=None)
        elif k == "pod-stop": pods[e["pod"]]["t1"] = ts(e["time"])
        elif k == "stage-start": stages[(e["stage"], e["pod"])] = dict(t0=ts(e["time"]), t1=None)
        elif k == "stage-end": stages[(e["stage"], e["pod"])]["t1"] = ts(e["time"])
    rows = {}; total = 0.0
    for pid, p in pods.items():
        t1 = p["t1"] or t_now; hours = (t1 - p["t0"]) / 3600; usd = hours * p["price"] + (t1 - p["t0"]) / 86400 * p["storage_day"]; total += usd
        rows[pid] = dict(gpu=p["gpu"], hours=round(hours, 3), usd=round(usd, 2), running=p["t1"] is None)
    per_stage = {}
    for (st, pid), s in stages.items():
        t1 = s["t1"] or t_now; usd = (t1 - s["t0"]) / 3600 * pods[pid]["price"]; per_stage[st] = per_stage.get(st, 0.0) + usd
    attributed = sum(per_stage.values())
    return dict(pods=rows, stages={k: round(v, 2) for k, v in sorted(per_stage.items())}, total_usd=round(total, 2), unattributed_usd=round(total - attributed, 2), cap_usd=cap,
                fraction_of_cap=round(total / cap, 3) if cap else None)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cmd", choices=["pod-start", "pod-stop", "stage-start", "stage-end", "report"]); ap.add_argument("--pod"); ap.add_argument("--gpu"); ap.add_argument("--price", type=float)
    ap.add_argument("--storage-usd-per-day", type=float, default=0.0); ap.add_argument("--stage"); ap.add_argument("--cap", type=float, default=100.0); ap.add_argument("--at"); ap.add_argument("--log", default=os.path.join(OUT, "spend.jsonl"))
    a = ap.parse_args(); os.makedirs(os.path.dirname(os.path.abspath(a.log)), exist_ok=True)
    if a.cmd == "report":
        r = report(read(a.log), a.cap, now(a)); print(json.dumps(r, indent=1)); sys.exit(2 if r["total_usd"] >= a.cap else 1 if r["total_usd"] >= 0.9 * a.cap else 0)
    ev = dict(event=a.cmd, time=now(a), pod=a.pod)
    if a.cmd == "pod-start":
        if a.price is None or not a.gpu or not a.pod: sys.exit("pod-start needs --pod, --gpu, --price")
        ev.update(gpu=a.gpu, price=a.price, storage_usd_per_day=a.storage_usd_per_day)
    if a.cmd.startswith("stage"): ev["stage"] = a.stage
    with open(a.log, "a") as f: f.write(json.dumps(ev) + "\n"); f.flush(); os.fsync(f.fileno())


if __name__ == "__main__":
    main()
