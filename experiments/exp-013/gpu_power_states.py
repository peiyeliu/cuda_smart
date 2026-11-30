"""GPU power state per session from the logs kept in research/results/. usage (repo root): python experiments/exp-013/gpu_power_states.py  -> markdown tables on stdout
Sources: nvidia-smi CSV logs (with header, or the 7-column samplers: time, SM clock, temp, power, memory, reasons, utilisation); per-run 'gpu' summaries in
nvMolKit result rows. Samples above 400 W are discarded as reading glitches (counted). "Busy" = utilisation >= 50 %."""
import collections, csv, datetime as dt, glob, json, os, re, statistics as st

ts = re.compile(r"^\d{4}/\d\d/\d\d \d\d:\d\d:\d\d")


def num(x):
    m = re.match(r"\s*([\d.]+)", x)
    return float(m.group(1)) if m else None


G = collections.defaultdict(list); glitch = collections.Counter()
for f in glob.glob("research/results/**/*.csv", recursive=True):
    if os.path.getsize(f) > 60e6:
        continue
    with open(f, errors="replace") as fh:
        first = fh.readline()
        if "power.draw" in first:
            h = [x.strip() for x in first.split(",")]
            col = lambda *k: next((i for i, x in enumerate(h) if all(s in x for s in k)), None)
            I = dict(p=col("power.draw"), s=col("clocks", "sm"), u=col("utilization.gpu"), r=col("reasons"), t=col("temperature"))
        elif ts.match(first) and len(first.split(",")) == 7:
            I = dict(s=1, t=2, p=3, r=5, u=6); fh.seek(0)
        else:
            continue
        m = re.search(r"research/results/(exp-\d{3})/(exp-\d{3}-\d{8}-\d{6}-\w{4})/", f)
        key = m.group(2) if m else os.path.dirname(f).replace("research/results/", "")
        for r in csv.reader(fh, skipinitialspace=True):
            if len(r) <= max(v for v in I.values() if v is not None) or not ts.match(r[0]):
                continue
            g = lambda k: None if I[k] is None else num(r[I[k]])
            p = g("p")
            if p is None:
                continue
            if p > 400:
                glitch[key] += 1; continue
            G[key].append((r[0][:19], p, g("s"), g("u"), "" if I["r"] is None else r[I["r"]].strip(), g("t")))
f0 = lambda x: "-" if x is None else "%.0f" % x
print("| first - last sample (local) | session (job id or directory) | command | busy / all samples | power busy median / p95 / max W | SM busy median MHz | max C | clock reasons while busy |")
print("|---|---|---|---|---|---|---|---|")
for key, v in sorted(G.items(), key=lambda kv: min(kv[1])[0]):
    v.sort(); B = [x for x in v if x[3] is not None and x[3] >= 50]
    if len(v) < 5:
        continue
    cmd = ""; m = re.match(r"(exp-\d{3})-", key)
    if m:
        mf = "research/results/%s/%s/manifest.json" % (m.group(1), key)
        if os.path.exists(mf):
            c = json.load(open(mf)).get("cmd", ""); c = " ".join(c) if isinstance(c, list) else str(c)
            c = re.sub(r"(env|timeout) .*?bash ", "", c); c = re.sub(r"\S*/", "", c.replace("bash ", "")); cmd = c[:34]
    P = sorted(x[1] for x in B); S = [x[2] for x in B if x[2]]
    thr = collections.Counter(x[4] for x in B).most_common(2)
    print("| %s - %s | %s | %s | %d / %d | %s / %s / %s | %s | %s | %s |" % (
        v[0][0][5:16], v[-1][0][5:16], key, cmd, len(B), len(v), f0(st.median(P) if P else None), f0(P[int(.95 * (len(P) - 1))] if P else None),
        f0(max(x[1] for x in v)), f0(st.median(S) if S else None), f0(max((x[5] for x in v if x[5]), default=None)),
        ", ".join("0x%s %d%%" % (a[-4:], 100 * c / len(B)) for a, c in thr if a) or "-"))
print("\nDiscarded readings above 400 W:", dict(glitch) or "none")
J = collections.defaultdict(list)
for f in glob.glob("research/results/**/*.jsonl", recursive=True):
    for l in open(f, errors="replace"):
        if '"power_med"' not in l:
            continue
        r = json.loads(l); g = r.get("gpu") or {}
        if g.get("power_med") and r.get("ts") and not r.get("warmup"):
            J[f.replace("research/results/", "").rsplit("/", 1)[0]].append((r["ts"], g["power_med"], g.get("clk_med"), g.get("temp_max")))
print("\n| first run (local) | nvMolKit runs in | n | power in the matching window, median (range) W | SM median MHz | max C |\n|---|---|---|---|---|---|")
for k, v in sorted(J.items(), key=lambda x: min(x[1])):
    v.sort()
    print("| %s | %s | %d | %.0f (%.0f-%.0f) | %.0f | %.0f |" % (dt.datetime.fromtimestamp(v[0][0]).strftime("%m-%d %H:%M"), k, len(v), st.median(x[1] for x in v),
          min(x[1] for x in v), max(x[1] for x in v), st.median(x[2] for x in v if x[2]), max(x[3] for x in v)))
