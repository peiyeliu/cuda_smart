"""Z0 path 2: stream ZINC20 2D tranche .smi files (public, no login), keep a seeded Bernoulli sample per file, never store raw data.
Pool = tranches MW letter C..H x logP letter B..I of the ZINC20 2D index (data/zinc/tranche_index.tsv). Parts -> data/zinc/sample_parts/<tranche><file>.smi (resumable).
usage: zinc_sample.py probe | run [--procs 4] ; then zinc_assemble.py"""
import sys, os, re, time, json, zlib, random, urllib.request, concurrent.futures as cf, hashlib
BASE = "https://files.docking.org/2D/"; OUT = "data/zinc/sample_parts"; os.makedirs(OUT, exist_ok=True)
UA = "cuda-smart-research-benchmark/1.0 (academic; streaming sample)"
MW, LP = "CDEFGH", "BCDEFGHI"
files = [l.rstrip("\n").split("\t") for l in open("data/zinc/tranche_index.tsv")]
pool = [(t, f, int(b)) for t, f, b in files if t[0] in MW and t[1] in LP]
TOTAL = sum(b for _, _, b in pool)
def opener(t, f, start=0):
    h = {"User-Agent": UA}
    if start: h["Range"] = f"bytes={start}-"
    return urllib.request.urlopen(urllib.request.Request(f"{BASE}{t}/{f}", headers=h), timeout=60)
def probe():
    rnd = random.Random(1); picks = rnd.sample(pool, 30); tot_b = tot_l = 0
    for t, f, b in picks:
        r = opener(t, f); data = r.read(2_000_000); r.close(); lines = data.split(b"\n")[1:-1]
        tot_b += sum(len(x) + 1 for x in lines); tot_l += len(lines)
    L = tot_b / tot_l; N = TOTAL / L; print(json.dumps(dict(files=len(pool), total_bytes=TOTAL, avg_line_bytes=L, est_molecules=N, p=10.6e6 / N)))
    return 10.6e6 / N
def work(task):
    t, f, b, p = task; part = f"{OUT}/{t}_{f}"
    if os.path.exists(part + ".done"): return f, 0, 0
    if os.path.exists(part + ".failed"): os.remove(part + ".failed")      # retry on every run
    rng = random.Random(zlib.crc32((t + f).encode()) ^ 0x5eed0); kept = n = 0; pos = 0; buf = b""; out = open(part + ".tmp", "w"); first = True
    for attempt in range(60):
        try:
            r = opener(t, f, pos)
            while True:
                chunk = r.read(1 << 20)
                if not chunk: break
                buf += chunk; pos += len(chunk); ls = buf.split(b"\n"); buf = ls.pop()
                for ln in ls:
                    if first and ln.startswith(b"smiles"): first = False; continue
                    first = False; n += 1
                    if rng.random() < p: out.write(ln.decode(errors="replace") + "\n"); kept += 1
            break
        except Exception as e:
            pos -= len(buf); buf = b""; open("data/zinc/errors.log", "a").write(f"{time.strftime('%H:%M:%S')} {t}/{f} attempt {attempt} pos {pos}: {type(e).__name__} {str(e)[:100]}\n"); time.sleep(min(60, 3 + 5 * attempt))     # resume at the last complete line boundary
    else:
        open(part + ".failed", "w").write("gave up after 60 attempts (HTTP 503)"); return f, 0, 0
    if buf.strip(): n += 1; kept += rng.random() < p and (out.write(buf.decode(errors="replace") + "\n") or 1)
    out.close(); os.replace(part + ".tmp", part); open(part + ".done", "w").write(json.dumps(dict(n=n, kept=kept)))
    return f, n, kept
if __name__ == "__main__":
    if sys.argv[1] == "probe": probe(); sys.exit()
    procs = int(sys.argv[sys.argv.index("--procs") + 1]) if "--procs" in sys.argv else 4
    pf = "data/zinc/sample_p.json"
    if os.path.exists(pf): p = json.load(open(pf))["p"]
    else: p = probe(); json.dump(dict(p=p, pool_files=len(pool), total_bytes=TOTAL, mw=MW, logp=LP), open(pf, "w"))
    tasks = sorted([(t, f, b, p) for t, f, b in pool], key=lambda x: -x[2]); done = tot_n = tot_k = 0; t0 = time.time()
    with cf.ThreadPoolExecutor(procs) as ex:
        for f, n, k in ex.map(work, tasks):
            done += 1; tot_n += n; tot_k += k
            if done % 100 == 0: print(f"{done}/{len(tasks)} files, {tot_n/1e6:.0f}M scanned this run, {tot_k/1e6:.2f}M kept, {time.time()-t0:.0f}s", flush=True)
    print("DONE", done, tot_n, tot_k)
