"""Z0 step 1: list ZINC20 2D tranche files (public directory index, no login) with sizes -> data/zinc/tranche_index.tsv (tranche, file, bytes). Index pages only (kB)."""
import re, sys, urllib.request, concurrent.futures as cf
BASE = "https://files.docking.org/2D/"
def get(u):
    for i in range(6):
        try: return urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "cuda-smart-research-benchmark/1.0 (academic; polite, 8 connections)"}), timeout=60).read().decode()
        except Exception as e: err = e; __import__("time").sleep(2 + 3 * i)
    raise err
top = sorted(set(re.findall(r'href="([A-K][A-K])/"', get(BASE))))
def conv(s):
    m = re.match(r"([\d.]+)([KMGT]?)", s); return float(m.group(1)) * {"": 1, "K": 1024, "M": 1024**2, "G": 1024**3, "T": 1024**4}[m.group(2)]
def lst(t):
    h = get(BASE + t + "/"); out = []
    for m in re.finditer(r'href="([A-K]{4}\.smi)".*?(\d{4}-\d\d-\d\d \d\d:\d\d)\s*</td><td[^>]*>\s*([\d.]+[KMGT]?)', h, re.S): out.append((t, m.group(1), int(conv(m.group(3)))))
    return out
with cf.ThreadPoolExecutor(3) as ex: rows = [r for rs in ex.map(lst, top) for r in rs]
with open("data/zinc/tranche_index.tsv", "w") as f:
    for r in rows: f.write("\t".join(map(str, r)) + "\n")
print(len(top), "first-level tranches", len(rows), "smi files", sum(r[2] for r in rows) / 1e9, "GB total (index sizes are rounded)")
