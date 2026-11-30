"""Z0 step 2: assemble the ZINC sample parts -> exactly 10M unique substances (seeded uniform subsample), data/zinc/zinc10m.smi.gz (smiles<TAB>zinc_id) + checksum + stats."""
import glob, gzip, hashlib, json, os, random, collections, numpy as np
parts = sorted(glob.glob("data/zinc/sample_parts/*.smi")); seen = set(); rows = []; per = collections.Counter(); dup = 0
for p in parts:
    t = os.path.basename(p)[:2]
    for ln in open(p):
        x = ln.split()
        if len(x) < 2: continue
        if x[1] in seen: dup += 1; continue
        seen.add(x[1]); rows.append((x[0], x[1], t))
n0 = len(rows); rng = np.random.default_rng(0); N = 10_000_000
sel = np.sort(rng.choice(n0, N, replace=False)) if n0 >= N else np.arange(n0)
os.makedirs("research/results/exp-004/zinc", exist_ok=True); h = hashlib.sha256()
with gzip.open("data/zinc/zinc10m.smi.gz", "wt") as f:
    for i in sel:
        s, z, _ = rows[i]; line = f"{s}\t{z}\n"; f.write(line); h.update(line.encode())
tr = collections.Counter(rows[i][2] for i in sel)
st = dict(parts=len(parts), pool_sample=n0, duplicates_dropped=dup, written=len(sel), sha256_of_lines=h.hexdigest(), tranches_used=len(tr), per_first_level_tranche=dict(sorted(tr.items())),
          pool="ZINC20 2D tranches, MW letter C-H x logP letter B-I (files.docking.org/2D), streaming Bernoulli sample p in data/zinc/sample_p.json, then uniform 10M draw (seed 0)")
json.dump(st, open("research/results/exp-004/zinc/stats.json", "w"), indent=1); open("research/results/exp-004/zinc/zinc10m.sha256", "w").write(h.hexdigest() + "  zinc10m (smiles\\tid lines)\n"); print({k: v for k, v in st.items() if k != "per_first_level_tranche"})
