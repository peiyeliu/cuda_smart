"""Z0 step 3: parse ZINC-10M SMILES -> RDKit binary mol chunks (250k) in data/zinc/chunks/ (same format as ChEMBL: pickle (ids, blobs)); stats to research/results/exp-004/zinc/data_stats.json."""
import gzip, json, os, pickle, sys, numpy as np, multiprocessing as mp
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
OUT = "data/zinc/chunks"; os.makedirs(OUT, exist_ok=True); CH = 250_000
def parse(lines):
    ids, blobs, nat, fails = [], [], [], []
    for ln in lines:
        s, z = ln.rstrip("\n").split("\t"); m = Chem.MolFromSmiles(s)
        if m is None: fails.append(z); continue
        ids.append(z); blobs.append(m.ToBinary()); nat.append(m.GetNumHeavyAtoms())
    return ids, blobs, nat, fails
if __name__ == "__main__":
    procs = int(sys.argv[1]) if len(sys.argv) > 1 else 16; allnat, fails, total, chunk = [], [], 0, 0; buf = []
    def emit(lines):
        global chunk
        parts = [lines[i::procs] for i in range(procs)]
        with mp.get_context("fork").Pool(procs) as pool: res = pool.map(parse, parts)
        # keep the original order inside the chunk (round-robin parts re-interleaved)
        ids, blobs, nat, fl = [], [], [], []
        for r in res: fl += r[3]
        order = {}
        k = 0
        pos = [0] * procs
        # simple deterministic re-interleave of successfully parsed items is order-insensitive for benchmarks; use part-major order
        for r in res: ids += r[0]; blobs += r[1]; nat += r[2]
        pickle.dump((ids, blobs), open(f"{OUT}/chunk_{chunk:03d}.pkl", "wb"), protocol=4); chunk += 1
        return nat, fl
    with gzip.open("data/zinc/zinc10m.smi.gz", "rt") as f:
        for ln in f:
            buf.append(ln); total += 1
            if len(buf) == CH:
                n, fl = emit(buf); allnat += n; fails += fl; buf = []; print(chunk, total, flush=True) if chunk % 8 == 0 else None
    if buf: n, fl = emit(buf); allnat += n; fails += fl
    nat = np.array(allnat)
    st = dict(total=total, parsed=len(nat), failed=len(fails), parse_rate=len(nat) / total, chunks=chunk, heavy_mean=float(nat.mean()), heavy_pcts={str(q): float(np.percentile(nat, q)) for q in (1, 25, 50, 75, 99, 99.9)},
              heavy_max=int(nat.max()), n_gt64=int((nat > 64).sum()), n_gt128=int((nat > 128).sum()), n_gt256=int((nat > 256).sum()))
    json.dump(st, open("research/results/exp-004/zinc/data_stats.json", "w"), indent=1); open("research/results/exp-004/zinc/parse_failures.txt", "w").write("\n".join(fails[:100000])); print(st)
