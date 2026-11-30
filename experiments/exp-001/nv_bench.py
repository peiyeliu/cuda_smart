"""E3: nvMolKit has-match benchmark on ChEMBL x union catalog.
usage: nv_bench.py --mode raw|lib --algo dfs|gsi --data sub100k|full|N --batch PAIRS
                   [--m M --seed S] [--repeats 5] [--warmup 1] [--tag T] [--save-hits]
Outputs under research/results/exp-001/ (runs.jsonl, nv/<tag>.json) and data/chembl36/nv_hits/<tag>.npz.
"""
import argparse, json, os, pickle, subprocess, sys, time, threading, glob, hashlib
import numpy as np
from rdkit import Chem
import nvmolkit
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
from nvmolkit.substruct_library import SubstructLibrary

ROOT = os.environ.get('CUDA_SMART_ROOT') or os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
RES = os.path.join(ROOT, 'research/results/exp-001')
CH = os.path.join(ROOT, 'data/chembl36')

def git_hash():
    return subprocess.run(['git', '-C', ROOT, 'rev-parse', 'HEAD'], capture_output=True, text=True).stdout.strip()

def load_targets(which):
    chunks = sorted(glob.glob(f'{CH}/chunks/chunk_*.pkl'))
    if which == 'sub100k':
        idx = np.load(f'{CH}/chunks/subsample100k_idx.npy'); want = set(idx.tolist()); order = {g: i for i, g in enumerate(idx.tolist())}
    mols, gids, off = [], [], 0
    for c in chunks:
        ids, blobs = pickle.load(open(c, 'rb'))
        for j, b in enumerate(blobs):
            g = off + j
            if which == 'sub100k' and g not in want: continue
            if isinstance(which, int) and len(mols) >= which: break
            m = Chem.Mol(b); Chem.GetSymmSSSR(m); mols.append(m); gids.append(g)
        off += len(blobs)
        if isinstance(which, int) and len(mols) >= which: break
    return mols, np.array(gids)

def iter_chunks(rows_per_chunk=250000):
    """Stream full ChEMBL in <=250k-mol groups (plan RAM rule). Yields (mols, global_ids)."""
    for c in sorted(glob.glob(f'{CH}/chunks/chunk_*.pkl')):
        pass
    off = 0
    for c in sorted(glob.glob(f'{CH}/chunks/chunk_*.pkl')):
        ids, blobs = pickle.load(open(c, 'rb'))
        mols = []
        for b in blobs:
            m = Chem.Mol(b); Chem.GetSymmSSSR(m); mols.append(m)
        yield mols, np.arange(off, off + len(mols))
        off += len(blobs); del mols, blobs

def load_patterns(m, seed):
    import csv
    rows = list(csv.DictReader(open(f'{ROOT}/experiments/exp-001/catalogs/union.csv')))
    pats = [Chem.MolFromSmarts(r['smarts']) for r in rows]
    ok_path = f'{RES}/nv/supported_patterns.json'
    if os.path.exists(ok_path):
        sup = set(json.load(open(ok_path))['supported'])
    else:
        probe, _ = load_targets(200)
        sup = set(); rej = {}
        for i, q in enumerate(pats):
            try:
                hasSubstructMatch(probe, [q], SubstructSearchConfig()); sup.add(i)
            except Exception as e:
                rej[i] = str(e)[:200]
        os.makedirs(os.path.dirname(ok_path), exist_ok=True)
        json.dump({'supported': sorted(sup), 'rejected': rej, 'n_total': len(pats)}, open(ok_path, 'w'), indent=1)
    ids = sorted(sup)
    if m:  # nested random subset of supported patterns, draw=seed
        perm = np.random.RandomState(seed).permutation(ids); ids = sorted(perm[:m].tolist())
    return ids, [pats[i] for i in ids]

class Sampler:
    def __init__(self, path):
        self.f = open(path, 'w')
        self.p = subprocess.Popen(['nvidia-smi', '--query-gpu=timestamp,clocks.sm,temperature.gpu,power.draw,memory.used,clocks_throttle_reasons.active,utilization.gpu',
                                   '--format=csv,noheader,nounits', '-lms', '200'], stdout=subprocess.PIPE, text=True)
        self.rows = []; self.t = threading.Thread(target=self._r, daemon=True); self.t.start()
    def _r(self):
        for l in self.p.stdout:
            self.rows.append((time.time(), l.strip().split(', ')))
    def window(self, t0, t1):
        r = [x for t, x in self.rows if t0 <= t <= t1]
        clk = [float(x[1]) for x in r if x[1].replace('.', '').isdigit()]
        mem = [float(x[4]) for x in r if x[4].replace('.', '').isdigit()]
        thr = sorted({x[5] for x in r})
        pw = [float(x[3]) for x in r if x[3].replace('.', '').isdigit()]
        tmp = [float(x[2]) for x in r if x[2].replace('.', '').isdigit()]
        return dict(n=len(r), clk_med=float(np.median(clk)) if clk else None, clk_min=min(clk) if clk else None,
                    temp_max=max(tmp) if tmp else None, power_med=float(np.median(pw)) if pw else None,
                    mem_max_mib=max(mem) if mem else None, throttle_reasons=thr)
    def stop(self): self.p.terminate()

def run_raw(mols, qs, algo, batch, chunk, hits):
    cfg = SubstructSearchConfig(batchSize=batch, algorithm=algo)
    for s in range(0, len(mols), chunk):
        r = hasSubstructMatch(mols[s:s + chunk], qs, cfg)
        if hits is not None:
            i, j = np.nonzero(r); hits.append((i + s, j))
        else:
            r.sum()

def run_lib(lib, qs, hits):
    futs = [lib.getMatches(q) for q in qs]
    for j, f in enumerate(futs):
        idx = np.asarray(f.result(), dtype=np.int64)
        if hits is not None: hits.append((idx, np.full(len(idx), j)))

def main_stream(a, tag, pids, qs):
    """Full-ChEMBL streaming: loading untimed, wall = sum of matching (and library query) time over chunks."""
    smp = Sampler(f'{RES}/nv/{tag}_smi.csv'); time.sleep(1)
    walls, stats = [], []
    for rep in range(a.warmup + a.repeats):
        last = rep == a.warmup + a.repeats - 1
        hits = [] if (a.save_hits and last) else None
        total = 0.0; build = 0.0; nm = 0; t0w = time.time()
        if rep < a.warmup:   # warmup on the first chunk only (cheap)
            it = iter_chunks(); first = next(it); chunks = [first]; it.close()
        else:
            chunks = iter_chunks()
        for mols, gids in chunks:
            nm += len(mols)
            if a.mode == 'raw':
                h = [] if hits is not None else None
                t0 = time.perf_counter(); run_raw(mols, qs, a.algo, a.batch, a.chunk, h); total += time.perf_counter() - t0
                if h: hits += [(gids[i], j) for i, j in h]
            else:
                t0 = time.perf_counter()
                lib = SubstructLibrary(SubstructSearchConfig(batchSize=a.batch, algorithm=a.algo), True)
                lib.addMols(mols); lib.finalize(); build += time.perf_counter() - t0
                h = [] if hits is not None else None
                t0 = time.perf_counter(); run_lib(lib, qs, h); total += time.perf_counter() - t0
                if h: hits += [(gids[i], j) for i, j in h]
                del lib
            del mols
        t1w = time.time(); time.sleep(0.5)
        st = smp.window(t0w, t1w); st.update(rep=rep, wall_s=total, build_s=build, n_mols=nm, warmup=rep < a.warmup)
        print(f'rep {rep} mols {nm} match_wall {total:.2f}s build {build:.1f}s clk_med {st["clk_med"]} min {st["clk_min"]} mem {st["mem_max_mib"]}', flush=True)
        stats.append(st)
        if rep >= a.warmup: walls.append(total)
        if hits:
            I = np.concatenate([h[0] for h in hits]); J = np.concatenate([h[1] for h in hits])
            np.savez_compressed(f'{CH}/nv_hits/{tag}.npz', mol=I.astype(np.int32), pat=np.array(pids)[J].astype(np.int16), n_mols=nm, n_hits=len(I))
        with open(f'{RES}/runs.jsonl', 'a') as f:
            f.write(json.dumps(dict(exp='exp-001', exp_id='E3', tag=tag, mode=a.mode, algo=a.algo, data='full-streamed-250k', n_mols=nm, n_patterns=len(qs),
                                    batch_pairs=a.batch, repeat=rep, warmup=rep < a.warmup, wall_s=total, build_s=build, commit=git_hash(), nvmolkit='0.7.0',
                                    gpu=st, argv=sys.argv, ts=time.time())) + '\n')
    smp.stop(); w = np.array(walls)
    out = dict(tag=tag, n_patterns=len(qs), walls=walls, median=float(np.median(w)) if len(w) else None,
               cv=float(w.std(ddof=1) / w.mean()) if len(w) > 1 else None, stats=stats)
    json.dump(out, open(f'{RES}/nv/{tag}.json', 'w'), indent=1); print('median', out['median'], 'cv', out['cv'])

def main():
    a = argparse.ArgumentParser()
    a.add_argument('--mode', default='raw'); a.add_argument('--algo', default='dfs'); a.add_argument('--data', default='sub100k')
    a.add_argument('--batch', type=int, default=1024); a.add_argument('--chunk', type=int, default=50000)
    a.add_argument('--m', type=int, default=0); a.add_argument('--seed', type=int, default=0)
    a.add_argument('--repeats', type=int, default=5); a.add_argument('--warmup', type=int, default=1)
    a.add_argument('--tag'); a.add_argument('--save-hits', action='store_true')
    a = a.parse_args()
    data = a.data if a.data in ('sub100k', 'full') else int(a.data)
    tag = a.tag or f'{a.mode}_{a.algo}_{a.data}_b{a.batch}_m{a.m}_s{a.seed}'
    os.makedirs(f'{RES}/nv', exist_ok=True); os.makedirs(f'{CH}/nv_hits', exist_ok=True)
    pids, qs = load_patterns(a.m, a.seed)
    if data == 'full':
        return main_stream(a, tag, pids, qs)
    t = time.time(); mols, gids = load_targets(None if data == 'full' else data) if data != 'full' else load_targets(10**9)
    print(f'{tag}: {len(mols)} mols, {len(qs)} patterns, load {time.time()-t:.1f}s', flush=True)
    smp = Sampler(f'{RES}/nv/{tag}_smi.csv'); time.sleep(1)
    build = None; lib = None
    if a.mode == 'lib':
        t0 = time.time()
        lib = SubstructLibrary(SubstructSearchConfig(batchSize=a.batch, algorithm=a.algo), True)
        lib.addMols(mols); lib.finalize(); build = time.time() - t0
        print(f'lib build {build:.1f}s maxConcurrent={lib.maxConcurrentQueries}', flush=True)
    walls = []; stats = []
    for rep in range(a.warmup + a.repeats):
        hits = [] if (a.save_hits and rep == a.warmup + a.repeats - 1) else None
        t0w = time.time(); t0 = time.perf_counter()
        if a.mode == 'raw': run_raw(mols, qs, a.algo, a.batch, a.chunk, hits)
        else: run_lib(lib, qs, hits)
        w = time.perf_counter() - t0; t1w = time.time(); time.sleep(0.5)
        st = smp.window(t0w, t1w); st['rep'] = rep; st['wall_s'] = w; st['warmup'] = rep < a.warmup
        print(f'rep {rep} wall {w:.2f}s clk_med {st["clk_med"]} min {st["clk_min"]} thr {st["throttle_reasons"]} mem {st["mem_max_mib"]}', flush=True)
        stats.append(st)
        if rep >= a.warmup: walls.append(w)
        if hits:
            I = np.concatenate([h[0] for h in hits]); J = np.concatenate([h[1] for h in hits])
            # map to global mol idx and global pattern id
            np.savez_compressed(f'{CH}/nv_hits/{tag}.npz', mol=gids[I].astype(np.int32), pat=np.array(pids)[J].astype(np.int16), n_mols=len(mols), n_hits=len(I))
        with open(f'{RES}/runs.jsonl', 'a') as f:
            f.write(json.dumps(dict(exp='exp-001', exp_id='E3', tag=tag, mode=a.mode, algo=a.algo, data=a.data, n_mols=len(mols), n_patterns=len(qs),
                                    batch_pairs=a.batch, chunk=a.chunk, m=a.m, seed=a.seed, repeat=rep, warmup=rep < a.warmup, wall_s=w, build_s=build,
                                    commit=git_hash(), nvmolkit=nvmolkit.__version__ if hasattr(nvmolkit, '__version__') else '0.7.0',
                                    gpu=st, argv=sys.argv, ts=time.time())) + '\n')
    smp.stop()
    w = np.array(walls)
    out = dict(tag=tag, n_mols=len(mols), n_patterns=len(qs), walls=walls, median=float(np.median(w)) if len(w) else None,
               cv=float(w.std(ddof=1) / w.mean()) if len(w) > 1 else None, build_s=build, stats=stats)
    json.dump(out, open(f'{RES}/nv/{tag}.json', 'w'), indent=1)
    print('median', out['median'], 'cv', out['cv'])

if __name__ == '__main__':
    main()
