"""RDKit GT over (patterns x molecules) with a watchdog for pathological pairs (exponential substructure search).
Workers process molecule chunks; a task running longer than TMAX is killed (SIGKILL) and re-run in 'fine mode' by a child that applies a per-pattern alarm (PAT_CAP_S);
patterns that exceed it on that chunk are flagged `gt_timeout` (their GT is unavailable and they are excluded from comparison for every tool). usage: gt_all(blobs, smarts, procs) -> (gt[P,N] bool, flagged set)"""
import os, sys, time, pickle, signal, subprocess, tempfile, multiprocessing as mp, numpy as np
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
TMAX = 90; PAT_CAP_S = 60; CH = 500
_BL = None; _SM = None; _Q = None
def _task(lo, hi, excl):
    out = []
    for i in range(lo, hi):
        m = Chem.Mol(_BL[i])
        for p, q in enumerate(_Q):
            if p not in excl and m.HasSubstructMatch(q): out.append((i, p))
    return out
def _worker(wid, qin, qout, state):
    while True:
        t = qin.get()
        if t is None: return
        state[2 * wid] = t[0]; state[2 * wid + 1] = time.time()
        r = _task(t[0], t[1], t[2]); state[2 * wid + 1] = 0; qout.put((t, r))
def fine_child(lo, hi, prog, outf, start_p, blob_file, sm_file, cap):
    _BL = pickle.load(open(blob_file, "rb")); sm = open(sm_file).read().split("\n"); mols = [Chem.Mol(b) for b in _BL[lo:hi]]
    for p in range(start_p, len(sm)):
        open(prog, "w").write(str(p)); q = Chem.MolFromSmarts(sm[p]); signal.setitimer(signal.ITIMER_REAL, cap); hits = [lo + j for j, m in enumerate(mols) if m.HasSubstructMatch(q)]
        signal.setitimer(signal.ITIMER_REAL, 0); open(outf, "a").write(f"{p}\t" + ",".join(map(str, hits)) + "\n")
    open(prog, "w").write("done")
def fine(lo, hi, BL, smarts):
    d = tempfile.mkdtemp(); bf = os.path.join(d, "b.pkl"); sf = os.path.join(d, "s.txt"); prog = os.path.join(d, "p"); outf = os.path.join(d, "o"); pickle.dump(BL[lo:hi], open(bf, "wb")); open(sf, "w").write("\n".join(smarts)); open(outf, "w").write("")
    flagged = set(); sp = 0
    while sp < len(smarts):
        subprocess.run([sys.executable, __file__, str(0), str(hi - lo), prog, outf, str(sp), bf, sf, str(PAT_CAP_S)], stderr=subprocess.DEVNULL); p = open(prog).read()
        if p == "done": break
        flagged.add(int(p)); sp = int(p) + 1
    res = []
    for l in open(outf):
        p, h = l.rstrip("\n").split("\t")
        if h: res += [(int(x) + lo, int(p)) for x in h.split(",")]
    return res, flagged
def gt_all(BL, smarts, procs):
    global _BL, _SM, _Q
    _BL = BL; _SM = smarts; _Q = [Chem.MolFromSmarts(s) for s in smarts]; N = len(BL); P = len(smarts)
    ctx = mp.get_context("fork"); qin = ctx.Queue(); qout = ctx.Queue(); state = ctx.Array("d", 2 * procs, lock=False)
    tasks = [(k, min(k + CH, N), frozenset()) for k in range(0, N, CH)]
    for t in tasks: qin.put(t)
    ws = [ctx.Process(target=_worker, args=(w, qin, qout, state)) for w in range(procs)]
    for w in ws: w.start()
    gt = np.zeros((P, N), bool); done = 0; flagged = set(); slow_tasks = []
    while done < len(tasks):
        try:
            t, r = qout.get(timeout=5)
            for i, p in r: gt[p, i] = True
            done += 1
        except Exception:
            now = time.time()
            for w in range(procs):
                if state[2 * w + 1] and now - state[2 * w + 1] > TMAX:
                    lo = int(state[2 * w]); os.kill(ws[w].pid, signal.SIGKILL); ws[w].join(); state[2 * w + 1] = 0
                    slow_tasks.append(lo); ws[w] = ctx.Process(target=_worker, args=(w, qin, qout, state)); ws[w].start()
                    # fine-mode rerun of the killed task happens in this (supervisor) process, serially
                    hi = min(lo + CH, N); res, fl = fine(lo, hi, BL, smarts); flagged |= fl
                    for i, p in res: gt[p, i] = True
                    done += 1
    for _ in ws: qin.put(None)
    for w in ws: w.join(timeout=10)
    for p in flagged: gt[p, :] = False
    return gt, flagged, slow_tasks
if __name__ == "__main__":
    fine_child(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4], int(sys.argv[5]), sys.argv[6], sys.argv[7], int(sys.argv[8]))
