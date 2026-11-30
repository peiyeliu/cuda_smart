"""Splitting a catalog into sub-catalogs that each fit the GPU kernels' static limits (exp-007 B).
Limits of one sub-catalog (csrc/cuda/arm_a.cu): K <= KMAX predicate bits (count-filter tables s_cnt[1024]), <= NMAX supported patterns (trie bitsets kBW = 40 words).
Every sub-catalog keeps the global pattern-id space (compile_v2(..., keep=group)), so hits/escapes of the parts are disjoint and merge by OR / concatenation.
Policies (deterministic):
  naive   - patterns in id order; open a new sub-catalog when adding the next pattern would exceed a limit.
  grouped - greedy: seed = unassigned pattern with the most bits (ties: lowest id); repeatedly add the unassigned pattern with the largest overlap fraction
            |bits(p) & group| / |bits(p)| (ties: fewest new bits, lowest id) while the limits hold; then start the next group."""
import numpy as np
from .compile2 import compile_v2
KMAX, NMAX, BMAX = 1000, 1280, 1300   # BMAX: predicate + environment rows; the shared-memory arms at W=4 need 53,248 B tile + (K+R)*32 B + static tables <= 101,376 B (sm_120 opt-in)
MAXSTEPS = 32   # kMaxSteps of the kernels (cand[]/mp[]/s_pm[] arrays, trie depth): longer patterns are answered by RDKit

def pattern_bits(Z):
    """per supported pattern: frozenset of bit ids it needs (predicate k < K, environment K + r), closed over predicate -> environment -> predicate references"""
    K = len(Z["pred_off"]) - 1; po = np.asarray(Z["pred_off"]); pc = Z["pred_code"]
    rec_of = [sorted({int(x) for x in pc["lo"][po[k]:po[k + 1]][pc["op"][po[k]:po[k + 1]] == 6]}) for k in range(K)]    # OP_REC = 6: env id in lo
    rso = np.asarray(Z["rec_step_off"]); rst = Z["rec_steps"]; pso = np.asarray(Z["pat_step_off"]); st = Z["steps"]
    env_preds = [sorted({int(x) for x in rst["pred"][rso[r]:rso[r + 1]]}) for r in range(len(rso) - 1)]
    def close(preds):
        seen_p, seen_e, todo = set(), set(), list(preds)
        while todo:
            k = todo.pop()
            if k in seen_p: continue
            seen_p.add(k)
            for r in rec_of[k]:
                if r not in seen_e: seen_e.add(r); todo += env_preds[r]
        return seen_p, seen_e
    out = {}
    for p in np.nonzero(np.asarray(Z["supported"]))[0]:
        if pso[p + 1] - pso[p] > MAXSTEPS: continue
        sp, se = close({int(x) for x in st["pred"][pso[p]:pso[p + 1]]}); out[int(p)] = frozenset(sp) | frozenset(K + r for r in se)
    return out, K

def _kcount(bits, K): return sum(1 for b in bits if b < K)

def split_patterns(Z, policy="grouped", kmax=KMAX, nmax=NMAX, bmax=BMAX):
    pb, K = pattern_bits(Z); ids = sorted(pb); groups = []
    if policy == "naive":
        cur, cb = [], set()
        for p in ids:
            nb = cb | pb[p]
            if cur and (_kcount(nb, K) > kmax or len(nb) > bmax or len(cur) + 1 > nmax): groups.append(cur); cur, cb = [], set(); nb = set(pb[p])
            cur.append(p); cb = nb
        if cur: groups.append(cur)
    elif policy == "grouped":
        left = set(ids); inv = {}
        for p in ids:
            for b in pb[p]: inv.setdefault(b, []).append(p)
        while left:
            seed = min(left, key=lambda p: (-len(pb[p]), p)); cur, cb = [seed], set(pb[seed]); left.discard(seed); ov = {}
            def bump(new):
                for b in new:
                    for q in inv[b]:
                        if q in left: ov[q] = ov.get(q, 0) + 1
            bump(cb)
            while left and len(cur) < nmax:
                cand = None
                for q, o in ov.items():     # only patterns sharing at least one bit with the group are candidates
                    if q not in left: continue
                    key = (-o / len(pb[q]), len(pb[q]) - o, q)
                    if (cand is None or key < cand[0]) and _kcount(cb | pb[q], K) <= kmax and len(cb | pb[q]) <= bmax: cand = (key, q)
                if cand is None:   # nothing overlapping fits: take the lowest-id pattern that fits (keeps groups full)
                    fit = [q for q in sorted(left) if _kcount(cb | pb[q], K) <= kmax and len(cb | pb[q]) <= bmax][:1]
                    if not fit: break
                    q = fit[0]
                else: q = cand[1]
                new = pb[q] - cb; cur.append(q); left.discard(q); cb |= pb[q]; bump(new)
            groups.append(sorted(cur))
    else: raise ValueError(policy)
    return groups, pb, K

def split_stats(groups, pb, K):
    """splitting overhead = sum of bits over sub-catalogs / bits of the unsplit catalog"""
    tot = set().union(*pb.values()) if pb else set(); per = [len(set().union(*(pb[p] for p in g))) for g in groups]
    return dict(n_sub=len(groups), bits_sum=int(sum(per)), bits_whole=len(tot), overhead=sum(per) / max(1, len(tot)), k_max=max(_kcount(set().union(*(pb[p] for p in g)), K) for g in groups))

def compile_split(smarts, freq, policy="grouped", kmax=KMAX, nmax=NMAX, Zwhole=None, bmax=BMAX):
    """returns (list of (group, Z) for the sub-catalogs, stats). Zwhole: compile_v2(smarts, freq)[3] if already available."""
    if Zwhole is None: Zwhole = compile_v2(smarts, freq)[3]
    groups, pb, K = split_patterns(Zwhole, policy, kmax, nmax, bmax); st = split_stats(groups, pb, K)
    parts = [(g, compile_v2(smarts, freq, keep=g)[3]) for g in groups]
    return parts, st
