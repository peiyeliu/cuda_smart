"""Compiler v2 (exp-003, INTERFACE_v2.md): shared predicate/environment schedule, count-filter conditions, greedy shared-prefix trie.
Statistics (predicate selectivity `freq`) must come from the disjoint seed-1 sample only."""
import collections, numpy as np
from rdkit import Chem
from .compile import Compiler, compile_catalog, serialize, OP_REC, INSTR, Unsupported

STEP = np.dtype([("pred", "<u2"), ("parent", "i1"), ("n_back", "u1"), ("bond", "<u2"), ("back_off", "<u2")])
BACK = np.dtype([("other", "u1"), ("pad", "u1"), ("bond", "<u2")])
RING_ONLY = sum(1 << c for c in range(5, 10))

def pred_envs(code):
    return [int(i["lo"]) for i in code if int(i["op"]) == OP_REC]

def make_schedule(C):
    """dependency order over K atom predicates and R envs. entry < 0x8000: predicate id; 0x8000|r: environment r."""
    sched, done_p, done_e = [], set(), set()
    def need_env(r):
        if r in done_e: return
        for st in C.rec_steps[r]: need_pred(st[0])
        done_e.add(r); sched.append(0x8000 | r)
    def need_pred(k):
        if k in done_p: return
        for r in pred_envs(C.preds[k]): need_env(r)
        done_p.add(k); sched.append(k)
    for r in C.rec_order: need_env(r)
    for k in range(len(C.preds)): need_pred(k)
    return np.array(sched, np.uint16)

def count_filter(C, pats, P):
    nat = np.zeros(P, np.uint8); nrb = np.zeros(P, np.uint8); off = [0]; cp, cc = [], []
    for p in range(P):
        if pats[p] is None: off.append(len(cp)); continue
        steps, back = pats[p]; nat[p] = len(steps)
        bonds = [bm for (_, par, _, bm, _) in steps if par >= 0] + [bm for (_, bm) in back]
        nrb[p] = sum(1 for bm in bonds if bm and (bm & ~RING_ONLY) == 0)
        for k, c in sorted(collections.Counter(s[0] for s in steps).items()): cp.append(k); cc.append(min(c, 255))
        off.append(len(cp))
    return dict(pat_natoms=nat, pat_nring_bonds=nrb, cf_off=np.array(off, np.uint32), cf_pred=np.array(cp, np.uint16), cf_cnt=np.array(cc, np.uint8))

class Node:
    __slots__ = ("kids", "end")
    def __init__(self): self.kids = {}; self.end = []

def build_trie(C, smarts_list, supported, freq):
    """greedy: at every step prefer a candidate that continues an existing trie path (most children first), else the rarest predicate."""
    comp = Compiler(freq); comp.preds, comp.pred_ids, comp.pred_key, comp.rec_ids = list(C.preds), dict(C.pred_ids), list(C.pred_key), dict(C.rec_ids)
    root = Node(); fr_of = lambda keys, i: freq.get(keys[i], 0.5)
    for p, s in enumerate(smarts_list):
        if not supported[p]: continue
        q = Chem.MolFromSmarts(s); pid, keys, bmask = comp.graph_of(q); n = q.GetNumAtoms()
        adj = {i: [] for i in range(n)}
        for (a, b) in bmask: adj[a].append(b)
        idx, node = {}, root
        def key_of(a):
            earlier = sorted([b for b in adj[a] if b in idx], key=lambda b: idx[b])
            par = idx[earlier[0]] if earlier else -1; bm = bmask[(a, earlier[0])] if earlier else 0
            return (pid[a], par, bm, tuple((idx[b], bmask[(a, b)]) for b in earlier[1:]))
        while len(idx) < n:
            cand = [a for a in range(n) if a not in idx and any(b in idx for b in adj[a])] or [a for a in range(n) if a not in idx]
            if not idx: cand = list(range(n))
            ks = {a: key_of(a) for a in cand}; hit = [a for a in cand if ks[a] in node.kids]
            a = max(hit, key=lambda a: (len(node.kids[ks[a]].kids), -fr_of(keys, a), -a)) if hit else min(cand, key=lambda a: (fr_of(keys, a), -len(adj[a]), a))
            k = ks[a]; idx[a] = len(idx)
            if k not in node.kids: node.kids[k] = Node()
            node = node.kids[k]
        node.end.append(p)
    return root

def serialize_trie(root, pred_freq=None, P=None):
    steps, back, depth, first, nch, end_off, end_pat, sub_lo, sub_hi, order = [], [], [], [], [], [0], [], [], [], []
    def number(node, d, out):
        for key, ch in node.kids.items(): out.append((key, ch, d))
    # pre-order numbering with contiguous children: assign ids by BFS over siblings, subtree ranges by separate pre-order => use two passes.
    nodes = []   # (key, node, depth, parent_id)
    def pre(node, d, pid):
        for key, ch in sorted(node.kids.items(), key=lambda kv: (pred_freq[kv[0][0]] if pred_freq else 0, kv[0])):   # rarest predicate first
            i = len(nodes); nodes.append([key, ch, d, pid, None]); pre(ch, d + 1, i)
    pre(root, 0, -1)
    N = len(nodes)
    # children contiguous requires level layout; keep pre-order ids but store explicit child list array (child_idx) + first/n over that list
    kids = [[] for _ in range(N)]; roots = []
    for i, (key, ch, d, pid, _) in enumerate(nodes): (kids[pid] if pid >= 0 else roots).append(i)
    child_idx, first, nch = [], [0] * N, [0] * N
    for i in range(N): first[i] = len(child_idx); nch[i] = len(kids[i]); child_idx += kids[i]
    root_first = len(child_idx); child_idx += roots
    pat_order = []; lo = [0] * N; hi = [0] * N
    for i in range(N):   # pre-order: node i's subtree = ids i..i+size-1
        pass
    size = [1] * N
    for i in range(N - 1, -1, -1):
        if nodes[i][3] >= 0: size[nodes[i][3]] += size[i]
    cnt_end = [len(nodes[i][1].end) for i in range(N)]
    pref = np.concatenate([[0], np.cumsum(cnt_end)])
    for i in range(N): lo[i] = int(pref[i]); hi[i] = int(pref[i + size[i]])
    for i in range(N):
        key, ch, d, pid, _ = nodes[i]; pred, par, bm, bks = key
        steps.append((pred, par, len(bks), bm, len(back))); back += [(o, 0, b) for (o, b) in bks]
        depth.append(d); pat_order += ch.end; end_off.append(len(pat_order)); end_pat += ch.end
    pos = np.full(P, 0xFFFF, np.uint16)
    for i, q in enumerate(pat_order): pos[q] = i
    mk = lambda a, dt: np.array([tuple(x) for x in a], dt) if len(a) else np.zeros(0, dt)
    return dict(tn_step=mk(steps, STEP), tn_back=mk(back, BACK), tn_depth=np.array(depth, np.uint8), tn_first_child=np.array(first, np.uint32),
                tn_n_child=np.array(nch, np.uint16), tn_child_idx=np.array(child_idx, np.uint32), tn_end_off=np.array(end_off, np.uint32),
                tn_end_pat=np.array(end_pat, np.uint16), tn_sub_lo=np.array(lo, np.uint32), tn_sub_hi=np.array(hi, np.uint32),
                tn_pat_order=np.array(pat_order, np.uint16), tn_pat_pos=pos, trie_root_first=np.array(root_first, np.uint32), trie_root_n=np.array(len(roots), np.uint32))

def compile_v2(smarts_list, freq, keep=None, dedup=True):
    """keep: optional ids to compile; all others stay in the id space (P unchanged) but are flagged unsupported and contribute nothing
    to predicates, envs, sched, count filter or trie."""
    if keep is not None:
        ks = set(int(i) for i in keep); smarts_list = [s if i in ks else "[" for i, s in enumerate(smarts_list)]
    P = len(smarts_list); C, pats, reasons = compile_catalog(smarts_list, freq, dedup); Z = serialize(C, pats, reasons, P)
    Z["sched"] = make_schedule(C); Z["n_pred"] = np.array(len(C.preds)); Z["n_env"] = np.array(len(C.rec_order)); Z["rec_bit_base"] = np.array(len(C.preds))
    Z.update(count_filter(C, pats, P))
    if dedup:
        root = build_trie(C, smarts_list, Z["supported"], freq); Z.update(serialize_trie(root, [freq.get(k, 0.5) for k in C.pred_key], P))
    else:   # no-dedup catalogs serve b2-style arms only: trie arrays are empty (root_n = 0)
        root = Node(); Z.update(serialize_trie(root, [], P))
    return C, pats, reasons, Z
