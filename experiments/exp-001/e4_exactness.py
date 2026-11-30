"""E4: nvMolKit hit sets vs RDKit GT (R3_full) on supported patterns; disagreements per config/family/pattern + minimal examples."""
import numpy as np, json, csv, pickle, glob, os, collections
from rdkit import Chem
R = 'research/results/exp-001'; os.makedirs(f'{R}/disagreements', exist_ok=True)
gt = np.load('data/chembl36/gt/R3_full.npz'); sup = np.array(json.load(open(f'{R}/nv/supported_patterns.json'))['supported'])
N = int(gt['n_mols']); K = 2000
gk = gt['row'].astype(np.int64) * K + gt['col']; gk = gk[np.isin(gt['col'], sup)]; gk.sort()
fam = collections.defaultdict(set)
for r in csv.DictReader(open('experiments/exp-001/catalogs/family_map.csv')): fam[int(r['pattern_id'])].add(r['family'])
smarts = {int(r['id']): r['smarts'] for r in csv.DictReader(open('experiments/exp-001/catalogs/union.csv'))}
res = {}; cfgs = ['E3full_lib_dfs_b2048', 'E3full_lib_gsi_b1024', 'E3full_raw_dfs_b4096', 'E3full_raw_gsi_b4096']
pairs_total = N * len(sup)
for c in cfgs:
    d = np.load(f'data/chembl36/nv_hits/{c}.npz'); nk = d['mol'].astype(np.int64) * K + d['pat']; nk.sort()
    fp = np.setdiff1d(nk, gk, assume_unique=True); fn = np.setdiff1d(gk, nk, assume_unique=True)
    perpat = collections.Counter(); fams = collections.Counter()
    for tag, a in (('FP', fp), ('FN', fn)):
        for p, n in zip(*np.unique(a % K, return_counts=True)): perpat[(int(p), tag)] += int(n)
        for p in a % K:
            for f in fam[int(p)]: fams[(f, tag)] += 1
    ub = 3 / pairs_total if len(fp) + len(fn) == 0 else None
    res[c] = dict(n_hits_nv=len(nk), n_hits_gt_supported=len(gk), FP=len(fp), FN=len(fn), pairs=pairs_total, rule_of_three_upper=ub,
                  per_family={f'{k[0]}:{k[1]}': v for k, v in sorted(fams.items())},
                  per_pattern={f'{k[0]}:{k[1]}': v for k, v in sorted(perpat.items(), key=lambda x: -x[1])},
                  fp_keys=fp[:50].tolist(), fn_keys=fn[:50].tolist())
    print(c, 'FP', len(fp), 'FN', len(fn), 'hits', len(nk), 'gt', len(gk))
    if c == cfgs[0]: DIS = (fp, fn)
json.dump(res, open(f'{R}/e4_exactness.json', 'w'), indent=1)
# minimal examples from the union of disagreements over all configs
allkeys = {}
for c in cfgs:
    d = np.load(f'data/chembl36/nv_hits/{c}.npz'); nk = np.sort(d['mol'].astype(np.int64) * K + d['pat'])
    for tag, a in (('FP', np.setdiff1d(nk, gk)), ('FN', np.setdiff1d(gk, nk))):
        for k in a: allkeys.setdefault((int(k // K), int(k % K), tag), []).append(c)
print('distinct disagreeing (mol,pat,type):', len(allkeys))
bypat = collections.defaultdict(list)
for (m, p, t), cs in allkeys.items(): bypat[p].append((m, t, cs))
top = sorted(bypat, key=lambda p: -len(bypat[p]))[:10]
need = {m for p in top for m, _, _ in bypat[p]}
off = 0; mols = {}
for c in sorted(glob.glob('data/chembl36/chunks/chunk_*.pkl')):
    ids, blobs = pickle.load(open(c, 'rb'))
    for m in need:
        if off <= m < off + len(blobs): mols[m] = (ids[m - off], Chem.Mol(blobs[m - off]))
    off += len(blobs)
ex = []
for p in top:
    q = Chem.MolFromSmarts(smarts[p]); best = min(bypat[p], key=lambda x: mols[x[0]][1].GetNumAtoms())
    cid, mol = mols[best[0]]
    ex.append(dict(pattern_id=p, smarts=smarts[p], families=sorted(fam[p]), n_disagreements=len(bypat[p]), type=best[1], configs=best[2],
                   mol_global_idx=best[0], chembl_id=str(cid), smiles=Chem.MolToSmiles(mol), n_atoms=mol.GetNumAtoms(), rdkit_hasmatch=bool(mol.HasSubstructMatch(q)),
                   cause_label='TBD (manual)'))
json.dump(ex, open(f'{R}/disagreements/top10_examples.json', 'w'), indent=1)
for e in ex: print(e['pattern_id'], e['type'], e['n_disagreements'], e['n_atoms'], e['smiles'], e['smarts'][:60])
