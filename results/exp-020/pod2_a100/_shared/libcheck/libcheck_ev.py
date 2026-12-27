import numpy as np, csv, json, hashlib, os
from rdkit import Chem
P='/workspace/pods/pod2/'; L='<pod-home>/pod2/'; R=P+'out/run1/'; D=R+'libcheck/'; NC=1<<21
def sha(p):
    h=hashlib.sha256(); f=open(p,'rb')
    for b in iter(lambda: f.read(1<<24), b''): h.update(b)
    return h.hexdigest()
def nlines(p): return sum(1 for l in open(p) if l.strip() and not l.startswith('#'))
sets={'er':dict(molecules=L+'data/er/molecules.smi',patterns=P+'out/run1/proof/in/er616.csv'),'c100k':dict(molecules=L+'data/chembl36/subsample_100k_seed0.smi',patterns=L+'code3/experiments/exp-001/catalogs/union.csv')}
out={'command':'tools/libcheck.sh (copy in _shared/tools_r4cfg? no: pod tools/libcheck.sh): per set and version: nvmolkit_run.py --smiles <molecules> --patterns <patterns> --algorithm dfs --batch 16384 --api lib|raw (lib_default, lib_nofp via nvmolkit_run_nofp.py, raw) --answered-cache --mol-cache --cache-procs 25; analyse_lib.py','code':'rc3 code3 (ccab8808)','sets':{}}
for k,v in sets.items():
    out['sets'][k]={x:dict(file=p.replace(L,'').replace(P,'') ,sha256=sha(p),lines=nlines(p)) for x,p in v.items()}
smi=sets['c100k']['molecules']
lines=[l.split()[0] for l in open(smi) if l.strip() and not l.startswith('#')]
rows=list(csv.DictReader(open(sets['c100k']['patterns'])))
def keys(t):
    z=np.load(D+'c100k/0_8_0/%s/pairs.npz'%t); return np.unique(z['rows'].astype(np.int64)*NC+z['cols'].astype(np.int64))
k_raw=keys('raw'); k_lib=keys('lib_default')
out['raw_equals_lib_default_c100k_0_8_0']=bool(np.array_equal(k_raw,k_lib))
res={}
for pid in (829,1042):
    q=Chem.MolFromSmarts(rows[pid]['smarts']); hit=[]
    for i,s in enumerate(lines):
        m=Chem.MolFromSmiles(s)
        if m is not None and m.HasSubstructMatch(q): hit.append(i)
    hit=np.array(hit,dtype=np.int64); rk=hit*NC+pid
    got=np.isin(rk,k_raw); extra=int((k_raw%NC==pid).sum())-int(got.sum())
    res[pid]=dict(pattern_id=pid,smarts=rows[pid]['smarts'],rdkit_matches=int(len(hit)),nvmolkit_raw_pairs=int((k_raw%NC==pid).sum()),false_negatives=int((~got).sum()),false_positives=extra)
out['fn_split_c100k_0_8_0_raw']=res
out['sum_fn_of_the_two_patterns']=sum(r['false_negatives'] for r in res.values())
json.dump(out,open(D+'libcheck_inputs.json','w'),indent=1)
with open(D+'fn_split_100k.csv','w') as f:
    f.write('pattern_index,smarts,rdkit_matches,nvmolkit_raw_pairs,fn,fp\n')
    for r in res.values(): f.write('%d,"%s",%d,%d,%d,%d\n'%(r['pattern_id'],r['smarts'],r['rdkit_matches'],r['nvmolkit_raw_pairs'],r['false_negatives'],r['false_positives']))
print(json.dumps(res)[:1500], out['sum_fn_of_the_two_patterns'], out['raw_equals_lib_default_c100k_0_8_0'])
