import csv,sys,json
from multiprocessing import Pool
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')
D='data/'
P='research/results/exp-020/pod2_a100/R8b_audit_fuzz/per_pattern/per_pattern.csv'
fz={}
for r in csv.DictReader(open(D+'fuzz/fuzz_patterns.csv')): fz[int(r['exp004_id'])]=r['smarts']
rows=[x for x in csv.DictReader(open(P)) if x['api']=='lib']
by={int(x['row']):x for x in rows}
ans=[x for x in rows if x['answered']=='1']
fp=sorted(ans,key=lambda x:-int(x['fp']))[:5]; fn=sorted(ans,key=lambda x:-int(x['fn']))[:5]
sel=fp+fn
smi=[l.split()[0] for l in open(D+'edge/edge100k.smi')]
mols=None
def init():
    global mols
    mols=[Chem.MolFromSmiles(s) for s in smi]
def count(sm):
    q=Chem.MolFromSmarts(sm); n=0
    for m in mols:
        if m is not None and m.HasSubstructMatch(q): n+=1
    return n, sum(m is None for m in mols)
if __name__=='__main__':
    uniq=sorted({fz[int(x['exp004_id'])] for x in sel})
    with Pool(8,initializer=init) as p: res=dict(zip(uniq,p.map(count,uniq)))
    out=[]
    for k,x in zip(['FP']*5+['FN']*5,sel):
        r=int(x['row']); s=fz[int(x['exp004_id'])]; n,bad=res[s]
        nb=[(by[r+d]['exp004_id'],by[r+d]['truth_hits'],by[r+d]['answered']) for d in(-1,1)]
        th,f1,f2=int(x['truth_hits']),int(x['fp']),int(x['fn'])
        out.append(dict(kind=k,row=r,id=x['exp004_id'],smarts=s,fp=f1,fn=f2,truth_hits=th,rdkit_hits=n,nv_count=th-f2+f1,neighbours=nb,unparsed_mols=bad))
    json.dump(out,open('spot.json','w'),indent=1)
    for o in out: print(o)
