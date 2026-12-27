import numpy as np, json, csv
R='/workspace/pods/pod2/out/run1/'; T='/workspace/truth/zinc_10m__union1155/'
a=np.load(R+'R1q_fn_rerun/0_8_0/answered.npy', allow_pickle=False)
print('answered', a.dtype, a.shape, a[:5])
n=1155
ans=np.zeros(n,bool)
if a.dtype==bool: ans=a
else: ans[a]=True
rej=np.where(~ans)[0]; print('rejected',len(rej))
u=[l.rstrip('\n') for l in open(R+'R1q_fn_rerun/0_8_0/union_smarts.csv')]
p=[l.rstrip('\n') for l in open(T+'patterns.csv')]
print(len(u),len(p),u[:2],p[:2])
idx=np.sort(np.random.default_rng(42).choice(10_000_000,1_000_000,replace=False))
d=np.load(T+'pairs.npz'); rows=d['rows']; cols=d['cols']
in1=np.zeros(10_000_000,bool); in1[idx]=True
sel=in1[rows]
per=np.bincount(cols[sel],minlength=n)
out=dict(n_rejected=int(len(rej)), rejected_pattern_ids=[int(x) for x in rej], true_pairs_in_audit_1m_per_rejected=[int(per[i]) for i in rej], sum_true_pairs_rejected=int(per[rej].sum()), total_true_pairs_audit_1m=int(per.sum()), nvmolkit_answered_pairs=5155326, patterns_text_equal=(u[:5]==p[:5] and len(u)==len(p)))
json.dump(out, open(R+'R8c_audit_zinc/rejected28_truth_pairs.json','w'), indent=1)
print({k:v for k,v in out.items() if k not in ('rejected_pattern_ids','true_pairs_in_audit_1m_per_rejected')})
