import numpy as np, csv, json, hashlib
B='<pod-home>/pod2/code4/'; T='/workspace/truth/zinc_10m__union1155/'; O='/workspace/pods/pod2/out/run1/R2_zinc_pains/truth_colsum_check.json'
def sha(p):
    h=hashlib.sha256(); f=open(p,'rb')
    for b in iter(lambda: f.read(1<<24), b''): h.update(b)
    return h.hexdigest()
rows=list(csv.DictReader(open(B+'experiments/exp-001/catalogs/union.csv')))
fam=[k for k in rows[0] if k=='families'][0]
ids=[i for i,r in enumerate(rows) if r[fam].startswith('PAINS')]
rec=np.load(B+'experiments/exp-003/catalog/pains_ids.npy')
d=np.load(T+'pairs.npz'); cols=d['cols']
per=np.bincount(cols,minlength=len(rows))
tot=int(per[ids].sum())
r=json.load(open('/workspace/pods/pod2/out/run1/R2_zinc_pains/results.jsonl'.replace('results.jsonl','summary.json')))
np_=[json.loads(l).get('n_pairs') for l in open('/workspace/pods/pod2/out/run1/R2_zinc_pains/results.jsonl') if 'cpu_d2' in l][:2]
out=dict(n_pains_columns=len(ids), column_family_field=fam, ids_equal_recorded_pains_ids=bool(np.array_equal(np.sort(rec),np.array(ids))), master_truth_column_sum=tot, stage_n_pairs_cpu_d2_rows=np_, expected=96258, equal=(tot==96258), source_truth=T+'pairs.npz', source_truth_sha256=sha(T+'pairs.npz'), catalog_csv='experiments/exp-001/catalogs/union.csv', catalog_sha256=sha(B+'experiments/exp-001/catalogs/union.csv'))
json.dump(out,open(O,'w'),indent=1); print(out)
