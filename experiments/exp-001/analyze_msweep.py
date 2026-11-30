import json, glob, numpy as np, re, sys
R='research/results/exp-001'
out={}
for cfg in ['lib_dfs_b2048','raw_dfs_b4096']:
    pts={}  # (M,seed)->median wall ; full M = n_patterns
    for f in glob.glob(f'{R}/nv/E3msweep_{cfg}_m*_s*.json'):
        d=json.load(open(f)); m=int(re.search(r'_m(\d+)_s',f).group(1)); s=int(re.search(r'_s(\d)\.json',f).group(1))
        M=d['n_patterns']; pts[(M,s)]=d['median']
    Ms=sorted({k[0] for k in pts}); seeds=sorted({k[1] for k in pts})
    tab={M:[pts[(M,s)] for s in seeds if (M,s) in pts] for M in Ms}
    def slope(Mlist,sel):
        x=np.log(np.concatenate([[M]*len(sel[M]) for M in Mlist])); y=np.log(np.concatenate([sel[M] for M in Mlist]))
        return np.polyfit(x,y,1)[0]
    rng=np.random.RandomState(0)
    res={'M':Ms,'median_s':{M:float(np.median(tab[M])) for M in Ms},'sd_s':{M:float(np.std(tab[M],ddof=1)) for M in Ms}}
    for name,Ml in [('all',Ms),('M>=100',[M for M in Ms if M>=100]),('M>=300',[M for M in Ms if M>=300])]:
        b=slope(Ml,tab); bs=[]
        for _ in range(2000):
            samp={M:list(rng.choice(tab[M],len(tab[M]))) for M in Ml}; bs.append(slope(Ml,samp))
        res['slope_'+name]=dict(b=float(b),ci=[float(np.percentile(bs,2.5)),float(np.percentile(bs,97.5))])
    out[cfg]=res; print(cfg,json.dumps(res,indent=1))
json.dump(out,open(f'{R}/msweep_slopes.json','w'),indent=1)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(5,4))
for cfg,r in out.items():
    Ms=r['M']; ax.errorbar(Ms,[r['median_s'][str(M)] if str(M) in r['median_s'] else r['median_s'][M] for M in Ms],yerr=[r['sd_s'][M] for M in Ms],marker='o',label=f"{cfg} b={r['slope_M>=100']['b']:.2f} (M>=100)")
ax.set_xscale('log');ax.set_yscale('log');ax.set_xlabel('M patterns');ax.set_ylabel('wall s (100k mols)');ax.legend();fig.tight_layout();fig.savefig(f'{R}/figures/msweep_nvmolkit.png',dpi=150)
