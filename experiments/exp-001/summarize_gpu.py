import json, glob, numpy as np, os
R = 'research/results/exp-001'; rng = np.random.RandomState(0)
def boot(w, n=10000): w = np.array(w); return [float(np.percentile([np.median(rng.choice(w, len(w))) for _ in range(n)], q)) for q in (2.5, 97.5)]
cpu = json.load(open(f'{R}/metrics_cpu.json'))['timing']
# R3 walls are not stored per repeat in metrics_cpu; use median/CI from there
best = {'raw_dfs': 'E3sweep_raw_dfs_b4096', 'raw_gsi': 'E3sweep_raw_gsi_b4096', 'lib_dfs_cap': 'E3sweep_lib_dfs_b2048', 'lib_dfs_uncap': 'E3sweep_lib_dfs_b4096',
        'lib_gsi_cap': 'E3sweep_lib_gsi_b1024', 'lib_gsi_uncap': 'E3sweep_lib_gsi_b4096'}
out = {'sweep_100k': {}, 'headline_100k': {}, 'full': {}}
for f in sorted(glob.glob(f'{R}/nv/E3sweep_*.json')):
    d = json.load(open(f)); w = d['walls']; out['sweep_100k'][d['tag']] = dict(median=d['median'], cv=d['cv'], ci95=boot(w), walls=w, peak_vram_mib=max(s['mem_max_mib'] or 0 for s in d['stats']))
r3 = cpu['R3']['median_s']; r3ci = cpu['R3']['ci95']
for k, t in best.items():
    s = out['sweep_100k'][t]; out['headline_100k'][k] = dict(tag=t, median_s=s['median'], ci95=s['ci95'], cv=s['cv'], mols_per_s=1e5 / s['median'], pairs_per_s=1e5 * 1127 / s['median'],
        peak_vram_mib=s['peak_vram_mib'], speedup_vs_R3_all1155=r3 / s['median'], speedup_vs_R3_ci=[r3ci[0] / s['ci95'][1], r3ci[1] / s['ci95'][0]], speedup_vs_R1=cpu['R1']['median_s'] / s['median'])
for f in sorted(glob.glob(f'{R}/nv/E3full_*.json')):
    d = json.load(open(f)); w = d['walls']; out['full'][d['tag']] = dict(median_match_s=d['median'], cv=d['cv'], walls=w, build_s=[s['build_s'] for s in d['stats'][1:]],
        peak_vram_mib=max(s['mem_max_mib'] or 0 for s in d['stats']), mols_per_s=2854800 / d['median'], speedup_vs_R3full_all1155=946.5 / d['median'])
for f in glob.glob(f'{R}/nsys/kernprof_*n100000.json'):
    d = json.load(open(f)); out.setdefault('kernel_share', {})[os.path.basename(f)] = dict(profiled_wall_s=d['wall_s'], kernel_busy_s=d['kernel_union_busy_s'], gpu_busy_s=d['gpu_union_busy_s'],
        f_vs_profiled_wall=d['kernel_union_busy_s'] / d['wall_s'], n_kernels=d['n_kernels'])
kb = out['kernel_share']; out['kernel_share']['f_lib_dfs_vs_unprofiled_wall'] = kb['kernprof_lib_dfs_b2048_n100000.json']['kernel_busy_s'] / out['sweep_100k']['E3sweep_lib_dfs_b2048']['median']
out['kernel_share']['f_raw_dfs_vs_unprofiled_wall'] = kb['kernprof_raw_dfs_b4096_n100000.json']['kernel_busy_s'] / out['sweep_100k']['E3sweep_raw_dfs_b4096']['median']
out['msweep'] = json.load(open(f'{R}/msweep_slopes.json')); out['e4'] = {c: {k: v[k] for k in ('FP', 'FN', 'n_hits_nv')} for c, v in json.load(open(f'{R}/e4_exactness.json')).items()}
json.dump(out, open(f'{R}/metrics_gpu.json', 'w'), indent=1)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(7, 4)); names, vals, lo, hi = [], [], [], []
for k in ('R1', 'R3', 'R4', 'R5'): names.append(k); vals.append(1e5 / cpu[k]['median_s']); lo.append(1e5 / cpu[k]['ci95'][1]); hi.append(1e5 / cpu[k]['ci95'][0])
for k, h in out['headline_100k'].items(): names.append('NV ' + k); vals.append(h['mols_per_s']); lo.append(1e5 / h['ci95'][1]); hi.append(1e5 / h['ci95'][0])
v = np.array(vals); ax.bar(range(len(v)), v, yerr=[v - np.array(lo), np.array(hi) - v], color=['#888'] * 4 + ['#2a7'] * (len(v) - 4)); ax.set_xticks(range(len(v))); ax.set_xticklabels(names, rotation=60, ha='right')
ax.set_yscale('log'); ax.set_ylabel('molecules/s (100k x union)'); fig.tight_layout(); fig.savefig(f'{R}/figures/throughput_100k.png', dpi=150)
fig, ax = plt.subplots(figsize=(5, 3.5)); lab = ['lib dfs', 'raw dfs']; ks = [out['kernel_share']['f_lib_dfs_vs_unprofiled_wall'], out['kernel_share']['f_raw_dfs_vs_unprofiled_wall']]
ax.bar(lab, ks, label='GPU kernel busy'); ax.bar(lab, [1 - k for k in ks], bottom=ks, label='other (host prep/fallback/sync/copies)', color='#ccc'); ax.axhline(0.67, ls='--', c='r'); ax.legend(fontsize=7); ax.set_ylabel('share of wall (100k)')
fig.tight_layout(); fig.savefig(f'{R}/figures/nvmolkit_breakdown.png', dpi=150)
print(json.dumps({k: out[k] for k in ('headline_100k',)}, indent=1)[:3500]); print(out['kernel_share']); print({k: (v['median_match_s'], v['peak_vram_mib'], v['speedup_vs_R3full_all1155']) for k, v in out['full'].items()})
