#!/usr/bin/env python3
"""Separate analysis of matched-unknown 2D/3D and 3D weak-scaling runs."""
import argparse
from collections import Counter,defaultdict
import csv
import json
import math
from pathlib import Path
from statistics import median
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

p=argparse.ArgumentParser()
p.add_argument('raw',type=Path)
p.add_argument('--output',type=Path,required=True)
a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
groups=defaultdict(list);failures=[]
for path in sorted(a.raw.glob('*.json')):
    try:
        r=json.loads(path.read_text(encoding='utf-8'))
        if r.get('status')!='ok' or r['steps_completed']!=5 or r['residual_rel_max']>r['tol']:
            raise ValueError(r.get('reason_if_failed','failed solve'))
        hosts=r['hostname_by_rank'] if r['dimension']==2 else [v['host'] for v in r['ranks']]
        expected=[1] if r['P']==1 else [r['P']//2]*2
        if len(hosts)!=r['P'] or sorted(Counter(hosts).values())!=expected: raise ValueError('bad placement')
        if any(not math.isfinite(r[k]) or r[k]<0 for k in ('solve_total_s','compute_s','halo_s','reduction_s')):
            raise ValueError('bad timing')
        if r['compute_s']+r['halo_s']+r['reduction_s']<=0: raise ValueError('zero denominator')
        groups[(r['study'],r['pair'],r['dimension'],r['solver'],r['P'])].append(r)
    except (OSError,KeyError,ValueError,TypeError) as e:
        failures.append((path.name,str(e)))
if not groups: raise SystemExit('No valid records')
rows=[]
for (study,pair,dimension,solver,p),runs in sorted(groups.items()):
    times=[r['solve_total_s'] for r in runs]
    fractions=[(r['halo_s']+r['reduction_s'])/(r['compute_s']+r['halo_s']+r['reduction_s']) for r in runs]
    rows.append(dict(study=study,pair=pair,dimension=dimension,solver=solver,P=p,
                     N=str(runs[0]['N']),trials=len(runs),median_s=median(times),min_s=min(times),max_s=max(times),
                     median_mpi_fraction=median(fractions),median_iterations=median(r['iteration_total'] for r in runs),
                     median_s_per_update=median(r['solve_total_s']/r['iteration_total'] for r in runs) if all(r['iteration_total'] for r in runs) else None))
with (a.output/'summary.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
(a.output/'failures.json').write_text(json.dumps(failures,indent=2)+'\n',encoding='utf-8')
for study in ('matched','weak'):
    subset=[r for r in rows if r['study']==study]
    if not subset:continue
    fig,axes=plt.subplots(1,2,figsize=(13,4.8))
    keys=sorted({(r['pair'],r['dimension'],r['solver']) for r in subset})
    for pair,dim,solver in keys:
        s=sorted((r for r in subset if (r['pair'],r['dimension'],r['solver'])==(pair,dim,solver)),key=lambda r:r['P'])
        label=f'{pair}, {dim}D {solver}'
        axes[0].plot([r['P'] for r in s],[r['median_s'] for r in s],marker='o',label=label)
        axes[0].fill_between([r['P'] for r in s],[r['min_s'] for r in s],[r['max_s'] for r in s],alpha=.08)
        metric='median_s_per_update' if study=='weak' else 'median_mpi_fraction'
        if all(r[metric] is not None for r in s): axes[1].plot([r['P'] for r in s],[r[metric] for r in s],marker='o',label=label)
    axes[0].set(ylabel='Five-step solver time (s)')
    axes[1].set(ylabel='Time per update (s)' if study=='weak' else 'MPI / (compute + MPI)')
    if study=='matched':axes[1].axhline(.5,color='black',ls='--',lw=.8)
    for ax in axes:ax.set_xscale('log',base=2);ax.set_xlabel('MPI ranks (1: one node; 8/64: two nodes)');ax.grid(alpha=.25);ax.legend(fontsize=7)
    fig.suptitle('3D weak scaling' if study=='weak' else 'Equal unknown count; fields, spacing and operators differ')
    fig.tight_layout();fig.savefig(a.output/(study+'.png'),dpi=220);fig.savefig(a.output/(study+'.pdf'));plt.close(fig)
print(f'{sum(map(len,groups.values()))} valid records, {len(rows)} groups, {len(failures)} failed/invalid')
