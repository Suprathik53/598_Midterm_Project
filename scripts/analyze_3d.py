#!/usr/bin/env python3
"""Validate and summarize 3D benchmark JSON without touching 2D results."""
import argparse
from collections import Counter,defaultdict
import csv
import json
import math
from pathlib import Path
from statistics import mean, median, stdev

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def check(record):
    if record.get('status')!='ok': raise ValueError(record.get('reason_if_failed','solver failed'))
    n=record['N']; dims=record['cart_dims']; ranks=record['ranks']
    if n!=list(record['planned_N']) or dims!=list(record['planned_dims']) or record['P']!=record['planned_P']:
        raise ValueError('requested/actual grid mismatch')
    if len(ranks)!=record['P'] or math.prod(dims)!=record['P']: raise ValueError('invalid rank count')
    hosts=Counter(x['host'] for x in ranks)
    expected=[1] if record['P']==1 else [record['P']//2]*2
    if sorted(hosts.values())!=expected: raise ValueError('unexpected node placement')
    if record['steps_completed']!=record['steps_requested'] or record['steps_completed']!=5: raise ValueError('incomplete steps')
    if record['residual_rel_max']>record['tol']: raise ValueError('residual exceeds tolerance')
    for key in ('solve_total_s','compute_s','halo_s','reduction_s'):
        if not math.isfinite(record[key]) or record[key]<0: raise ValueError('invalid timing '+key)
    if record['compute_s']+record['halo_s']+record['reduction_s']<=0: raise ValueError('zero denominator')
    if not math.isclose(record['solve_total_s'],sum(record[k] for k in ('compute_s','halo_s','reduction_s','other_s')),abs_tol=1e-9):
        raise ValueError('inconsistent timing sum')
    if sum(math.prod(x['local']) for x in ranks)!=math.prod(n): raise ValueError('incomplete partition')
    for s in record['step_timings']:
        times=s['rank_timings']; c=s['critical_rank']
        if len(times)!=record['P'] or c!=max(range(len(times)),key=lambda i:(times[i][0],-i)):
            raise ValueError('invalid critical rank')
        if s['true_residual']>record['tol']: raise ValueError('step residual failure')


def halo_geometry(record):
    ranks=record['ranks']; byrank={r['rank']:r for r in ranks}
    cells=messages=cross=0
    for rank in ranks:
        x,y,z=rank['local']
        areas=(y*z,y*z,x*z,x*z,x*y,x*y)
        for other,area in zip(rank['neighbors'],areas):
            if other is not None:
                cells+=area; messages+=1
                if byrank[other]['host']!=rank['host']: cross+=area
    return cells,messages,cross


def main():
    p=argparse.ArgumentParser(); p.add_argument('raw',type=Path); p.add_argument('--output',type=Path,required=True)
    args=p.parse_args(); args.output.mkdir(parents=True,exist_ok=True)
    groups=defaultdict(list); failures=[]
    for path in sorted(args.raw.glob('*.json')):
        try:
            record=json.loads(path.read_text(encoding='utf-8')); check(record)
            groups[(record['shape'],record['solver'],record['layout'],record['P'])].append(record)
        except (OSError,ValueError,KeyError,TypeError,IndexError) as e: failures.append((path.name,str(e)))
    if not groups: raise SystemExit('No validated records')
    rows=[]
    for (shape,solver,layout,p),runs in sorted(groups.items()):
        times=[r['solve_total_s'] for r in runs]
        fractions=[(r['halo_s']+r['reduction_s'])/(r['compute_s']+r['halo_s']+r['reduction_s']) for r in runs]
        cells,messages,cross=halo_geometry(runs[0])
        rows.append(dict(shape=shape,solver=solver,layout=layout,P=p,N='x'.join(map(str,runs[0]['N'])),
                         dims='x'.join(map(str,runs[0]['cart_dims'])),trials=len(runs),
                         median_s=median(times),min_s=min(times),max_s=max(times),cv=stdev(times)/mean(times) if len(times)>1 else None,
                         median_compute_s=median(r['compute_s'] for r in runs),
                         median_halo_s=median(r['halo_s'] for r in runs),
                         median_reduction_s=median(r['reduction_s'] for r in runs),
                         median_mpi_fraction=median(fractions),min_mpi_fraction=min(fractions),max_mpi_fraction=max(fractions),
                         median_iterations=median(r['iteration_total'] for r in runs),
                         median_s_per_update=median([r['solve_total_s']/r['iteration_total'] for r in runs if r['iteration_total']]) if all(r['iteration_total'] for r in runs) else None,
                         directed_face_cells_per_exchange=cells,directed_messages_per_exchange=messages,
                         cross_node_face_cells_first_trial=cross))
    with (args.output/'summary.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]); w.writeheader(); w.writerows(rows)
    (args.output/'failures.json').write_text(json.dumps(failures,indent=2)+'\n',encoding='utf-8')
    crossings=[]
    for shape,solver,layout in sorted({(r['shape'],r['solver'],r['layout']) for r in rows if r['layout']!='baseline'}):
        series=sorted((r for r in rows if (r['shape'],r['solver'],r['layout'])==(shape,solver,layout)),key=lambda r:r['P'])
        baseline=next((r for r in rows if (r['shape'],r['solver'],r['layout'])==(shape,solver,'baseline')),None)
        if baseline: series=[baseline]+series
        below=None; bracket=None; uncertain=False
        nonmonotonic=any(b['median_mpi_fraction'] < a['median_mpi_fraction']
                         for a,b in zip(series,series[1:]))
        for r in series:
            uncertain |= r['min_mpi_fraction']<=.5<=r['max_mpi_fraction']
            if r['median_mpi_fraction']<.5:
                below=r['P']
            elif r['median_mpi_fraction']>.5 and not bracket:
                bracket=(below,r['P'])
        status=('bracketed' if bracket and bracket[0] else 'above at first sampled' if bracket else 'not observed')
        crossings.append(dict(shape=shape,solver=solver,layout=layout,status=status,
                              P_low=bracket[0] if bracket else '',P_high=bracket[1] if bracket else '',
                              uncertain=uncertain,nonmonotonic=nonmonotonic,
                              samples=';'.join(f"{r['P']}:{r['median_mpi_fraction']:.5f}[{r['min_mpi_fraction']:.5f},{r['max_mpi_fraction']:.5f}]" for r in series)))
    if crossings:
        with (args.output/'crossovers.csv').open('w',encoding='utf-8',newline='') as f:
            w=csv.DictWriter(f,fieldnames=crossings[0]);w.writeheader();w.writerows(crossings)
    for shape in sorted({r['shape'] for r in rows}):
        fig,axes=plt.subplots(2,2,figsize=(13,9))
        for row,solver in enumerate(('jacobi','cg')):
            for layout in ('slab','pencil','block'):
                series=sorted((r for r in rows if r['shape']==shape and r['solver']==solver and r['layout']==layout),key=lambda r:r['P'])
                base=next((r for r in rows if r['shape']==shape and r['solver']==solver and r['layout']=='baseline'),None)
                if base: series=[base]+series
                if not series: continue
                xs=[r['P'] for r in series]
                axes[row,0].plot(xs,[r['median_s'] for r in series],marker='o',label=layout)
                axes[row,0].fill_between(xs,[r['min_s'] for r in series],[r['max_s'] for r in series],alpha=.08)
                axes[row,1].plot(xs,[r['median_mpi_fraction'] for r in series],marker='o',label=layout)
            axes[row,0].set(title=f'{shape}: {solver} runtime',xlabel='MPI ranks (P=1 one node; P≥2 two)',ylabel='Five-step critical solve time (s)')
            axes[row,1].set(title=f'{shape}: {solver} MPI fraction',xlabel='MPI ranks',ylabel='MPI / (local + MPI)')
            axes[row,1].axhline(.5,color='black',ls='--',lw=.8)
            for ax in axes[row]: ax.set_xscale('log',base=2);ax.grid(alpha=.25);ax.legend()
        fig.tight_layout();fig.savefig(args.output/f'{shape}_scaling.png',dpi=220);fig.savefig(args.output/f'{shape}_scaling.pdf');plt.close(fig)
    print(f'{sum(len(g) for g in groups.values())} valid runs; {len(rows)} groups; {len(failures)} invalid/failed')


if __name__=='__main__': main()
