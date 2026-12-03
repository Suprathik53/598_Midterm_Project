#!/usr/bin/env python3
"""Publication-oriented final-study graphics and traceable plotted-data tables."""
from collections import defaultdict
import csv
import json
from pathlib import Path
from statistics import median
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
RESULTS=ROOT/'results'/'final-3d'
OUT=ROOT/'figures'/'final-3d'
OUT.mkdir(parents=True,exist_ok=True)
core=list(csv.DictReader((RESULTS/'core-analysis-12912831'/'summary.csv').open(encoding='utf-8',newline='')))
supp=list(csv.DictReader((RESULTS/'supplement-analysis-12912886'/'summary.csv').open(encoding='utf-8',newline='')))
raw=[json.loads(p.read_text(encoding='utf-8')) for p in (RESULTS/'data'/'core3d-12912831').glob('*.json')]
audit=json.loads((RESULTS/'audit.json').read_text(encoding='utf-8'))
if audit['errors'] or len(raw)!=390 or len(core)!=78 or len(supp)!=30:
    raise SystemExit('Expected a passing audit and complete summary tables')
for row in core:
    for key in ('P','trials'):row[key]=int(row[key])
    for key in ('median_s','min_s','max_s','cv','median_halo_s','median_reduction_s',
                'median_mpi_fraction','min_mpi_fraction','max_mpi_fraction','median_iterations','median_s_per_update',
                'directed_face_cells_per_exchange','cross_node_face_cells_first_trial'):
        row[key]=float(row[key])
for row in supp:
    for key in ('P','dimension','trials'):row[key]=int(row[key])
    for key in ('median_s','min_s','max_s','median_mpi_fraction','median_iterations','median_s_per_update'):
        row[key]=float(row[key])
groups=defaultdict(list)
for r in raw:groups[(r['shape'],r['solver'],r['layout'],r['P'])].append(r)
colors={'slab':'#b55b39','pencil':'#377aa8','block':'#438269'}
shape_label={'cube':'Cube 128×128×128','long':'Long box 256×128×64','thin':'Thin box 512×128×32'}
plt.rcParams.update({'font.size':10,'axes.titlesize':11,'axes.labelsize':10,'legend.fontsize':8,'figure.dpi':100})


def save(fig,name):
    fig.savefig(OUT/(name+'.png'),dpi=220,bbox_inches='tight')
    fig.savefig(OUT/(name+'.pdf'),bbox_inches='tight')
    plt.close(fig)


def table(name,rows):
    if not rows:return
    with (OUT/(name+'.csv')).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)


def series(shape,solver,layout):
    arr=sorted((r for r in core if r['shape']==shape and r['solver']==solver and r['layout']==layout),key=lambda x:x['P'])
    base=next(r for r in core if r['shape']==shape and r['solver']==solver and r['layout']=='baseline')
    return [base]+arr


# Compact crossover brackets; each label is an observed interval, not an estimate.
cross=list(csv.DictReader((RESULTS/'core-analysis-12912831'/'crossovers.csv').open(encoding='utf-8',newline='')))
fig,axes=plt.subplots(2,3,figsize=(14,7),sharex=True)
for i,solver in enumerate(('jacobi','cg')):
    for j,shape in enumerate(('cube','long','thin')):
        ax=axes[i,j]
        for k,layout in enumerate(('slab','pencil','block')):
            row=next(r for r in cross if (r['shape'],r['solver'],r['layout'])==(shape,solver,layout))
            if row['status']=='bracketed':
                lo,hi=int(row['P_low']),int(row['P_high'])
                ax.plot([lo,hi],[k,k],color=colors[layout],lw=5,solid_capstyle='round')
                ax.scatter([lo,hi],[k,k],color=colors[layout],s=35,zorder=3)
                ax.text(hi+1,k,f'{lo}–{hi}'+(' *' if row['uncertain']=='True' else ''),va='center',fontsize=9)
            else:
                ax.text(1,k,row['status'],va='center',fontsize=9)
        ax.set(xlim=(0,82),ylim=(-.6,2.6),yticks=(0,1,2),yticklabels=('slab','pencil','block'),
               xlabel='sampled ranks',title=f'{shape_label[shape]} · {solver.upper()}')
        ax.set_xticks([1,8,16,32,64]);ax.grid(axis='x',alpha=.2)
fig.suptitle('Median MPI share first crosses 50% between sampled counts; * trial range crosses 50%',fontsize=12)
fig.tight_layout(rect=(0,0,1,.95));save(fig,'crossover_brackets')


# A schematic only: no claim that MPI ranks map to pictured locations.
fig=plt.figure(figsize=(12,4))
for idx,(label,dims) in enumerate((('Slab / slice',(8,1,1)),('Pencil',(4,2,1)),('3D block',(2,2,2))),1):
    ax=fig.add_subplot(1,3,idx,projection='3d')
    px,py,pz=dims
    for i in range(px+1):
        for j in range(py+1):ax.plot([i/px]*2,[j/py]*2,[0,1],color=colors[label.split()[0].lower() if idx<3 else 'block'],lw=.8)
    for i in range(px+1):
        for k in range(pz+1):ax.plot([i/px]*2,[0,1],[k/pz]*2,color=colors['block' if idx==3 else ('slab' if idx==1 else 'pencil')],lw=.8)
    for j in range(py+1):
        for k in range(pz+1):ax.plot([0,1],[j/py]*2,[k/pz]*2,color=colors['block' if idx==3 else ('slab' if idx==1 else 'pencil')],lw=.8)
    ax.set(xlim=(0,1),ylim=(0,1),zlim=(0,1),title=f'{label}: {px}×{py}×{pz}',xlabel='x',ylabel='y',zlabel='z')
    ax.set_xticks([]);ax.set_yticks([]);ax.set_zticks([]);ax.view_init(elev=23,azim=-55)
fig.suptitle('Illustrative 8-rank Cartesian decompositions (not node placement)',fontsize=13)
fig.tight_layout();save(fig,'decomposition_schematic')

# Each row is a shape; columns are solvers.
for metric,name,ylabel in [('median_s','strong_runtime','5-step critical solve time (s)'),
                           ('median_mpi_fraction','communication_fraction','MPI / (compute + MPI)')]:
    fig,axes=plt.subplots(3,2,figsize=(13,12))
    for i,shape in enumerate(('cube','long','thin')):
        for j,solver in enumerate(('jacobi','cg')):
            ax=axes[i,j]
            for layout in ('slab','pencil','block'):
                s=series(shape,solver,layout);xs=[r['P'] for r in s];ys=[r[metric] for r in s]
                ax.plot(xs,ys,marker='o',ms=3,label=layout,color=colors[layout])
                if metric=='median_s':
                    ax.fill_between(xs,[r['min_s'] for r in s],[r['max_s'] for r in s],color=colors[layout],alpha=.09)
                else:
                    ax.fill_between(xs,[r['min_mpi_fraction'] for r in s],[r['max_mpi_fraction'] for r in s],color=colors[layout],alpha=.09)
            if metric!='median_s':ax.axhline(.5,color='black',ls='--',lw=.9)
            ax.set_xscale('log',base=2);ax.set_xticks([1,8,16,32,64],labels=[1,8,16,32,64])
            ax.set(title=f'{shape_label[shape]} · {solver.upper()}',xlabel='MPI ranks',ylabel=ylabel)
            ax.grid(alpha=.2);ax.legend(ncol=3)
    fig.suptitle('Five trials per point; shaded band = min–max. P=1: one node; P≥8: two nodes.',fontsize=12)
    fig.tight_layout(rect=(0,0,1,.97));save(fig,name)

# Relative to each shape/solver's own single-rank median.
speed=[]
fig,axes=plt.subplots(2,3,figsize=(15,8))
for i,solver in enumerate(('jacobi','cg')):
    for j,shape in enumerate(('cube','long','thin')):
        ax=axes[i,j]
        for layout in ('slab','pencil','block'):
            s=series(shape,solver,layout);base=s[0]['median_s']
            for r in s:
                speed.append(dict(shape=shape,solver=solver,layout=layout,P=r['P'],speedup=base/r['median_s'],efficiency=base/r['median_s']/r['P']))
            ax.plot([r['P'] for r in s],[base/r['median_s'] for r in s],marker='o',ms=3,label=layout,color=colors[layout])
        ax.plot([1,8,16,32,64],[1,8,16,32,64],ls=':',color='gray',label='ideal')
        ax.set_xscale('log',base=2);ax.set_yscale('log',base=2)
        ax.set_xticks([1,8,16,32,64],labels=[1,8,16,32,64]);ax.set(title=f'{shape_label[shape]} · {solver.upper()}',xlabel='MPI ranks',ylabel='Speedup vs P=1')
        ax.grid(alpha=.2);ax.legend(ncol=2)
fig.suptitle('Median speedup; P=1 one node, P≥8 two nodes; 5 trials per case',fontsize=12)
fig.tight_layout(rect=(0,0,1,.95));save(fig,'strong_speedup');table('speedup_data',speed)

# Efficiency in a separate graphic; ratios are of medians, not per-run paired speedups.
fig,axes=plt.subplots(2,3,figsize=(15,8))
for i,solver in enumerate(('jacobi','cg')):
    for j,shape in enumerate(('cube','long','thin')):
        ax=axes[i,j]
        for layout in ('slab','pencil','block'):
            s=series(shape,solver,layout);base=s[0]['median_s']
            ax.plot([r['P'] for r in s],[base/r['median_s']/r['P'] for r in s],marker='o',ms=3,label=layout,color=colors[layout])
        ax.axhline(1,color='gray',ls=':')
        ax.set_xscale('log',base=2);ax.set_xticks([1,8,16,32,64],labels=[1,8,16,32,64])
        ax.set(title=f'{shape_label[shape]} · {solver.upper()}',xlabel='MPI ranks',ylabel='Efficiency = speedup/P')
        ax.grid(alpha=.2);ax.legend(ncol=3)
fig.suptitle('Parallel efficiency; P=1 one node, P≥8 two nodes',fontsize=12)
fig.tight_layout(rect=(0,0,1,.95));save(fig,'strong_efficiency')

# Matched 64-rank comparisons; include actual trial ranges as error bars.
fig,axes=plt.subplots(1,2,figsize=(14,5),sharey=False)
for i,solver in enumerate(('jacobi','cg')):
    ax=axes[i]; width=.23; labels=('cube','long','thin'); x=np.arange(len(labels))
    for j,layout in enumerate(('slab','pencil','block')):
        s=[next(r for r in core if (r['shape'],r['solver'],r['layout'],r['P'])==(shape,solver,layout,64)) for shape in labels]
        y=[r['median_s'] for r in s]
        ax.bar(x+(j-1)*width,y,width,label=layout,color=colors[layout],
               yerr=np.array([[r['median_s']-r['min_s'] for r in s],[r['max_s']-r['median_s'] for r in s]]),capsize=3)
    ax.set_xticks(x,labels=[shape_label[s] for s in labels]);ax.tick_params(axis='x',labelrotation=12)
    ax.set(title=f'{solver.upper()} · P=64',ylabel='Five-step solve time (s)');ax.grid(axis='y',alpha=.2);ax.legend()
fig.suptitle('Domain shape and decomposition at 64 ranks · median and min–max, n=5',fontsize=12)
fig.tight_layout(rect=(0,0,1,.94));save(fig,'layout_comparison')

# Stacked components from one actual trial per group, selected by median total.
fig,axes=plt.subplots(2,1,figsize=(14,9)); representatives=[]
for i,solver in enumerate(('jacobi','cg')):
    ax=axes[i];labels=[];selected=[]
    for shape in ('cube','long','thin'):
        for layout in ('slab','pencil','block'):
            runs=sorted(groups[(shape,solver,layout,64)],key=lambda r:r['solve_total_s']);r=runs[len(runs)//2]
            selected.append(r);labels.append(f'{shape}\n{layout}')
            representatives.append(dict(shape=shape,solver=solver,layout=layout,P=64,run_id=r['run_id'],
                                        total=r['solve_total_s'],compute=r['compute_s'],halo=r['halo_s'],reduction=r['reduction_s'],other=r['other_s']))
    bottom=np.zeros(len(selected))
    for key,label,color in [('compute_s','local incl. packing','#526b78'),('halo_s','halo MPI','#df9850'),
                            ('reduction_s','reductions','#ba614e'),('other_s','other','#bbbbbb')]:
        vals=np.array([r[key] for r in selected]);ax.bar(range(len(selected)),vals,bottom=bottom,label=label,color=color);bottom+=vals
    ax.set_xticks(range(len(selected)),labels);ax.set(ylabel='5-step critical time (s)',title=f'{solver.upper()} · P=64 · actual median-total trial')
    ax.grid(axis='y',alpha=.2);ax.legend(ncol=4)
fig.tight_layout();save(fig,'critical_breakdown');table('representative_trials',representatives)

# Count geometry for P64: directed rank-summed face sends, with cross-node subset.
fig,axes=plt.subplots(1,3,figsize=(15,4.6),sharey=True);geometry=[]
for ax,shape in zip(axes,('cube','long','thin')):
    subset=[next(r for r in core if (r['shape'],r['solver'],r['layout'],r['P'])==(shape,'cg',layout,64)) for layout in ('slab','pencil','block')]
    total=[r['directed_face_cells_per_exchange']/1e6 for r in subset]
    cross=[r['cross_node_face_cells_first_trial']/1e6 for r in subset]
    ax.bar(range(3),total,color='#62828f',label='all rank-to-rank sends')
    ax.bar(range(3),cross,color='#d47e43',label='cross-node subset')
    ax.set_xticks(range(3),['slab','pencil','block']);ax.set(title=shape_label[shape],ylabel='Million sent face cells / exchange')
    ax.grid(axis='y',alpha=.2)
    for r in subset:geometry.append(dict(shape=shape,layout=r['layout'],P=64,directed_cells=r['directed_face_cells_per_exchange'],cross_node_cells=r['cross_node_face_cells_first_trial']))
axes[0].legend(fontsize=7)
fig.suptitle('Geometric traffic count, not measured network time · P=64',fontsize=12)
fig.tight_layout(rect=(0,0,1,.94));save(fig,'halo_geometry');table('halo_geometry_data',geometry)

# Iteration counts vary by shape/solver but not across layouts in this dataset.
fig,axes=plt.subplots(1,2,figsize=(12,4.5))
for i,solver in enumerate(('jacobi','cg')):
    ax=axes[i]
    for shape in ('cube','long','thin'):
        s=series(shape,solver,'block')
        ax.plot([r['P'] for r in s],[r['median_iterations'] for r in s],marker='o',label=shape)
    ax.set_xscale('log',base=2);ax.set_xticks([1,8,16,32,64],labels=[1,8,16,32,64])
    ax.set(title=f'{solver.upper()} · 3D block',xlabel='MPI ranks',ylabel='Updates over 5 timesteps');ax.grid(alpha=.2);ax.legend()
fig.suptitle('Iteration counts: solver, shape and fixed residual tolerance',fontsize=12)
fig.tight_layout(rect=(0,0,1,.94));save(fig,'iterations')

# Total solve time divided by updates includes necessary solve-level work.
fig,axes=plt.subplots(2,3,figsize=(15,8))
for i,solver in enumerate(('jacobi','cg')):
    for j,shape in enumerate(('cube','long','thin')):
        ax=axes[i,j]
        for layout in ('slab','pencil','block'):
            s=series(shape,solver,layout)
            ax.plot([r['P'] for r in s],[1000*r['median_s_per_update'] for r in s],marker='o',ms=3,
                    label=layout,color=colors[layout])
        ax.set_xscale('log',base=2);ax.set_xticks([1,8,16,32,64],labels=[1,8,16,32,64])
        ax.set(title=f'{shape_label[shape]} · {solver.upper()}',xlabel='MPI ranks',ylabel='Median solve time/update (ms)')
        ax.grid(alpha=.2);ax.legend(ncol=3)
fig.suptitle('Includes solve-level checks; not an isolated iteration kernel · n=5',fontsize=12)
fig.tight_layout(rect=(0,0,1,.95));save(fig,'time_per_update')

# Use measured rank-local compute durations to describe spread, not to assign network delay.
fig,axes=plt.subplots(1,2,figsize=(14,5));imbalance=[]
for i,solver in enumerate(('jacobi','cg')):
    ax=axes[i];width=.23;shapes=('cube','long','thin');x=np.arange(3)
    for j,layout in enumerate(('slab','pencil','block')):
        med=[];low=[];high=[]
        for shape in shapes:
            values=[]
            for run in groups[(shape,solver,layout,64)]:
                per_step=[]
                for st in run['step_timings']:
                    local=[t[1] for t in st['rank_timings']]
                    per_step.append(max(local)/(sum(local)/len(local)))
                values.append(sum(per_step)/len(per_step))
            med.append(median(values));low.append(min(values));high.append(max(values))
            imbalance.append(dict(shape=shape,solver=solver,layout=layout,P=64,median=median(values),min=min(values),max=max(values)))
        ax.bar(x+(j-1)*width,med,width,label=layout,color=colors[layout],
               yerr=np.array([[v-l for v,l in zip(med,low)],[h-v for h,v in zip(high,med)]]),capsize=3)
    ax.set_xticks(x,labels=[shape_label[s] for s in shapes]);ax.tick_params(axis='x',labelrotation=12)
    ax.axhline(1,color='gray',ls=':')
    ax.set(title=f'{solver.upper()} · P=64',ylabel='Mean across steps of max rank / mean rank compute')
    ax.grid(axis='y',alpha=.2);ax.legend()
fig.suptitle('Local-compute timing spread; medians and min–max trial values · not network latency',fontsize=12)
fig.tight_layout(rect=(0,0,1,.94));save(fig,'compute_imbalance');table('compute_imbalance_data',imbalance)

# Independent 3D evolution: the solver's per-step critical times are separately recorded.
evdir=RESULTS/'data'/'evolution3d-12912726';ev=json.loads((evdir/'run.json').read_text())
if ev['status']!='ok' or ev['steps_completed']!=100:raise SystemExit('Invalid evolution run')
times=[s['step']*ev['dt'] for s in ev['step_timings']]
fig,axes=plt.subplots(1,3,figsize=(16,4.3))
axes[0].plot(times,[s['updates'] for s in ev['step_timings']],color='#438269')
axes[0].set(xlabel='Physical time',ylabel='CG updates',title='Updates per timestep')
axes[1].plot(times,[1000*s['total_s'] for s in ev['step_timings']],color='#377aa8')
axes[1].set(xlabel='Physical time',ylabel='Critical solve time per step (ms)',title='Per-step solver timing')
fractions=[(s['halo_s']+s['reduction_s'])/(s['compute_s']+s['halo_s']+s['reduction_s']) for s in ev['step_timings']]
axes[2].plot(times,fractions,color='#b55b39')
axes[2].axhline(.5,color='gray',ls='--',lw=.8)
axes[2].set(xlabel='Physical time',ylabel='MPI / (local + MPI)',title='Per-step MPI share')
for ax in axes:ax.grid(alpha=.2)
fig.suptitle('Separate 64³, 8-rank, 100-step evolution diagnostic; not the scaling matrix',fontsize=11)
fig.tight_layout(rect=(0,0,1,.92));save(fig,'evolution_metrics')
table('evolution_metrics_data',[dict(step=s['step'],physical_time=s['step']*ev['dt'],updates=s['updates'],total_s=s['total_s'],
                                    compute_s=s['compute_s'],halo_s=s['halo_s'],reduction_s=s['reduction_s'],
                                    mpi_fraction=(s['halo_s']+s['reduction_s'])/(s['compute_s']+s['halo_s']+s['reduction_s']),
                                    true_residual=s['true_residual']) for s in ev['step_timings']])

# Supplemental measured data; plotting comparisons does not imply identical physics.
for study,name in (('matched','matched_2d_3d'),('weak','weak_scaling')):
    subset=[r for r in supp if r['study']==study];fig,axes=plt.subplots(1,2,figsize=(13,5))
    for pair,dimension,solver in sorted({(r['pair'],r['dimension'],r['solver']) for r in subset}):
        s=sorted((r for r in subset if (r['pair'],r['dimension'],r['solver'])==(pair,dimension,solver)),key=lambda r:r['P'])
        label=f'{pair} · {dimension}D · {solver.upper()}' if study=='matched' else solver.upper()
        xs=[r['P'] for r in s]
        axes[0].plot(xs,[r['median_s'] for r in s],marker='o',label=label)
        axes[0].fill_between(xs,[r['min_s'] for r in s],[r['max_s'] for r in s],alpha=.08)
        y='median_mpi_fraction' if study=='matched' else 'median_s_per_update'
        axes[1].plot(xs,[r[y] for r in s],marker='o',label=label)
    axes[0].set(ylabel='5-step solve time (s)',title='Median time; shaded min–max')
    axes[1].set(ylabel='MPI / (compute + MPI)' if study=='matched' else 'Time per update (s)',title='MPI share' if study=='matched' else 'Total solve time / updates')
    if study=='matched':axes[1].axhline(.5,ls='--',color='black',lw=.8)
    for ax in axes:
        ax.set_xscale('log',base=2);ax.set_xticks([1,8,64],labels=[1,8,64]);ax.set_xlabel('MPI ranks · P=1 one node, P≥8 two')
        ax.grid(alpha=.2);ax.legend(fontsize=7)
    fig.suptitle('Equal unknown count, but field, dt and operator differ' if study=='matched'
                 else '3D weak scaling · 64³ cells/rank · h and dt fixed; physical domain grows',fontsize=12)
    fig.tight_layout(rect=(0,0,1,.94));save(fig,name)

print('Generated final 3D figures and plotted-data tables in',OUT)
