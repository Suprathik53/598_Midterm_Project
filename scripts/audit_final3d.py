#!/usr/bin/env python3
"""Independently audit final-study records, Cartesian partitions, and binding logs."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import re
from statistics import median

ROOT=Path(__file__).resolve().parents[1]
BINDING=re.compile(r'\[([^:\]]+):\d+\]\s+Rank\s+(\d+)\s+bound to\s+(.+)')


def fail(condition,message):
    if not condition: raise ValueError(message)


def binding_check(path,ranks):
    entries=BINDING.findall(path.read_text(encoding='utf-8',errors='replace'))
    bindings={int(rank):(host,where.strip()) for host,rank,where in entries}
    fail(len(entries)==len(ranks) and len(bindings)==len(ranks),'missing or duplicate binding entries')
    used=set()
    for rank in ranks:
        host,where=bindings[rank['rank']]
        fail(host==rank['host'],'binding hostname differs from rank hostname')
        key=(host,where)
        fail(key not in used,'multiple ranks bound to same reported core')
        used.add(key)


def audit_grid(r):
    n,dims=r['N'],r['cart_dims']
    ranks=r['ranks']; bycoord={tuple(v['coord']):v for v in ranks}
    fail(len(ranks)==r['P'] and len(bycoord)==r['P'] and math.prod(dims)==r['P'],'invalid grid cardinality')
    fail(sorted(v['rank'] for v in ranks)==list(range(r['P'])),'invalid rank IDs')
    for v in ranks:
        coords=v['coord']
        for a in range(3):
            coord=coords[a]; fail(0<=coord<dims[a],'invalid coordinate')
            local=n[a]//dims[a]+(coord<n[a]%dims[a])
            offset=coord*(n[a]//dims[a])+min(coord,n[a]%dims[a])
            fail(v['local'][a]==local and v['offset'][a]==offset,'invalid quotient/remainder partition')
            for side,delta in enumerate((-1,1)):
                other=list(coords);other[a]+=delta
                expected=bycoord[tuple(other)]['rank'] if 0<=other[a]<dims[a] else None
                fail(v['neighbors'][2*a+side]==expected,'invalid neighbor')
    fail(sum(math.prod(v['local']) for v in ranks)==math.prod(n),'invalid partition volume')


def audit_core(path):
    r=json.loads(path.read_text(encoding='utf-8')); fail(r['status']=='ok','failed run')
    expected_shapes={'cube':[128,128,128],'long':[256,128,64],'thin':[512,128,32]}
    expected_dims={8:{'slab':[8,1,1],'pencil':[4,2,1],'block':[2,2,2]},
                   16:{'slab':[16,1,1],'pencil':[4,4,1],'block':[4,2,2]},
                   32:{'slab':[32,1,1],'pencil':[8,4,1],'block':[4,4,2]},
                   64:{'slab':[64,1,1],'pencil':[8,8,1],'block':[4,4,4]}}
    fail(r['N']==expected_shapes[r['shape']],'wrong shape')
    dims=[1,1,1] if r['P']==1 and r['layout']=='baseline' else expected_dims[r['P']][r['layout']]
    fail(r['cart_dims']==dims,'wrong layout')
    fail(r['solver'] in ('jacobi','cg') and r['init']=='gaussian','wrong solver or field')
    fail(r['tol']==1e-8 and r['alpha']==1 and r['h']==[.01]*3 and r['coefficients']==[2]*3,'wrong physics')
    fail(math.isclose(r['dt'],.0002,rel_tol=1e-14) and r['warmup_steps']==1,'wrong timestep or warmup')
    fail(r['steps_requested']==5 and r['steps_completed']==5 and len(r['step_timings'])==5,'incomplete steps')
    fail(1<=r['trial']<=5 and r['iteration_total']>0,'invalid trial or updates')
    hosts=Counter(v['host'] for v in r['ranks'])
    fail(sorted(hosts.values())==([1] if r['P']==1 else [r['P']//2]*2),'unexpected placement')
    audit_grid(r); binding_check(path.with_name(path.stem+'.stderr.txt'),r['ranks'])
    selected=[]
    for s in r['step_timings']:
        timings=s['rank_timings'];fail(len(timings)==r['P'],'missing rank timing')
        c=max(range(r['P']),key=lambda i:(timings[i][0],-i))
        fail(c==s['critical_rank'],'invalid critical selection')
        for index,key in enumerate(('total_s','compute_s','halo_s','reduction_s','verification_s')):
            fail(math.isclose(timings[c][index],s[key],abs_tol=1e-11),'component mismatch')
        fail(math.isfinite(s['true_residual']) and s['true_residual']<=r['tol'] and not s['breakdown'],'invalid step')
        selected.append(s)
    for key,component in [('solve_total_s','total_s'),('compute_s','compute_s'),('halo_s','halo_s'),('reduction_s','reduction_s')]:
        fail(math.isclose(r[key],sum(s[component] for s in selected),abs_tol=1e-9),'aggregate mismatch')
    fail(sum(s['updates'] for s in selected)==r['iteration_total'],'update count mismatch')
    fail(math.isclose(max(s['true_residual'] for s in selected),r['residual_rel_max'],abs_tol=1e-18),'maximum residual mismatch')
    return r


def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    core=ROOT/'results/final-3d/data/core3d-12912831';supp=ROOT/'results/final-3d/data/supplement3d-12912886'
    errors=[]; data=[];keys=set()
    for path in sorted(core.glob('*.json')):
        try:
            r=audit_core(path)
            key=(r['shape'],r['solver'],r['layout'],r['P'],r['trial'])
            fail(key not in keys,'duplicate run'); keys.add(key);data.append(r)
        except (OSError,ValueError,KeyError,TypeError,IndexError,ZeroDivisionError) as e:errors.append([path.name,str(e)])
    expected={(shape,solver,layout,p,trial) for shape in ('cube','long','thin') for solver in ('jacobi','cg')
              for p in (8,16,32,64) for layout in ('slab','pencil','block') for trial in range(1,6)}
    expected|={(shape,solver,'baseline',1,trial) for shape in ('cube','long','thin') for solver in ('jacobi','cg') for trial in range(1,6)}
    for key in sorted(expected-keys): errors.append(['missing core',str(key)])
    for key in sorted(keys-expected): errors.append(['unexpected core',str(key)])
    supplemental=[];skeys=set()
    for path in sorted(supp.glob('*.json')):
        try:
            r=json.loads(path.read_text(encoding='utf-8'))
            fail(r['status']=='ok' and r['steps_completed']==5 and r['warmup_steps']==1,'supplemental failure')
            fail(r['residual_rel_max']<=r['tol']==1e-8 and r['P']==r['planned_P'],'invalid supplemental residual/P')
            hosts=r['hostname_by_rank'] if r['dimension']==2 else [v['host'] for v in r['ranks']]
            fail(sorted(Counter(hosts).values())==([1] if r['P']==1 else [r['P']//2]*2),'supplemental placement')
            fail(len(hosts)==r['P'] and r['alpha']==1 and r['iteration_total']>0,'invalid supplemental physics/ranks')
            if r['dimension']==2:
                expected_n={'small':512,'large':1024}[r['pair']]
                fail(r['N']==expected_n and r['r']==2,'invalid matched 2D configuration')
                rank_info=[{'rank':i,'host':host} for i,host in enumerate(hosts)]
            else:
                expected_n=({'small':[64,64,64],'large':[128,128,64]}[r['pair']]
                            if r['study']=='matched' else {1:[64,64,64],8:[128,128,128],64:[256,256,256]}[r['P']])
                fail(r['N']==expected_n and r['h']==[.01]*3 and r['coefficients']==[2]*3,'invalid supplemental 3D configuration')
                fail(math.isclose(r['dt'],.0002,rel_tol=1e-14),'invalid supplemental timestep')
                audit_grid(r);rank_info=r['ranks']
            binding_check(path.with_name(path.stem+'.stderr.txt'),rank_info)
            for key in ('solve_total_s','compute_s','halo_s','reduction_s','other_s'):
                fail(math.isfinite(r[key]),'nonfinite supplemental timing')
            fail(math.isclose(r['solve_total_s'],sum(r[k] for k in ('compute_s','halo_s','reduction_s','other_s')),abs_tol=1e-9),
                 'supplemental timing sum mismatch')
            key=(r['study'],r['pair'],r['dimension'],r['solver'],r['P'],r['trial'])
            fail(key not in skeys,'duplicate supplemental');skeys.add(key); supplemental.append(r)
        except (OSError,ValueError,KeyError,TypeError,IndexError) as e:errors.append([path.name,str(e)])
    supp_expected={(study,pair,dim,solver,p,t) for study,pair,dim in
                   [('matched','small',2),('matched','small',3),('matched','large',2),('matched','large',3),('weak','local64',3)]
                   for solver in ('jacobi','cg') for p in (1,8,64) for t in range(1,6)}
    for key in sorted(supp_expected-skeys):errors.append(['missing supplemental',str(key)])
    for key in sorted(skeys-supp_expected):errors.append(['unexpected supplemental',str(key)])
    # Independently recompute key statistics directly from the raw records.
    try:
        grouped=defaultdict(list)
        for r in data:grouped[(r['shape'],r['solver'],r['layout'],r['P'])].append(r)
        summary=list(csv.DictReader((ROOT/'results/final-3d/core-analysis-12912831/summary.csv').open(encoding='utf-8',newline='')))
        fail(len(summary)==len(grouped),'core summary group count')
        for row in summary:
            group=grouped[(row['shape'],row['solver'],row['layout'],int(row['P']))]
            times=[r['solve_total_s'] for r in group]
            shares=[(r['halo_s']+r['reduction_s'])/(r['compute_s']+r['halo_s']+r['reduction_s']) for r in group]
            for key,expected_value in [('median_s',median(times)),('min_s',min(times)),('max_s',max(times)),
                                       ('median_mpi_fraction',median(shares)),('min_mpi_fraction',min(shares)),('max_mpi_fraction',max(shares)),
                                       ('median_iterations',median(r['iteration_total'] for r in group))]:
                fail(math.isclose(float(row[key]),expected_value,rel_tol=1e-12,abs_tol=1e-12),'summary mismatch '+key)
        sg=defaultdict(list)
        for r in supplemental:sg[(r['study'],r['pair'],r['dimension'],r['solver'],r['P'])].append(r)
        ssummary=list(csv.DictReader((ROOT/'results/final-3d/supplement-analysis-12912886/summary.csv').open(encoding='utf-8',newline='')))
        fail(len(ssummary)==len(sg),'supplemental summary group count')
        for row in ssummary:
            group=sg[(row['study'],row['pair'],int(row['dimension']),row['solver'],int(row['P']))]
            times=[r['solve_total_s'] for r in group]
            shares=[(r['halo_s']+r['reduction_s'])/(r['compute_s']+r['halo_s']+r['reduction_s']) for r in group]
            for key,expected_value in [('median_s',median(times)),('min_s',min(times)),('max_s',max(times)),
                                       ('median_mpi_fraction',median(shares)),('median_iterations',median(r['iteration_total'] for r in group))]:
                fail(math.isclose(float(row[key]),expected_value,rel_tol=1e-12,abs_tol=1e-12),'supplemental summary mismatch '+key)
        cross=list(csv.DictReader((ROOT/'results/final-3d/core-analysis-12912831/crossovers.csv').open(encoding='utf-8',newline='')))
        fail(len(cross)==18,'crossover count')
        for row in cross:
            shape,solver,layout=row['shape'],row['solver'],row['layout']
            keys_to_check=[(shape,solver,'baseline',1)]+[(shape,solver,layout,p) for p in (8,16,32,64)]
            medians=[]
            for key in keys_to_check:
                records=grouped[key]
                shares=[(r['halo_s']+r['reduction_s'])/(r['compute_s']+r['halo_s']+r['reduction_s']) for r in records]
                medians.append((key[3],median(shares)))
            below=None;bracket=None
            for p,share in medians:
                if share<.5:below=p
                elif share>.5 and bracket is None:bracket=(below,p)
            if bracket and bracket[0] is not None:
                fail(row['status']=='bracketed' and int(row['P_low'])==bracket[0] and int(row['P_high'])==bracket[1],'crossover mismatch')
            elif bracket:
                fail(row['status']=='above at first sampled','crossover initial state mismatch')
            else:
                fail(row['status']=='not observed','crossover absence mismatch')
    except (OSError,KeyError,ValueError,TypeError,IndexError,ZeroDivisionError) as e:
        errors.append(['independent summary/crossover audit',str(e)])
    hashes=defaultdict(set)
    for r in data:hashes['core_source'].add(r['source_sha256']);hashes['core_header'].add(r['header_sha256']);hashes['core_binary'].add(r['binary_sha256'])
    for r in supplemental:hashes[f"supplement_{r['dimension']}d_binary"].add(r['binary_sha256'])
    for key,values in hashes.items():
        if len(values)!=1:errors.append(['hashes',f'{key}: inconsistent'])
    if data:
        for key,filename in [('core_source','src/3d/main.cpp'),('core_header','src/3d/heat3d.hpp')]:
            actual=hashlib.sha256((ROOT/filename).read_bytes()).hexdigest()
            if hashes[key]!={actual}:errors.append(['hashes',f'{filename}: local source differs from data'])
    if hashes['core_binary']!=hashes['supplement_3d_binary']: errors.append(['hashes','3D binary differs across runs'])
    result={'core_valid_records':len(data),'core_expected':len(expected),'supplement_valid_records':len(supplemental),
            'supplement_expected':len(supp_expected),'max_core_true_residual':max((r['residual_rel_max'] for r in data),default=None),
            'max_supplement_true_residual':max((r['residual_rel_max'] for r in supplemental),default=None),
            'core_job_ids':sorted({r['job_id'] for r in data}),'supplement_job_ids':sorted({r['job_id'] for r in supplemental}),
            'hashes':{k:sorted(v) for k,v in hashes.items()},'errors':errors,
            'limits':['Result verification does not independently recompute full benchmark fields, which were not saved.',
                      'Tests, true residuals and instrumented per-rank timers do not measure pure network time.']}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))
    if errors:raise SystemExit(1)


if __name__=='__main__':main()
