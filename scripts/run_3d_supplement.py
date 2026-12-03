#!/usr/bin/env python3
"""Matched-unknown 2D/3D and 3D weak-scaling experiments in one allocation."""
import argparse
from collections import Counter
import datetime
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parents[1]


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output-dir',type=Path,required=True)
    p.add_argument('--repeats',type=int,default=5)
    p.add_argument('--seed',type=int,default=113)
    p.add_argument('--timeout',type=int,default=600)
    p.add_argument('--dry-run',action='store_true')
    a=p.parse_args()
    if a.repeats<1 or a.timeout<1: p.error('repeats and timeout must be positive')
    pairs=[('small',512,(64,64,64)),('large',1024,(128,128,64))]
    layouts={1:(1,1,1),8:(2,2,2),64:(4,4,4)}
    cases=[]
    for trial in range(1,a.repeats+1):
        for solver in ('jacobi','cg'):
            for label,n2,n3 in pairs:
                for ranks,dims in layouts.items():
                    cases.append(('matched',label,2,n2,ranks,None,solver,trial))
                    cases.append(('matched',label,3,n3,ranks,dims,solver,trial))
            for n,ranks in ((64,1),(128,8),(256,64)):
                cases.append(('weak','local64',3,(n,n,n),ranks,layouts[ranks],solver,trial))
    random.Random(a.seed).shuffle(cases)
    if not a.dry_run: a.output_dir.mkdir(parents=True,exist_ok=True)
    failures=0
    for order,(study,label,dimension,n,ranks,dims,solver,trial) in enumerate(cases):
        name=f'{study}_{label}_{dimension}d_{solver}_P{ranks}_trial{trial}'
        path=a.output_dir/(name+'.json')
        mapping=['--map-by','core'] if ranks==1 else ['--map-by',f'ppr:{ranks//2}:node']
        binary=ROOT/'build'/('implicit_heat' if dimension==2 else 'implicit_heat_3d')
        cmd=['mpirun','--bind-to','core','--report-bindings',*mapping,'-np',str(ranks),str(binary)]
        if dimension==2: cmd+=['--N',str(n)]
        else: cmd+=['--Nx',str(n[0]),'--Ny',str(n[1]),'--Nz',str(n[2]),
                    '--px',str(dims[0]),'--py',str(dims[1]),'--pz',str(dims[2]),'--h','.01']
        cmd+=['--solver',solver,'--r','2','--tol','1e-8','--steps','5','--warmup-steps','1','--trial',str(trial)]
        if a.dry_run: print(name,' '.join(cmd));continue
        if path.exists(): print('PRESERVE existing record',name,flush=True);continue
        print('RUN',name,flush=True)
        out=err='';record={'status':'failed','reason_if_failed':'no solver output'}
        try:
            proc=subprocess.run(cmd,capture_output=True,text=True,timeout=a.timeout)
            out,err=proc.stdout,proc.stderr
            if out.strip(): record=json.loads(out.strip().splitlines()[-1])
            hosts=record.get('hostname_by_rank',[]) if dimension==2 else [r['host'] for r in record.get('ranks',[])]
            expected=[1] if ranks==1 else [ranks//2,ranks//2]
            if proc.returncode: record.update(status='failed',reason_if_failed=f'exit {proc.returncode}')
            elif record.get('status')!='ok' or record.get('steps_completed')!=5 or record.get('residual_rel_max',float('inf'))>1e-8:
                record.update(status='failed',reason_if_failed='invalid solve or residual')
            elif len(hosts)!=ranks or sorted(Counter(hosts).values())!=expected:
                record.update(status='failed',reason_if_failed='unexpected node placement')
        except (OSError,ValueError,KeyError,subprocess.TimeoutExpired) as e:
            record={'status':'failed','reason_if_failed':str(e)}
            if isinstance(e,subprocess.TimeoutExpired):
                out=e.stdout.decode(errors='replace') if isinstance(e.stdout,bytes) else (e.stdout or '')
                err=e.stderr.decode(errors='replace') if isinstance(e.stderr,bytes) else (e.stderr or '')
        (a.output_dir/(name+'.stdout.txt')).write_text(out,encoding='utf-8')
        (a.output_dir/(name+'.stderr.txt')).write_text(err,encoding='utf-8')
        record.update(run_id=name,study=study,pair=label,dimension=dimension,trial=trial,seed=a.seed,order=order,
                      planned_P=ranks,job_id=os.environ.get('SLURM_JOB_ID'),timestamp_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                      binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),command=cmd)
        with tempfile.NamedTemporaryFile('w',encoding='utf-8',dir=a.output_dir,delete=False) as f:
            json.dump(record,f,indent=2,allow_nan=False);f.write('\n');tmp=f.name
        os.replace(tmp,path)
        if record['status']!='ok': failures+=1;print('FAILED',name,record.get('reason_if_failed'),flush=True)
    print(f'Finished {len(cases)} requested trials; {failures} failures',flush=True)
    return bool(failures)


if __name__=='__main__': raise SystemExit(main())
