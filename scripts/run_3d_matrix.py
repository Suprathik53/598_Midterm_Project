#!/usr/bin/env python3
"""Run the documented rectangular 3D pilot/core inside a two-node allocation."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SHAPES = {'cube': (128,128,128), 'long': (256,128,64), 'thin': (512,128,32)}
LAYOUTS = {
    8: {'slab': (8,1,1), 'pencil': (4,2,1), 'block': (2,2,2)},
    16: {'slab': (16,1,1), 'pencil': (4,4,1), 'block': (4,2,2)},
    32: {'slab': (32,1,1), 'pencil': (8,4,1), 'block': (4,4,2)},
    64: {'slab': (64,1,1), 'pencil': (8,8,1), 'block': (4,4,4)},
}


def hashfile(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--mode',choices=('pilot','core'),required=True)
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--repeats',type=int)
    parser.add_argument('--timeout',type=int,default=600)
    parser.add_argument('--seed',type=int,default=598)
    parser.add_argument('--dry-run',action='store_true')
    args=parser.parse_args()
    repeats=args.repeats if args.repeats is not None else (1 if args.mode=='pilot' else 5)
    if repeats<1 or args.timeout<1: parser.error('repeats and timeout must be positive')
    cases=[]
    for name,n in SHAPES.items():
        for trial in range(1,repeats+1):
            for solver in ('jacobi','cg'):
                cases.append((name,n,1,'baseline',(1,1,1),solver,trial))
                for p in ((8,64) if args.mode=='pilot' else (8,16,32,64)):
                    for layout,dims in LAYOUTS[p].items():
                        cases.append((name,n,p,layout,dims,solver,trial))
    random.Random(args.seed).shuffle(cases)
    if not args.dry_run: args.output_dir.mkdir(parents=True,exist_ok=True)
    binary=ROOT/'build'/'implicit_heat_3d'
    source_hash=hashfile(ROOT/'src'/'3d'/'main.cpp')
    header_hash=hashfile(ROOT/'src'/'3d'/'heat3d.hpp')
    binary_hash=hashfile(binary) if not args.dry_run else None
    failures=0
    for order,(shape,n,p,layout,dims,solver,trial) in enumerate(cases):
        name=f'{shape}_{solver}_P{p}_{layout}_trial{trial}'
        path=args.output_dir/(name+'.json')
        mapping=['--map-by','core'] if p==1 else ['--map-by',f'ppr:{p//2}:node']
        cmd=['mpirun','--bind-to','core','--report-bindings',*mapping,'-np',str(p),str(binary),
             '--Nx',str(n[0]),'--Ny',str(n[1]),'--Nz',str(n[2]),
             '--px',str(dims[0]),'--py',str(dims[1]),'--pz',str(dims[2]),
             '--h','.01','--r','2','--alpha','1','--solver',solver,
             '--tol','1e-8','--steps','5','--warmup-steps','1','--trial',str(trial)]
        if args.dry_run:
            print(name, ' '.join(cmd)); continue
        if path.exists():
            try:
                old=json.loads(path.read_text(encoding='utf-8'))
                if old.get('status')=='ok': print('SKIP validated record',name,flush=True); continue
            except (ValueError,OSError): pass
            print('PRESERVE existing failed or malformed record',name,flush=True); failures+=1; continue
        print('RUN',name,flush=True)
        record={'status':'failed','reason_if_failed':'no solver record'}
        stdout=stderr=''
        try:
            proc=subprocess.run(cmd,capture_output=True,text=True,timeout=args.timeout)
            stdout,stderr=proc.stdout,proc.stderr
            if stdout.strip(): record=json.loads(stdout.strip().splitlines()[-1])
            hosts=[x['host'] for x in record.get('ranks',[])]
            counts=sorted(hosts.count(host) for host in set(hosts))
            expected=[1] if p==1 else [p//2,p//2]
            if proc.returncode:
                record.update(status='failed',reason_if_failed=f'exit {proc.returncode}')
            elif record.get('status')!='ok':
                record['reason_if_failed']='solver reported failure'
            elif len(hosts)!=p or counts!=expected or record.get('cart_dims')!=list(dims):
                record.update(status='failed',reason_if_failed='unexpected actual placement or layout')
            elif record.get('steps_completed')!=5 or record.get('residual_rel_max',float('inf'))>1e-8:
                record.update(status='failed',reason_if_failed='incomplete steps or residual failure')
        except (ValueError,KeyError,subprocess.TimeoutExpired,OSError) as exc:
            record={'status':'failed','reason_if_failed':str(exc)}
            if isinstance(exc,subprocess.TimeoutExpired):
                stdout=exc.stdout.decode(errors='replace') if isinstance(exc.stdout,bytes) else (exc.stdout or '')
                stderr=exc.stderr.decode(errors='replace') if isinstance(exc.stderr,bytes) else (exc.stderr or '')
        (args.output_dir/(name+'.stdout.txt')).write_text(stdout,encoding='utf-8')
        (args.output_dir/(name+'.stderr.txt')).write_text(stderr,encoding='utf-8')
        record.update(run_id=name,study='shape_layout',mode=args.mode,shape=shape,layout=layout,planned_N=n,
                      planned_P=p,planned_dims=dims,trial=trial,seed=args.seed,order=order,
                      job_id=os.environ.get('SLURM_JOB_ID'),timestamp_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                      source_sha256=source_hash,header_sha256=header_hash,binary_sha256=binary_hash,command=cmd)
        with tempfile.NamedTemporaryFile('w',encoding='utf-8',dir=args.output_dir,delete=False) as f:
            json.dump(record,f,indent=2,allow_nan=False); f.write('\n'); temp=f.name
        os.replace(temp,path)
        if record['status']!='ok':
            failures+=1; print('FAILED',name,record.get('reason_if_failed'),flush=True)
    print(f'Finished {len(cases)} requested configurations; {failures} failed or require review.',flush=True)
    return bool(failures)


if __name__=='__main__': raise SystemExit(main())
