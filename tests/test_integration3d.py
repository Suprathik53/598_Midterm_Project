#!/usr/bin/env python3
"""Cluster-safe small 3D verification against independent equations."""
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
EXE = ROOT/'build'/'implicit_heat_3d'
STENCIL = ROOT/'build'/'test_stencil3d'
MPI = os.environ.get('MPIEXEC', 'mpirun')


def invoke(p, dims, n=(7, 5, 3), solver='cg', extra=(), success=True, field=True):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/'field.txt'
        cmd = [MPI, '-np', str(p), str(EXE), '--Nx', str(n[0]), '--Ny', str(n[1]), '--Nz', str(n[2]),
               '--px', str(dims[0]), '--py', str(dims[1]), '--pz', str(dims[2]),
               '--steps', '1', '--warmup-steps', '0', '--tol', '1e-10',
               '--solver', solver]
        if '--hx' not in extra:
            cmd += ['--h', '.1']
        if '--dt' not in extra:
            cmd += ['--r', '2']
        if field:
            cmd += ['--dump-field', str(path)]
        cmd += list(extra)
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
        if not success:
            assert p.returncode != 0, (cmd,p.stdout,p.stderr)
            try:
                return json.loads(p.stdout.strip().splitlines()[-1]), None
            except (ValueError,IndexError):
                return None, None
        assert p.returncode == 0, (cmd,p.stdout,p.stderr)
        record = json.loads(p.stdout.strip().splitlines()[-1])
        assert record['status']=='ok' and record['residual_rel_max'] <= record['tol']
        return record, [float(s) for s in path.read_text().splitlines()] if field else None


def initial(n, kind='gaussian'):
    values=[]
    for i in range(n[0]):
        for j in range(n[1]):
            for k in range(n[2]):
                u,v,w=(i+1)/(n[0]+1),(j+1)/(n[1]+1),(k+1)/(n[2]+1)
                a=math.sin(math.pi*u)*math.sin(math.pi*v)*math.sin(math.pi*w)
                if kind=='gaussian':
                    a*=.25+1.1*math.exp(-((u-.30)**2+(v-.35)**2+(w-.40)**2)/.012)+.65*math.exp(-((u-.74)**2+(v-.63)**2+(w-.67)**2)/.006)
                values.append(a)
    return values


def operator(n, x, coeff):
    def at(i,j,k):
        return x[(i*n[1]+j)*n[2]+k] if 0<=i<n[0] and 0<=j<n[1] and 0<=k<n[2] else 0
    result=[]
    for i in range(n[0]):
        for j in range(n[1]):
            for k in range(n[2]):
                result.append((1+2*sum(coeff))*at(i,j,k)
                    -coeff[0]*(at(i-1,j,k)+at(i+1,j,k))
                    -coeff[1]*(at(i,j-1,k)+at(i,j+1,k))
                    -coeff[2]*(at(i,j,k-1)+at(i,j,k+1)))
    return result


def dense_solve(n,b,coeff):
    m=len(b)
    columns=[]
    for j in range(m):
        v=[0.0]*m; v[j]=1.0; columns.append(operator(n,v,coeff))
    a=[[columns[j][i] for j in range(m)]+[b[i]] for i in range(m)]
    for k in range(m):
        for i in range(k+1,m):
            f=a[i][k]/a[k][k]
            for j in range(k,m+1): a[i][j]-=f*a[k][j]
    x=[0.0]*m
    for i in reversed(range(m)):
        x[i]=(a[i][-1]-sum(a[i][j]*x[j] for j in range(i+1,m)))/a[i][i]
    return x


def close(a,b,tol=1e-8):
    assert len(a)==len(b) and max(abs(x-y) for x,y in zip(a,b))<tol


def main():
    for dims in ((1,1,1),(2,1,1),(1,2,1),(1,1,2),(2,2,1),(2,1,2),(1,2,2),(2,2,2)):
        p=math.prod(dims)
        result=subprocess.run([MPI,'-np',str(p),str(STENCIL),*[str(v) for v in dims]],text=True,capture_output=True,timeout=90)
        assert result.returncode==0,(result.stdout,result.stderr)
        print(result.stdout.strip(),flush=True)
    n=(4,3,2); rhs=initial(n); reference=dense_solve(n,rhs,(2,2,2))
    for solver in ('jacobi','cg'):
        n=(4,3,2)
        for dims in ((1,1,1),(2,1,1),(1,2,1),(1,1,2),(2,2,2)):
            rec,values=invoke(math.prod(dims),dims,n,solver)
            close(values,reference)
            residual=[a-b for a,b in zip(rhs,operator(n,values,(2,2,2)))]
            rel=math.sqrt(sum(v*v for v in residual)/sum(v*v for v in rhs))
            assert rel<=1e-10 and abs(rel-rec['residual_rel_max'])<1e-13
            covered=set()
            for rank in rec['ranks']:
                o=rank['offset']; l=rank['local']
                for i in range(o[0],o[0]+l[0]):
                    for j in range(o[1],o[1]+l[1]):
                        for k in range(o[2],o[2]+l[2]):
                            assert (i,j,k) not in covered
                            covered.add((i,j,k))
            assert len(covered)==math.prod(n)
            for step in rec['step_timings']:
                rows=step['rank_timings']; chosen=max(range(len(rows)),key=lambda i:(rows[i][0],-i))
                assert chosen==step['critical_rank']
                for idx,key in enumerate(('total_s','compute_s','halo_s','reduction_s','verification_s')):
                    assert math.isclose(rows[chosen][idx],step[key],rel_tol=1e-12,abs_tol=1e-12)
            print('PASS',solver,'serial, residual, partition, timing',dims,flush=True)
        rec,values=invoke(8,(2,2,2),(2,2,2),solver)
        close(values,dense_solve((2,2,2),initial((2,2,2)),(2,2,2)))
        rec,values=invoke(2,(2,1,1),(4,3,2),solver,('--init','zero'))
        assert rec['iteration_total']==0 and max(map(abs,values))==0
        rec,_=invoke(2,(2,1,1),(4,3,2),solver,('--init','sine','--tol','10'))
        assert rec['iteration_total']==0
        invoke(2,(2,1,1),(4,3,2),solver,('--max-iter','1'),success=False)
        rec,_=invoke(1,(1,1,1),(1,1,1),solver,('--init','sine','--max-iter','1'))
        assert rec['iteration_total']==1
        print('PASS',solver,'single-cell, zero, initial convergence, cap',flush=True)
        n=(4,3,2); steps=3
        _,values=invoke(4,(2,2,1),n,solver,('--init','sine','--steps',str(steps),'--hx','.1','--hy','.2','--hz','.3','--dt','.02'))
        coeff=(2,.5,.02/.09)
        factor=(1+4*sum(c*math.sin(math.pi/(2*(nn+1)))**2 for c,nn in zip(coeff,n)))**(-steps)
        close(values,[factor*v for v in initial(n,'sine')])
        print('PASS',solver,'unequal-spacing discrete analytic',flush=True)
        errors=[]
        for nn,steps in ((3,2),(7,8),(15,32)):
            n=(nn,nn,nn); h=1/(nn+1); dt=.025/steps
            _,values=invoke(2,(2,1,1),n,solver,('--init','sine','--steps',str(steps),'--h',str(h),'--dt',str(dt)))
            exact=[math.exp(-3*math.pi**2*.025)*v for v in initial(n,'sine')]
            errors.append(math.sqrt(sum((a-b)**2 for a,b in zip(values,exact))/len(values)))
        assert errors[0]>errors[1]>errors[2],errors
        print('PASS',solver,'fixed-time refinement',errors,flush=True)
        peaks=[max(initial((7,5,3)))]
        for count in (1,2,3):
            _,values=invoke(4,(2,2,1),(7,5,3),solver,('--steps',str(count)))
            assert min(values)>=-1e-10
            peaks.append(max(values))
        assert all(a>=b-1e-10 for a,b in zip(peaks,peaks[1:])),peaks
        print('PASS',solver,'positive and nonincreasing peaks',peaks,flush=True)
    # Recursive CG convergence must not override a failing independently recomputed residual.
    mismatch=False
    for tol in ('1e-14','1e-15','1e-16','1e-17','1e-18'):
        cmd=[MPI,'-np','4',str(EXE),'--Nx','7','--Ny','5','--Nz','3','--px','2','--py','2','--pz','1',
             '--h','.1','--r','2','--steps','1','--warmup-steps','0','--solver','cg','--tol',tol]
        p=subprocess.run(cmd,text=True,capture_output=True,timeout=90)
        rec=json.loads(p.stdout.strip().splitlines()[-1])
        step=rec['step_timings'][0]
        if step['recursive_residual']<=float(tol)<step['true_residual']:
            assert p.returncode!=0 and rec['status']=='nonconverged'
            print('PASS CG recursive/true mismatch rejected',tol,step['recursive_residual'],step['true_residual'],flush=True)
            mismatch=True; break
    assert mismatch, 'Could not construct CG residual mismatch on this MPI/compiler'
    with tempfile.TemporaryDirectory() as tmp:
        prefix=str(Path(tmp)/'slice')
        cmd=[MPI,'-np','4',str(EXE),'--Nx','7','--Ny','5','--Nz','3','--px','2','--py','2','--pz','1',
             '--h','.1','--r','2','--steps','1','--warmup-steps','0','--tol','1e-10',
             '--slice-prefix',prefix,'--snapshot-steps','0,1','--dump-field',str(Path(tmp)/'field')]
        p=subprocess.run(cmd,text=True,capture_output=True,timeout=90)
        assert p.returncode==0,(p.stdout,p.stderr)
        initial_field=initial((7,5,3))
        final_field=[float(v) for v in (Path(tmp)/'field').read_text().splitlines()]
        for step,full in ((0,initial_field),(1,final_field)):
            image=[float(v) for line in Path(prefix+f'_step{step}.csv').read_text().splitlines() for v in line.split(',')]
            expected=[full[(i*5+j)*3+1] for i in range(7) for j in range(5)]
            close(image,expected,tol=1e-12)
    print('PASS central slice initial/final',flush=True)
    for args in (('--r','0'),('--tol','nan'),('--max-iter','0'),('--px','0'),('--Nx','0'),('--dt','-1'),('--r','2','--dt','.1')):
        invoke(2,(2,1,1),extra=args,success=False)
    print('PASS invalid arguments',flush=True)
    print('All 3D integration tests passed.',flush=True)


if __name__=='__main__': main()
