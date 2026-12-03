#!/usr/bin/env python3
"""Validate 3D layouts on two distinct nodes inside an exclusive allocation."""
from collections import Counter
import json
from pathlib import Path
import subprocess
import tempfile
from test_integration3d import initial, dense_solve, close

root=Path(__file__).resolve().parents[1]
n=(9,5,3)
reference=dense_solve(n,initial(n),(2,2,2))
for solver in ('jacobi','cg'):
    for dims in ((8,1,1),(4,2,1),(2,2,2)):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'out.json'; field=Path(tmp)/'field.txt'
            cmd=['mpirun','--bind-to','core','--map-by','ppr:4:node','-np','8',
                 str(root/'build'/'implicit_heat_3d'),'--Nx','9','--Ny','5','--Nz','3',
                 '--px',str(dims[0]),'--py',str(dims[1]),'--pz',str(dims[2]),
                 '--h','.1','--r','2','--steps','1','--warmup-steps','0','--solver',solver,
                 '--tol','1e-10','--dump-field',str(field),'--output',str(out)]
            proc=subprocess.run(cmd,text=True,capture_output=True,timeout=120)
            assert proc.returncode==0,(cmd,proc.stdout,proc.stderr)
            record=json.loads(out.read_text())
            assert record['status']=='ok' and record['residual_rel_max']<=record['tol']
            assert sorted(Counter(r['host'] for r in record['ranks']).values())==[4,4]
            close([float(v) for v in field.read_text().splitlines()],reference)
            print('PASS two-node',solver,dims,flush=True)
print('All two-node 3D layout tests passed.',flush=True)
