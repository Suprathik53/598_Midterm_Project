#!/usr/bin/env python3
"""Plot actual central-z slices from one 3D evolution run."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

p=argparse.ArgumentParser()
p.add_argument('data',type=Path)
p.add_argument('--output',type=Path,required=True)
a=p.parse_args()
r=json.loads((a.data/'run.json').read_text(encoding='utf-8'))
if r['status']!='ok' or r['steps_completed']!=r['steps_requested'] or r['residual_rel_max']>r['tol']:
    raise SystemExit('Evolution run failed validation')
paths=sorted(a.data.glob('center_step*.csv'),key=lambda x:int(x.stem.split('step')[-1]))
if not paths or int(paths[0].stem.split('step')[-1])!=0: raise SystemExit('Initial snapshot missing')
images=[np.loadtxt(f,delimiter=',') for f in paths]
if any(x.shape!=tuple(r['N'][:2]) for x in images): raise SystemExit('Slice size mismatch')
if not all(np.isfinite(x).all() for x in images): raise SystemExit('Nonfinite field')
vmax=max(float(x.max()) for x in images)
fig,axes=plt.subplots(1,len(paths),figsize=(4*len(paths),4.5),squeeze=False)
for ax,path,image in zip(axes[0],paths,images):
    step=int(path.stem.split('step')[-1])
    lengthx=(r['N'][0]+1)*r['h'][0]; lengthy=(r['N'][1]+1)*r['h'][1]
    extent=[r['h'][0],lengthx-r['h'][0],r['h'][1],lengthy-r['h'][1]]
    im=ax.imshow(image.T,origin='lower',extent=extent,vmin=0,vmax=vmax,cmap='inferno',aspect='equal')
    time=step*r['dt']
    ax.set(xlabel='x',ylabel='y',title=f'step {step}\nt={time:.4g}')
fig.colorbar(im,ax=axes.ravel().tolist(),label='temperature',shrink=.75)
fig.suptitle('Actual central-z heat slices; shared color scale')
a.output.parent.mkdir(parents=True,exist_ok=True)
fig.savefig(a.output,dpi=220,bbox_inches='tight'); plt.close(fig)
print(f'Plotted {len(paths)} snapshots from {a.data}')
